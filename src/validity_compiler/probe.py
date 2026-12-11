#!/usr/bin/env python3
"""Module 4A: Pure-Code Algebraic Structural Prober (0 LLM Calls).

Deterministically scans counts.csv + samples.csv + target specification to produce
structural candidates ONLY (never auto-assigns unconfirmed scientific roles!).

Structural candidate classes discovered purely from contingency-table algebra:
  1. complete_confounding_candidates:
     Column X whose contingency table with target variable Y is block-diagonal
     (every level of X maps to exactly 1 level of Y, with |X| >= 2).
     NOTE: Could be a real confounded batch OR a redundant group alias — MUST be
     disambiguated by confirmed semantic role / study description, never assumed!
  2. complete_block_pairing_candidates:
     Column X where every level of X spans >= 2 levels of Y (and covers all contrast
     levels cleanly, e.g., airway `cell` 4x2 or parathyroid `patient` 4x2).
  3. estimable_covariate_candidates:
     Column X with >= 2 levels that crosses Y without complete confounding and leaves
     residual df >= 1 when added to `~ X + Y` (structurally includable candidate,
     not automatically scientifically required).
  4. multi_run_library_candidates:
     Column X with repeated values where all non-run design attributes are invariant
     within each value of X (candidate library/biological-unit grouping for collapse).
  5. sample_alignment & reference_id_diagnostics:
     Exact sample ID set alignment (zero silent intersection), HTSeq meta-row check,
     Ensembl version suffix & species prefix compatibility.
"""

from __future__ import annotations

import collections
import csv
import pathlib
import re
from typing import Any

HTSEQ_SUMMARY_ROWS = frozenset({
    "no_feature", "ambiguous", "too_low_aQual", "not_aligned", "alignment_not_unique",
    "__no_feature", "__ambiguous", "__too_low_aQual", "__not_aligned", "__alignment_not_unique",
})


def _read_counts_header_and_genes(counts_csv: pathlib.Path) -> tuple[list[str], list[str]]:
    with counts_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        sample_cols = [c.strip() for c in header[1:]]
        genes = [row[0].strip() for row in reader if row]
    return sample_cols, genes


def _read_sample_sheet(samples_csv: pathlib.Path) -> tuple[list[str], list[dict[str, str]]]:
    with samples_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        cols = list(reader.fieldnames or [])
        rows = [{k: (v.strip() if v is not None else "") for k, v in row.items()} for row in reader]
    return cols, rows


def _contingency_table(rows: list[dict[str, str]], col_x: str, col_y: str) -> dict[str, dict[str, int]]:
    table: dict[str, dict[str, int]] = collections.defaultdict(lambda: collections.defaultdict(int))
    for r in rows:
        table[r[col_x]][r[col_y]] += 1
    return {x: dict(ys) for x, ys in table.items()}


def probe_study_structure(
    counts_csv: pathlib.Path,
    samples_csv: pathlib.Path,
    target_spec: dict[str, Any],
    sample_id_col: str | None = None,
) -> dict[str, Any]:
    """Produce a deterministic structural fingerprint (0 LLM calls)."""
    count_cols, genes = _read_counts_header_and_genes(counts_csv)
    meta_cols, rows = _read_sample_sheet(samples_csv)
    if not meta_cols:
        raise ValueError("Empty sample sheet")

    sid_col = sample_id_col if (sample_id_col and sample_id_col in meta_cols) else meta_cols[0]
    meta_ids = [r[sid_col] for r in rows]

    # 1. Sample ID integrity (strict, never silent intersection)
    dup_count_cols = [k for k, v in collections.Counter(count_cols).items() if v > 1]
    dup_meta_ids = [k for k, v in collections.Counter(meta_ids).items() if v > 1]
    counts_only = sorted(set(count_cols) - set(meta_ids))
    meta_only = sorted(set(meta_ids) - set(count_cols))
    alignment_ok = (not dup_count_cols and not dup_meta_ids and not counts_only and not meta_only)

    # 2. Gene ID & reference compatibility check
    htseq_rows = [g for g in genes if g in HTSEQ_SUMMARY_ROWS]
    clean_genes = [g for g in genes if g not in HTSEQ_SUMMARY_ROWS]
    ercc_count = sum(1 for g in clean_genes if g.startswith("ERCC-"))
    ensg_ver = sum(1 for g in clean_genes if re.match(r"^ENSG\d+\.\d+$", g))
    ensg_plain = sum(1 for g in clean_genes if re.match(r"^ENSG\d+$", g))
    ensmusg = sum(1 for g in clean_genes if re.match(r"^ENSMUSG\d+", g))
    opaque_gene = sum(1 for g in clean_genes if re.match(r"^GENE_\d+$", g))
    n_endog = max(1, len(clean_genes) - ercc_count)

    gene_id_profile = {
        "total_rows": len(genes),
        "htseq_summary_rows": htseq_rows,
        "ercc_rows": ercc_count,
        "endogenous_rows": len(clean_genes) - ercc_count,
        "frac_ensg_versioned": round(ensg_ver / n_endog, 4),
        "frac_ensg_plain": round(ensg_plain / n_endog, 4),
        "frac_ensmusg": round(ensmusg / n_endog, 4),
        "frac_opaque_id": round(opaque_gene / n_endog, 4),
    }

    species_req = str(target_spec.get("species", "")).lower()
    ref_req = str(target_spec.get("reference", "")).lower()
    require_annot = bool(target_spec.get("require_annotation_mapping", False))

    reference_status = "compatible"
    reference_detail = "ok"
    if require_annot and (species_req in ("", "unknown") or ref_req in ("", "unknown")):
        reference_status = "unknown_reference"
        reference_detail = "Annotation mapping requested but species/reference provenance is unknown"
    elif "sapiens" in species_req and gene_id_profile["frac_ensmusg"] > 0.5:
        reference_status = "cross_species_mismatch"
        reference_detail = "Count matrix contains mouse ENSMUSG IDs while Homo sapiens reference was requested"
    elif "unversioned" in ref_req and gene_id_profile["frac_ensg_versioned"] > 0.5:
        reference_status = "recoverable_version_suffix"
        reference_detail = "ENSG IDs carry trailing .version suffixes; recoverable via stripping"

    # 3. Target contrast inspection
    target_var = str(target_spec.get("variable", ""))
    num_lvl = str(target_spec.get("numerator", ""))
    den_lvl = str(target_spec.get("denominator", ""))
    target_present = target_var in meta_cols
    target_counts: dict[str, int] = {}
    if target_present:
        target_counts = dict(collections.Counter(r[target_var] for r in rows))

    # 4. Contingency-table structural candidate discovery (ZERO column-name hardcoding!)
    confounding_candidates: list[dict[str, Any]] = []
    pairing_candidates: list[dict[str, Any]] = []
    covariate_candidates: list[dict[str, Any]] = []
    collapse_candidates: list[dict[str, Any]] = []
    missing_value_cols: list[str] = []

    n_rows = len(rows)
    contrast_levels = {num_lvl, den_lvl}

    if target_present:
        # Filter rows to those belonging to the requested contrast levels for identifiability checks
        c_rows = [r for r in rows if r[target_var] in contrast_levels]
        n_c = len(c_rows)
        for col in meta_cols:
            if col in (sid_col, target_var):
                continue
            vals = [r[col] for r in c_rows]
            if any(v == "" or v.upper() == "NA" for v in vals):
                missing_value_cols.append(col)
                continue
            unique_vals = sorted(set(vals))
            k = len(unique_vals)
            if k <= 1:
                continue  # Constant column carries no structural variation

            # Check if column is a unique per-row identifier (e.g., run_id, SampleName)
            if k == n_c:
                continue

            ct = _contingency_table(c_rows, col, target_var)

            # A) Multi-run / repeated biological unit candidate:
            #    Does every level of `col` stay invariant on target_var (pure nesting inside target)
            #    while having multiple rows per level?
            max_y_per_x = max(len(ys) for ys in ct.values())
            min_y_per_x = min(len(ys) for ys in ct.values())
            rows_per_x = {x: sum(ys.values()) for x, ys in ct.items()}
            has_repeated_x = any(cnt > 1 for cnt in rows_per_x.values())

            # Purely nested inside Y (every X maps to exactly 1 Y level):
            if max_y_per_x == 1:
                # Could EITHER be complete confounding (e.g., 2 batches == 2 conditions)
                # OR repeated technical runs of libraries (e.g., 6 libraries x 2 runs = 12 rows)
                # OR redundant alias column!
                y_to_x_count = collections.Counter(next(iter(ys.keys())) for ys in ct.values())
                # If every Y level maps to ONLY ONE X level (exact 1-to-1 bijection between X and Y):
                if all(cnt == 1 for cnt in y_to_x_count.values()):
                    confounding_candidates.append({
                        "column": col,
                        "levels": unique_vals,
                        "contingency": ct,
                        "pattern": "block_diagonal_bijection",
                        "ambiguity_note": "Could be complete batch-condition confounding OR redundant group alias OR single biological unit per condition; requires semantic role confirmation.",
                    })
                    if has_repeated_x:
                        collapse_candidates.append({
                            "column": col,
                            "unique_groups": k,
                            "total_rows": n_c,
                            "groups_per_contrast_level": dict(y_to_x_count),
                            "max_rows_per_group": max(rows_per_x.values()),
                            "pattern": "nested_multi_row_unit_single_per_condition",
                        })
                elif has_repeated_x:
                    # Multiple distinct X units per Y level, with >1 rows per X unit -> classic multi-run libraries!
                    collapse_candidates.append({
                        "column": col,
                        "unique_groups": k,
                        "total_rows": n_c,
                        "groups_per_contrast_level": dict(y_to_x_count),
                        "max_rows_per_group": max(rows_per_x.values()),
                        "pattern": "nested_multi_run_libraries",
                    })
                else:
                    # Multiple X levels nested inside Y without crossing -> nested sub-batch confounding
                    confounding_candidates.append({
                        "column": col,
                        "levels": unique_vals,
                        "contingency": ct,
                        "pattern": "nested_block_diagonal_confounding",
                        "ambiguity_note": "Every level of column appears exclusively in one condition; cannot separate from condition if it represents batch/technical factor.",
                    })
            else:
                # X crosses multiple levels of Y!
                # Check residual df if added as additive factor: parameters = k + (|Y|-1) = k + 1
                resid_df_if_added = n_c - (k + 1)
                if resid_df_if_added >= 1:
                    # Complete paired/blocked pattern: every X covers ALL contrast levels cleanly (e.g., 1+1 per donor)
                    is_complete_pair = (
                        min_y_per_x >= len(contrast_levels)
                        and all(all(c == 1 for c in ys.values()) for ys in ct.values())
                    )
                    if is_complete_pair:
                        pairing_candidates.append({
                            "column": col,
                            "levels": unique_vals,
                            "contingency": ct,
                            "residual_df_if_added": resid_df_if_added,
                            "pattern": "complete_1to1_block_pairing",
                            "ambiguity_note": "Structurally matches 1:1 paired/blocked design; confirm via study metadata whether column is biological pairing unit or batch block.",
                        })
                    else:
                        covariate_candidates.append({
                            "column": col,
                            "levels": unique_vals,
                            "contingency": ct,
                            "residual_df_if_added": resid_df_if_added,
                            "balanced": len(set(v for ys in ct.values() for v in ys.values())) == 1,
                            "pattern": "crossed_structurally_includable",
                            "ambiguity_note": "Structurally estimable additive covariate candidate; confirm scientific role before adjusting.",
                        })

    # Compact structural signature hash-friendly summary
    structural_flags = {
        "has_confounding_candidate": len(confounding_candidates) > 0,
        "has_pairing_candidate": len(pairing_candidates) > 0,
        "has_covariate_candidate": len(covariate_candidates) > 0,
        "has_collapse_candidate": len(collapse_candidates) > 0,
        "has_htseq_summary_rows": len(htseq_rows) > 0,
    }

    return {
        "schema": "bioseeki-structural-probe/1",
        "sample_id_col": sid_col,
        "n_samples_raw": n_rows,
        "alignment": {
            "ok": alignment_ok,
            "duplicate_count_cols": dup_count_cols,
            "duplicate_meta_ids": dup_meta_ids,
            "counts_only": counts_only,
            "meta_only": meta_only,
        },
        "target": {
            "variable": target_var,
            "present": target_present,
            "numerator": num_lvl,
            "denominator": den_lvl,
            "level_counts": target_counts,
            "raw_replicates_ok": (
                target_present
                and target_counts.get(num_lvl, 0) >= 2
                and target_counts.get(den_lvl, 0) >= 2
            ),
        },
        "gene_id_profile": gene_id_profile,
        "reference_check": {
            "status": reference_status,
            "detail": reference_detail,
        },
        "missing_value_cols": missing_value_cols,
        "candidates": {
            "confounding": confounding_candidates,
            "pairing": pairing_candidates,
            "covariate": covariate_candidates,
            "collapse": collapse_candidates,
        },
        "structural_flags": structural_flags,
    }
