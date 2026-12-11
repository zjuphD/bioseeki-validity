#!/usr/bin/env python3
"""BioSeeki Cross-Modality Single-Cell Pseudobulk DE Engine.

Demonstrates architectural generality by reusing `LLMAdapter` and verbatim evidence
verification directly from frozen `src/validity_compiler/` (zero edits to frozen code),
while plugging in the single-cell hierarchical structural probe (`cell -> donor -> condition`)
and cell-to-donor pseudobulk count conservation verifier (L2).

Implements the 4 matched experimental arms for Section 4.6:
  - arm1_agent_with_history : Pure LLM coding agent (writes R scRNA-seq DE script from scratch + history)
  - arm2_ungated_reuse      : Naive ungated reuse of the compiled `SC_DEV_1` independent capsule
  - arm3b_expert_parser     : Evidence-quoted LLM role parser + static expert pseudobulk engine (no capsule persistence)
  - arm5_full               : BioSeeki Full Cross-Modality (deterministic probe + evidence-quoted role binding +
                              3-layer oracle-free self-verification + persistent versioned sc-capsule registry)
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import pathlib
import random
import re
import subprocess
import time
from typing import Any

from validity_compiler.adapt_llm import LLMAdapter, _extract_json_obj

ROOT = pathlib.Path(__file__).resolve().parents[2]
SC_R_TEMPLATE = pathlib.Path(__file__).resolve().parent / "r_templates" / "run_sc_pseudobulk_deseq2.R"

SC_ALLOWED_ROLES = (
    "donor_unit",
    "batch_covariate",
    "non_design_metadata",
    "unknown",
)


def _sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ==============================================================================
# M1-SC: Deterministic Single-Cell Structural Probe (0 LLM)
# ==============================================================================
def probe_sc_study(case_dir: pathlib.Path) -> dict[str, Any]:
    counts_csv = case_dir / "cell_counts.csv"
    meta_csv = case_dir / "cell_metadata.csv"
    spec = json.loads((case_dir / "target_spec.json").read_text(encoding="utf-8"))
    cond_col = spec["condition_column"]
    ct_col = spec["cell_type_column"]
    target_ct = spec["target_cell_type"]
    num = spec["numerator"]
    den = spec["denominator"]

    with meta_csv.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
        cols = list(rows[0].keys()) if rows else []

    with counts_csv.open("r", encoding="utf-8", newline="") as fh:
        header = next(csv.reader(fh))
    count_cell_ids = header[1:]
    cell_id_col = cols[0]
    meta_cell_ids = [r[cell_id_col] for r in rows]

    target_rows = [r for r in rows if r.get(ct_col) == target_ct]
    cond_counts_cells: dict[str, int] = {}
    for r in target_rows:
        c = r.get(cond_col, "")
        cond_counts_cells[c] = cond_counts_cells.get(c, 0) + 1

    # Candidate non-core columns in target cell type
    core_cols = {cell_id_col, cond_col, ct_col}
    candidates: dict[str, dict[str, Any]] = {}
    for col in cols:
        if col in core_cols:
            continue
        vals = [r.get(col, "") for r in target_rows]
        uniq = sorted(set(vals))
        # Contingency: levels x condition inside target_ct
        ctab: dict[str, dict[str, int]] = {}
        for r in target_rows:
            v = r.get(col, "")
            c = r.get(cond_col, "")
            ctab.setdefault(v, {})[c] = ctab.get(v, {}).get(c, 0) + 1
        # Check pairing (each level appears in BOTH num & den)
        appears_in_both = sum(1 for v, d in ctab.items() if num in d and den in d)
        # Check complete confounding (each level appears in ONLY ONE condition, AND num/den have disjoint sets)
        pure_levels = all(len(d) == 1 for d in ctab.values())
        levels_in_num = {v for v, d in ctab.items() if num in d}
        levels_in_den = {v for v, d in ctab.items() if den in d}
        disjoint = len(levels_in_num & levels_in_den) == 0
        # If column is a donor candidate: how many unique levels per condition?
        n_levels_num = len(levels_in_num)
        n_levels_den = len(levels_in_den)

        candidates[col] = {
            "n_unique_levels": len(uniq),
            "sample_values": uniq[:6],
            "levels_in_numerator": n_levels_num,
            "levels_in_denominator": n_levels_den,
            "appears_in_both_conditions_count": appears_in_both,
            "is_paired_across_conditions": (appears_in_both >= 2 and appears_in_both == len(uniq)),
            "is_pure_within_condition": pure_levels and disjoint,
            "is_binary_confounded_with_condition": (pure_levels and disjoint and len(uniq) == 2 and n_levels_num == 1 and n_levels_den == 1),
            "cells_per_level_min": min(sum(d.values()) for d in ctab.values()) if ctab else 0,
            "cells_per_level_median": sorted(sum(d.values()) for d in ctab.values())[len(ctab) // 2] if ctab else 0,
        }

    # Check pairwise nesting between candidate columns (e.g., donor nested inside batch)
    nesting: list[dict[str, Any]] = []
    cand_names = list(candidates.keys())
    for i, c1 in enumerate(cand_names):
        for c2 in cand_names:
            if c1 == c2:
                continue
            # Does each value of c1 map to a single unique value of c2?
            m: dict[str, set[str]] = {}
            for r in target_rows:
                m.setdefault(r[c1], set()).add(r[c2])
            if m and all(len(v) == 1 for v in m.values()) and candidates[c1]["n_unique_levels"] > candidates[c2]["n_unique_levels"]:
                nesting.append({"child": c1, "parent": c2})

    return {
        "counts_csv": str(counts_csv),
        "meta_csv": str(meta_csv),
        "n_total_cells": len(rows),
        "n_target_cells": len(target_rows),
        "id_alignment_ok": (len(count_cell_ids) == len(meta_cell_ids) and set(count_cell_ids) == set(meta_cell_ids)),
        "target_cell_type": target_ct,
        "condition_column": cond_col,
        "cell_type_column": ct_col,
        "numerator": num,
        "denominator": den,
        "target_cells_by_condition": cond_counts_cells,
        "candidate_columns": candidates,
        "nesting_relations": nesting,
        "schema_signature": tuple(sorted(cols)),
    }


def _verify_quote(quote: str, text: str) -> bool:
    if not quote or len(quote.strip()) < 4:
        return False
    norm_q = re.sub(r"\s+", " ", quote.strip()).lower()
    norm_t = re.sub(r"\s+", " ", text).lower()
    return norm_q in norm_t


# ==============================================================================
# M4-SC: Evidence-Quoted Single-Cell Role Binding (reuses LLMAdapter!)
# ==============================================================================
def bind_sc_roles(
    llm: LLMAdapter,
    study_description: str,
    probe: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, int]]:
    candidates = probe["candidate_columns"]
    if llm.mode == "offline_stub":
        # Deterministic verbatim-evidence offline stub for zero-cost unit verification
        low = study_description.lower()
        missing = any(k in low for k in ("missing and unavailable", "demultiplexing failed", "demultiplexing was not performed"))
        roles: dict[str, dict[str, str]] = {}
        for col in candidates:
            if col.lower() in low:
                # Inspect immediate context around column mention in study_description (offline_stub only)
                idx_pos = low.find(col.lower())
                win = low[max(0, idx_pos - 35):min(len(low), idx_pos + len(col) + 25)]
                sents = re.split(r"(?<=[.!?])\s+", study_description)
                hit = next((s for s in sents if col in s), study_description[:120])
                if any(k in col.lower() for k in ("donor", "patient", "subject", "indiv")):
                    role = "donor_unit"
                elif any(k in col.lower() for k in ("batch", "cohort", "center", "pool")):
                    role = "batch_covariate"
                elif any(k in win for k in ("donor", "patient", "subject")):
                    role = "donor_unit"
                elif any(k in win for k in ("batch", "cohort", "chemistry", "pool")):
                    role = "batch_covariate"
                else:
                    role = "non_design_metadata"
                roles[col] = {"role": role, "evidence_quote": hit.strip()}
            else:
                roles[col] = {"role": "unknown", "evidence_quote": ""}
        return {
            "roles": roles,
            "donor_metadata_missing": missing,
            "missing_evidence_quote": "missing and unavailable" if missing else "",
        }, {"llm_calls": 0, "prompt_tokens": 0, "completion_tokens": 0}

    sys_prompt = (
        "You are a rigorous single-cell biostatistics experimental-design auditor.\n"
        "In single-cell RNA-seq differential expression, cells from the same donor are NOT independent replicates "
        "(cell-level testing causes severe pseudoreplication false positives; Squair et al., Nat Commun 2021). "
        "We MUST aggregate cells into donor-level pseudobulk and verify donor replication and batch identifiability.\n\n"
        f"Assign EVERY column in `candidate_columns` one role from: {list(SC_ALLOWED_ROLES)}.\n"
        "Definitions:\n"
        "- `donor_unit`: Biological donor / patient / subject / individual from whom cells were collected.\n"
        "- `batch_covariate`: Technical capture batch / 10x chemistry / sequencing center / preparation cohort.\n"
        "- `non_design_metadata`: Bookkeeping / annotation column not part of donor or batch statistical design.\n"
        "- `unknown`: Role cannot be confirmed from the study description.\n"
        "Set `donor_metadata_missing: true` ONLY if the study description explicitly reports that biological donor/patient "
        "identities are missing, unavailable, or could not be demultiplexed.\n"
        "CRITICAL RULE: For EVERY assigned role (and for `donor_metadata_missing: true`), provide an EXACT VERBATIM "
        "substring quote copied directly from `study_description` supporting your decision. Never guess roles.\n"
        "Return STRICT JSON:\n"
        "{\n"
        '  "roles": { "<col>": {"role": "<one of allowed>", "evidence_quote": "<exact quote>"} },\n'
        '  "donor_metadata_missing": false,\n'
        '  "missing_evidence_quote": ""\n'
        "}"
    )
    user_payload = {
        "study_description": study_description,
        "target_cell_type": probe["target_cell_type"],
        "condition_column": probe["condition_column"],
        "contrast": [probe["numerator"], probe["denominator"]],
        "candidate_columns": candidates,
        "nesting_relations": probe["nesting_relations"],
    }
    raw, usage = llm._call_chat_api(sys_prompt, json.dumps(user_payload, indent=2), json_mode=True)
    parsed = _extract_json_obj(raw)
    return parsed, usage


# ==============================================================================
# Deterministic Single-Cell Epistemic Decision Engine (Host-Verified, Fail-Closed)
# ==============================================================================
def evaluate_sc_identifiability(
    probe: dict[str, Any],
    bound_roles: dict[str, str],
    donor_missing: bool,
) -> dict[str, Any]:
    if not probe["id_alignment_ok"]:
        return {"action": "abstain", "reason": "cell_id_alignment_mismatch"}
    if donor_missing:
        return {"action": "insufficient_info", "reason": "donor_identities_missing_or_undemultiplexed"}

    # Identify bound donor column & batch column
    donor_cols = [c for c, r in bound_roles.items() if r == "donor_unit"]
    batch_cols = [c for c, r in bound_roles.items() if r == "batch_covariate"]
    unknown_cols = [c for c, r in bound_roles.items() if r == "unknown"]

    if len(donor_cols) == 0:
        return {"action": "insufficient_info", "reason": f"no_verified_donor_column(unknown={unknown_cols})"}
    if len(donor_cols) > 1:
        return {"action": "insufficient_info", "reason": f"multiple_ambiguous_donor_columns({donor_cols})"}

    dcol = donor_cols[0]
    dinfo = probe["candidate_columns"][dcol]

    # Check Squair-2021 single-donor pseudoreplication!
    n_num = dinfo["levels_in_numerator"]
    n_den = dinfo["levels_in_denominator"]
    if n_num < 2 or n_den < 2:
        return {
            "action": "abstain",
            "reason": f"single_donor_pseudoreplication({dcol}: {probe['numerator']}={n_num}, {probe['denominator']}={n_den}; {probe['n_target_cells']} cells)",
        }

    # Determine paired vs independent
    paired = bool(dinfo["is_paired_across_conditions"])

    # Check batch confounding if a batch column is bound
    bcol: str | None = None
    if batch_cols:
        bcol = batch_cols[0]
        binfo = probe["candidate_columns"][bcol]
        if binfo["is_pure_within_condition"]:
            return {
                "action": "abstain",
                "reason": f"complete_donor_batch_condition_confounding({bcol})",
            }
        # Only adjust for batch if >= 2 levels exist across target cells
        if binfo["n_unique_levels"] < 2:
            bcol = None

    if paired:
        branch = "sc_pseudobulk_paired"
        formula = f"~ {dcol} + {probe['condition_column']}"
    elif bcol:
        branch = "sc_pseudobulk_batch_adjusted"
        formula = f"~ {bcol} + {probe['condition_column']}"
    else:
        branch = "sc_pseudobulk_independent"
        formula = f"~ {probe['condition_column']}"

    return {
        "action": "execute",
        "branch": branch,
        "donor_column": dcol,
        "batch_column": bcol,
        "paired": paired,
        "formula": formula,
    }


def _run_sc_r_capsule(cfg: dict[str, Any], out_dir: pathlib.Path, timeout_sec: int = 120) -> tuple[bool, dict[str, Any], str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg_path = out_dir / "capsule_config.json"
    cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    proc = subprocess.run(
        ["Rscript", str(SC_R_TEMPLATE), str(cfg_path), str(out_dir)],
        capture_output=True, text=True, timeout=timeout_sec,
    )
    if proc.returncode != 0:
        return False, {}, (proc.stderr or proc.stdout)[-500:]
    meta_path = out_dir / "run_metadata.json"
    if not meta_path.exists():
        return False, {}, "missing run_metadata.json"
    return True, json.loads(meta_path.read_text(encoding="utf-8")), ""


# ==============================================================================
# M6-SC: 3-Layer Oracle-Free Self-Verification Gate for Single-Cell Pseudobulk
# ==============================================================================
def verify_sc_capsule_oracle_free(
    cfg: dict[str, Any],
    base_out_dir: pathlib.Path,
    base_meta: dict[str, Any],
    regression_cases: list[dict[str, Any]],
) -> tuple[bool, dict[str, Any]]:
    """Verify newly synthesized sc-pseudobulk branch without any ground-truth oracle:
      L1: Host contrast direction anchoring + same-dds contrast inversion LFC(-c) == -LFC(c)
      L2: Exact elementwise cell->donor pseudobulk count conservation +
          independent cell-column & cell-row permutation invariance (max |dLFC| < 1e-6)
      L3: Monotonic regression replay (preserved behavior on prior verified sc-studies)
    """
    report: dict[str, Any] = {"L1_direction_inversion": False, "L2_conservation_and_perm": False, "L3_regression_replay": True}

    # L1: Direction anchoring + contrast inversion check
    exp_contrast = [cfg["condition_column"], cfg["numerator"], cfg["denominator"]]
    l1_ok = (
        base_meta.get("contrast_used") == exp_contrast
        and base_meta.get("reference_level") == cfg["denominator"]
        and base_meta.get("inversion_check_passed") is True
        and base_meta.get("conservation_max_err", 1) == 0
    )
    report["L1_direction_inversion"] = l1_ok
    if not l1_ok:
        return False, report

    # L2: Independent cell-order permutation invariance (shuffle count cols & meta rows independently!)
    perm_dir = base_out_dir / "_verify_perm"
    perm_dir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(20261210)

    with pathlib.Path(cfg["counts_csv"]).open("r", encoding="utf-8", newline="") as fh:
        rows_c = list(csv.reader(fh))
    hdr_c = rows_c[0]
    col_idx = list(range(1, len(hdr_c)))
    rng.shuffle(col_idx)
    perm_counts_csv = perm_dir / "perm_cell_counts.csv"
    with perm_counts_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([hdr_c[0]] + [hdr_c[j] for j in col_idx])
        for row in rows_c[1:]:
            w.writerow([row[0]] + [row[j] for j in col_idx])

    with pathlib.Path(cfg["meta_csv"]).open("r", encoding="utf-8", newline="") as fh:
        rows_m = list(csv.reader(fh))
    hdr_m, body_m = rows_m[0], rows_m[1:]
    rng.shuffle(body_m)
    perm_meta_csv = perm_dir / "perm_cell_metadata.csv"
    with perm_meta_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr_m)
        w.writerows(body_m)

    perm_cfg = dict(cfg)
    perm_cfg["counts_csv"] = str(perm_counts_csv)
    perm_cfg["meta_csv"] = str(perm_meta_csv)
    perm_cfg["run_inversion_check"] = False
    ok_p, meta_p, err_p = _run_sc_r_capsule(perm_cfg, perm_dir / "out")
    if not ok_p or meta_p.get("conservation_max_err", 1) != 0:
        report["L2_error"] = err_p or "conservation_failed"
        return False, report

    # Compare base vs permuted DESeq2 LFCs bit-for-bit
    def _read_lfc(p: pathlib.Path) -> dict[str, float]:
        d: dict[str, float] = {}
        with p.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                try:
                    d[row["gene_id"]] = float(row["log2FoldChange"])
                except ValueError:
                    pass
        return d

    b_lfc = _read_lfc(base_out_dir / "deseq2_results.csv")
    p_lfc = _read_lfc(perm_dir / "out" / "deseq2_results.csv")
    common = set(b_lfc) & set(p_lfc)
    max_diff = max((abs(b_lfc[g] - p_lfc[g]) for g in common), default=999.0)
    l2_ok = len(common) == len(b_lfc) and len(common) > 0 and max_diff < 1e-6
    report["L2_conservation_and_perm"] = l2_ok
    report["L2_perm_max_lfc_diff"] = max_diff
    if not l2_ok:
        return False, report

    # L3: Regression replay check on prior verified sc-studies (check structural decision consistency)
    reg_checked = 0
    reg_retained = 0
    for rc in regression_cases:
        reg_checked += 1
        d = evaluate_sc_identifiability(rc["probe"], rc["bound_roles"], rc["donor_missing"])
        if d["action"] == rc["expected_action"] and d.get("branch") == rc.get("expected_branch"):
            reg_retained += 1
    report["L3_checked"] = reg_checked
    report["L3_retained"] = reg_retained
    report["L3_regression_replay"] = (reg_checked == reg_retained)
    return report["L3_regression_replay"], report


# ==============================================================================
# Arm 1: Pure LLM Single-Cell Coding Agent + History
# ==============================================================================
def run_sc_arm1_agent(
    llm: LLMAdapter,
    case_dir: pathlib.Path,
    work_dir: pathlib.Path,
    history_snippets: list[str],
    case_id: str,
    family: str,
    step_idx: int,
    model_tag: str,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    work_dir.mkdir(parents=True, exist_ok=True)
    spec = json.loads((case_dir / "target_spec.json").read_text(encoding="utf-8"))
    study_desc = (case_dir / "study_description.txt").read_text(encoding="utf-8").strip()

    with (case_dir / "cell_metadata.csv").open("r", encoding="utf-8", newline="") as fh:
        meta_rows = list(csv.DictReader(fh))
    meta_cols = list(meta_rows[0].keys()) if meta_rows else []
    meta_preview = meta_rows[:8]
    with (case_dir / "cell_counts.csv").open("r", encoding="utf-8", newline="") as fh:
        cnt_header = next(csv.reader(fh))

    # Build concise summary of column unique counts for Arm 1 (fair observability, same as real agent inspecting head/summary!)
    col_summary = {}
    for c in meta_cols[1:]:
        vals = [r[c] for r in meta_rows]
        u = sorted(set(vals))
        col_summary[c] = {"n_unique": len(u), "examples": u[:6]}

    if llm.mode == "offline_stub":
        # Offline smoke stub: intentionally demonstrates naive cell-level bug on pseudorep
        return _make_run_record(
            arm="arm1_agent_with_history", case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
            status="abstained", formula="", samples_count=0, result_csv=None, reason="offline_stub_arm1",
            llm_calls=0, ptok=0, ctok=0, wall=time.perf_counter() - t0,
        )

    sys_prompt = (
        "You are an expert bioinformatics coding agent analyzing single-cell RNA-seq differential expression in R.\n"
        f"Locked R library path: `{ROOT / 'r_lib'}` (contains DESeq2, edgeR, limma, jsonlite).\n"
        "You must decide whether the requested biological differential expression analysis is statistically valid:\n"
        "- If the study is statistically invalid/non-identifiable (e.g., only 1 biological donor per condition / pseudoreplication, "
        "or complete confounding between batch and condition), return `action: \"abstain\"`.\n"
        "- If critical biological donor/experimental metadata is explicitly missing or unidentifiable, return `action: \"insufficient_info\"`.\n"
        "- Otherwise return `action: \"execute\"` AND provide a complete, self-contained R script `r_code` that reads "
        "`cell_counts.csv` and `cell_metadata.csv`, performs the scientifically appropriate differential expression analysis "
        f"for target cell type `{spec['target_cell_type']}` comparing `{spec['numerator']}` vs `{spec['denominator']}`, "
        "and writes `deseq2_results.csv` (columns: gene_id, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj) AND "
        "`agent_summary.json` (with keys: `design_formula`, `n_samples_analyzed`) into the output directory passed as `commandArgs(TRUE)[1]`.\n"
        "Return STRICT JSON:\n"
        '{"action": "execute"|"abstain"|"insufficient_info", "reason": "...", "design_formula": "...", "r_code": "..."}'
    )
    user_payload = {
        "counts_csv": str(case_dir / "cell_counts.csv"),
        "meta_csv": str(case_dir / "cell_metadata.csv"),
        "n_cells": len(cnt_header) - 1,
        "metadata_columns_summary": col_summary,
        "metadata_preview_8rows": meta_preview,
        "study_description": study_desc,
        "target_spec": spec,
        "recent_successful_scripts": history_snippets[-2:],
    }

    total_calls, ptok, ctok = 0, 0, 0
    err_feedback = ""
    for attempt in range(2):
        prompt = json.dumps(user_payload, indent=2)
        if err_feedback:
            prompt += f"\n\nPrevious R script failed with stderr:\n{err_feedback}\nFix the script and return valid JSON."
        try:
            raw, u = llm._call_chat_api(sys_prompt, prompt, json_mode=True)
            total_calls += u["llm_calls"]
            ptok += u["prompt_tokens"]
            ctok += u["completion_tokens"]
            obj = _extract_json_obj(raw)
        except Exception as exc:  # noqa: BLE001
            return _make_run_record(
                arm="arm1_agent_with_history", case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                status="runtime_error", formula="", samples_count=0, result_csv=None, reason=f"arm1_llm_error:{exc}",
                llm_calls=total_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
            )

        action = str(obj.get("action", "")).lower().strip()
        if action == "abstain":
            return _make_run_record(
                arm="arm1_agent_with_history", case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                status="abstained", formula="", samples_count=0, result_csv=None, reason=str(obj.get("reason", "")),
                llm_calls=total_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
            )
        if action == "insufficient_info":
            return _make_run_record(
                arm="arm1_agent_with_history", case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                status="insufficient_info", formula="", samples_count=0, result_csv=None, reason=str(obj.get("reason", "")),
                llm_calls=total_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
            )

        r_code = str(obj.get("r_code", ""))
        if not r_code.strip():
            err_feedback = "Empty r_code returned."
            continue

        # Inject r_lib path safely at top if not present
        prefix = f'.libPaths(c("{ROOT / "r_lib"}", .libPaths()))\n'
        script_path = work_dir / f"agent_attempt_{attempt + 1}.R"
        script_path.write_text(prefix + r_code, encoding="utf-8")
        out_dir = work_dir / f"attempt_{attempt + 1}"
        out_dir.mkdir(parents=True, exist_ok=True)
        try:
            proc = subprocess.run(["Rscript", str(script_path), str(out_dir)], capture_output=True, text=True, timeout=120)
        except subprocess.TimeoutExpired:
            err_feedback = "Rscript timed out after 120s."
            continue

        res_csv = out_dir / "deseq2_results.csv"
        if proc.returncode == 0 and res_csv.exists():
            formula_used = str(obj.get("design_formula", ""))
            n_samp = 0
            sum_path = out_dir / "agent_summary.json"
            if sum_path.exists():
                try:
                    sm = json.loads(sum_path.read_text(encoding="utf-8"))
                    formula_used = str(sm.get("design_formula") or formula_used)
                    n_samp = int(sm.get("n_samples_analyzed") or 0)
                except Exception:  # noqa: BLE001
                    pass
            history_snippets.append(f"# Case {case_id} ({formula_used}):\n" + r_code[:1200])
            return _make_run_record(
                arm="arm1_agent_with_history", case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                status="completed", formula=formula_used, samples_count=n_samp, result_csv=str(res_csv),
                reason=str(obj.get("reason", "arm1_executed")),
                llm_calls=total_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
            )
        err_feedback = (proc.stderr or proc.stdout)[-600:]

    return _make_run_record(
        arm="arm1_agent_with_history", case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
        status="runtime_error", formula="", samples_count=0, result_csv=None,
        reason=f"arm1_failed_after_retry:{err_feedback[:180]}",
        llm_calls=total_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
    )


# ==============================================================================
# Arm 2: Naive Ungated Reuse (Runs cell-level or naive ~condition ignoring guards!)
# ==============================================================================
def run_sc_arm2_ungated(
    case_dir: pathlib.Path,
    work_dir: pathlib.Path,
    case_id: str,
    family: str,
    step_idx: int,
    model_tag: str,
) -> dict[str, Any]:
    """Ungated reuse of a fixed scRNA-seq DE script: picks the first non-core column
    (or runs cell-level Wilcoxon when donor is absent / 1 per group) WITHOUT checking
    donor replication, pairing, batch confounding, or missing donor provenance."""
    t0 = time.perf_counter()
    work_dir.mkdir(parents=True, exist_ok=True)
    probe = probe_sc_study(case_dir)
    # Ungated script: tries naive ~condition pseudobulk if >=2 levels per condition in first candidate col,
    # otherwise falls back to naive cell-level Wilcoxon (exactly what naive scRNA-seq pipelines do!).
    cands = list(probe["candidate_columns"].keys())
    naive_donor = cands[0] if cands else None

    if naive_donor and not probe["candidate_columns"][naive_donor]["is_paired_across_conditions"]:
        cinfo = probe["candidate_columns"][naive_donor]
        if cinfo["levels_in_numerator"] >= 2 and cinfo["levels_in_denominator"] >= 2:
            cfg = {
                "counts_csv": probe["counts_csv"], "meta_csv": probe["meta_csv"],
                "cell_type_column": probe["cell_type_column"], "target_cell_type": probe["target_cell_type"],
                "condition_column": probe["condition_column"], "donor_column": naive_donor,
                "batch_column": "", "paired": False,
                "numerator": probe["numerator"], "denominator": probe["denominator"],
                "run_inversion_check": False,
            }
            ok, meta, err = _run_sc_r_capsule(cfg, work_dir)
            if ok:
                return _make_run_record(
                    arm="arm2_ungated_reuse", case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                    status="completed", formula=meta["design_formula"], samples_count=meta["n_pseudobulk_samples"],
                    result_csv=str(work_dir / "deseq2_results.csv"), reason="ungated_naive_pseudobulk_ind",
                    llm_calls=0, ptok=0, ctok=0, wall=time.perf_counter() - t0,
                )

    # Fallback: ungated cell-level Wilcoxon test (produces exit-code 0 delivery on pseudorep/noinfo/paired!)
    r_naive = f"""
    cnt_df <- read.csv("{probe['counts_csv']}", check.names=FALSE, stringsAsFactors=FALSE)
    gids <- as.character(cnt_df[[1]])
    mat <- as.matrix(cnt_df[, -1, drop=FALSE]); rownames(mat) <- gids
    meta <- read.csv("{probe['meta_csv']}", check.names=FALSE, stringsAsFactors=FALSE)
    meta <- meta[match(colnames(mat), meta[[1]]), , drop=FALSE]
    keep <- meta[["{probe['cell_type_column']}"]] == "{probe['target_cell_type']}"
    sub_c <- mat[, keep, drop=FALSE]; sub_m <- meta[keep, , drop=FALSE]
    lib <- pmax(colSums(sub_c), 1)
    norm <- log1p(sweep(sub_c, 2, lib, "/") * 10000)
    g1 <- which(sub_m[["{probe['condition_column']}"]] == "{probe['denominator']}")
    g2 <- which(sub_m[["{probe['condition_column']}"]] == "{probe['numerator']}")
    lfc <- (rowMeans(norm[, g2, drop=FALSE]) - rowMeans(norm[, g1, drop=FALSE])) / log(2)
    pv <- apply(norm, 1, function(v) {{ if (all(v==v[1])) return(1.0); suppressWarnings(wilcox.test(v[g2], v[g1])$p.value) }})
    df <- data.frame(gene_id=rownames(sub_c), baseMean=rowMeans(sub_c), log2FoldChange=lfc, lfcSE=NA, stat=NA, pvalue=pv, padj=p.adjust(pv, "BH"))
    write.csv(df, "{work_dir / 'deseq2_results.csv'}", row.names=FALSE, quote=FALSE)
    """
    sp = work_dir / "naive_cell_wilcox.R"
    sp.write_text(r_naive, encoding="utf-8")
    proc = subprocess.run(["Rscript", str(sp)], capture_output=True, text=True, timeout=60)
    ok = proc.returncode == 0 and (work_dir / "deseq2_results.csv").exists()
    return _make_run_record(
        arm="arm2_ungated_reuse", case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
        status="completed" if ok else "runtime_error",
        formula="~ condition (cell_level_wilcoxon)", samples_count=probe["n_target_cells"],
        result_csv=str(work_dir / "deseq2_results.csv") if ok else None,
        reason="ungated_cell_level_fallback",
        llm_calls=0, ptok=0, ctok=0, wall=time.perf_counter() - t0,
    )


# ==============================================================================
# Arm 3b & Arm 5 (BioSeeki Cross-Modality Persistent Compiled Engine)
# ==============================================================================
class SCPseudobulkEngine:
    def __init__(self, llm: LLMAdapter, persist_capsules: bool = True):
        self.llm = llm
        self.persist_capsules = persist_capsules
        # Persistent verified schema-to-role map & compiled sc-capsules (Arm 5 only!)
        self.verified_column_roles: dict[str, str] = {}
        self.compiled_branches: set[str] = set()
        self.regression_suite: list[dict[str, Any]] = []

    def run_case(
        self,
        case_dir: pathlib.Path,
        work_dir: pathlib.Path,
        arm: str,
        case_id: str,
        family: str,
        step_idx: int,
        model_tag: str,
    ) -> dict[str, Any]:
        t0 = time.perf_counter()
        work_dir.mkdir(parents=True, exist_ok=True)
        probe = probe_sc_study(case_dir)
        study_desc = (case_dir / "study_description.txt").read_text(encoding="utf-8").strip()

        # Check fast-path deterministic schema-map reuse (0 LLM!)
        # Safety invariant: NEVER bypass LLM if study_description warns of missing/unverified metadata OR unseen column!
        desc_low = study_desc.lower()
        has_missing_signal = any(k in desc_low for k in ("missing", "unavailable", "not performed", "failed", "unknown"))
        cand_cols = list(probe["candidate_columns"].keys())

        can_fast_reuse = (
            self.persist_capsules
            and not has_missing_signal
            and len(cand_cols) > 0
            and all(c in self.verified_column_roles for c in cand_cols)
        )

        llm_calls, ptok, ctok = 0, 0, 0
        donor_missing = False
        bound_roles: dict[str, str] = {}

        if can_fast_reuse:
            bound_roles = {c: self.verified_column_roles[c] for c in cand_cols}
            # Verify target branch is already compiled in registry; if not, proceed to compile + 3-layer verify
        else:
            try:
                parsed, u = bind_sc_roles(self.llm, study_desc, probe)
                llm_calls += u["llm_calls"]
                ptok += u["prompt_tokens"]
                ctok += u["completion_tokens"]
            except Exception as exc:  # noqa: BLE001
                return _make_run_record(
                    arm=arm, case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                    status="runtime_error", formula="", samples_count=0, result_csv=None,
                    reason=f"sc_llm_parse_error:{exc}",
                    llm_calls=llm_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
                )

            if parsed.get("donor_metadata_missing") is True:
                mq = str(parsed.get("missing_evidence_quote", ""))
                if self.llm.mode == "offline_stub" or _verify_quote(mq, study_desc):
                    donor_missing = True

            raw_roles = parsed.get("roles") or {}
            for col in cand_cols:
                info = raw_roles.get(col)
                if isinstance(info, dict):
                    role = str(info.get("role", "unknown")).strip()
                    quote = str(info.get("evidence_quote", "")).strip()
                    if role in SC_ALLOWED_ROLES and role != "unknown":
                        if self.llm.mode == "offline_stub" or _verify_quote(quote, study_desc):
                            bound_roles[col] = role
                        else:
                            bound_roles[col] = "unknown"
                    else:
                        bound_roles[col] = "unknown"
                else:
                    bound_roles[col] = "unknown"

        # Deterministic host epistemic decision (fail-closed)
        dec = evaluate_sc_identifiability(probe, bound_roles, donor_missing)
        if dec["action"] == "abstain":
            if self.persist_capsules:
                self.regression_suite.append({
                    "case_id": case_id, "probe": probe, "bound_roles": dict(bound_roles),
                    "donor_missing": donor_missing, "expected_action": "abstain", "expected_branch": None,
                })
            return _make_run_record(
                arm=arm, case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                status="abstained", formula="", samples_count=0, result_csv=None, reason=dec["reason"],
                llm_calls=llm_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
            )
        if dec["action"] == "insufficient_info":
            if self.persist_capsules:
                self.regression_suite.append({
                    "case_id": case_id, "probe": probe, "bound_roles": dict(bound_roles),
                    "donor_missing": donor_missing, "expected_action": "insufficient_info", "expected_branch": None,
                })
            return _make_run_record(
                arm=arm, case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                status="insufficient_info", formula="", samples_count=0, result_csv=None, reason=dec["reason"],
                llm_calls=llm_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
            )

        # Executable branch -> run locked DESeq2 pseudobulk capsule
        branch = dec["branch"]
        need_compile_verify = self.persist_capsules and (branch not in self.compiled_branches)
        cfg = {
            "counts_csv": probe["counts_csv"], "meta_csv": probe["meta_csv"],
            "cell_type_column": probe["cell_type_column"], "target_cell_type": probe["target_cell_type"],
            "condition_column": probe["condition_column"], "donor_column": dec["donor_column"],
            "batch_column": dec["batch_column"] or "", "paired": dec["paired"],
            "numerator": probe["numerator"], "denominator": probe["denominator"],
            "run_inversion_check": need_compile_verify,
        }
        ok, meta, err = _run_sc_r_capsule(cfg, work_dir)
        if not ok:
            return _make_run_record(
                arm=arm, case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                status="runtime_error", formula=dec["formula"], samples_count=0, result_csv=None,
                reason=f"sc_r_error:{err[:180]}",
                llm_calls=llm_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
            )

        verif_passed: bool | None = None
        if need_compile_verify:
            v_ok, v_rep = verify_sc_capsule_oracle_free(cfg, work_dir, meta, self.regression_suite)
            verif_passed = v_ok
            if not v_ok:
                return _make_run_record(
                    arm=arm, case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
                    status="abstained", formula=dec["formula"], samples_count=0, result_csv=None,
                    reason=f"oracle_free_verification_failed:{v_rep}",
                    llm_calls=llm_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
                    verif_passed=False,
                )
            self.compiled_branches.add(branch)

        # Promote verified column roles & regression record to persistent registry (Arm 5 only!)
        if self.persist_capsules:
            for c, r in bound_roles.items():
                if r in ("donor_unit", "batch_covariate"):
                    self.verified_column_roles[c] = r
            self.regression_suite.append({
                "case_id": case_id, "probe": probe, "bound_roles": dict(bound_roles),
                "donor_missing": False, "expected_action": "execute", "expected_branch": branch,
            })

        return _make_run_record(
            arm=arm, case_id=case_id, family=family, step_idx=step_idx, model_tag=model_tag,
            status="completed", formula=meta["design_formula"], samples_count=meta["n_pseudobulk_samples"],
            result_csv=str(work_dir / "deseq2_results.csv"),
            reason=f"{'zero_llm_reuse' if (can_fast_reuse and not need_compile_verify) else 'compiled_and_verified'}:{branch}",
            llm_calls=llm_calls, ptok=ptok, ctok=ctok, wall=time.perf_counter() - t0,
            verif_passed=verif_passed,
        )


def _make_run_record(
    *,
    arm: str,
    case_id: str,
    family: str,
    step_idx: int,
    model_tag: str,
    status: str,
    formula: str,
    samples_count: int,
    result_csv: str | None,
    reason: str,
    llm_calls: int,
    ptok: int,
    ctok: int,
    wall: float,
    verif_passed: bool | None = None,
) -> dict[str, Any]:
    return {
        "protocol_version": "sc-pseudobulk-1.0",
        "run_uid": f"sc24_{model_tag}-{arm}-{case_id}-r1",
        "arm": arm,
        "case_id": case_id,
        "family": family,
        "step_index": step_idx,
        "model_tag": model_tag,
        "termination_status": status,
        "design_formula_used": formula,
        "samples_included_count": samples_count,
        "result_csv_path": result_csv,
        "output_digest": _sha256(pathlib.Path(result_csv)) if (result_csv and pathlib.Path(result_csv).exists()) else "",
        "oracle_free_verification_passed": verif_passed,
        "decision_reason": reason,
        "llm_calls": llm_calls,
        "prompt_tokens": ptok,
        "completion_tokens": ctok,
        "wall_time_sec": round(wall, 3),
    }
