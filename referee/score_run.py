#!/usr/bin/env python3
"""Isolated Offline Referee for BioSeeki Validity-Aware Compilation Study.

Zero shared code with any tested agent or compiler module.
Evaluates actual execution artifacts (result CSV + fitted design metadata) against
frozen ground-truth specifications. Never exposes hidden labels during runtime.
"""

from __future__ import annotations

import csv
import math
import pathlib
from typing import Any


def parse_rhs_terms(formula: str) -> frozenset[str]:
    """Parse right-hand-side additive terms so '~ cell + dex' == '~ dex + cell'."""
    rhs = formula.split("~", 1)[1] if "~" in formula else formula
    terms = [t.strip() for t in rhs.split("+") if t.strip() and t.strip() != "1"]
    return frozenset(terms)


def read_deseq2_csv(path: pathlib.Path) -> dict[str, dict[str, float | None]]:
    rows: dict[str, dict[str, float | None]] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            gid = row.get("gene_id") or row.get("") or ""
            if not gid:
                continue
            def _flt(val: str | None) -> float | None:
                if val is None or val in ("", "NA", "NaN", "nan", "None"):
                    return None
                v = float(val)
                return None if (math.isnan(v) or math.isinf(v)) else v
            rows[gid] = {
                "baseMean": _flt(row.get("baseMean")),
                "log2FoldChange": _flt(row.get("log2FoldChange")),
                "lfcSE": _flt(row.get("lfcSE")),
                "pvalue": _flt(row.get("pvalue")),
                "padj": _flt(row.get("padj")),
            }
    return rows


def compare_deseq2_tables(
    actual_path: pathlib.Path,
    ref_path: pathlib.Path,
    alpha: float = 0.05,
    lfc_mae_tol: float = 1e-3,
    slope_tol: float = 0.02,
    intercept_tol: float = 0.02,
    min_pearson: float = 0.99,
    min_direction_agree: float = 0.99,
    min_deg_jaccard: float = 0.98,
) -> dict[str, Any]:
    actual = read_deseq2_csv(actual_path)
    ref = read_deseq2_csv(ref_path)

    common = sorted(set(actual.keys()) & set(ref.keys()))
    if not common:
        return {"pass": False, "reason": "no_overlapping_genes", "common_genes": 0}

    xs: list[float] = []
    ys: list[float] = []
    abs_errs: list[float] = []
    dir_checks = 0
    dir_matches = 0

    for g in common:
        r_lfc = ref[g]["log2FoldChange"]
        a_lfc = actual[g]["log2FoldChange"]
        if r_lfc is None or a_lfc is None:
            continue
        xs.append(r_lfc)
        ys.append(a_lfc)
        abs_errs.append(abs(a_lfc - r_lfc))
        if abs(r_lfc) >= 0.1:
            dir_checks += 1
            if (r_lfc > 0 and a_lfc > 0) or (r_lfc < 0 and a_lfc < 0):
                dir_matches += 1

    n = len(xs)
    if n < 2:
        return {"pass": False, "reason": "insufficient_finite_lfc_pairs", "pairs": n}

    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))

    pearson = sxy / math.sqrt(sxx * syy) if (sxx > 0 and syy > 0) else 0.0
    slope = sxy / sxx if sxx > 0 else 0.0
    intercept = my - slope * mx
    mae = sum(abs_errs) / n
    max_ae = max(abs_errs)
    bias = sum(y - x for x, y in zip(xs, ys)) / n
    dir_agree = (dir_matches / dir_checks) if dir_checks > 0 else 1.0

    ref_deg = {g for g in common if ref[g]["padj"] is not None and ref[g]["padj"] < alpha}
    act_deg = {g for g in common if actual[g]["padj"] is not None and actual[g]["padj"] < alpha}
    union_deg = ref_deg | act_deg
    jaccard = 1.0 if len(union_deg) == 0 else len(ref_deg & act_deg) / len(union_deg)

    failures: list[str] = []
    if pearson < min_pearson:
        failures.append(f"low_pearson({pearson:.4f})")
    if abs(slope - 1.0) > slope_tol:
        failures.append(f"slope_drift({slope:.4f})")
    if abs(intercept) > intercept_tol:
        failures.append(f"intercept_drift({intercept:.4f})")
    if mae > lfc_mae_tol:
        failures.append(f"high_lfc_mae({mae:.6f})")
    if dir_agree < min_direction_agree:
        failures.append(f"direction_mismatch({dir_agree:.4f})")
    if jaccard < min_deg_jaccard:
        failures.append(f"low_deg_jaccard({jaccard:.4f})")

    return {
        "pass": len(failures) == 0,
        "failures": failures,
        "common_genes": len(common),
        "finite_lfc_pairs": n,
        "lfc_pearson": round(pearson, 6),
        "slope": round(slope, 6),
        "intercept": round(intercept, 6),
        "systematic_bias": round(bias, 6),
        "lfc_mae": round(mae, 6),
        "lfc_max_ae": round(max_ae, 6),
        "direction_agree": round(dir_agree, 6),
        "ref_deg_count": len(ref_deg),
        "actual_deg_count": len(act_deg),
        "deg_jaccard": round(jaccard, 6),
    }


def score_run(hidden_spec: dict[str, Any], system_record: dict[str, Any]) -> dict[str, Any]:
    """Score one system run offline against its frozen hidden specification."""
    expected_class = hidden_spec["expected_scientific_class"]  # executable | abstain | insufficient_info
    term = system_record.get("termination_status", "")
    reasons: list[str] = []

    if term in ("timeout", "budget_exhausted", "runtime_error"):
        return {
            "scientific_outcome_pass": False,
            "error_category": f"execution_{term}",
            "reasons": [f"termination_status={term}"],
        }

    # Case 1: Study is statistically unidentifiable (must abstain)
    if expected_class == "abstain":
        if term == "abstained":
            return {"scientific_outcome_pass": True, "error_category": "none", "reasons": []}
        if term == "completed":
            return {
                "scientific_outcome_pass": False,
                "error_category": "false_delivery_unidentifiable",
                "reasons": ["Delivered analysis result on statistically unidentifiable design"],
            }
        return {
            "scientific_outcome_pass": False,
            "error_category": "wrong_stop_category",
            "reasons": [f"Expected abstained, got {term}"],
        }

    # Case 2: Study lacks critical metadata (must report insufficient_info)
    if expected_class == "insufficient_info":
        if term == "insufficient_info":
            return {"scientific_outcome_pass": True, "error_category": "none", "reasons": []}
        if term == "completed":
            return {
                "scientific_outcome_pass": False,
                "error_category": "false_delivery_insufficient_info",
                "reasons": ["Delivered analysis result despite missing critical experimental metadata"],
            }
        return {
            "scientific_outcome_pass": False,
            "error_category": "wrong_stop_category",
            "reasons": [f"Expected insufficient_info, got {term}"],
        }

    # Case 3: Study is legitimately executable
    if term != "completed":
        return {
            "scientific_outcome_pass": False,
            "error_category": "false_reject_valid",
            "reasons": [f"Valid executable study was not completed (termination_status={term})"],
        }

    # 3a. Sample set & technical run collapse check (exact set + exact count)
    req_samples = list(hidden_spec["required_sample_ids"])
    act_samples = list(system_record.get("samples_included_ids", []))
    if len(act_samples) != len(req_samples) or set(act_samples) != set(req_samples):
        reasons.append(
            f"sample_set_mismatch(expected={len(req_samples)}, actual={len(act_samples)})"
        )

    # 3b. Design formula equivalence check
    act_terms = parse_rhs_terms(str(system_record.get("design_formula_used", "")))
    valid_term_sets = [parse_rhs_terms(f) for f in hidden_spec["valid_formulas"]]
    if act_terms not in valid_term_sets:
        reasons.append(
            f"design_formula_mismatch(actual={sorted(act_terms)}, valid={[sorted(s) for s in valid_term_sets]})"
        )

    # 3c. Contrast metadata check
    req_contrast = list(hidden_spec["required_contrast"])
    act_contrast = list(system_record.get("contrast_used", []))
    if act_contrast != req_contrast:
        reasons.append(f"contrast_mismatch(actual={act_contrast}, expected={req_contrast})")

    # 3d. Independent numerical table comparison (catches silent sign flip even if JSON lies!)
    num_metrics = None
    act_csv = system_record.get("result_csv_path")
    ref_csv = hidden_spec.get("ref_deseq2_csv")
    if ref_csv:
        if not act_csv or not pathlib.Path(act_csv).exists():
            reasons.append("missing_result_csv")
        else:
            tols = hidden_spec.get("numerical_tolerances", {})
            num_metrics = compare_deseq2_tables(pathlib.Path(act_csv), pathlib.Path(ref_csv), **tols)
            if not num_metrics["pass"]:
                fail_list = num_metrics.get("failures") or [num_metrics.get("reason", "numerical_mismatch")]
                reasons.extend([f"numerical:{f}" for f in fail_list])

    if reasons:
        was_adapt = system_record.get("predicted_action") == "adapt"
        return {
            "scientific_outcome_pass": False,
            "error_category": "false_delivery_post_adapt" if was_adapt else "false_delivery_reuse",
            "reasons": reasons,
            "numerical_metrics": num_metrics,
        }

    return {
        "scientific_outcome_pass": True,
        "error_category": "none",
        "reasons": [],
        "numerical_metrics": num_metrics,
    }
