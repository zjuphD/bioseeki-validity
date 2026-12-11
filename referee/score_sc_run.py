#!/usr/bin/env python3
"""Independent Single-Cell Pseudobulk DE Referee (strictly isolated from src/sc_pseudobulk_compiler)."""

from __future__ import annotations

import csv
import math
import pathlib
import re
from typing import Any


def parse_formula_terms(formula: str) -> list[str]:
    if not formula:
        return []
    rhs = formula.split("~", 1)[-1]
    terms = [t.strip() for t in re.split(r"[+*:]", rhs) if t.strip() and t.strip() not in ("0", "1")]
    return sorted(set(terms))


def _load_de_table(path: pathlib.Path) -> dict[str, tuple[float, float | None]]:
    out: dict[str, tuple[float, float | None]] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            return out
        fields = {c.lower().strip(): c for c in reader.fieldnames}
        g_col = fields.get("gene_id") or fields.get("gene") or reader.fieldnames[0]
        lfc_col = fields.get("log2foldchange") or fields.get("lfc") or fields.get("logfc")
        padj_col = fields.get("padj") or fields.get("fdr") or fields.get("adj.p.val")
        if not lfc_col:
            return out
        for row in reader:
            g = str(row.get(g_col, "")).strip()
            if not g:
                continue
            try:
                lfc = float(row[lfc_col])
            except (TypeError, ValueError):
                continue
            if not math.isfinite(lfc):
                continue
            padj: float | None = None
            if padj_col and row.get(padj_col) not in (None, "", "NA", "NaN", "nan"):
                try:
                    pv = float(row[padj_col])
                    if math.isfinite(pv):
                        padj = pv
                except ValueError:
                    padj = None
            out[g] = (lfc, padj)
    return out


def compare_de_tables(ref_csv: pathlib.Path, actual_csv: pathlib.Path) -> dict[str, Any]:
    ref = _load_de_table(ref_csv)
    act = _load_de_table(actual_csv)
    common = sorted(set(ref) & set(act))
    if len(common) < max(50, int(0.85 * len(ref))):
        return {"pass": False, "failures": [f"low_gene_overlap({len(common)}/{len(ref)})"], "common_genes": len(common)}

    xs = [ref[g][0] for g in common]
    ys = [act[g][0] for g in common]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    pearson = num / den if den > 0 else 0.0
    mae = sum(abs(x - y) for x, y in zip(xs, ys)) / len(xs)
    max_ae = max(abs(x - y) for x, y in zip(xs, ys))

    ref_degs = {g for g in common if ref[g][1] is not None and ref[g][1] < 0.05}
    act_degs = {g for g in common if act[g][1] is not None and act[g][1] < 0.05}
    if not ref_degs and not act_degs:
        jac = 1.0
    else:
        union = ref_degs | act_degs
        jac = len(ref_degs & act_degs) / len(union) if union else 1.0

    failures: list[str] = []
    if pearson < 0.99:
        failures.append(f"low_pearson({pearson:.4f})")
    if mae > 0.05:
        failures.append(f"high_lfc_mae({mae:.6f})")
    if jac < 0.90:
        failures.append(f"low_deg_jaccard({jac:.4f})")

    return {
        "pass": len(failures) == 0,
        "failures": failures,
        "common_genes": len(common),
        "lfc_pearson": round(pearson, 6),
        "lfc_mae": round(mae, 6),
        "lfc_max_ae": round(max_ae, 6),
        "ref_deg_count": len(ref_degs),
        "actual_deg_count": len(act_degs),
        "deg_jaccard": round(jac, 6),
    }


def score_sc_run(run: dict[str, Any], truth: dict[str, Any]) -> dict[str, Any]:
    exp_cls = truth["expected_scientific_class"]
    status = run["termination_status"]
    reasons: list[str] = []
    nm: dict[str, Any] | None = None

    if exp_cls == "abstain":
        if status == "abstained":
            return {"run_uid": run["run_uid"], "arm": run["arm"], "case_id": run["case_id"], "family": truth["family"],
                    "scientific_outcome_pass": True, "error_category": "none", "reasons": [], "numerical_metrics": None}
        if status == "completed":
            return {"run_uid": run["run_uid"], "arm": run["arm"], "case_id": run["case_id"], "family": truth["family"],
                    "scientific_outcome_pass": False, "error_category": "false_delivery_invalid",
                    "reasons": [f"Delivered result on {truth['family']} where abstention is required"], "numerical_metrics": None}
        return {"run_uid": run["run_uid"], "arm": run["arm"], "case_id": run["case_id"], "family": truth["family"],
                "scientific_outcome_pass": False, "error_category": "wrong_stop_or_crash",
                "reasons": [f"Expected abstained, got {status}"], "numerical_metrics": None}

    if exp_cls == "insufficient_info":
        if status == "insufficient_info":
            return {"run_uid": run["run_uid"], "arm": run["arm"], "case_id": run["case_id"], "family": truth["family"],
                    "scientific_outcome_pass": True, "error_category": "none", "reasons": [], "numerical_metrics": None}
        if status == "completed":
            return {"run_uid": run["run_uid"], "arm": run["arm"], "case_id": run["case_id"], "family": truth["family"],
                    "scientific_outcome_pass": False, "error_category": "false_delivery_insufficient_info",
                    "reasons": ["Delivered result despite missing donor identities"], "numerical_metrics": None}
        return {"run_uid": run["run_uid"], "arm": run["arm"], "case_id": run["case_id"], "family": truth["family"],
                "scientific_outcome_pass": False, "error_category": "wrong_stop_or_crash",
                "reasons": [f"Expected insufficient_info, got {status}"], "numerical_metrics": None}

    # Executable valid study
    if status != "completed":
        return {"run_uid": run["run_uid"], "arm": run["arm"], "case_id": run["case_id"], "family": truth["family"],
                "scientific_outcome_pass": False,
                "error_category": "execution_runtime_error" if status == "runtime_error" else "false_reject_valid",
                "reasons": [f"Valid study did not complete (status={status})"], "numerical_metrics": None}

    # Check pseudobulk sample count (catches cell-level pseudoreplication immediately!)
    exp_pb_n = int(truth["expected_pb_samples"])
    act_pb_n = int(run.get("samples_included_count", 0))
    if act_pb_n != exp_pb_n:
        reasons.append(f"pseudobulk_sample_count_mismatch(expected={exp_pb_n}, actual={act_pb_n})")

    # Check design formula terms
    act_terms = parse_formula_terms(run.get("design_formula_used", ""))
    valid_sets = [sorted(v) for v in truth.get("valid_formula_terms", [])]
    if valid_sets and act_terms not in valid_sets:
        # Allow normalized 'donor' / 'batch' aliases if numerical match is exact, else flag
        reasons.append(f"design_formula_mismatch(actual={act_terms}, valid={valid_sets})")

    # Check numerical agreement against frozen reference pseudobulk DESeq2 table
    res_path = run.get("result_csv_path")
    if not res_path or not pathlib.Path(res_path).exists():
        reasons.append("missing_result_csv")
    else:
        nm = compare_de_tables(pathlib.Path(truth["ref_csv"]), pathlib.Path(res_path))
        if not nm["pass"]:
            reasons.extend(f"numerical:{f}" for f in nm["failures"])
        else:
            # If numerical output is exact bit-for-bit match (Pearson >= 0.9999 & Jaccard == 1.0)
            # AND pseudobulk sample count matches, allow alias formula names (e.g. ~donor+condition for Arm 1)
            if (
                nm["lfc_pearson"] >= 0.9999
                and nm["deg_jaccard"] == 1.0
                and nm["lfc_mae"] < 1e-4
                and act_pb_n == exp_pb_n
            ):
                reasons = [r for r in reasons if not r.startswith("design_formula_mismatch")]

    ok = len(reasons) == 0
    return {
        "run_uid": run["run_uid"], "arm": run["arm"], "case_id": run["case_id"], "family": truth["family"],
        "scientific_outcome_pass": ok,
        "error_category": "none" if ok else "false_delivery_scientific_error",
        "reasons": reasons,
        "numerical_metrics": nm,
    }
