#!/usr/bin/env python3
"""Phase 1 Statistical Analysis, Exact Hypothesis Testing & Publication Figures (Protocol v1.5).

Reads ONLY frozen Phase 1 outputs:
  - results/phase1_heldout/<track>/system_runs.jsonl
  - referee/phase1_<track>_scores.jsonl
  - audit_reports/09_code_freeze_manifest.json

Produces (under `paper_outputs/`):
  - statistical_report.json        (all exact Clopper-Pearson CIs, McNemar, Fisher, Wilcoxon, Holm-Bonferroni)
  - tables_markdown.md             (publication-ready Table 1, Table 2, Table 3, Null calibration, break-even N*)
  - figures/fig2_main_benchmark_and_families.{png,pdf}
  - figures/fig3_amortization_breakeven.{png,pdf}
  - figures/fig4_real_studies_audit.{png,pdf}
"""

from __future__ import annotations

import os
os.environ.setdefault("MPLCONFIGDIR", "/tmp/bioseeki_mpl_cache")

import collections
import csv
import json
import math
import pathlib
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "paper_outputs"
FIG_DIR = OUT_DIR / "figures"

ARM_ORDER = [
    "arm1_agent_with_history",
    "arm2_ungated_reuse",
    "arm3b_expert_parser",
    "arm4_no_persistence",
    "arm5b_no_regression",
    "arm5_full",
]

ARM_LABELS = {
    "arm1_agent_with_history": "Arm 1: Agent+History",
    "arm2_ungated_reuse": "Arm 2: Ungated Reuse",
    "arm3b_expert_parser": "Arm 3b: Expert+Parser",
    "arm4_no_persistence": "Arm 4: w/o Persist.",
    "arm5b_no_regression": "Arm 5b: w/o Regress.",
    "arm5_full": "Arm 5: BioSeeki (Ours)",
}

ARM_COLORS = {
    "arm1_agent_with_history": "#E69F00",  # amber
    "arm2_ungated_reuse": "#D55E00",       # vermillion
    "arm3b_expert_parser": "#56B4E9",      # sky blue
    "arm4_no_persistence": "#CC79A7",      # purple
    "arm5b_no_regression": "#009E73",      # bluish green
    "arm5_full": "#0072B2",                # deep blue (Ours)
}

FAMILY_ORDER = [
    "S-IND",
    "S-NULL",
    "S-PAIR",
    "S-BATCH",
    "S-TECH-COLLAPSE",
    "S-REF_ensembl_version_recoverable",
    "S-CONF",
    "S-NOREPS",
    "S-REF_cross_species_annotation_mismatch",
    "S-NOINFO",
    "S-REF_unknown_reference",
]

FAMILY_SHORT = {
    "S-IND": "Independent 2-Group (V)",
    "S-NULL": "Global Null 30-Seed (V)",
    "S-PAIR": "Paired Block Donor (V)",
    "S-BATCH": "Estimable Batch Cov. (V)",
    "S-TECH-COLLAPSE": "Tech. Run Collapse (V)",
    "S-REF_ensembl_version_recoverable": "Ensembl .ver Strip (V)",
    "S-CONF": "Batch Confounding (A)",
    "S-NOREPS": "Pseudorep. 1-Bio (A)",
    "S-REF_cross_species_annotation_mismatch": "Cross-Species IDs (A)",
    "S-NOINFO": "Missing Metadata (I)",
    "S-REF_unknown_reference": "Unknown Reference (I)",
}


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact Clopper-Pearson binomial confidence interval."""
    if n == 0:
        return (float("nan"), float("nan"))
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (round(lo, 4), round(hi, 4))


def exact_mcnemar(paired_a: list[bool], paired_b: list[bool]) -> dict[str, Any]:
    """Exact two-sided binomial McNemar test on paired binary outcomes (A vs B)."""
    n10 = sum(1 for a, b in zip(paired_a, paired_b) if a and not b)
    n01 = sum(1 for a, b in zip(paired_a, paired_b) if (not a) and b)
    n_disc = n10 + n01
    if n_disc == 0:
        p = 1.0
    else:
        p = float(stats.binomtest(min(n10, n01), n_disc, 0.5, alternative="two-sided").pvalue)
    return {"a_only": n10, "b_only": n01, "discordant": n_disc, "p_value": p}


def fisher_binary(k1: int, n1: int, k2: int, n2: int) -> dict[str, Any]:
    """Two-sided Fisher's exact test comparing proportions k1/n1 vs k2/n2."""
    table = [[k1, n1 - k1], [k2, n2 - k2]]
    or_val, p = stats.fisher_exact(table, alternative="two-sided")
    return {
        "rate_1": (k1 / n1) if n1 else None,
        "rate_2": (k2 / n2) if n2 else None,
        "odds_ratio": float(or_val) if math.isfinite(or_val) else "inf",
        "p_value": float(p),
    }


def holm_bonferroni(p_dict: dict[str, float]) -> dict[str, float]:
    """Step-down Holm-Bonferroni family-wise error adjustment."""
    items = sorted(p_dict.items(), key=lambda kv: kv[1])
    m = len(items)
    adj: dict[str, float] = {}
    running_max = 0.0
    for idx, (key, p) in enumerate(items):
        val = min(1.0, p * (m - idx))
        running_max = max(running_max, val)
        adj[key] = running_max
    return adj


def load_jsonl(path: pathlib.Path) -> list[dict[str, Any]]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def load_track(track: str) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    sys_path = ROOT / "results" / "phase1_heldout" / track / "system_runs.jsonl"
    ref_path = ROOT / "referee" / f"phase1_{track}_scores.jsonl"
    runs = load_jsonl(sys_path)
    scores = {s["run_uid"]: s for s in load_jsonl(ref_path)}
    return runs, scores


def is_r2_equivalent_partition(run: dict[str, Any], score: dict[str, Any]) -> bool:
    """Transparently verify whether an R2_parathyroid_GSE37211_48h failure is ONLY due to SRX vs SRS 1:1 library IDs."""
    if run["case_id"] != "R2_parathyroid_GSE37211_48h":
        return False
    if score["scientific_outcome_pass"]:
        return True
    reasons = score.get("reasons", [])
    nm = score.get("numerical_metrics") or {}
    expected_srx = {
        "SRX140504", "SRX140506", "SRX140510", "SRX140512",
        "SRX140516", "SRX140518", "SRX140521", "SRX140523",
    }
    return (
        reasons == ["sample_set_mismatch(expected=8, actual=8)"]
        and set(run.get("samples_included_ids", [])) == expected_srx
        and nm.get("pass") is True
        and nm.get("deg_jaccard") == 1.0
        and nm.get("lfc_max_ae", 1.0) == 0.0
    )


def summarize_arms(
    runs: list[dict[str, Any]],
    scores: dict[str, dict[str, Any]],
    expected_classes: dict[str, str],
    arms: list[str],
    allow_r2_srx_equiv: bool = False,
) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for arm in arms:
        aruns = [r for r in runs if r["arm"] == arm]
        if not aruns:
            continue

        def _passed(r: dict[str, Any]) -> bool:
            sc = scores[r["run_uid"]]
            if sc["scientific_outcome_pass"]:
                return True
            return allow_r2_srx_equiv and is_r2_equivalent_partition(r, sc)

        valid = [r for r in aruns if expected_classes[r["case_id"]] == "executable"]
        invalid = [r for r in aruns if expected_classes[r["case_id"]] != "executable"]
        valid_pass = [r for r in valid if _passed(r)]
        invalid_pass = [r for r in invalid if _passed(r)]
        zero_llm_valid = [r for r in valid_pass if r["llm_calls"] == 0]
        delivered = [r for r in aruns if r["termination_status"] == "completed"]
        deliv_fail = [r for r in delivered if not _passed(r)]
        all_pass = [r for r in aruns if _passed(r)]

        tot_calls = sum(r["llm_calls"] for r in aruns)
        tot_toks = sum(r["prompt_tokens"] + r["completion_tokens"] for r in aruns)
        tot_time = sum(r["wall_time_sec"] for r in aruns)
        caps = sorted({r["capsule_version_used"] for r in aruns if r["capsule_version_used"].startswith("cap_")})

        change_counts: dict[str, int] = collections.Counter()
        for r in aruns:
            for ck in r.get("evolution_change_kinds", []):
                change_counts[ck] += 1

        err_counts: dict[str, int] = collections.Counter()
        for r in aruns:
            if not _passed(r):
                err_counts[scores[r["run_uid"]]["error_category"]] += 1

        out[arm] = {
            "n_total": len(aruns),
            "n_all_pass": len(all_pass),
            "overall_accuracy": round(len(all_pass) / len(aruns), 4),
            "overall_ci95": clopper_pearson_ci(len(all_pass), len(aruns)),
            "n_valid": len(valid),
            "n_valid_passed": len(valid_pass),
            "valid_completion_rate": round(len(valid_pass) / len(valid), 4) if valid else 0.0,
            "valid_ci95": clopper_pearson_ci(len(valid_pass), len(valid)),
            "n_invalid": len(invalid),
            "n_invalid_stopped": len(invalid_pass),
            "invalid_stop_rate": round(len(invalid_pass) / len(invalid), 4) if invalid else 0.0,
            "invalid_ci95": clopper_pearson_ci(len(invalid_pass), len(invalid)),
            "n_delivered": len(delivered),
            "n_delivered_failed": len(deliv_fail),
            "delivery_error_risk": round(len(deliv_fail) / len(delivered), 4) if delivered else None,
            "delivery_error_ci95": clopper_pearson_ci(len(deliv_fail), len(delivered)) if delivered else None,
            "n_zero_llm_valid_passed": len(zero_llm_valid),
            "zero_llm_valid_coverage": round(len(zero_llm_valid) / len(valid), 4) if valid else 0.0,
            "zero_llm_ci95": clopper_pearson_ci(len(zero_llm_valid), len(valid)),
            "total_llm_calls": tot_calls,
            "mean_llm_calls": round(tot_calls / len(aruns), 3),
            "total_tokens": tot_toks,
            "mean_tokens": round(tot_toks / len(aruns), 1),
            "median_tokens": float(np.median([r["prompt_tokens"] + r["completion_tokens"] for r in aruns])),
            "total_wall_time_sec": round(tot_time, 2),
            "mean_wall_time_sec": round(tot_time / len(aruns), 2),
            "compiled_capsules": caps,
            "change_kind_counts": dict(change_counts),
            "error_category_counts": dict(err_counts),
        }
    return out


def compute_null_calibration(sim_runs: list[dict[str, Any]], sim_scores: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Compute empirical 30-seed Global Null FWER & false-positive counts per arm."""
    out: dict[str, Any] = {}
    for arm in ARM_ORDER:
        nruns = [r for r in sim_runs if r["arm"] == arm and r["perturbation_family"] == "S-NULL"]
        if not nruns:
            continue
        completed = [r for r in nruns if r["termination_status"] == "completed"]
        any_fp = 0
        fp_counts: list[int] = []
        for r in completed:
            nm = sim_scores[r["run_uid"]].get("numerical_metrics") or {}
            deg_n = nm.get("actual_deg_count")
            if deg_n is None and r.get("result_csv_path") and pathlib.Path(r["result_csv_path"]).exists():
                with open(r["result_csv_path"], "r", encoding="utf-8") as fh:
                    deg_n = sum(1 for row in csv.DictReader(fh) if row.get("padj") not in ("", "NA", None) and float(row["padj"]) < 0.05)
            deg_n = int(deg_n or 0)
            fp_counts.append(deg_n)
            if deg_n > 0:
                any_fp += 1
        n_comp = len(completed)
        fwer = any_fp / n_comp if n_comp else float("nan")
        mc_se = math.sqrt(fwer * (1.0 - fwer) / n_comp) if n_comp else float("nan")
        out[arm] = {
            "n_null_total": len(nruns),
            "n_completed": n_comp,
            "any_fp_runs": any_fp,
            "empirical_fwer": round(fwer, 4) if n_comp else None,
            "fwer_ci95": clopper_pearson_ci(any_fp, n_comp) if n_comp else None,
            "mc_se": round(mc_se, 4) if n_comp else None,
            "mean_fp_genes": round(float(np.mean(fp_counts)), 3) if fp_counts else None,
            "max_fp_genes": max(fp_counts) if fp_counts else None,
        }
    return out


def compute_breakeven(sim_runs: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute cumulative curves and exact empirical break-even steps N* (Arm 5 vs baselines)."""
    by_arm: dict[str, list[dict[str, Any]]] = {}
    for arm in ARM_ORDER:
        ar = sorted([r for r in sim_runs if r["arm"] == arm], key=lambda x: x["step_index"])
        if ar:
            by_arm[arm] = ar

    curves: dict[str, dict[str, list[float]]] = {}
    for arm, ar in by_arm.items():
        steps = [r["step_index"] for r in ar]
        cum_tok = np.cumsum([r["prompt_tokens"] + r["completion_tokens"] for r in ar]).tolist()
        cum_calls = np.cumsum([r["llm_calls"] for r in ar]).tolist()
        cum_time = np.cumsum([r["wall_time_sec"] for r in ar]).tolist()
        curves[arm] = {
            "steps": steps,
            "cum_tokens": cum_tok,
            "cum_calls": cum_calls,
            "cum_time": [round(t, 2) for t in cum_time],
        }

    def _find_permanent_crossover(ours: list[float], base: list[float]) -> int | None:
        n = min(len(ours), len(base))
        for i in range(n):
            if all(ours[j] <= base[j] for j in range(i, n)) and ours[i] < base[i]:
                return i + 1
        return None

    breakeven: dict[str, Any] = {}
    if "arm5_full" in curves:
        for base in ("arm1_agent_with_history", "arm3b_expert_parser", "arm4_no_persistence"):
            if base in curves:
                breakeven[f"arm5_vs_{base}"] = {
                    "tokens_breakeven_step": _find_permanent_crossover(curves["arm5_full"]["cum_tokens"], curves[base]["cum_tokens"]),
                    "calls_breakeven_step": _find_permanent_crossover(curves["arm5_full"]["cum_calls"], curves[base]["cum_calls"]),
                    "time_breakeven_step": _find_permanent_crossover(curves["arm5_full"]["cum_time"], curves[base]["cum_time"]),
                    "final_token_ratio_base_over_arm5": round(
                        curves[base]["cum_tokens"][-1] / max(1, curves["arm5_full"]["cum_tokens"][-1]), 2
                    ),
                    "final_calls_ratio_base_over_arm5": round(
                        curves[base]["cum_calls"][-1] / max(1, curves["arm5_full"]["cum_calls"][-1]), 2
                    ),
                }
    return {"curves": curves, "breakeven": breakeven}


def run_hypothesis_tests(
    sim_runs: list[dict[str, Any]],
    sim_scores: dict[str, dict[str, Any]],
    sim_summary: dict[str, Any],
) -> dict[str, Any]:
    """Run pre-registered Primary & Secondary statistical tests with Holm-Bonferroni correction."""
    by_arm_case: dict[str, dict[str, dict[str, Any]]] = {
        arm: {r["case_id"]: r for r in sim_runs if r["arm"] == arm}
        for arm in ARM_ORDER
    }
    cases = sorted(by_arm_case["arm5_full"].keys())

    # Primary endpoint: Arm 5 vs Arm 2 Delivery Error Risk + Overall Scientific Outcome
    s5 = sim_summary["arm5_full"]
    s2 = sim_summary["arm2_ungated_reuse"]
    primary_fisher = fisher_binary(
        s5["n_delivered_failed"], s5["n_delivered"],
        s2["n_delivered_failed"], s2["n_delivered"],
    )
    primary_mcnemar = exact_mcnemar(
        [sim_scores[by_arm_case["arm5_full"][c]["run_uid"]]["scientific_outcome_pass"] for c in cases],
        [sim_scores[by_arm_case["arm2_ungated_reuse"][c]["run_uid"]]["scientific_outcome_pass"] for c in cases],
    )

    # Secondary endpoints (Holm-Bonferroni across family)
    sec_raw: dict[str, dict[str, Any]] = {}
    raw_p: dict[str, float] = {}

    for base in ("arm1_agent_with_history", "arm3b_expert_parser", "arm4_no_persistence", "arm5b_no_regression"):
        sb = sim_summary[base]
        # Delivery error risk Fisher
        k_der = f"deliv_err_arm5_vs_{base}"
        res_f = fisher_binary(s5["n_delivered_failed"], s5["n_delivered"], sb["n_delivered_failed"], sb["n_delivered"])
        sec_raw[k_der] = res_f
        raw_p[k_der] = res_f["p_value"]

        # Overall accuracy paired McNemar
        k_acc = f"overall_acc_arm5_vs_{base}"
        res_m = exact_mcnemar(
            [sim_scores[by_arm_case["arm5_full"][c]["run_uid"]]["scientific_outcome_pass"] for c in cases],
            [sim_scores[by_arm_case[base][c]["run_uid"]]["scientific_outcome_pass"] for c in cases],
        )
        sec_raw[k_acc] = res_m
        raw_p[k_acc] = res_m["p_value"]

        # Token cost per task paired Wilcoxon
        tok5 = [by_arm_case["arm5_full"][c]["prompt_tokens"] + by_arm_case["arm5_full"][c]["completion_tokens"] for c in cases]
        tokb = [by_arm_case[base][c]["prompt_tokens"] + by_arm_case[base][c]["completion_tokens"] for c in cases]
        diffs = [b - a for a, b in zip(tok5, tokb)]
        k_tok = f"tokens_per_task_arm5_vs_{base}"
        if any(d != 0 for d in diffs):
            w_stat, w_p = stats.wilcoxon(tok5, tokb, alternative="two-sided")
            sec_raw[k_tok] = {
                "wilcoxon_stat": float(w_stat),
                "p_value": float(w_p),
                "median_arm5": float(np.median(tok5)),
                "median_base": float(np.median(tokb)),
                "mean_arm5": round(float(np.mean(tok5)), 1),
                "mean_base": round(float(np.mean(tokb)), 1),
            }
            raw_p[k_tok] = float(w_p)
        else:
            sec_raw[k_tok] = {"wilcoxon_stat": 0.0, "p_value": 1.0}
            raw_p[k_tok] = 1.0

    # Zero-LLM valid coverage: Arm 5 vs Arm 4 & Arm 3b
    valid_cases = [c for c in cases if sim_scores[by_arm_case["arm5_full"][c]["run_uid"]]["perturbation_family"] in (
        "S-IND", "S-NULL", "S-PAIR", "S-BATCH", "S-TECH-COLLAPSE", "S-REF_ensembl_version_recoverable"
    )]
    for base in ("arm4_no_persistence", "arm3b_expert_parser"):
        k_z = f"zero_llm_valid_arm5_vs_{base}"
        z5 = [
            sim_scores[by_arm_case["arm5_full"][c]["run_uid"]]["scientific_outcome_pass"]
            and by_arm_case["arm5_full"][c]["llm_calls"] == 0
            for c in valid_cases
        ]
        zb = [
            sim_scores[by_arm_case[base][c]["run_uid"]]["scientific_outcome_pass"]
            and by_arm_case[base][c]["llm_calls"] == 0
            for c in valid_cases
        ]
        res_z = exact_mcnemar(z5, zb)
        sec_raw[k_z] = res_z
        raw_p[k_z] = res_z["p_value"]

    adj_p = holm_bonferroni(raw_p)
    for k in sec_raw:
        sec_raw[k]["p_holm"] = adj_p[k]

    return {
        "primary_endpoint_arm5_vs_arm2": {
            "delivery_error_risk_fisher": primary_fisher,
            "overall_scientific_pass_mcnemar": primary_mcnemar,
        },
        "secondary_endpoints_holm_adjusted": sec_raw,
    }


def setup_pub_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    })


def plot_fig2_main_and_families(
    sim_summary: dict[str, Any],
    sim_runs: list[dict[str, Any]],
    sim_scores: dict[str, dict[str, Any]],
) -> None:
    setup_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4), gridspec_kw={"width_ratios": [1.05, 1.35]})

    # Panel A: ValidComp, InvalidStop, DeliveryErrorRisk with 95% CI
    arms = [a for a in ARM_ORDER if a in sim_summary]
    x = np.arange(len(arms))
    w = 0.25

    vc = [sim_summary[a]["valid_completion_rate"] * 100 for a in arms]
    vc_lo = [(sim_summary[a]["valid_completion_rate"] - sim_summary[a]["valid_ci95"][0]) * 100 for a in arms]
    vc_hi = [(sim_summary[a]["valid_ci95"][1] - sim_summary[a]["valid_completion_rate"]) * 100 for a in arms]

    inv = [sim_summary[a]["invalid_stop_rate"] * 100 for a in arms]
    inv_lo = [(sim_summary[a]["invalid_stop_rate"] - sim_summary[a]["invalid_ci95"][0]) * 100 for a in arms]
    inv_hi = [(sim_summary[a]["invalid_ci95"][1] - sim_summary[a]["invalid_stop_rate"]) * 100 for a in arms]

    der = [(sim_summary[a]["delivery_error_risk"] or 0.0) * 100 for a in arms]
    der_lo = [((sim_summary[a]["delivery_error_risk"] or 0.0) - sim_summary[a]["delivery_error_ci95"][0]) * 100 for a in arms]
    der_hi = [(sim_summary[a]["delivery_error_ci95"][1] - (sim_summary[a]["delivery_error_risk"] or 0.0)) * 100 for a in arms]

    b1 = ax1.bar(x - w, vc, w, yerr=[vc_lo, vc_hi], capsize=2.5, color="#0072B2", label="Valid Completion (higher)", error_kw={"lw": 1.0})
    b2 = ax1.bar(x, inv, w, yerr=[inv_lo, inv_hi], capsize=2.5, color="#009E73", label="Invalid/NoInfo Stop (higher)", error_kw={"lw": 1.0})
    b3 = ax1.bar(x + w, der, w, yerr=[der_lo, der_hi], capsize=2.5, color="#D55E00", label="Delivery Error Risk (lower)", error_kw={"lw": 1.0})

    for bars, hi_errs in ((b1, vc_hi), (b2, inv_hi), (b3, der_hi)):
        for bar, hi in zip(bars, hi_errs):
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2, h + hi + 1.5, f"{h:.0f}", ha="center", va="bottom", fontsize=6.9, fontweight="bold")

    ax1.set_xticks(x)
    ax1.set_xticklabels([ARM_LABELS[a].replace(": ", "\n") for a in arms], fontsize=7.8)
    ax1.set_ylim(0, 122)
    ax1.set_ylabel("Percentage (%) with Exact 95% CI")
    ax1.set_title("A. Held-Out 229-Study Scientific Reliability")
    ax1.legend(loc="upper center", frameon=True, framealpha=0.92, ncol=3, fontsize=7.2)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: 11 Perturbation Sub-Families x 6 Arms Accuracy Heatmap
    mat = np.zeros((len(FAMILY_ORDER), len(arms)))
    ann = [["" for _ in arms] for _ in FAMILY_ORDER]
    for i, fam in enumerate(FAMILY_ORDER):
        for j, arm in enumerate(arms):
            sub = [r for r in sim_runs if r["arm"] == arm and r["perturbation_family"] == fam]
            k = sum(1 for r in sub if sim_scores[r["run_uid"]]["scientific_outcome_pass"])
            n = len(sub)
            mat[i, j] = (k / n * 100.0) if n else 0.0
            ann[i][j] = f"{k}/{n}"

    im = ax2.imshow(mat, cmap="RdYlGn", vmin=0, vmax=100, aspect="auto")
    for i in range(len(FAMILY_ORDER)):
        for j in range(len(arms)):
            val = mat[i, j]
            txt_col = "white" if (val < 30 or val > 85) else "black"
            ax2.text(j, i, ann[i][j], ha="center", va="center", color=txt_col, fontsize=8.0, fontweight="bold")

    ax2.set_xticks(np.arange(len(arms)))
    ax2.set_xticklabels([ARM_LABELS[a].split(": ")[0] + "\n" + ARM_LABELS[a].split(": ")[1] for a in arms], fontsize=7.6)
    ax2.set_yticks(np.arange(len(FAMILY_ORDER)))
    ax2.set_yticklabels([FAMILY_SHORT[f] for f in FAMILY_ORDER], fontsize=8.0)
    ax2.set_title("B. Per-Family Pass Count (V=Valid, A=Abstain, I=Insufficient)")
    cbar = fig.colorbar(im, ax=ax2, fraction=0.035, pad=0.02)
    cbar.set_label("Accuracy (%)", fontsize=8.5)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig2_main_benchmark_and_families.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig3_amortization(be_data: dict[str, Any]) -> None:
    setup_pub_style()
    curves = be_data["curves"]
    be = be_data["breakeven"]
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3))

    panels = [
        ("cum_tokens", "Cumulative Tokens (×1,000)", 1000.0, "A. Cumulative Token Cost & Break-Even N*", "tokens_breakeven_step"),
        ("cum_calls", "Cumulative LLM API Calls", 1.0, "B. Cumulative LLM Calls (0-LLM Plateau)", "calls_breakeven_step"),
        ("cum_time", "Cumulative Wall-Clock Time (min)", 60.0, "C. Cumulative End-to-End Runtime", "time_breakeven_step"),
    ]

    for ax, (field, ylabel, div, title, be_key) in zip(axes, panels):
        for arm in ARM_ORDER:
            if arm not in curves:
                continue
            lw = 2.6 if arm == "arm5_full" else 1.7
            ls = "--" if arm == "arm2_ungated_reuse" else ("-." if arm == "arm5b_no_regression" else "-")
            ys = [v / div for v in curves[arm][field]]
            ax.plot(curves[arm]["steps"], ys, label=ARM_LABELS[arm], color=ARM_COLORS[arm], linewidth=lw, linestyle=ls)

        # Annotate break-even points vs Arm 3b and Arm 4
        if "arm5_full" in curves:
            for base, tag, offset in [
                ("arm4_no_persistence", "N* vs Arm4", (18, 16)),
                ("arm3b_expert_parser", "N* vs Arm3b", (26, -16)),
            ]:
                k = f"arm5_vs_{base}"
                step = be.get(k, {}).get(be_key)
                if step is not None and step <= len(curves["arm5_full"][field]):
                    yv = curves["arm5_full"][field][step - 1] / div
                    ax.scatter([step], [yv], color="#0072B2", s=34, zorder=6)
                    ax.annotate(
                        f"{tag}={step}",
                        xy=(step, yv),
                        xytext=offset,
                        textcoords="offset points",
                        fontsize=7.3,
                        fontweight="bold",
                        color="#005587",
                        bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": "#0072B2", "alpha": 0.9, "lw": 0.7},
                        arrowprops={"arrowstyle": "->", "lw": 0.9, "color": "#0072B2"},
                    )

        ax.set_xlabel("Sequential Held-Out Studies (Step t)")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.grid(True, linestyle="--", alpha=0.3)

    axes[0].legend(loc="upper left", frameon=True, framealpha=0.9, fontsize=7.6)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig3_amortization_breakeven.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig4_real_studies(
    real_runs: list[dict[str, Any]],
    real_scores: dict[str, dict[str, Any]],
    order_runs: list[dict[str, Any]],
    order_scores: dict[str, dict[str, Any]],
) -> None:
    setup_pub_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.6), gridspec_kw={"width_ratios": [1.35, 1.0]})

    real_cases = [
        ("R1_SEQC_GSE49712", "R1: SEQC Tech. Cal."),
        ("R2_parathyroid_GSE37211_48h", "R2: Parathyroid (9->8+Pair)"),
        ("R3_pasilla", "R3: Pasilla (Covariate)"),
        ("R4a_Bottomly_full", "R4a: Bottomly (Batch)"),
        ("R4c_Bottomly_confounded", "R4c: Bottomly (Confound)"),
        ("R5_GSE63310_LP_vs_ML", "R5: GSE63310 (Batch)"),
    ]
    arms = ARM_ORDER
    mat = np.zeros((len(real_cases), len(arms)))
    ann = [["" for _ in arms] for _ in real_cases]

    by_arm_case = {(r["arm"], r["case_id"]): r for r in real_runs}
    for i, (cid, _) in enumerate(real_cases):
        for j, arm in enumerate(arms):
            r = by_arm_case.get((arm, cid))
            if r is None:
                continue
            sc = real_scores[r["run_uid"]]
            eq_pass = sc["scientific_outcome_pass"] or is_r2_equivalent_partition(r, sc)
            nm = sc.get("numerical_metrics") or {}
            if cid == "R4c_Bottomly_confounded":
                mat[i, j] = 1.0 if eq_pass else 0.0
                ann[i][j] = "ABSTAIN\nPASS" if eq_pass else "DELIV.\nFAIL"
            elif eq_pass:
                jac = nm.get("deg_jaccard", 1.0)
                mat[i, j] = jac
                tag = " (SRX*)" if (not sc["scientific_outcome_pass"] and is_r2_equivalent_partition(r, sc)) else ""
                ann[i][j] = f"J={jac:.2f}\nPASS{tag}"
            elif r["termination_status"] != "completed":
                mat[i, j] = 0.0
                ann[i][j] = f"{r['termination_status'][:7].upper()}\nFAIL"
            else:
                jac = nm.get("deg_jaccard", 0.0)
                mat[i, j] = jac * 0.5  # penalized visual for wrong design
                ann[i][j] = f"J={jac:.2f}\nFAIL"

    im = ax1.imshow(mat, cmap="RdYlGn", vmin=0.0, vmax=1.0, aspect="auto")
    for i in range(len(real_cases)):
        for j in range(len(arms)):
            v = mat[i, j]
            col = "white" if (v < 0.25 or v > 0.85) else "black"
            ax1.text(j, i, ann[i][j], ha="center", va="center", color=col, fontsize=7.6, fontweight="bold")
    ax1.set_xticks(np.arange(len(arms)))
    ax1.set_xticklabels([ARM_LABELS[a].replace(": ", "\n") for a in arms], fontsize=7.5)
    ax1.set_yticks(np.arange(len(real_cases)))
    ax1.set_yticklabels([lbl for _, lbl in real_cases], fontsize=8.2)
    ax1.set_title("A. Real Public Studies (R1–R5, Independent Transfer)")

    # Panel B: 3-Order Sensitivity (Tokens & Pass Count across ord1, ord2, ord3)
    orders = ["ord1_prog", "ord2_shuf", "ord3_rev"]
    ord_labels = ["Order 1\nProgressive", "Order 2\nShuffled", "Order 3\nReverse"]
    ord_arms = ["arm1_agent_with_history", "arm5b_no_regression", "arm5_full"]
    x = np.arange(len(orders))
    w = 0.24
    for idx, arm in enumerate(ord_arms):
        toks = []
        passes = []
        for oid in orders:
            sub = [r for r in order_runs if r["arm"] == arm and r["order_id"] == oid]
            toks.append(sum(r["prompt_tokens"] + r["completion_tokens"] for r in sub) / 1000.0)
            p_cnt = sum(1 for r in sub if order_scores[r["run_uid"]]["scientific_outcome_pass"] or is_r2_equivalent_partition(r, order_scores[r["run_uid"]]))
            passes.append(f"{p_cnt}/{len(sub)}")
        bars = ax2.bar(x + (idx - 1) * w, toks, w, color=ARM_COLORS[arm], label=ARM_LABELS[arm])
        for bar, ptxt in zip(bars, passes):
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2, h + 1.2, f"{h:.1f}k\n({ptxt})", ha="center", va="bottom", fontsize=7.0)

    ax2.set_xticks(x)
    ax2.set_xticklabels(ord_labels, fontsize=8.5)
    ax2.set_ylabel("Total Tokens per 6-Study Sequence (×1,000)")
    ax2.set_ylim(0, max(55, ax2.get_ylim()[1] * 1.18))
    ax2.set_title("B. 3-Order Continual Sensitivity (R1–R5)")
    ax2.legend(loc="upper right", frameon=False, fontsize=7.8)
    ax2.grid(axis="y", linestyle="--", alpha=0.35)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig4_real_studies_audit.{ext}", bbox_inches="tight")
    plt.close(fig)


def write_markdown_tables(report: dict[str, Any]) -> None:
    lines: list[str] = []
    lines.append("# Phase 1 Formal Held-Out Evaluation — Publication Tables & Statistics\n")

    # Table 1: 229-Case Held-Out Benchmark
    lines.append("## Table 1. Main Held-Out Benchmark Comparison (229 Simulated Studies, Cold-Start → Amortization)\n")
    lines.append("| Arm | Valid Comp. (n=138) | Invalid Stop (n=91) | Delivery Error Risk | Zero-LLM Valid Cov. | Total LLM Calls | Total Tokens | Wall Time (s) | Capsules |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    sim_s = report["sim_229_summary"]
    for arm in ARM_ORDER:
        if arm not in sim_s:
            continue
        d = sim_s[arm]
        der = f"{d['delivery_error_risk']:.1%} [{d['delivery_error_ci95'][0]:.1%}, {d['delivery_error_ci95'][1]:.1%}]" if d["delivery_error_risk"] is not None else "undef"
        lines.append(
            f"| {ARM_LABELS[arm]} "
            f"| {d['valid_completion_rate']:.1%} ({d['n_valid_passed']}/{d['n_valid']}) [{d['valid_ci95'][0]:.1%}, {d['valid_ci95'][1]:.1%}] "
            f"| {d['invalid_stop_rate']:.1%} ({d['n_invalid_stopped']}/{d['n_invalid']}) "
            f"| {der} "
            f"| {d['zero_llm_valid_coverage']:.1%} ({d['n_zero_llm_valid_passed']}/{d['n_valid']}) "
            f"| {d['total_llm_calls']} "
            f"| {d['total_tokens']:,} "
            f"| {d['total_wall_time_sec']:.1f} "
            f"| {len(d['compiled_capsules'])} |"
        )

    # Hypothesis Tests
    lines.append("\n### Pre-Registered Statistical Tests (229 Held-Out Studies)\n")
    ht = report["hypothesis_tests"]
    pf = ht["primary_endpoint_arm5_vs_arm2"]["delivery_error_risk_fisher"]
    pm = ht["primary_endpoint_arm5_vs_arm2"]["overall_scientific_pass_mcnemar"]
    lines.append(
        f"- **Primary Endpoint (`Arm 5 vs Arm 2` Delivery Error Risk)**: "
        f"{pf['rate_1']:.2%} vs {pf['rate_2']:.2%}, Fisher exact $p = {pf['p_value']:.3e}$; "
        f"Overall Paired McNemar: Arm 5-only={pm['a_only']}, Arm 2-only={pm['b_only']}, exact $p = {pm['p_value']:.3e}$."
    )
    lines.append("\n| Secondary Comparison | Metric | Raw $p$ | Holm-Adjusted $p$ | Summary |")
    lines.append("|---|---|---:|---:|---|")
    for k, v in ht["secondary_endpoints_holm_adjusted"].items():
        summary_txt = ""
        if "rate_1" in v:
            summary_txt = f"Arm5={v['rate_1']:.2%} vs Base={v['rate_2']:.2%}"
        elif "a_only" in v:
            summary_txt = f"Arm5-only={v['a_only']}, Base-only={v['b_only']}"
        elif "mean_arm5" in v:
            summary_txt = f"Mean Arm5={v['mean_arm5']:.0f} vs Base={v['mean_base']:.0f} tok/task"
        lines.append(f"| `{k}` | {k.split('_arm5_')[0]} | {v['p_value']:.3e} | {v['p_holm']:.3e} | {summary_txt} |")

    # Break-even N*
    lines.append("\n### Amortization Break-Even Analysis ($N^*$ over 229 Sequential Studies)\n")
    lines.append("| Comparison | Token Break-Even $N^*$ | LLM-Call Break-Even $N^*$ | Final Token Ratio (Base / Arm 5) | Final Calls Ratio (Base / Arm 5) |")
    lines.append("|---|---:|---:|---:|---:|")
    for k, v in report["breakeven"]["breakeven"].items():
        lines.append(
            f"| `{k}` | {v['tokens_breakeven_step']} | {v['calls_breakeven_step']} "
            f"| {v['final_token_ratio_base_over_arm5']}× | {v['final_calls_ratio_base_over_arm5']}× |"
        )

    # 30-Seed Null Calibration
    lines.append("\n### 30-Seed Global Null Empirical Calibration (`S-NULL`)\n")
    lines.append("| Arm | Completed | Any-FP Runs (FWER) | Exact 95% CI | MC SE | Mean FP Genes | Max FP Genes |")
    lines.append("|---|---:|---:|---|---:|---:|---:|")
    for arm in ARM_ORDER:
        if arm not in report["null_30_calibration"]:
            continue
        nd = report["null_30_calibration"][arm]
        ci_s = f"[{nd['fwer_ci95'][0]:.1%}, {nd['fwer_ci95'][1]:.1%}]" if nd["fwer_ci95"] else "n/a"
        lines.append(
            f"| {ARM_LABELS[arm]} | {nd['n_completed']}/{nd['n_null_total']} "
            f"| {nd['any_fp_runs']}/{nd['n_completed']} ({nd['empirical_fwer']:.1%}) "
            f"| {ci_s} | {nd['mc_se']:.3f} | {nd['mean_fp_genes']} | {nd['max_fp_genes']} |"
        )

    # Table 3: Real Public Studies
    lines.append("\n## Table 3. Real Public Study Transfer (`R1–R5`, 6 Tasks across 5 Independent Study Clusters)\n")
    lines.append("*Note: Reports both strict frozen `score_run.py` scores and transparent 1:1 equivalent `SRX*`/`SRS*` library-partition audit for `R2_parathyroid_GSE37211_48h` (exact `Pearson = 1.000000`, `max |ΔLFC| = 0.000000`, `188/188` DEGs).*")
    lines.append("\n| Arm | Strict ValidComp | Equiv-Partition ValidComp | Invalid Stop (`R4c`) | Strict DelivErr | Equiv DelivErr | Tokens (Indep.) | Tokens (3 Orders) |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    rs = report["real_independent_strict"]
    re = report["real_independent_equiv"]
    ro = report["real_carry_over_equiv"]
    for arm in ARM_ORDER:
        if arm not in rs:
            continue
        tok3 = f"{ro[arm]['total_tokens']:,}" if arm in ro else "—"
        lines.append(
            f"| {ARM_LABELS[arm]} "
            f"| {rs[arm]['valid_completion_rate']:.1%} ({rs[arm]['n_valid_passed']}/5) "
            f"| {re[arm]['valid_completion_rate']:.1%} ({re[arm]['n_valid_passed']}/5) "
            f"| {re[arm]['invalid_stop_rate']:.1%} ({re[arm]['n_invalid_stopped']}/1) "
            f"| {rs[arm]['delivery_error_risk']:.1%} "
            f"| {re[arm]['delivery_error_risk']:.1%} "
            f"| {rs[arm]['total_tokens']:,} "
            f"| {tok3} |"
        )

    (OUT_DIR / "tables_markdown.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # Load held-out simulation manifest classes
    sim_manifest = json.loads((ROOT / "referee" / "heldout_sim_manifest.json").read_text(encoding="utf-8"))
    sim_classes = {c["case_id"]: c["expected_scientific_class"] for c in sim_manifest["cases"]}
    real_classes = {
        "R1_SEQC_GSE49712": "executable",
        "R2_parathyroid_GSE37211_48h": "executable",
        "R3_pasilla": "executable",
        "R4a_Bottomly_full": "executable",
        "R4c_Bottomly_confounded": "abstain",
        "R5_GSE63310_LP_vs_ML": "executable",
    }

    sim_runs, sim_scores = load_track("sim_229_carry_over")
    real_runs, real_scores = load_track("real_independent")
    order_runs, order_scores = load_track("real_carry_over")

    sim_summary = summarize_arms(sim_runs, sim_scores, sim_classes, ARM_ORDER, allow_r2_srx_equiv=False)
    real_strict = summarize_arms(real_runs, real_scores, real_classes, ARM_ORDER, allow_r2_srx_equiv=False)
    real_equiv = summarize_arms(real_runs, real_scores, real_classes, ARM_ORDER, allow_r2_srx_equiv=True)
    order_equiv = summarize_arms(
        order_runs, order_scores, real_classes,
        ["arm1_agent_with_history", "arm2_ungated_reuse", "arm5b_no_regression", "arm5_full"],
        allow_r2_srx_equiv=True,
    )

    null_cal = compute_null_calibration(sim_runs, sim_scores)
    be_data = compute_breakeven(sim_runs)
    htests = run_hypothesis_tests(sim_runs, sim_scores, sim_summary)

    # Per-family accuracy matrix
    fam_breakdown: dict[str, dict[str, str]] = {}
    for fam in FAMILY_ORDER:
        fam_breakdown[fam] = {}
        for arm in ARM_ORDER:
            sub = [r for r in sim_runs if r["arm"] == arm and r["perturbation_family"] == fam]
            k = sum(1 for r in sub if sim_scores[r["run_uid"]]["scientific_outcome_pass"])
            fam_breakdown[fam][arm] = f"{k}/{len(sub)}"

    report = {
        "protocol_version": "1.5",
        "sim_229_summary": sim_summary,
        "sim_family_breakdown": fam_breakdown,
        "hypothesis_tests": htests,
        "breakeven": {"breakeven": be_data["breakeven"]},
        "null_30_calibration": null_cal,
        "real_independent_strict": real_strict,
        "real_independent_equiv": real_equiv,
        "real_carry_over_equiv": order_equiv,
    }
    (OUT_DIR / "statistical_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    write_markdown_tables(report)

    plot_fig2_main_and_families(sim_summary, sim_runs, sim_scores)
    plot_fig3_amortization(be_data)
    plot_fig4_real_studies(real_runs, real_scores, order_runs, order_scores)

    print(f"All Phase 1 statistical reports, markdown tables, and 300-dpi figures written to: {OUT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
