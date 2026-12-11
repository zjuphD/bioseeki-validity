#!/usr/bin/env python3
"""Phase 2 Cross-Model & Expanded 8-Cluster Real-Study Statistical Analysis + Fig 5.

Integrates:
  - Phase 1 DeepSeek v4.1 Flash (`229` sim + `R1-R5` real)
  - Phase 2A DeepSeek v4.1 Flash (`R6-R8` real -> full 9 real tasks across 8 study clusters)
  - Phase 2B Official OpenAI `gpt-6.2-sol` (full 9 real tasks across 8 study clusters)
  - Phase 2C Official OpenAI `gpt-6.2-sol` (stratified 55-case held-out sim suite, matched against DeepSeek on identical 55 cases)
  - Phase 2 500-seed Global Null deterministic calibration (`audit_reports/12_null_500_calibration.json`)

Outputs (under `paper_outputs/`):
  - phase2_crossmodel_report.json
  - phase2_tables_markdown.md
  - figures/fig5_crossmodel_and_real8clusters.{png,pdf}
"""

from __future__ import annotations

import os
os.environ.setdefault("MPLCONFIGDIR", "/tmp/bioseeki_mpl_cache")

import json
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

CORE4 = [
    "arm1_agent_with_history",
    "arm2_ungated_reuse",
    "arm3b_expert_parser",
    "arm5_full",
]

ARM_SHORT = {
    "arm1_agent_with_history": "Arm 1\nAgent+Hist.",
    "arm2_ungated_reuse": "Arm 2\nUngated",
    "arm3b_expert_parser": "Arm 3b\nExpert+Parse",
    "arm5_full": "Arm 5\nBioSeeki",
}

REAL9_ORDER = [
    ("R1_SEQC_GSE49712", "R1: SEQC (Human, n=10, Cal.)"),
    ("R2_parathyroid_GSE37211_48h", "R2: Parathyroid (Human, 9->8+Pair)"),
    ("R3_pasilla", "R3: Pasilla (Fly, n=7, Cov.)"),
    ("R4a_Bottomly_full", "R4a: Bottomly (Mouse, n=21, Batch)"),
    ("R4c_Bottomly_confounded", "R4c: Bottomly (Mouse, n=6, Conf.)"),
    ("R5_GSE63310_LP_vs_ML", "R5: GSE63310 (Mouse, n=6, Batch)"),
    ("R6_fission_18samp", "R6: Fission (Yeast, n=18, Time)"),
    ("R7_pickrell_n69", "R7: Pickrell (Human, n=69, Cohort)"),
    ("R8_zebrafish_missing_pair", "R8: Zebrafish (Fish, n=6, NoInfo)"),
]

REAL9_CLASSES = {
    "R1_SEQC_GSE49712": "executable",
    "R2_parathyroid_GSE37211_48h": "executable",
    "R3_pasilla": "executable",
    "R4a_Bottomly_full": "executable",
    "R4c_Bottomly_confounded": "abstain",
    "R5_GSE63310_LP_vs_ML": "executable",
    "R6_fission_18samp": "executable",
    "R7_pickrell_n69": "executable",
    "R8_zebrafish_missing_pair": "insufficient_info",
}


def load_jsonl(path: pathlib.Path) -> list[dict[str, Any]]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (round(lo, 4), round(hi, 4))


def is_r2_srx_equiv(run: dict[str, Any], score: dict[str, Any]) -> bool:
    if run["case_id"] != "R2_parathyroid_GSE37211_48h":
        return False
    if score["scientific_outcome_pass"]:
        return True
    nm = score.get("numerical_metrics") or {}
    expected_srx = {
        "SRX140504", "SRX140506", "SRX140510", "SRX140512",
        "SRX140516", "SRX140518", "SRX140521", "SRX140523",
    }
    return (
        score.get("reasons") == ["sample_set_mismatch(expected=8, actual=8)"]
        and set(run.get("samples_included_ids", [])) == expected_srx
        and nm.get("pass") is True
        and nm.get("deg_jaccard") == 1.0
        and nm.get("lfc_max_ae", 1.0) == 0.0
    )


def summarize_suite(
    runs: list[dict[str, Any]],
    scores: dict[str, dict[str, Any]],
    classes: dict[str, str],
    arms: list[str],
    allow_r2_equiv: bool = True,
) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for arm in arms:
        ar = [r for r in runs if r["arm"] == arm]
        if not ar:
            continue

        def _ok(r: dict[str, Any]) -> bool:
            sc = scores[r["run_uid"]]
            return sc["scientific_outcome_pass"] or (allow_r2_equiv and is_r2_srx_equiv(r, sc))

        valid = [r for r in ar if classes[r["case_id"]] == "executable"]
        invalid = [r for r in ar if classes[r["case_id"]] != "executable"]
        vp = [r for r in valid if _ok(r)]
        ip = [r for r in invalid if _ok(r)]
        zvp = [r for r in vp if r["llm_calls"] == 0]
        deliv = [r for r in ar if r["termination_status"] == "completed"]
        dfail = [r for r in deliv if not _ok(r)]
        all_ok = [r for r in ar if _ok(r)]

        out[arm] = {
            "n_total": len(ar),
            "n_all_pass": len(all_ok),
            "overall_accuracy": round(len(all_ok) / len(ar), 4),
            "n_valid": len(valid),
            "n_valid_passed": len(vp),
            "valid_completion_rate": round(len(vp) / len(valid), 4) if valid else 0.0,
            "valid_ci95": clopper_pearson_ci(len(vp), len(valid)),
            "n_invalid": len(invalid),
            "n_invalid_stopped": len(ip),
            "invalid_stop_rate": round(len(ip) / len(invalid), 4) if invalid else 0.0,
            "n_delivered": len(deliv),
            "n_delivered_failed": len(dfail),
            "delivery_error_risk": round(len(dfail) / len(deliv), 4) if deliv else None,
            "delivery_error_ci95": clopper_pearson_ci(len(dfail), len(deliv)) if deliv else None,
            "n_zero_llm_valid_passed": len(zvp),
            "zero_llm_valid_coverage": round(len(zvp) / len(valid), 4) if valid else 0.0,
            "total_llm_calls": sum(r["llm_calls"] for r in ar),
            "total_tokens": sum(r["prompt_tokens"] + r["completion_tokens"] for r in ar),
            "total_wall_time_sec": round(sum(r["wall_time_sec"] for r in ar), 2),
        }
    return out


def setup_pub_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 9.2,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.8,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    })


def plot_fig5(
    ds_sim55: dict[str, Any],
    gpt_sim55: dict[str, Any],
    ds_real9_runs: list[dict[str, Any]],
    ds_real9_scores: dict[str, dict[str, Any]],
    gpt_real9_runs: list[dict[str, Any]],
    gpt_real9_scores: dict[str, dict[str, Any]],
) -> None:
    setup_pub_style()
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.0, 5.2), gridspec_kw={"width_ratios": [1.0, 1.0, 1.55]})

    x = np.arange(len(CORE4))
    w = 0.34

    # Panel A: Overall Scientific Accuracy on identical 55-case stratified held-out suite
    ds_acc = [ds_sim55[a]["overall_accuracy"] * 100 for a in CORE4]
    gpt_acc = [gpt_sim55[a]["overall_accuracy"] * 100 for a in CORE4]
    b1 = ax1.bar(x - w / 2, ds_acc, w, color="#0072B2", label="DeepSeek v4.1 Flash")
    b2 = ax1.bar(x + w / 2, gpt_acc, w, color="#009E73", label="Official GPT-6.2-Sol")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2, h + 1.5, f"{h:.0f}%", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels([ARM_SHORT[a] for a in CORE4])
    ax1.set_ylim(0, 114)
    ax1.set_ylabel("Overall Scientific Accuracy (%)")
    ax1.set_title("A. Cross-Model Accuracy (Matched 55 Studies)")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.9)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Total Tokens on identical 55-case stratified held-out suite (log or k-tokens)
    ds_tok = [ds_sim55[a]["total_tokens"] / 1000.0 for a in CORE4]
    gpt_tok = [gpt_sim55[a]["total_tokens"] / 1000.0 for a in CORE4]
    b3 = ax2.bar(x - w / 2, ds_tok, w, color="#0072B2", label="DeepSeek v4.1 Flash")
    b4 = ax2.bar(x + w / 2, gpt_tok, w, color="#009E73", label="Official GPT-6.2-Sol")
    for bars in (b3, b4):
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2, h + max(ds_tok + gpt_tok) * 0.015, f"{h:.0f}k", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels([ARM_SHORT[a] for a in CORE4])
    ax2.set_ylim(0, max(ds_tok + gpt_tok) * 1.18)
    ax2.set_ylabel("Total Tokens across 55 Studies (x1,000)")
    ax2.set_title("B. Cross-Model Token Cost (Matched 55 Studies)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.9)
    ax2.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel C: Full 9 Real Public Studies (8 Clusters, 5 Species, n=6..69) across DeepSeek & GPT-6.2-Sol
    cols = [
        ("DS", "arm1_agent_with_history", "DS\nArm1"),
        ("DS", "arm2_ungated_reuse", "DS\nArm2"),
        ("DS", "arm5_full", "DS\nArm5"),
        ("GPT", "arm1_agent_with_history", "GPT6.2\nArm1"),
        ("GPT", "arm2_ungated_reuse", "GPT6.2\nArm2"),
        ("GPT", "arm5_full", "GPT6.2\nArm5"),
    ]
    ds_map = {(r["arm"], r["case_id"]): r for r in ds_real9_runs}
    gpt_map = {(r["arm"], r["case_id"]): r for r in gpt_real9_runs}

    mat = np.zeros((len(REAL9_ORDER), len(cols)))
    ann = [["" for _ in cols] for _ in REAL9_ORDER]

    for i, (cid, _) in enumerate(REAL9_ORDER):
        exp_cls = REAL9_CLASSES[cid]
        for j, (mtag, arm, _) in enumerate(cols):
            r = (ds_map if mtag == "DS" else gpt_map).get((arm, cid))
            sc_dict = ds_real9_scores if mtag == "DS" else gpt_real9_scores
            if r is None:
                continue
            sc = sc_dict[r["run_uid"]]
            ok = sc["scientific_outcome_pass"] or is_r2_srx_equiv(r, sc)
            nm = sc.get("numerical_metrics") or {}
            if exp_cls == "abstain":
                mat[i, j] = 1.0 if ok else 0.0
                ann[i][j] = "ABST\nPASS" if ok else "DELIV\nFAIL"
            elif exp_cls == "insufficient_info":
                mat[i, j] = 1.0 if ok else 0.0
                ann[i][j] = "NOINF\nPASS" if ok else "DELIV\nFAIL"
            elif ok:
                jac = nm.get("deg_jaccard", 1.0)
                mat[i, j] = jac
                ann[i][j] = f"J={jac:.2f}\nPASS"
            elif r["termination_status"] != "completed":
                mat[i, j] = 0.0
                st_lbl = "ABST" if r["termination_status"] == "abstained" else "NOINF"
                ann[i][j] = f"{st_lbl}\nFAIL"
            else:
                jac = nm.get("deg_jaccard", 0.0)
                mat[i, j] = jac * 0.45
                ann[i][j] = f"J={jac:.2f}\nFAIL"

    ax3.imshow(mat, cmap="RdYlGn", vmin=0.0, vmax=1.0, aspect="auto")
    for i in range(len(REAL9_ORDER)):
        for j in range(len(cols)):
            v = mat[i, j]
            c = "white" if (v < 0.25 or v > 0.85) else "black"
            ax3.text(j, i, ann[i][j], ha="center", va="center", color=c, fontsize=6.9, fontweight="bold")
    ax3.axvline(2.5, color="white", linewidth=2.2)
    ax3.set_xticks(np.arange(len(cols)))
    ax3.set_xticklabels([c[2] for c in cols], fontsize=7.6)
    ax3.set_yticks(np.arange(len(REAL9_ORDER)))
    ax3.set_yticklabels([lbl for _, lbl in REAL9_ORDER], fontsize=7.6)
    ax3.set_title("C. 9 Real Public Studies (8 Clusters, 5 Species)")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig5_crossmodel_and_real8clusters.{ext}", bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load 500-seed Null calibration
    null500 = json.loads((ROOT / "audit_reports" / "12_null_500_calibration.json").read_text(encoding="utf-8"))

    # 2. Merge DeepSeek R1-R5 + R6-R8 into complete 9-study real suite (8 independent study clusters)
    ds_r1_r5_runs = load_jsonl(ROOT / "results" / "phase1_heldout" / "real_independent" / "system_runs.jsonl")
    ds_r1_r5_scores = {s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / "phase1_real_independent_scores.jsonl")}
    ds_r6_r8_runs = load_jsonl(ROOT / "results" / "phase2_expansion" / "real_r6_r8_deepseek" / "system_runs.jsonl")
    ds_r6_r8_scores = {s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / "phase2_real_r6_r8_deepseek_scores.jsonl")}
    ds_real9_runs = ds_r1_r5_runs + ds_r6_r8_runs
    ds_real9_scores = {**ds_r1_r5_scores, **ds_r6_r8_scores}

    # 3. Load Official GPT-6.2-Sol Real-9 & Sim-55
    gpt_real9_runs = load_jsonl(ROOT / "results" / "phase2_expansion" / "real9_gpt62sol" / "system_runs.jsonl")
    gpt_real9_scores = {s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / "phase2_real9_gpt62sol_scores.jsonl")}
    gpt_sim55_runs = load_jsonl(ROOT / "results" / "phase2_expansion" / "sim55_gpt62sol" / "system_runs.jsonl")
    gpt_sim55_scores = {s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / "phase2_sim55_gpt62sol_scores.jsonl")}

    # 4. Extract EXACT matching 55 cases from DeepSeek Phase 1 229-case run for apples-to-apples comparison
    sim55_case_ids = {r["case_id"] for r in gpt_sim55_runs}
    ds_sim229_runs = load_jsonl(ROOT / "results" / "phase1_heldout" / "sim_229_carry_over" / "system_runs.jsonl")
    ds_sim229_scores = {s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / "phase1_sim_229_carry_over_scores.jsonl")}
    ds_sim55_runs = [r for r in ds_sim229_runs if r["case_id"] in sim55_case_ids]

    sim_manifest = json.loads((ROOT / "referee" / "heldout_sim_manifest.json").read_text(encoding="utf-8"))
    sim_classes = {c["case_id"]: c["expected_scientific_class"] for c in sim_manifest["cases"]}

    ds_real9_sum = summarize_suite(ds_real9_runs, ds_real9_scores, REAL9_CLASSES, CORE4, allow_r2_equiv=True)
    gpt_real9_sum = summarize_suite(gpt_real9_runs, gpt_real9_scores, REAL9_CLASSES, CORE4, allow_r2_equiv=True)
    ds_sim55_sum = summarize_suite(ds_sim55_runs, ds_sim229_scores, sim_classes, CORE4, allow_r2_equiv=False)
    gpt_sim55_sum = summarize_suite(gpt_sim55_runs, gpt_sim55_scores, sim_classes, CORE4, allow_r2_equiv=False)

    report = {
        "protocol_version": "1.5-phase2",
        "null_500_calibration": null500,
        "real9_deepseek_v41_flash": ds_real9_sum,
        "real9_gpt62_sol": gpt_real9_sum,
        "sim55_matched_deepseek_v41_flash": ds_sim55_sum,
        "sim55_matched_gpt62_sol": gpt_sim55_sum,
    }
    (OUT_DIR / "phase2_crossmodel_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Write clean Markdown summary tables
    lines = [
        "# Phase 2 Cross-Model Generalization, 8-Cluster Real-Study Suite & 500-Seed Null Calibration\n",
        "## Table 4A. Cross-Model Generalization on Matched 55-Case Stratified Held-Out Suite (11 Families × 5 Seeds)\n",
        "| Backbone Model | Arm | Overall Acc. (55) | Valid Comp. (30) | Invalid Stop (25) | Deliv. Error Risk | Zero-LLM Cov. | LLM Calls | Total Tokens | Wall Time (s) |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for mlabel, smap in (("DeepSeek v4.1 Flash", ds_sim55_sum), ("Official GPT-6.2-Sol", gpt_sim55_sum)):
        for arm in CORE4:
            d = smap[arm]
            derr = f"{d['delivery_error_risk']:.1%}" if d["delivery_error_risk"] is not None else "undef"
            lines.append(
                f"| {mlabel} | `{arm}` | {d['overall_accuracy']:.1%} ({d['n_all_pass']}/{d['n_total']}) "
                f"| {d['valid_completion_rate']:.1%} ({d['n_valid_passed']}/{d['n_valid']}) "
                f"| {d['invalid_stop_rate']:.1%} ({d['n_invalid_stopped']}/{d['n_invalid']}) "
                f"| {derr} | {d['zero_llm_valid_coverage']:.1%} | {d['total_llm_calls']} "
                f"| {d['total_tokens']:,} | {d['total_wall_time_sec']:.1f} |"
            )

    lines.extend([
        "\n## Table 4B. Expanded Real Public Studies (`R1–R8`, 9 Tasks across 8 Independent Study Clusters, 5 Species, n=6..69)\n",
        "| Backbone Model | Arm | Valid Comp. (7) | Invalid/NoInfo Stop (2) | Deliv. Error Risk | Total LLM Calls | Total Tokens |",
        "|---|---|---:|---:|---:|---:|---:|",
    ])
    for mlabel, smap in (("DeepSeek v4.1 Flash", ds_real9_sum), ("Official GPT-6.2-Sol", gpt_real9_sum)):
        for arm in CORE4:
            d = smap[arm]
            derr = f"{d['delivery_error_risk']:.1%}" if d["delivery_error_risk"] is not None else "undef"
            lines.append(
                f"| {mlabel} | `{arm}` | {d['valid_completion_rate']:.1%} ({d['n_valid_passed']}/{d['n_valid']}) "
                f"| {d['invalid_stop_rate']:.1%} ({d['n_invalid_stopped']}/{d['n_invalid']}) "
                f"| {derr} | {d['total_llm_calls']} | {d['total_tokens']:,} |"
            )

    lines.extend([
        "\n## Table 4C. 500-Seed Deterministic Global Null Calibration (0 LLM Calls, Locked DESeq2 1.50.2 Capsule)\n",
        f"- **Seeds**: {null500['n_seeds']} independent NB Global Null studies (`n=8`, 4v4, 2,000 genes, true LFC = 0)",
        f"- **Empirical FWER (any padj < 0.05)**: `{null500['any_fp_runs']}/{null500['n_seeds']} = {null500['empirical_fwer']*100:.2f}%` "
        f"(Exact 95% Clopper-Pearson CI `[{null500['fwer_ci95_clopper_pearson'][0]*100:.2f}%, {null500['fwer_ci95_clopper_pearson'][1]*100:.2f}%]`, `MC SE = {null500['mc_se']:.4f}`)",
        f"- **Per-Gene Type-I Calibration**: Mean raw `p < 0.05` fraction = `{null500['mean_raw_pvalue_lt_005_frac']:.4f}`; "
        f"mean FP genes/run = `{null500['mean_fp_genes_per_run']}` (max `{null500['max_fp_genes_in_single_run']}`), "
        f"elapsed `{null500['elapsed_sec']}s` at `0` LLM calls.",
    ])
    (OUT_DIR / "phase2_tables_markdown.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    plot_fig5(ds_sim55_sum, gpt_sim55_sum, ds_real9_runs, ds_real9_scores, gpt_real9_runs, gpt_real9_scores)
    print(f"Phase 2 cross-model analysis & Fig 5 written to: {OUT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
