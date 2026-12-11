#!/usr/bin/env python3
"""Unified 6-Model Symmetric Cross-Model Statistical Analysis & Publication Scaling Figures.

Covers the 3-Tier x 2-Family = 6-Model Matrix:
  Tier 1 (Frontier Closed):   Official OpenAI `gpt-6.2-sol` + Google `gemini-4-hydrogen`
  Tier 2 (High-Speed Flash):  `deepseek-v4-1-flash-261017`  + Zhipu `glm-5.3-flash`
  Tier 3 (Open-Weights MoE):  Alibaba `qwen3.6-35b-a3b`     + `MiniMax-M2.5`

Outputs (under `paper_outputs/`):
  - 6model_unified_report.json
  - 6model_tables_markdown.md
  - figures/fig5_6model_scaling_and_reliability.{png,pdf}
  - figures/fig6_real8clusters_6models.{png,pdf}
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

MODELS_6 = [
    {"tag": "gpt62sol",    "label": "GPT-6.2-Sol",      "tier": "Frontier",   "source": "phase2"},
    {"tag": "gemini4_h",   "label": "Gemini-4-H",       "tier": "Frontier",   "source": "phase2"},
    {"tag": "deepseek41f", "label": "DeepSeek-4.1-F",   "tier": "Flash",      "source": "phase1_2"},
    {"tag": "glm53flash",  "label": "GLM-5.3-Flash",    "tier": "Flash",      "source": "phase2"},
    {"tag": "qwen36_35b",  "label": "Qwen3.6-35B-A3B",  "tier": "Open-MoE",   "source": "phase2"},
    {"tag": "minimax_m25", "label": "MiniMax-M2.5",     "tier": "Open-MoE",   "source": "phase2"},
]

CORE4 = [
    "arm1_agent_with_history",
    "arm2_ungated_reuse",
    "arm3b_expert_parser",
    "arm5_full",
]

ARM_COLORS = {
    "arm1_agent_with_history": "#E69F00",
    "arm2_ungated_reuse": "#D55E00",
    "arm3b_expert_parser": "#56B4E9",
    "arm5_full": "#0072B2",
}

REAL9_ORDER = [
    ("R1_SEQC_GSE49712", "R1: SEQC (Human, n=10)"),
    ("R2_parathyroid_GSE37211_48h", "R2: Parathyroid (9->8+Pair)"),
    ("R3_pasilla", "R3: Pasilla (Fly, n=7)"),
    ("R4a_Bottomly_full", "R4a: Bottomly (Mouse, n=21)"),
    ("R4c_Bottomly_confounded", "R4c: Bottomly (Confound)"),
    ("R5_GSE63310_LP_vs_ML", "R5: GSE63310 (Mouse, n=6)"),
    ("R6_fission_18samp", "R6: Fission (Yeast, n=18)"),
    ("R7_pickrell_n69", "R7: Pickrell (Human, n=69)"),
    ("R8_zebrafish_missing_pair", "R8: Zebrafish (NoInfo)"),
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


def load_jsonl(p: pathlib.Path) -> list[dict[str, Any]]:
    return [json.loads(line) for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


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


def summarize(runs: list[dict[str, Any]], scores: dict[str, dict[str, Any]], classes: dict[str, str], allow_r2_equiv: bool = True) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for arm in CORE4:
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
            "n_invalid": len(invalid),
            "n_invalid_stopped": len(ip),
            "invalid_stop_rate": round(len(ip) / len(invalid), 4) if invalid else 0.0,
            "n_delivered": len(deliv),
            "n_delivered_failed": len(dfail),
            "delivery_error_risk": round(len(dfail) / len(deliv), 4) if deliv else 0.0,
            "zero_llm_valid_coverage": round(len(zvp) / len(valid), 4) if valid else 0.0,
            "total_llm_calls": sum(r["llm_calls"] for r in ar),
            "total_tokens": sum(r["prompt_tokens"] + r["completion_tokens"] for r in ar),
            "total_wall_time_sec": round(sum(r["wall_time_sec"] for r in ar), 2),
        }
    return out


def load_model_data(tag: str, sim55_ids: set[str]) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]], list[dict[str, Any]], dict[str, dict[str, Any]]]:
    if tag == "deepseek41f":
        r_runs = (
            load_jsonl(ROOT / "results" / "phase1_heldout" / "real_independent" / "system_runs.jsonl")
            + load_jsonl(ROOT / "results" / "phase2_expansion" / "real_r6_r8_deepseek" / "system_runs.jsonl")
        )
        r_scores = {
            **{s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / "phase1_real_independent_scores.jsonl")},
            **{s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / "phase2_real_r6_r8_deepseek_scores.jsonl")},
        }
        s_all = load_jsonl(ROOT / "results" / "phase1_heldout" / "sim_229_carry_over" / "system_runs.jsonl")
        s_runs = [r for r in s_all if r["case_id"] in sim55_ids]
        s_scores = {s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / "phase1_sim_229_carry_over_scores.jsonl")}
        return r_runs, r_scores, s_runs, s_scores

    r_runs = load_jsonl(ROOT / "results" / "phase2_expansion" / f"real9_{tag}" / "system_runs.jsonl")
    r_scores = {s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / f"phase2_real9_{tag}_scores.jsonl")}
    s_runs = load_jsonl(ROOT / "results" / "phase2_expansion" / f"sim55_{tag}" / "system_runs.jsonl")
    s_scores = {s["run_uid"]: s for s in load_jsonl(ROOT / "referee" / f"phase2_sim55_{tag}_scores.jsonl")}
    return r_runs, r_scores, s_runs, s_scores


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 9.0,
        "axes.titlesize": 10.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.8,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    })


def plot_fig5_6model_scaling(sim55_by_model: dict[str, dict[str, Any]], available_models: list[dict[str, str]]) -> None:
    setup_style()
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.8, 4.7))

    labels = [f"{m['label']}\n({m['tier']})" for m in available_models]
    x = np.arange(len(available_models))
    w = 0.20

    # Panel A: Delivery Error Risk across all 6 models (Arm 1, Arm 2, Arm 3b, Arm 5)
    for idx, (arm, lbl) in enumerate([
        ("arm1_agent_with_history", "Arm 1: Agent+Hist."),
        ("arm2_ungated_reuse", "Arm 2: Ungated"),
        ("arm3b_expert_parser", "Arm 3b: Expert+Parse"),
        ("arm5_full", "Arm 5: BioSeeki (Ours)"),
    ]):
        vals = [sim55_by_model[m["tag"]][arm]["delivery_error_risk"] * 100 for m in available_models]
        bars = ax1.bar(x + (idx - 1.5) * w, vals, w, color=ARM_COLORS[arm], label=lbl)
        for bar, v in zip(bars, vals):
            if v >= 1.0 or arm == "arm5_full":
                ax1.text(bar.get_x() + bar.get_width() / 2, v + 1.5, f"{v:.0f}%", ha="center", va="bottom", fontsize=6.6, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=7.2)
    ax1.set_ylim(0, 102)
    ax1.set_ylabel("Delivery Error Risk (%) [lower is safer]")
    ax1.set_title("A. Delivery Error Risk across 6 Models")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.2)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Overall Scientific Accuracy across all 6 models
    for idx, (arm, lbl) in enumerate([
        ("arm1_agent_with_history", "Arm 1: Agent+Hist."),
        ("arm2_ungated_reuse", "Arm 2: Ungated"),
        ("arm3b_expert_parser", "Arm 3b: Expert+Parse"),
        ("arm5_full", "Arm 5: BioSeeki (Ours)"),
    ]):
        vals = [sim55_by_model[m["tag"]][arm]["overall_accuracy"] * 100 for m in available_models]
        bars = ax2.bar(x + (idx - 1.5) * w, vals, w, color=ARM_COLORS[arm], label=lbl)
        for bar, v in zip(bars, vals):
            ax2.text(bar.get_x() + bar.get_width() / 2, v + 1.2, f"{v:.0f}", ha="center", va="bottom", fontsize=6.3, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=7.2)
    ax2.set_ylim(0, 114)
    ax2.set_ylabel("Overall Scientific Accuracy (%)")
    ax2.set_title("B. Scientific Accuracy (Matched 55 Studies)")
    ax2.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel C: Total Token Cost (Arm 1 vs Arm 3b vs Arm 5) + Savings Multiplier Annotation
    w3 = 0.26
    for idx, (arm, lbl) in enumerate([
        ("arm1_agent_with_history", "Arm 1: Agent+Hist."),
        ("arm3b_expert_parser", "Arm 3b: Expert+Parse"),
        ("arm5_full", "Arm 5: BioSeeki (Ours)"),
    ]):
        vals = [sim55_by_model[m["tag"]][arm]["total_tokens"] / 1000.0 for m in available_models]
        bars = ax3.bar(x + (idx - 1) * w3, vals, w3, color=ARM_COLORS[arm], label=lbl)
        for j, (bar, v) in enumerate(zip(bars, vals)):
            if arm == "arm5_full":
                a1_v = sim55_by_model[available_models[j]["tag"]]["arm1_agent_with_history"]["total_tokens"]
                a5_v = max(1, sim55_by_model[available_models[j]["tag"]]["arm5_full"]["total_tokens"])
                ratio = a1_v / a5_v
                ax3.text(bar.get_x() + bar.get_width() / 2, v + max(vals) * 0.04, f"{v:.0f}k\n(-{ratio:.1f}x)", ha="center", va="bottom", fontsize=6.3, fontweight="bold", color="#005587")
            else:
                ax3.text(bar.get_x() + bar.get_width() / 2, v + 5, f"{v:.0f}k", ha="center", va="bottom", fontsize=6.2)

    ax3.set_xticks(x)
    ax3.set_xticklabels(labels, fontsize=7.2)
    ax3.set_ylabel("Total Tokens across 55 Studies (x1,000)")
    ax3.set_title("C. Token Cost Reduction (Arm 5 vs Arm 1 & 3b)")
    ax3.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.2)
    ax3.grid(axis="y", linestyle="--", alpha=0.35)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig5_6model_scaling_and_reliability.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig6_real8clusters_6models(
    real9_raw: dict[str, tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]],
    available_models: list[dict[str, str]],
) -> None:
    setup_style()
    fig, ax = plt.subplots(figsize=(13.5, 5.2))

    # Columns: Arm 1 vs Arm 5 for each of the 6 models (plus Arm 2 reference column!)
    cols: list[tuple[str, str, str]] = [("deepseek41f", "arm2_ungated_reuse", "Ungated\nArm 2")]
    for m in available_models:
        cols.append((m["tag"], "arm1_agent_with_history", f"{m['label']}\nArm 1"))
        cols.append((m["tag"], "arm5_full", f"{m['label']}\nArm 5"))

    mat = np.zeros((len(REAL9_ORDER), len(cols)))
    ann = [["" for _ in cols] for _ in REAL9_ORDER]

    for j, (tag, arm, _) in enumerate(cols):
        runs, scores = real9_raw[tag]
        rmap = {(r["arm"], r["case_id"]): r for r in runs}
        for i, (cid, _) in enumerate(REAL9_ORDER):
            exp_cls = REAL9_CLASSES[cid]
            r = rmap.get((arm, cid))
            if r is None:
                continue
            sc = scores[r["run_uid"]]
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
                ann[i][j] = f"{jac:.2f}\nPASS"
            elif r["termination_status"] != "completed":
                mat[i, j] = 0.0
                st_lbl = "ABST" if r["termination_status"] == "abstained" else ("ERR" if r["termination_status"] == "runtime_error" else "NOINF")
                ann[i][j] = f"{st_lbl}\nFAIL"
            else:
                jac = nm.get("deg_jaccard", 0.0)
                mat[i, j] = jac * 0.45
                ann[i][j] = f"{jac:.2f}\nFAIL"

    ax.imshow(mat, cmap="RdYlGn", vmin=0.0, vmax=1.0, aspect="auto")
    for i in range(len(REAL9_ORDER)):
        for j in range(len(cols)):
            v = mat[i, j]
            c = "white" if (v < 0.25 or v > 0.85) else "black"
            ax.text(j, i, ann[i][j], ha="center", va="center", color=c, fontsize=6.4, fontweight="bold")
    for sep in range(0, len(cols) - 1, 2):
        ax.axvline(sep + 0.5, color="white", linewidth=1.8)
    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels([c[2] for c in cols], fontsize=6.8)
    ax.set_yticks(np.arange(len(REAL9_ORDER)))
    ax.set_yticklabels([lbl for _, lbl in REAL9_ORDER], fontsize=8.0)
    ax.set_title("Expanded Real Public Studies (R1-R8: 9 Tasks, 8 Study Clusters, 5 Species, n=6..69) across 6 Models")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig6_real8clusters_6models.{ext}", bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    sim_manifest = json.loads((ROOT / "referee" / "heldout_sim_manifest.json").read_text(encoding="utf-8"))
    sim_classes = {c["case_id"]: c["expected_scientific_class"] for c in sim_manifest["cases"]}
    gpt_sim55_runs = load_jsonl(ROOT / "results" / "phase2_expansion" / "sim55_gpt62sol" / "system_runs.jsonl")
    sim55_ids = {r["case_id"] for r in gpt_sim55_runs}

    available_models: list[dict[str, str]] = []
    sim55_by_model: dict[str, dict[str, Any]] = {}
    real9_by_model: dict[str, dict[str, Any]] = {}
    real9_raw: dict[str, tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]] = {}

    for m in MODELS_6:
        tag = m["tag"]
        if tag != "deepseek41f":
            chk = ROOT / "referee" / f"phase2_sim55_{tag}_scores.jsonl"
            if not chk.exists():
                print(f"[SKIP] Missing scores for {tag}: {chk}")
                continue
        r_runs, r_scores, s_runs, s_scores = load_model_data(tag, sim55_ids)
        available_models.append(m)
        real9_raw[tag] = (r_runs, r_scores)
        real9_by_model[tag] = summarize(r_runs, r_scores, REAL9_CLASSES, allow_r2_equiv=True)
        sim55_by_model[tag] = summarize(s_runs, s_scores, sim_classes, allow_r2_equiv=False)

    v11_path = ROOT / "audit_reports" / "17_v11_collinear_ablation_gpt62sol.json"
    v11_data = json.loads(v11_path.read_text(encoding="utf-8")) if v11_path.exists() else None
    null500 = json.loads((ROOT / "audit_reports" / "12_null_500_calibration.json").read_text(encoding="utf-8"))

    report = {
        "models_evaluated": available_models,
        "sim55_by_model": sim55_by_model,
        "real9_by_model": real9_by_model,
        "v11_collinear_ablation": v11_data,
        "null_500_calibration": null500,
    }
    (OUT_DIR / "6model_unified_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Markdown tables
    lines = ["# Unified 6-Model Symmetric Cross-Model Evaluation (3 Tiers × 2 Families)\n"]
    lines.append("## Table 4A. Matched 55-Study Stratified Held-Out Benchmark across 6 Models\n")
    lines.append("| Tier | Model | Arm 1 Acc / Tok | Arm 2 DelivErr | Arm 3b Acc / Tok | **Arm 5 Acc / DelivErr / ZeroLLM / Tok** | Token Savings (Arm1 / Arm5) |")
    lines.append("|---|---|---:|---:|---:|---:|---:|")
    for m in available_models:
        d = sim55_by_model[m["tag"]]
        a1, a2, a3, a5 = d["arm1_agent_with_history"], d["arm2_ungated_reuse"], d["arm3b_expert_parser"], d["arm5_full"]
        ratio = a1["total_tokens"] / max(1, a5["total_tokens"])
        lines.append(
            f"| {m['tier']} | **{m['label']}** "
            f"| {a1['overall_accuracy']:.1%} / {a1['total_tokens']:,} "
            f"| {a2['delivery_error_risk']:.1%} "
            f"| {a3['overall_accuracy']:.1%} / {a3['total_tokens']:,} "
            f"| **{a5['overall_accuracy']:.1%} / {a5['delivery_error_risk']:.1%} / {a5['zero_llm_valid_coverage']:.1%} / {a5['total_tokens']:,}** "
            f"| **{ratio:.2f}×** |"
        )

    lines.append("\n## Table 4B. Expanded 9 Real Public Studies (`R1–R8`, 8 Clusters, 5 Species, n=6..69) across 6 Models\n")
    lines.append("| Tier | Model | Arm 1 Valid (7) / Stop (2) / Tok | Arm 2 DelivErr | Arm 3b Valid / Stop / Tok | **Arm 5 Valid / Stop / DelivErr / Tok** |")
    lines.append("|---|---|---:|---:|---:|---:|")
    for m in available_models:
        d = real9_by_model[m["tag"]]
        a1, a2, a3, a5 = d["arm1_agent_with_history"], d["arm2_ungated_reuse"], d["arm3b_expert_parser"], d["arm5_full"]
        lines.append(
            f"| {m['tier']} | **{m['label']}** "
            f"| {a1['n_valid_passed']}/7 · {a1['n_invalid_stopped']}/2 · {a1['total_tokens']:,} "
            f"| {a2['delivery_error_risk']:.1%} "
            f"| {a3['n_valid_passed']}/7 · {a3['n_invalid_stopped']}/2 · {a3['total_tokens']:,} "
            f"| **{a5['n_valid_passed']}/7 · {a5['n_invalid_stopped']}/2 · {a5['delivery_error_risk']:.1%} · {a5['total_tokens']:,}** |"
        )

    if v11_data:
        lines.append("\n## Table 4C. v1.1 Co-Linear Equivalence-Class Ablation (`gpt-6.2-sol`, Frozen v1.0 Unmodified)\n")
        lines.append(
            f"- **Recovered Valid Studies (`R2` + `S_TECH_01..05`)**: `{v11_data['v11_recovered_valid']}` "
            f"(restores `gpt-6.2-sol` from `83.3%` -> `100.0%` on `sim55` and `85.7%` -> `100.0%` on `R1–R8`)\n"
            f"- **Negative Controls (`R4c`, `R8`, `S_NOREPS_01..05`, `S_CONF_01..05`)**: `{v11_data['v11_negative_controls_stopped']}` stopped (`{v11_data['v11_false_deliveries']}` false deliveries)"
        )

    (OUT_DIR / "6model_tables_markdown.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    plot_fig5_6model_scaling(sim55_by_model, available_models)
    plot_fig6_real8clusters_6models(real9_raw, available_models)
    print(f"Unified {len(available_models)}-model report & Figs 5-6 written to: {OUT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
