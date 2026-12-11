#!/usr/bin/env python3
"""Section 4.6 Cross-Modality Single-Cell Pseudobulk DE Analysis & Figure 7 Generator.

Summarizes the 3 diagonal representative models:
  - Flagship Closed:       GPT-6.2-Sol (`gpt62sol`)
  - High-Speed Flagship:   DeepSeek-4.1-Flash (`deepseek41f`)
  - Compact Open-Weights:  Qwen4-35B-A3B (`qwen4_35b`)

Outputs:
  - paper_outputs/sc_transfer_report.json
  - paper_outputs/sc_transfer_tables_markdown.md
  - paper_outputs/figures/fig7_scrna_pseudobulk_transfer.{png,pdf}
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

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "paper_outputs"
FIG_DIR = OUT_DIR / "figures"

SC_MODELS = [
    {"tag": "gpt62sol",    "label": "GPT-6.2-Sol",        "tier": "Flagship Closed"},
    {"tag": "deepseek41f", "label": "DeepSeek-4.1-Flash", "tier": "High-Speed Open"},
    {"tag": "qwen4_35b",   "label": "Qwen4-35B-A3B",      "tier": "Compact Open-MoE"},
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

FAMILIES = [
    ("SC-IND", "Indep.\nPseudobulk"),
    ("SC-PAIR", "Paired\nDonor"),
    ("SC-BATCH", "Batch\nAdjusted"),
    ("SC-PSEUDOREP", "1-Donor\nPseudorep"),
    ("SC-CONF", "Donor-Batch\nConfound"),
    ("SC-NOINFO", "Missing\nDonor ID"),
]


def load_jsonl(p: pathlib.Path) -> list[dict[str, Any]]:
    return [json.loads(l) for l in p.read_text(encoding="utf-8").splitlines() if l.strip()]


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 8.8,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7.6,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.6,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    })


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    squair_audit = json.loads((ROOT / "audit_reports" / "23_sc_pseudorep_naive_audit.json").read_text(encoding="utf-8"))
    mean_naive_fp = float(np.mean([v["naive_cell_level_fp_rate"] for v in squair_audit.values()])) * 100.0

    avail: list[dict[str, str]] = []
    summaries: dict[str, dict[str, Any]] = {}
    fam_acc: dict[str, dict[str, list[float]]] = {a: {f: [] for f, _ in FAMILIES} for a in CORE4}

    for m in SC_MODELS:
        sp = ROOT / "audit_reports" / f"24_sc24_{m['tag']}_summary.json"
        scp = ROOT / "referee" / f"phase3_sc24_{m['tag']}_scores.jsonl"
        if not sp.exists() or not scp.exists():
            print(f"[SKIP] Missing sc24 outputs for {m['tag']}")
            continue
        avail.append(m)
        summaries[m["tag"]] = json.loads(sp.read_text(encoding="utf-8"))
        scores = load_jsonl(scp)
        for arm in CORE4:
            for fkey, _ in FAMILIES:
                sub = [s for s in scores if s["arm"] == arm and s["family"] == fkey]
                if sub:
                    fam_acc[arm][fkey].append(sum(1 for s in sub if s["scientific_outcome_pass"]) / len(sub) * 100.0)

    report = {
        "models_evaluated": avail,
        "squair2021_naive_cell_level_mean_fp_pct": round(mean_naive_fp, 2),
        "squair2021_detail": squair_audit,
        "summaries_by_model": summaries,
        "family_mean_accuracy_pct": {
            a: {f: round(float(np.mean(v)), 2) if v else 0.0 for f, v in fd.items()}
            for a, fd in fam_acc.items()
        },
    }
    (OUT_DIR / "sc_transfer_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Markdown table
    lines = ["# Section 4.6 Cross-Modality Single-Cell Pseudobulk DE Transfer (24 Held-Out Studies)\n"]
    lines.append(f"- **Squair et al. (2021) Cell-Level Pseudoreplication Baseline (`SC-PSEUDOREP`, 0 true DEGs)**: Naive cell-level Wilcoxon yields **{mean_naive_fp:.1f}%** false-positive genes across 481–526 target cells from 1 donor/group.\n")
    lines.append("| Tier | Model | Arm 1 Acc / DelivErr / Tok | Arm 2 DelivErr | Arm 3b Acc / Tok | **Arm 5 Acc / DelivErr / ZeroLLM / Tok** | Token Savings |")
    lines.append("|---|---|---:|---:|---:|---:|---:|")
    for m in avail:
        d = summaries[m["tag"]]
        a1, a2, a3, a5 = d["arm1_agent_with_history"], d["arm2_ungated_reuse"], d["arm3b_expert_parser"], d["arm5_full"]
        ratio = a1["total_tokens"] / max(1, a5["total_tokens"])
        lines.append(
            f"| {m['tier']} | **{m['label']}** "
            f"| {a1['overall_accuracy']:.1%} / {a1['delivery_error_risk']:.1%} / {a1['total_tokens']:,} "
            f"| {a2['delivery_error_risk']:.1%} "
            f"| {a3['overall_accuracy']:.1%} / {a3['total_tokens']:,} "
            f"| **{a5['overall_accuracy']:.1%} / {a5['delivery_error_risk']:.1%} / {a5['zero_llm_valid_coverage']:.1%} / {a5['total_tokens']:,}** "
            f"| **{ratio:.2f}x** |"
        )
    (OUT_DIR / "sc_transfer_tables_markdown.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    if not avail:
        print("No completed API sc24 runs yet; skipping Fig 7 plot.")
        return 0

    # Plot Fig 7 (3-panel publication figure)
    setup_style()
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.4, 4.7))

    # Panel A: Delivery Error Risk across 3 diagonal models
    x = np.arange(len(avail))
    w = 0.20
    for idx, (arm, lbl) in enumerate([
        ("arm1_agent_with_history", "Arm 1: Agent+Hist."),
        ("arm2_ungated_reuse", "Arm 2: Ungated"),
        ("arm3b_expert_parser", "Arm 3b: Expert+Parse"),
        ("arm5_full", "Arm 5: BioSeeki (Ours)"),
    ]):
        vals = [summaries[m["tag"]][arm]["delivery_error_risk"] * 100.0 for m in avail]
        bars = ax1.bar(x + (idx - 1.5) * w, vals, w, color=ARM_COLORS[arm], label=lbl)
        for b, v in zip(bars, vals):
            if v >= 0.5 or arm == "arm5_full":
                ax1.text(b.get_x() + b.get_width() / 2, v + 1.8, f"{v:.0f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{m['label']}\n({m['tier']})" for m in avail], fontsize=7.6)
    ax1.set_ylim(0, 108)
    ax1.set_ylabel("Delivery Error Risk (%) [lower is safer]")
    ax1.set_title("A. scRNA-seq Delivery Error Risk")
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Mean Accuracy by Single-Cell Perturbation Family (6 families)
    fx = np.arange(len(FAMILIES))
    w2 = 0.20
    for idx, (arm, lbl) in enumerate([
        ("arm1_agent_with_history", "Arm 1"),
        ("arm2_ungated_reuse", "Arm 2"),
        ("arm3b_expert_parser", "Arm 3b"),
        ("arm5_full", "Arm 5 (Ours)"),
    ]):
        vals = [float(np.mean(fam_acc[arm][fk])) if fam_acc[arm][fk] else 0.0 for fk, _ in FAMILIES]
        ax2.bar(fx + (idx - 1.5) * w2, vals, w2, color=ARM_COLORS[arm], label=lbl)
    ax2.set_xticks(fx)
    ax2.set_xticklabels([fl for _, fl in FAMILIES], fontsize=7.2)
    ax2.set_ylim(0, 118)
    ax2.set_ylabel("Mean Scientific Accuracy (%)")
    ax2.set_title("B. Accuracy Across 6 scRNA-seq Families")
    ax2.text(
        0.50, 0.96,
        f"Naive cell-level DE on 1-Donor Pseudorep: {mean_naive_fp:.1f}% FP genes",
        transform=ax2.transAxes, ha="center", va="top", fontsize=6.9, fontweight="bold", color="#922B21",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FDEDEC", edgecolor="#D55E00", lw=0.8),
    )
    ax2.grid(axis="y", linestyle="--", alpha=0.35)

    # Panel C: Token Cost across 3 diagonal models
    w3 = 0.26
    max_tok_k = max(summaries[m["tag"]]["arm1_agent_with_history"]["total_tokens"] / 1000.0 for m in avail)
    for idx, (arm, lbl) in enumerate([
        ("arm1_agent_with_history", "Arm 1: Agent+Hist."),
        ("arm3b_expert_parser", "Arm 3b: Expert+Parse"),
        ("arm5_full", "Arm 5: BioSeeki (Ours)"),
    ]):
        vals = [summaries[m["tag"]][arm]["total_tokens"] / 1000.0 for m in avail]
        bars = ax3.bar(x + (idx - 1) * w3, vals, w3, color=ARM_COLORS[arm], label=lbl)
        for j, (b, v) in enumerate(zip(bars, vals)):
            if arm == "arm5_full":
                a1v = summaries[avail[j]["tag"]]["arm1_agent_with_history"]["total_tokens"]
                a5v = max(1, summaries[avail[j]["tag"]]["arm5_full"]["total_tokens"])
                ax3.text(b.get_x() + b.get_width() / 2, v + 3.5, f"{v:.0f}k\n(-{a1v/a5v:.1f}x)", ha="center", va="bottom", fontsize=7.1, fontweight="bold", color="#005587")
            else:
                ax3.text(b.get_x() + b.get_width() / 2, v + 3.0, f"{v:.0f}k", ha="center", va="bottom", fontsize=7.1)
    ax3.set_xticks(x)
    ax3.set_xticklabels([f"{m['label']}\n({m['tier']})" for m in avail], fontsize=7.6)
    ax3.set_ylim(0, max_tok_k * 1.15)
    ax3.set_ylabel("Total Tokens across 24 scRNA-seq Studies (x1,000)")
    ax3.set_title("C. Cross-Modality Token Savings")
    ax3.grid(axis="y", linestyle="--", alpha=0.35)

    handles, labels_leg = ax1.get_legend_handles_labels()
    fig.legend(
        handles, labels_leg, loc="lower center", ncol=4,
        bbox_to_anchor=(0.5, -0.025), frameon=True, framealpha=0.95, fontsize=8.3,
    )
    fig.suptitle(
        "Cross-Modality Transfer to Single-Cell Pseudobulk Differential Expression (24 Held-Out Multi-Donor Studies, 3 Diagonal Models)",
        fontsize=11.4, fontweight="bold", y=0.995,
    )
    fig.tight_layout(rect=[0.0, 0.055, 1.0, 0.94])
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig7_scrna_pseudobulk_transfer.{ext}", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved Fig 7 and scRNA-seq transfer report ({len(avail)}/3 models) to {OUT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
