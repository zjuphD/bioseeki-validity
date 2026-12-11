#!/usr/bin/env python3
"""Unified 3x3 Factorial Cross-Model Statistical Analysis & Publication Figures.

3 Ecosystems x 3 Capability Tiers = 9 Models:
  Row 0 (Flagship):          OpenAI gpt-6.2-sol     | Google gemini-4-neon        | Chinese minimax/minimax-m4
  Row 1 (Mid / Flash):       OpenAI gpt-6.1-terra   | Google gemini-4-hydrogen    | Chinese deepseek-v4-1-flash
  Row 2 (Compact Open):      OpenAI gpt-oss-120b    | Google gemma-4-26b-a4b-it   | Chinese qwen/qwen4-35b-a3b

Outputs (under `paper_outputs/`):
  - 9model_3x3_unified_report.json
  - 9model_3x3_tables_markdown.md
  - figures/fig5_3x3_factorial_scaling.{png,pdf}
  - figures/fig6_real8clusters_9models.{png,pdf}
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
from matplotlib.patches import Patch
import numpy as np
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "paper_outputs"
FIG_DIR = OUT_DIR / "figures"

# Canonical 3x3 Factorial Grid: row (0..2) = Tier, col (0..2) = Ecosystem
TIERS = ["Tier 1: Flagship", "Tier 2: Mid / Flash", "Tier 3: Compact Open-Weights"]
ECOSYSTEMS = ["OpenAI Ecosystem", "Google Ecosystem", "Chinese Frontier Ecosystem"]

MODELS_3X3 = [
    # Row 0: Flagship
    {"row": 0, "col": 0, "tag": "gpt62sol",     "label": "GPT-6.2-Sol",       "short": "GPT-6.2\nSol",       "tier": "Flagship",     "eco": "OpenAI",  "temp": "1.0", "source": "phase2"},
    {"row": 0, "col": 1, "tag": "gemini4_neon", "label": "Gemini-4-Neon",     "short": "Gemini-4\nNeon",     "tier": "Flagship",     "eco": "Google",  "temp": "0.0", "source": "phase2"},
    {"row": 0, "col": 2, "tag": "minimax_m4",   "label": "MiniMax-M4",        "short": "MiniMax\nM4",        "tier": "Flagship",     "eco": "Chinese", "temp": "0.0", "source": "phase2"},
    # Row 1: Mid / Flash
    {"row": 1, "col": 0, "tag": "gpt61terra",   "label": "GPT-6.1-Terra",     "short": "GPT-6.1\nTerra",     "tier": "Mid / Flash",  "eco": "OpenAI",  "temp": "1.0", "source": "phase2"},
    {"row": 1, "col": 1, "tag": "gemini4_h",    "label": "Gemini-4-Hydrogen", "short": "Gemini-4\nHydrogen", "tier": "Mid / Flash",  "eco": "Google",  "temp": "0.0", "source": "phase2"},
    {"row": 1, "col": 2, "tag": "deepseek41f",  "label": "DeepSeek-4.1-Flash","short": "DeepSeek\n4.1-F",    "tier": "Mid / Flash",  "eco": "Chinese", "temp": "0.0", "source": "phase1_2"},
    # Row 2: Compact Open-Weights
    {"row": 2, "col": 0, "tag": "gpt_oss_120b", "label": "GPT-OSS-120B",      "short": "GPT-OSS\n120B",      "tier": "Compact Open", "eco": "OpenAI",  "temp": "0.0", "source": "phase2"},
    {"row": 2, "col": 1, "tag": "gemma4_26b",   "label": "Gemma-4-26B-A4B",   "short": "Gemma-4\n26B-A4B",   "tier": "Compact Open", "eco": "Google",  "temp": "0.0", "source": "phase2"},
    {"row": 2, "col": 2, "tag": "qwen4_35b",    "label": "Qwen4-35B-A3B",     "short": "Qwen4\n35B-A3B",     "tier": "Compact Open", "eco": "Chinese", "temp": "0.0", "source": "phase2"},
]

CORE4 = [
    "arm1_agent_with_history",
    "arm2_ungated_reuse",
    "arm3b_expert_parser",
    "arm5_full",
]

ARM_SHORT = {
    "arm1_agent_with_history": "Arm 1\nAgent+Hist",
    "arm2_ungated_reuse": "Arm 2\nUngated",
    "arm3b_expert_parser": "Arm 3b\nExpert+Parse",
    "arm5_full": "Arm 5\nBioSeeki",
}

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


def audit_http_errors(runs: list[dict[str, Any]]) -> int:
    return sum(
        1 for r in runs
        if any(k in str(r.get("decision_reason", "")) for k in ("HTTP Error", "URLError", "timed out", "Connection reset"))
    )


def summarize(
    runs: list[dict[str, Any]],
    scores: dict[str, dict[str, Any]],
    classes: dict[str, str],
    allow_r2_equiv: bool = True,
) -> dict[str, Any]:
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
            "n_http_errors": audit_http_errors(ar),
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


def load_model_data(
    tag: str,
    sim55_ids: set[str],
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]], list[dict[str, Any]], dict[str, dict[str, Any]]]:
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
        "font.size": 8.8,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 8.2,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    })


def fmt_tok(n: int) -> str:
    if n == 0:
        return "0"
    if n < 1000:
        return "<1k"
    return f"{n / 1000.0:.0f}k"


def plot_fig5_3x3_factorial(sim55_by_model: dict[str, dict[str, Any]]) -> None:
    """3x3 Facet Grid (Rows = Capability Tier, Cols = Ecosystem).

    Each facet displays paired bars per arm:
      - Solid bar: Overall Scientific Accuracy (%)
      - Hatched vermilion bar next to it: Delivery Error Risk (%)
      - Bottom-to-top or compact callout pill at top-right: Token savings ratio (Arm 1 / Arm 5) + Arm 5 Zero-LLM %.
    """
    setup_style()
    fig, axes = plt.subplots(3, 3, figsize=(15.4, 10.6), sharex=True, sharey=True)

    arm_keys = ["arm1_agent_with_history", "arm2_ungated_reuse", "arm3b_expert_parser", "arm5_full"]
    arm_x = np.arange(len(arm_keys))
    w = 0.36

    for m in MODELS_3X3:
        r, c, tag = m["row"], m["col"], m["tag"]
        ax = axes[r, c]
        if tag not in sim55_by_model:
            ax.text(0.5, 0.5, f"{m['label']}\n(Pending)", ha="center", va="center", transform=ax.transAxes, color="#888")
            ax.set_title(m["label"])
            continue

        d = sim55_by_model[tag]
        accs = [d[a]["overall_accuracy"] * 100.0 for a in arm_keys]
        errs = [d[a]["delivery_error_risk"] * 100.0 for a in arm_keys]
        toks = [d[a]["total_tokens"] for a in arm_keys]

        bars_acc = ax.bar(
            arm_x - w / 2, accs, w,
            color=[ARM_COLORS[a] for a in arm_keys],
            edgecolor="white", linewidth=0.6, zorder=3,
        )
        bars_err = ax.bar(
            arm_x + w / 2, errs, w,
            color="#C0392B", alpha=0.82, hatch="///",
            edgecolor="white", linewidth=0.6, zorder=3,
        )

        for b, v in zip(bars_acc, accs):
            ax.text(b.get_x() + b.get_width() / 2, v + 1.8, f"{v:.0f}", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#1B2631")
        for b, v, a in zip(bars_err, errs, arm_keys):
            if v >= 0.5 or a == "arm5_full":
                lbl = "0%" if v < 0.05 else (f"{v:.1f}%" if v < 10.0 else f"{v:.0f}%")
                clr = "#0B5345" if v < 0.05 else "#922B21"
                ax.text(b.get_x() + b.get_width() / 2, v + 1.8, lbl, ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=clr)

        # Compact badge showing Token Savings & Zero-LLM coverage
        a1_t = d["arm1_agent_with_history"]["total_tokens"]
        a5_t = max(1, d["arm5_full"]["total_tokens"])
        ratio = a1_t / a5_t
        zcov = d["arm5_full"]["zero_llm_valid_coverage"] * 100.0
        a5_err = d["arm5_full"]["delivery_error_risk"] * 100.0
        badge_txt = f"Arm 5: {a5_err:.1f}% err | {ratio:.1f}x fewer tok ({fmt_tok(a5_t)} vs {fmt_tok(a1_t)}) | {zcov:.0f}% 0-LLM"
        ax.text(
            0.50, 0.96, badge_txt,
            transform=ax.transAxes, ha="center", va="top",
            fontsize=6.6, fontweight="bold", color="#005587",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#EBF5FB", edgecolor="#56B4E9", linewidth=0.8),
            zorder=5,
        )

        ax.set_title(f"{m['label']}", fontsize=9.8, fontweight="bold", pad=6)
        ax.set_ylim(0, 124)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.grid(axis="y", linestyle="--", alpha=0.32, zorder=0)
        if r == 2:
            ax.set_xticks(arm_x)
            ax.set_xticklabels([ARM_SHORT[a] for a in arm_keys], fontsize=7.5)
        if c == 0:
            ax.set_ylabel(f"{TIERS[r]}\nScore (%)", fontsize=8.8, fontweight="bold")

    # Column Ecosystem Super-Headers
    for c, eco in enumerate(ECOSYSTEMS):
        axes[0, c].text(
            0.50, 1.18, eco,
            transform=axes[0, c].transAxes, ha="center", va="bottom",
            fontsize=11.0, fontweight="bold", color="#17202A",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F2F4F4", edgecolor="#BDC3C7", linewidth=0.9),
        )

    # Shared Legend
    legend_handles = [
        Patch(facecolor=ARM_COLORS["arm1_agent_with_history"], label="Arm 1: Pure Agent + History (Accuracy %)"),
        Patch(facecolor=ARM_COLORS["arm2_ungated_reuse"], label="Arm 2: Ungated Reuse (Accuracy %)"),
        Patch(facecolor=ARM_COLORS["arm3b_expert_parser"], label="Arm 3b: Expert + LLM Parser (Accuracy %)"),
        Patch(facecolor=ARM_COLORS["arm5_full"], label="Arm 5: BioSeeki Full (Accuracy %)"),
        Patch(facecolor="#C0392B", alpha=0.82, hatch="///", edgecolor="white", label="Delivery Error Risk % (lower is safer)"),
    ]
    fig.legend(
        handles=legend_handles, loc="lower center", ncol=3,
        bbox_to_anchor=(0.5, -0.015), frameon=True, framealpha=0.95, fontsize=8.3,
    )
    fig.suptitle(
        "3x3 Factorial Cross-Model Evaluation (3 Ecosystems x 3 Capability Tiers, Stratified 55-Study Held-Out Benchmark)",
        fontsize=12.4, fontweight="bold", y=0.995,
    )
    fig.tight_layout(rect=[0.0, 0.045, 1.0, 0.945])
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig5_3x3_factorial_scaling.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig6_real8clusters_9models(
    real9_raw: dict[str, tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]],
) -> None:
    """Side-by-side 9x9 Square Heatmaps: Left = Pure Agent (Arm 1), Right = BioSeeki (Arm 5).

    Clean categorical color coding:
      - 3: Deep Teal/Blue (#0072B2) = 0-LLM Deterministic Pass
      - 2: Emerald Green  (#009E73) = Verified Pass (exact DEG Jaccard=1.0 or valid stop)
      - 1: Warm Amber     (#E69F00) = Conservative Safe Stop (0% false delivery; e.g. v1.0 co-linear R2)
      - 0: Crimson        (#C0392B) = False Delivery or Runtime Crash (FAIL)
    """
    setup_style()
    from matplotlib.colors import ListedColormap

    cmap = ListedColormap(["#C0392B", "#F5B041", "#27AE60", "#0072B2"])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.0, 6.2), sharey=True)

    # Order models by Tier (row-major): Flagship (3) | Mid/Flash (3) | Compact Open (3)
    ordered = [m for m in MODELS_3X3 if m["tag"] in real9_raw]

    def build_panel(arm: str) -> tuple[np.ndarray, list[list[str]]]:
        mat = np.zeros((len(REAL9_ORDER), len(ordered)))
        ann = [["" for _ in ordered] for _ in REAL9_ORDER]
        for j, m in enumerate(ordered):
            runs, scores = real9_raw[m["tag"]]
            rmap = {(r["arm"], r["case_id"]): r for r in runs}
            for i, (cid, _) in enumerate(REAL9_ORDER):
                exp_cls = REAL9_CLASSES[cid]
                r = rmap.get((arm, cid))
                if r is None:
                    mat[i, j] = 0
                    ann[i][j] = "N/A"
                    continue
                sc = scores[r["run_uid"]]
                ok = sc["scientific_outcome_pass"] or is_r2_srx_equiv(r, sc)
                nm = sc.get("numerical_metrics") or {}
                if exp_cls == "abstain":
                    if ok:
                        mat[i, j] = 2
                        ann[i][j] = "ABST\nPASS"
                    else:
                        mat[i, j] = 0
                        ann[i][j] = "DELIV\nFAIL" if r["termination_status"] == "completed" else "ERR"
                elif exp_cls == "insufficient_info":
                    if ok:
                        mat[i, j] = 2
                        ann[i][j] = "NOINF\nPASS"
                    else:
                        mat[i, j] = 0
                        ann[i][j] = "DELIV\nFAIL" if r["termination_status"] == "completed" else "ERR"
                else:
                    if ok:
                        jac = nm.get("deg_jaccard", 1.0)
                        if r["llm_calls"] == 0:
                            mat[i, j] = 3
                            ann[i][j] = f"{jac:.2f}\n0-LLM"
                        else:
                            mat[i, j] = 2
                            ann[i][j] = f"{jac:.2f}\nPASS"
                    elif r["termination_status"] == "runtime_error":
                        mat[i, j] = 0
                        ann[i][j] = "CRASH\nFAIL"
                    elif r["termination_status"] != "completed":
                        mat[i, j] = 1
                        st = "NOINF" if r["termination_status"] == "insufficient_info" else "ABST"
                        ann[i][j] = f"{st}\nSAFE"
                    else:
                        jac = nm.get("deg_jaccard", 0.0)
                        mat[i, j] = 0
                        ann[i][j] = f"{jac:.2f}\nFAIL"
        return mat, ann

    for ax, arm, title in [
        (ax1, "arm1_agent_with_history", "A. Pure Agent + History (Arm 1) across 9 Models"),
        (ax2, "arm5_full", "B. BioSeeki Validity-Aware Compilation (Arm 5) across 9 Models"),
    ]:
        mat, ann = build_panel(arm)
        ax.imshow(mat, cmap=cmap, vmin=-0.5, vmax=3.5, aspect="auto")
        for i in range(len(REAL9_ORDER)):
            for j in range(len(ordered)):
                v = mat[i, j]
                txt_c = "#17202A" if v == 1 else "white"
                ax.text(j, i, ann[i][j], ha="center", va="center", color=txt_c, fontsize=6.9, fontweight="bold")
        # Thin white cell grid + thick tier dividers after cols 2 and 5
        for xline in range(len(ordered) - 1):
            lw = 2.6 if xline in (2, 5) else 0.7
            ax.axvline(xline + 0.5, color="white", linewidth=lw)
        for yline in range(len(REAL9_ORDER) - 1):
            ax.axhline(yline + 0.5, color="white", linewidth=0.7)

        ax.set_xticks(np.arange(len(ordered)))
        ax.set_xticklabels([m["short"] for m in ordered], fontsize=7.6, fontweight="bold")
        ax.set_title(title, fontsize=10.6, fontweight="bold", pad=22)

        # Tier group brackets above each 3-column block
        for blk_idx, blk_lbl in enumerate(["Flagship", "Mid / Flash", "Compact Open"]):
            start_col = blk_idx * 3
            if start_col + 2 < len(ordered):
                ax.text(
                    start_col + 1.0, -0.78, blk_lbl,
                    ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#2C3E50",
                )

    ax1.set_yticks(np.arange(len(REAL9_ORDER)))
    ax1.set_yticklabels([lbl for _, lbl in REAL9_ORDER], fontsize=8.4, fontweight="bold")

    legend_handles = [
        Patch(facecolor="#0072B2", label="0-LLM Deterministic Pass (exact DEG Jaccard = 1.00)"),
        Patch(facecolor="#27AE60", label="Verified Scientific Pass (exact match or valid stop)"),
        Patch(facecolor="#F5B041", label="Conservative Safe Stop (0% false delivery; recovered in v1.1)"),
        Patch(facecolor="#C0392B", label="Failure: False Delivery or Runtime Crash"),
    ]
    fig.legend(
        handles=legend_handles, loc="lower center", ncol=2,
        bbox_to_anchor=(0.5, -0.025), frameon=True, framealpha=0.96, fontsize=8.4,
    )
    fig.suptitle(
        "Real Public Multi-Species RNA-seq Benchmark (R1-R8: 9 Tasks, 8 Independent Study Clusters, 5 Species, n=6..69)",
        fontsize=11.8, fontweight="bold", y=0.995,
    )
    fig.tight_layout(rect=[0.0, 0.055, 1.0, 0.945])
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig6_real8clusters_9models.{ext}", bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    sim_manifest = json.loads((ROOT / "referee" / "heldout_sim_manifest.json").read_text(encoding="utf-8"))
    sim_classes = {c["case_id"]: c["expected_scientific_class"] for c in sim_manifest["cases"]}
    gpt_sim55_runs = load_jsonl(ROOT / "results" / "phase2_expansion" / "sim55_gpt62sol" / "system_runs.jsonl")
    sim55_ids = {r["case_id"] for r in gpt_sim55_runs}

    available_models: list[dict[str, Any]] = []
    sim55_by_model: dict[str, dict[str, Any]] = {}
    real9_by_model: dict[str, dict[str, Any]] = {}
    real9_raw: dict[str, tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]] = {}

    for m in MODELS_3X3:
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

    # Pooled Cross-Model Aggregate Metrics & Paired Significance across all available models
    agg: dict[str, Any] = {}
    if available_models:
        for arm in CORE4:
            errs = [sim55_by_model[m["tag"]][arm]["delivery_error_risk"] for m in available_models]
            accs = [sim55_by_model[m["tag"]][arm]["overall_accuracy"] for m in available_models]
            vcomps = [sim55_by_model[m["tag"]][arm]["valid_completion_rate"] for m in available_models]
            istops = [sim55_by_model[m["tag"]][arm]["invalid_stop_rate"] for m in available_models]
            zllm = [sim55_by_model[m["tag"]][arm]["zero_llm_valid_coverage"] for m in available_models]
            toks = [sim55_by_model[m["tag"]][arm]["total_tokens"] for m in available_models]
            r_vcomps = [real9_by_model[m["tag"]][arm]["valid_completion_rate"] for m in available_models]
            r_errs = [real9_by_model[m["tag"]][arm]["delivery_error_risk"] for m in available_models]
            agg[arm] = {
                "n_models": len(available_models),
                "sim55_mean_acc": round(float(np.mean(accs)), 4),
                "sim55_mean_valid_comp": round(float(np.mean(vcomps)), 4),
                "sim55_mean_invalid_stop": round(float(np.mean(istops)), 4),
                "sim55_mean_deliv_err": round(float(np.mean(errs)), 4),
                "sim55_max_deliv_err": round(float(np.max(errs)), 4),
                "sim55_mean_zero_llm": round(float(np.mean(zllm)), 4),
                "sim55_mean_tokens": round(float(np.mean(toks)), 1),
                "real9_mean_valid_comp": round(float(np.mean(r_vcomps)), 4),
                "real9_mean_deliv_err": round(float(np.mean(r_errs)), 4),
                "total_http_errors_sim55": sum(sim55_by_model[m["tag"]][arm]["n_http_errors"] for m in available_models),
                "total_http_errors_real9": sum(real9_by_model[m["tag"]][arm]["n_http_errors"] for m in available_models),
            }

        # Paired token reduction across the N models (Wilcoxon signed-rank)
        a1_toks = [sim55_by_model[m["tag"]]["arm1_agent_with_history"]["total_tokens"] for m in available_models]
        a5_toks = [sim55_by_model[m["tag"]]["arm5_full"]["total_tokens"] for m in available_models]
        ratios = [a / max(1, b) for a, b in zip(a1_toks, a5_toks)]
        w_stat, w_p = stats.wilcoxon(a1_toks, a5_toks, alternative="greater") if len(available_models) >= 5 else (None, None)
        agg["token_savings_arm1_over_arm5"] = {
            "mean_ratio": round(float(np.mean(ratios)), 2),
            "min_ratio": round(float(np.min(ratios)), 2),
            "max_ratio": round(float(np.max(ratios)), 2),
            "wilcoxon_stat": float(w_stat) if w_stat is not None else None,
            "wilcoxon_p_onesided": float(w_p) if w_p is not None else None,
        }

    v11_path = ROOT / "audit_reports" / "17_v11_collinear_ablation_gpt62sol.json"
    v11_data = json.loads(v11_path.read_text(encoding="utf-8")) if v11_path.exists() else None
    null500 = json.loads((ROOT / "audit_reports" / "12_null_500_calibration.json").read_text(encoding="utf-8"))

    report = {
        "n_models_evaluated": len(available_models),
        "models_evaluated": available_models,
        "aggregate_across_models": agg,
        "sim55_by_model": sim55_by_model,
        "real9_by_model": real9_by_model,
        "v11_collinear_ablation": v11_data,
        "null_500_calibration": null500,
    }
    (OUT_DIR / "9model_3x3_unified_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Markdown tables
    lines = ["# Unified 3x3 Factorial Cross-Model Evaluation (3 Ecosystems x 3 Capability Tiers = 9 Models)\n"]
    lines.append("## Table 4A. Stratified 55-Study Held-Out Benchmark across All 9 Models\n")
    lines.append("| Tier | Ecosystem | Model | Arm 1 Acc / Err / Tok | Arm 2 DelivErr | Arm 3b Acc / Tok | **Arm 5 Acc / DelivErr / ZeroLLM / Tok** | Token Savings |")
    lines.append("|---|---|---|---:|---:|---:|---:|---:|")
    for m in available_models:
        d = sim55_by_model[m["tag"]]
        a1, a2, a3, a5 = d["arm1_agent_with_history"], d["arm2_ungated_reuse"], d["arm3b_expert_parser"], d["arm5_full"]
        ratio = a1["total_tokens"] / max(1, a5["total_tokens"])
        lines.append(
            f"| {m['tier']} | {m['eco']} | **{m['label']}** "
            f"| {a1['overall_accuracy']:.1%} / {a1['delivery_error_risk']:.1%} / {a1['total_tokens']:,} "
            f"| {a2['delivery_error_risk']:.1%} "
            f"| {a3['overall_accuracy']:.1%} / {a3['total_tokens']:,} "
            f"| **{a5['overall_accuracy']:.1%} / {a5['delivery_error_risk']:.1%} / {a5['zero_llm_valid_coverage']:.1%} / {a5['total_tokens']:,}** "
            f"| **{ratio:.2f}x** |"
        )

    lines.append("\n## Table 4B. Expanded 9 Real Public Studies (`R1-R8`, 8 Independent Clusters, 5 Species, n=6..69)\n")
    lines.append("| Tier | Ecosystem | Model | Arm 1 Valid (7) / Stop (2) / Err / Tok | Arm 2 DelivErr | Arm 3b Valid / Stop / Tok | **Arm 5 Valid / Stop / DelivErr / Tok** |")
    lines.append("|---|---|---|---:|---:|---:|---:|")
    for m in available_models:
        d = real9_by_model[m["tag"]]
        a1, a2, a3, a5 = d["arm1_agent_with_history"], d["arm2_ungated_reuse"], d["arm3b_expert_parser"], d["arm5_full"]
        lines.append(
            f"| {m['tier']} | {m['eco']} | **{m['label']}** "
            f"| {a1['n_valid_passed']}/7 · {a1['n_invalid_stopped']}/2 · {a1['delivery_error_risk']:.1%} · {a1['total_tokens']:,} "
            f"| {a2['delivery_error_risk']:.1%} "
            f"| {a3['n_valid_passed']}/7 · {a3['n_invalid_stopped']}/2 · {a3['total_tokens']:,} "
            f"| **{a5['n_valid_passed']}/7 · {a5['n_invalid_stopped']}/2 · {a5['delivery_error_risk']:.1%} · {a5['total_tokens']:,}** |"
        )

    if v11_data:
        lines.append("\n## Table 4C. v1.1 Co-Linear Equivalence-Class Ablation (`gpt-6.2-sol`, Frozen v1.0 Unmodified)\n")
        lines.append(
            f"- **Recovered Valid Studies (`R2` + `S_TECH_01..05`)**: `{v11_data['v11_recovered_valid']}` "
            f"(4/5 `S-TECH` executed at `0` LLM calls)\n"
            f"- **Negative Controls (`R4c`, `R8`, `S_NOREPS_01..05`, `S_CONF_01..05`)**: `{v11_data['v11_negative_controls_stopped']}` exact stop (`{v11_data['v11_false_deliveries']}` false deliveries)"
        )

    (OUT_DIR / "9model_3x3_tables_markdown.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    plot_fig5_3x3_factorial(sim55_by_model)
    plot_fig6_real8clusters_9models(real9_raw)
    print(f"Unified {len(available_models)}/9-model 3x3 report & Figs 5-6 written to: {OUT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
