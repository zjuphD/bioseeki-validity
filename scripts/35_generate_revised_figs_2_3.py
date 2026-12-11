#!/usr/bin/env python3
"""Phase V3: Publication-Grade Colorblind-Safe Figures 2 and 3 (JBI Final Revision).

Addresses all E/F/G/H critiques:
  - Fig 2:
      A: 7-Arm benchmark with crisp non-overlapping 100.0% labels, tight ylim(0, 115),
         Arm 3c renamed 'Expert + Full Cache', Arm 4 renamed 'Forced Re-Spec.'.
      B: Zero-LLM coverage & token comparison using distinct neutral/navy palette (ZERO
         cross-panel color conflict with Panel A), exact 45.7% (63/138), Arm 2 '<1k (442)',
         clean non-colliding x-axis labels.
      C: Controlled M6 fault injection with F4b explicitly split into v1.0 (0/4) vs v1.1 patch (4/4),
         transparently showing frozen v1.0 = 27/31 (87.1%) and clean FRR = 0/6 (CI upper 45.9%).
  - Fig 3:
      A: Cumulative tokens with t in [1, 85] inset zoom, higher-contrast Arm 1 gold-ochre (#C27803),
         explicit Arm 5 vs Arm 5b legend entries.
      B: 50-order stateful simulation delta (Arm 5 - Arm 3b) with exact Median N* = 17.5
         (IQR 9-24, range 2-45) matching manuscript text.
      C: End-to-end wall-clock runtime plotting Arm 5 and Arm 5b separately (+2.3% L3 overhead).
"""
from __future__ import annotations

import csv
import json
import pathlib
import random
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

ROOT = pathlib.Path("/Users/lichen/.gemini/antigravity/scratch/bioseeki-validity-paper")
FIG_DIR = ROOT / "paper_outputs/figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# High-Contrast Colorblind-Safe Okabe-Ito Palette
C_BLUE = "#0072B2"
C_SKY = "#56B4E9"
C_TEAL = "#009E73"
C_OCHRE = "#B86B00"      # Higher-contrast golden ochre for Arm 1 on white background
C_VERMIL = "#D55E00"
C_PURPLE = "#9B4D96"
C_GRAY = "#64748B"
C_DARK = "#0F172A"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica Neue"],
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "text.color": "#0F172A",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save_fig(fig: plt.Figure, stem: str):
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight", dpi=300)
    fig.savefig(FIG_DIR / f"{stem}.png", bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"Saved {stem}.{{pdf,png}}")


def make_fig2():
    st = json.loads((ROOT / "paper_outputs/r1_revised_statistics.json").read_text())
    arms_d = st["primary_229_7arm_summary"]

    arm_order = [
        ("arm1_agent_with_history", "Arm 1:\nPure Agent"),
        ("arm2_ungated_reuse", "Arm 2:\nUngated"),
        ("arm3b_expert_parser", "Arm 3b:\nExpert+Parse"),
        ("arm3c_expert_same_cache", "Arm 3c:\nFull Cache"),
        ("arm4_no_persistence", "Arm 4:\nForced Re-Spec"),
        ("arm5b_no_regression", "Arm 5b:\nNo L3 Regr."),
        ("arm5_full", "Arm 5:\nBioSeeki v1.0"),
    ]
    arm_order = [(k, l) for k, l in arm_order if k in arms_d]

    fig = plt.figure(figsize=(14.6, 8.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.04, 1.08], width_ratios=[1.15, 1.05], hspace=0.40, wspace=0.52)
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])

    # ── Panel A: 7-Arm Valid Comp, Exact Stop, Conditional Delivery Error Rate ──
    x = np.arange(len(arm_order))
    w = 0.27
    v_rates = [arms_d[k]["valid_comp_rate"] * 100 for k, _ in arm_order]
    v_lo = [(arms_d[k]["valid_comp_rate"] - arms_d[k]["valid_comp_ci95"][0]) * 100 for k, _ in arm_order]
    v_hi = [(arms_d[k]["valid_comp_ci95"][1] - arms_d[k]["valid_comp_rate"]) * 100 for k, _ in arm_order]

    s_rates = [arms_d[k]["invalid_exact_stop_rate"] * 100 for k, _ in arm_order]
    e_rates = [arms_d[k]["cond_delivery_error_rate"] * 100 for k, _ in arm_order]
    e_lo = [(arms_d[k]["cond_delivery_error_rate"] - arms_d[k]["cond_delivery_error_ci95"][0]) * 100 for k, _ in arm_order]
    e_hi = [(arms_d[k]["cond_delivery_error_ci95"][1] - arms_d[k]["cond_delivery_error_rate"]) * 100 for k, _ in arm_order]

    axA.bar(x - w, v_rates, width=w * 0.86, color=C_BLUE, yerr=[v_lo, v_hi], capsize=2.5,
            error_kw=dict(lw=0.85, ecolor="#1E293B"), label="Valid Completion (n/138, higher is better)", zorder=3)
    axA.bar(x, s_rates, width=w * 0.86, color=C_TEAL, label="Exact Stop-Category Rate (n/91, higher is better)", zorder=3)
    axA.bar(x + w, [max(e, 0.4) if e == 0 else e for e in e_rates], width=w * 0.86, color=C_VERMIL,
            yerr=[e_lo, e_hi], capsize=2.5, error_kw=dict(lw=0.85, ecolor="#7C2D12"),
            label="Conditional Delivery Error Rate (err/delivered, lower is safer)", zorder=3)

    for i, (k, _) in enumerate(arm_order):
        # Slight horizontal separation so adjacent 100.0% / 100.0% labels never touch
        v_txt = f"{v_rates[i]:.1f}%"
        s_txt = f"{s_rates[i]:.1f}%"
        axA.text(x[i] - w - 0.025, v_rates[i] + v_hi[i] + 1.4, v_txt, ha="center", va="bottom",
                 fontsize=7.0, fontweight="bold", color=C_BLUE)
        axA.text(x[i] + 0.025, s_rates[i] + 1.4, s_txt, ha="center", va="bottom",
                 fontsize=7.0, fontweight="bold", color=C_TEAL)
        lbl_e = f"{e_rates[i]:.1f}%" if e_rates[i] > 0 else "0.0%"
        axA.text(x[i] + w, max(e_rates[i] + e_hi[i], 3.1) + 1.3, lbl_e, ha="center", va="bottom",
                 fontsize=7.0, fontweight="bold", color=C_VERMIL)

    axA.annotate("Arm 2 (mechanistic negative control):\n60.1% false deliv. on valid (83/138)\n100.0% false deliv. on invalid (91/91)",
                 xy=(1 + w, 76.0), xytext=(1.88, 56.0),
                 arrowprops=dict(arrowstyle="->", color=C_VERMIL, lw=1.2),
                 fontsize=7.4, fontweight="bold", color=C_VERMIL,
                 bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec=C_VERMIL, lw=0.8), zorder=5)

    axA.set_xticks(x); axA.set_xticklabels([l for _, l in arm_order], fontsize=8.2, fontweight="bold")
    axA.set_ylim(0, 118); axA.set_yticks([0, 20, 40, 60, 80, 100])
    axA.set_ylabel("Percentage (%) with Exact 95% CI", fontsize=9.0, fontweight="bold")
    axA.set_title("A. Primary 229-Study Held-Out Bulk RNA-seq Benchmark across 7 Configurations (DeepSeek-4.1-Flash)",
                  fontsize=10.2, fontweight="bold", pad=10, loc="left")
    axA.grid(axis="y", linestyle=":", alpha=0.45)
    axA.spines["top"].set_visible(False); axA.spines["right"].set_visible(False)
    axA.legend(loc="upper center", ncol=3, fontsize=7.9, frameon=True, framealpha=0.96)

    # ── Panel B: Zero-LLM Coverage & Token Cost (Distinct Slate/Indigo Palette — No Cross-Panel Color Conflict!) ──
    z_rates = [arms_d[k]["zero_llm_valid_cov"] * 100 for k, _ in arm_order]
    toks_raw = [arms_d[k]["total_tokens"] for k, _ in arm_order]
    # Distinct neutral-to-indigo palette representing cache depth (zero conflict with Panel A metric colors)
    bar_cols = ["#94A3B8", "#CBD5E1", "#64748B", "#312E81", "#94A3B8", "#4F46E5", "#1E40AF"]
    barsB = axB.bar(x, z_rates, width=0.56, color=bar_cols[:len(arm_order)], edgecolor="#1E293B", lw=0.6, zorder=3)
    for bar, z, tok in zip(barsB, z_rates, toks_raw):
        tok_lbl = f"({tok} tok)" if tok < 1000 else f"({tok / 1000.0:.0f}k tok)"
        axB.text(bar.get_x() + bar.get_width() / 2, z + 2.0, f"{z:.1f}%\n{tok_lbl}",
                 ha="center", va="bottom", fontsize=6.9, fontweight="bold", color="#0F172A")
    axB.set_xticks(x)
    axB.set_xticklabels(["Arm 1\nAgent", "Arm 2\nUngated", "Arm 3b\nExp+Prs", "Arm 3c\nFull Cch",
                         "Arm 4\nRe-Spec", "Arm 5b\nNo L3", "Arm 5\nFull v1.0"], fontsize=7.3, fontweight="bold")
    axB.set_ylim(0, 114); axB.set_yticks([0, 20, 40, 60, 80, 100])
    axB.set_ylabel("Zero-LLM Valid Coverage (% of 138)", fontsize=8.8, fontweight="bold")
    axB.set_title("B. Zero-LLM Coverage & Token Cost (Cache Scope vs. Admission)", fontsize=9.6, fontweight="bold", pad=8, loc="left")
    axB.grid(axis="y", linestyle=":", alpha=0.45)
    axB.spines["top"].set_visible(False); axB.spines["right"].set_visible(False)

    # ── Panel C: Controlled M6 Fault Injection & Layer Ablation (F4b explicitly split by version!) ──
    fault_rows = [
        ("F1: Flipped Contrast (4)",         [1.0, 0.0, 0.0, 0.0, np.nan]),
        ("F2: Bad Reversal (4)",             [0.0, 1.0, np.nan, np.nan, np.nan]),
        ("F3: Positional Shuffle (12)",      [0.0, 0.0, 1.0, np.nan, np.nan]),
        ("F4a: Uncollapsed Runs (4)",        [0.0, 0.0, np.nan, 1.0, np.nan]),
        ("F4b: Count-Sum Mut. (4) [v1.0]",   [0.0, 0.0, np.nan, -1.0, np.nan]),
        ("F4b: Count-Sum Mut. (4) [v1.1]*",  [0.0, 0.0, np.nan, 2.0, np.nan]),
        ("F5: Spec./Route Regr. (3)",        [np.nan, np.nan, np.nan, np.nan, 1.0]),
        ("F6: Semantic Omission (2)",        [0.0, 0.0, 0.0, 0.0, 0.0]),
        ("Clean Valid Reject (6)†",          [0.0, 0.0, 0.0, 0.0, 0.0]),
    ]
    cols_c = ["L1\nAnchor", "L2a\nReversal", "L2b\nPermute", "L2d\nCollapse", "L3\nRegress."]
    axC.set_xlim(0, len(cols_c)); axC.set_ylim(0, len(fault_rows)); axC.invert_yaxis()
    for ri, (rlbl, vals) in enumerate(fault_rows):
        for ci, v in enumerate(vals):
            if np.isnan(v):
                fc, tc, txt = "#F1F5F9", "#94A3B8", "—"
            elif ri == 8:  # Clean valid candidates: 0/6 FRR
                fc, tc, txt = "#DBEAFE", C_BLUE, "0/6"
            elif ri == 7:  # F6 semantic boundary control
                fc, tc, txt = "#FEF3C7", "#92400E", "0/2"
            elif v == 1.0:
                fc, tc, txt = C_TEAL, "white", "100%"
            elif v == 2.0:
                fc, tc, txt = "#0284C7", "white", "4/4 (v1.1)"
            elif v == -1.0:
                fc, tc, txt = "#FEE2E2", "#991B1B", "0/4 (v1.0)"
            else:
                fc, tc, txt = "#E2E8F0", "#475569", "0%"
            rect = patches.Rectangle((ci + 0.05, ri + 0.08), 0.90, 0.84, facecolor=fc, edgecolor="white", lw=1.0)
            axC.add_patch(rect)
            axC.text(ci + 0.5, ri + 0.5, txt, ha="center", va="center", fontsize=6.5, fontweight="bold", color=tc)

    axC.set_xticks(np.arange(len(cols_c)) + 0.5); axC.set_xticklabels(cols_c, fontsize=7.5, fontweight="bold")
    axC.set_yticks(np.arange(len(fault_rows)) + 0.5); axC.set_yticklabels([r[0] for r in fault_rows], fontsize=7.2)
    axC.tick_params(length=0)
    for sp in axC.spines.values():
        sp.set_visible(False)
    axC.set_title("C. Controlled M6 Fault Injection (v1.0: 27/31 = 87.1%)", fontsize=9.6, fontweight="bold", pad=8, loc="left")
    axC.text(0.0, -0.15, "*v1.1 diagnostic elementwise check (4/4). †Clean FRR = 0/6 (exact 95% CI upper bound 45.9%).",
             transform=axC.transAxes, fontsize=6.6, style="italic", color="#475569")

    save_fig(fig, "fig2_main_benchmark_and_families")


def make_fig3():
    st = json.loads((ROOT / "paper_outputs/r1_revised_statistics.json").read_text())
    p1_rows = [json.loads(l) for l in (ROOT / "results/phase1_heldout/sim_229_carry_over/system_runs.jsonl").open()]
    arm3c_path = ROOT / "results/phase_r1_revisions/arm3c_sim229/runs_sim229_s2026_arm3c_expert_same_cache.jsonl"
    a3c_rows = [json.loads(l) for l in arm3c_path.open()] if arm3c_path.exists() else []

    by_arm = {}
    for arm in ("arm1_agent_with_history", "arm2_ungated_reuse", "arm3b_expert_parser",
                "arm4_no_persistence", "arm5b_no_regression", "arm5_full"):
        sub = sorted([r for r in p1_rows if r["arm"] == arm], key=lambda r: r["step_index"])
        by_arm[arm] = sub
    if a3c_rows:
        by_arm["arm3c_expert_same_cache"] = sorted(a3c_rows, key=lambda r: r["step_index"])

    styles = [
        ("arm1_agent_with_history", "Arm 1: Pure Agent + Hist.", C_OCHRE, "-", 2.1),
        ("arm4_no_persistence",     "Arm 4: Forced Re-Spec.",    C_PURPLE, "-.", 1.8),
        ("arm3b_expert_parser",     "Arm 3b: Expert + Parser",   C_SKY, "-", 1.9),
        ("arm3c_expert_same_cache", "Arm 3c: Expert + Full Cache", C_TEAL, "--", 2.0),
        ("arm5b_no_regression",     "Arm 5b: BioSeeki w/o L3",   "#6366F1", ":", 1.9),
        ("arm5_full",               "Arm 5: BioSeeki Full (v1.0)", C_BLUE, "-", 2.3),
        ("arm2_ungated_reuse",      "Arm 2: Ungated (76% err)",  C_VERMIL, ":", 1.6),
    ]

    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(14.5, 4.7), gridspec_kw={"width_ratios": [1.22, 1.05, 1.0], "wspace": 0.27})
    steps = np.arange(1, 230)

    # ── Panel A: Cumulative Tokens + Inset Zoom [1, 85] ──
    for arm, lbl, col, ls, lw in styles:
        if arm not in by_arm:
            continue
        ctok = np.cumsum([r["prompt_tokens"] + r["completion_tokens"] for r in by_arm[arm]]) / 1000.0
        axA.plot(steps, ctok, color=col, linestyle=ls, linewidth=lw, label=lbl, zorder=4 if arm == "arm5_full" else 3)

    axA.set_xlabel("Sequential Held-Out Studies (Step t)", fontsize=8.8, fontweight="bold")
    axA.set_ylabel("Cumulative Tokens (×1,000)", fontsize=8.8, fontweight="bold")
    axA.set_title("A. Cumulative Tokens & Break-Even Zoom", fontsize=9.8, fontweight="bold", pad=8)
    axA.set_xlim(1, 229); axA.set_ylim(-25, 1420)
    axA.grid(True, linestyle=":", alpha=0.45)
    axA.spines["top"].set_visible(False); axA.spines["right"].set_visible(False)

    axins = inset_axes(axA, width="54%", height="48%", loc="upper left", borderpad=1.6)
    for arm, lbl, col, ls, lw in styles:
        if arm not in by_arm or arm == "arm2_ungated_reuse":
            continue
        ctok = np.cumsum([r["prompt_tokens"] + r["completion_tokens"] for r in by_arm[arm]]) / 1000.0
        axins.plot(steps[:85], ctok[:85], color=col, linestyle=ls, linewidth=lw * 0.9)
    axins.axvline(56, color=C_BLUE, ls=":", lw=1.0)
    axins.axvline(11, color=C_PURPLE, ls=":", lw=0.9)
    axins.text(57.5, 15, "N*=56\n(vs 3b)", fontsize=6.6, fontweight="bold", color=C_BLUE)
    axins.text(12.5, 95, "N*=11\n(vs 4)", fontsize=6.6, fontweight="bold", color=C_PURPLE)
    axins.set_xlim(1, 85); axins.set_ylim(0, 145)
    axins.tick_params(labelsize=6.8)
    axins.set_title("Zoom: t ∈ [1, 85] (×1k tok)", fontsize=7.0, fontweight="bold", pad=2)
    axins.grid(True, linestyle=":", alpha=0.4)

    # ── Panel B: Stateful 50-Order Simulation Delta (Arm 5 − Arm 3b) ──
    man_cases = json.loads((ROOT / "referee/heldout_sim_manifest.json").read_text())["cases"]
    schema_by_cid = {}
    for mc in man_cases:
        with open(mc["samples_csv"]) as fh:
            schema_by_cid[mc["case_id"]] = next(csv.reader(fh))
    a3b_map = {r["case_id"]: r["prompt_tokens"] + r["completion_tokens"] for r in by_arm["arm3b_expert_parser"]}
    a5_rec = {r["case_id"]: r for r in by_arm["arm5_full"]}
    valid_cids = {mc["case_id"] for mc in man_cases if mc["expected_scientific_class"] == "executable"}
    mean_comp = st["multi_order_stateful_breakeven_50seeds"]["mean_single_regime_compile_tok"]
    cids = sorted(a5_rec.keys())

    all_deltas = []
    for s in range(2026, 2076):
        ord_c = list(cids)
        random.Random(s).shuffle(ord_c)
        seen_reg, seen_map = set(), set()
        c3b = c5 = 0.0
        deltas = []
        for cid in ord_c:
            fam = a5_rec[cid]["perturbation_family"]
            cols = schema_by_cid[cid]
            cand_key = regime = None
            if fam in ("S-IND", "S-NULL", "S-REF_recoverable_ensembl_ver"):
                regime = "independent_2group"
            elif fam == "S-PAIR":
                regime, cand_key = "paired_block", (cols[1], "pairing")
            elif fam == "S-BATCH":
                regime, cand_key = "estimable_covariate", (cols[1], "covariate")
            elif fam == "S-TECH-COLLAPSE":
                regime, cand_key = "collapse_then_de", ("library_id", "collapse")
            if cid not in valid_cids:
                t5 = a3b_map[cid]
            else:
                p_cost = a3b_map[cid] if (cand_key is not None and cand_key not in seen_map) else 0.0
                if regime not in seen_reg:
                    c_cost = mean_comp
                    seen_reg.add(regime)
                    if cand_key is not None:
                        seen_map.add(cand_key)
                else:
                    c_cost = 0.0
                t5 = p_cost + c_cost
            c3b += a3b_map[cid]
            c5 += t5
            deltas.append((c5 - c3b) / 1000.0)
        all_deltas.append(deltas)

    arr = np.array(all_deltas)
    med = np.median(arr, axis=0)
    p25, p75 = np.percentile(arr, 25, axis=0), np.percentile(arr, 75, axis=0)
    p05, p95 = np.percentile(arr, 5, axis=0), np.percentile(arr, 95, axis=0)

    axB.axhline(0, color="#334155", ls="--", lw=1.1, zorder=2)
    axB.fill_between(steps, p05, p95, color=C_SKY, alpha=0.22, label="5th–95th pct (50 sims)")
    axB.fill_between(steps, p25, p75, color=C_BLUE, alpha=0.35, label="IQR (25th–75th pct)")
    axB.plot(steps, med, color=C_BLUE, lw=2.2, label="Median Δ (Arm 5 − Arm 3b)")

    obs_delta = (np.cumsum([r["prompt_tokens"] + r["completion_tokens"] for r in by_arm["arm5_full"]])
                 - np.cumsum([r["prompt_tokens"] + r["completion_tokens"] for r in by_arm["arm3b_expert_parser"]])) / 1000.0
    axB.plot(steps, obs_delta, color=C_DARK, ls=":", lw=1.5, label="Observed stream (seed=2026)")

    ns = st["multi_order_stateful_breakeven_50seeds"]["vs_arm3b"]
    axB.text(0.03, 0.08,
             f"50 stateful order sims vs Arm 3b:\n"
             f"Median N* = {ns['median']:.1f} (IQR {round(ns['iqr'][0])}–{round(ns['iqr'][1])}, range {ns['min_max'][0]}–{ns['min_max'][1]})\n"
             f"Sustained break-even: {ns['n_orders_reached_breakeven']} orders",
             transform=axB.transAxes, fontsize=7.0, fontweight="bold", color=C_DARK,
             bbox=dict(boxstyle="round,pad=0.24", fc="#F8FAFC", ec="#CBD5E1"))

    axB.set_xlabel("Sequential Held-Out Studies (Step t)", fontsize=8.8, fontweight="bold")
    axB.set_ylabel("Cumulative Δ Tokens: Arm 5 − Arm 3b (×1,000)", fontsize=8.5, fontweight="bold")
    axB.set_title("B. Multi-Order Amortization (50 Stateful Sims)", fontsize=9.8, fontweight="bold", pad=8)
    axB.set_xlim(1, 229)
    axB.set_ylim(-114, 24)
    axB.grid(True, linestyle=":", alpha=0.45)
    axB.spines["top"].set_visible(False); axB.spines["right"].set_visible(False)
    axB.legend(loc="upper right", fontsize=6.9, frameon=True)

    # ── Panel C: End-to-End Runtime (Arm 5 vs Arm 5b plotted distinctly) ──
    for arm, lbl, col, ls, lw in styles:
        if arm not in by_arm:
            continue
        ctime = np.cumsum([r["wall_time_sec"] for r in by_arm[arm]]) / 60.0
        axC.plot(steps, ctime, color=col, linestyle=ls, linewidth=lw, zorder=4 if arm == "arm5_full" else 3)

    axC.set_xlabel("Sequential Held-Out Studies (Step t)", fontsize=8.8, fontweight="bold")
    axC.set_ylabel("Cumulative Wall-Clock Time (min)", fontsize=8.8, fontweight="bold")
    axC.set_title("C. End-to-End Runtime (L3 Overhead = +2.3%)", fontsize=9.8, fontweight="bold", pad=8)
    axC.set_xlim(1, 229)
    axC.grid(True, linestyle=":", alpha=0.45)
    axC.spines["top"].set_visible(False); axC.spines["right"].set_visible(False)

    handles, labels = axA.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.105), fontsize=7.7, frameon=True)

    save_fig(fig, "fig3_amortization_breakeven")


if __name__ == "__main__":
    make_fig2()
    make_fig3()
