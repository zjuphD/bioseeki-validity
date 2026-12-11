#!/usr/bin/env python3
"""Generate Publication-Grade Figure 1: BioSeeki Validity-Aware Compilation Architecture.

Renders a crisp, zero-overlap vector diagram (PDF + 300-dpi PNG) illustrating:
  - Left column: Incoming RNA-seq Study Package -> M1 Deterministic Structural Probe (0 LLM)
  - Top lane (Fast Path): M2 Applicability Contract Matcher -> M3 Frozen DESeq2 Capsule ->
    Post-Execution Audit Gate -> Certified Scientific Delivery
  - Middle strip: Left = Epistemic Gate (Abstain / Insufficient Info);
    Right = Versioned Capsule & Schema-Map Registry
  - Bottom lane (Slow Path): M4 Evidence-Quoted LLM Role Binding ->
    M5 Guarded Branch Synthesis & Compilation -> M6 3-Layer Oracle-Free Self-Verification Gate

Palette: Okabe-Ito colorblind-safe publication palette.
"""

from __future__ import annotations

import os
os.environ.setdefault("MPLCONFIGDIR", "/tmp/bioseeki_mpl_cache")

import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = pathlib.Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "paper_outputs" / "figures"


def draw_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    subtitle: str = "",
    facecolor: str = "#F7F9FC",
    edgecolor: str = "#2C3E50",
    title_color: str = "#1B2631",
    subtitle_color: str = "#424949",
    lw: float = 1.4,
    title_size: float = 8.6,
    sub_size: float = 7.0,
    badge: str = "",
    badge_color: str = "#0072B2",
    title_y_frac: float = 0.67,
    sub_y_frac: float = 0.28,
) -> None:
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.010,rounding_size=0.016",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        zorder=3,
    )
    ax.add_patch(box)
    if subtitle:
        ax.text(
            x + w / 2, y + h * title_y_frac, title,
            ha="center", va="center", fontsize=title_size,
            fontweight="bold", color=title_color, zorder=4,
        )
        ax.text(
            x + w / 2, y + h * sub_y_frac, subtitle,
            ha="center", va="center", fontsize=sub_size,
            color=subtitle_color, linespacing=1.24, zorder=4,
        )
    else:
        ax.text(
            x + w / 2, y + h / 2, title,
            ha="center", va="center", fontsize=title_size,
            fontweight="bold", color=title_color, zorder=4,
        )
    if badge:
        bw = max(0.052, len(badge) * 0.0063 + 0.014)
        bh = 0.028
        bx = x + w - bw - 0.004
        by = y + h - bh * 0.35
        pill = FancyBboxPatch(
            (bx, by), bw, bh,
            boxstyle="round,pad=0.003,rounding_size=0.010",
            facecolor=badge_color, edgecolor="white", linewidth=0.9, zorder=6,
        )
        ax.add_patch(pill)
        ax.text(
            bx + bw / 2, by + bh / 2, badge,
            ha="center", va="center", fontsize=6.2,
            fontweight="bold", color="white", zorder=7,
        )


def draw_arrow(
    ax: plt.Axes,
    p1: tuple[float, float],
    p2: tuple[float, float],
    color: str = "#34495E",
    lw: float = 1.5,
    rad: float = 0.0,
    style: str = "-|>",
    ls: str = "-",
    label: str = "",
    label_pos: tuple[float, float] | None = None,
    label_color: str | None = None,
    zorder: int = 5,
) -> None:
    arr = FancyArrowPatch(
        p1, p2,
        arrowstyle=style,
        mutation_scale=11.5,
        color=color,
        linewidth=lw,
        linestyle=ls,
        connectionstyle=f"arc3,rad={rad}",
        zorder=zorder,
    )
    ax.add_patch(arr)
    if label:
        lx, ly = label_pos if label_pos else ((p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2 + 0.016)
        ax.text(
            lx, ly, label,
            ha="center", va="center", fontsize=6.7,
            fontweight="bold", color=label_color or color,
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.92),
            zorder=8,
        )


def draw_polyline_arrow(
    ax: plt.Axes,
    pts: list[tuple[float, float]],
    color: str = "#34495E",
    lw: float = 1.5,
    ls: str = "-",
    label: str = "",
    label_pos: tuple[float, float] | None = None,
    label_color: str | None = None,
) -> None:
    """Draw a clean orthogonal/polyline path with an arrowhead on the final segment."""
    xs = [p[0] for p in pts[:-1]]
    ys = [p[1] for p in pts[:-1]]
    # Draw up to the penultimate point, plus last segment via FancyArrowPatch
    if len(pts) >= 3:
        ax.plot(xs + [pts[-2][0]], ys + [pts[-2][1]], color=color, lw=lw, ls=ls, solid_capstyle="round", zorder=5)
        for i in range(len(pts) - 2):
            ax.plot([pts[i][0], pts[i + 1][0]], [pts[i][1], pts[i + 1][1]], color=color, lw=lw, ls=ls, solid_capstyle="round", zorder=5)
    arr = FancyArrowPatch(
        pts[-2], pts[-1],
        arrowstyle="-|>", mutation_scale=11.5,
        color=color, linewidth=lw, linestyle=ls, zorder=5,
    )
    ax.add_patch(arr)
    if label and label_pos:
        ax.text(
            label_pos[0], label_pos[1], label,
            ha="center", va="center", fontsize=6.7,
            fontweight="bold", color=label_color or color,
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.93),
            zorder=8,
        )


def main() -> int:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "figure.dpi": 150,
        "savefig.dpi": 300,
    })

    fig, ax = plt.subplots(figsize=(14.4, 7.3))
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Main Title Banner
    ax.text(
        0.50, 0.968,
        "BioSeeki: Validity-Aware Compilation and Oracle-Free Self-Verification of Bioinformatics Workflows",
        ha="center", va="center", fontsize=12.0, fontweight="bold", color="#17202A",
    )
    ax.text(
        0.50, 0.936,
        "Separating deterministic algebraic/statistical identifiability from evidence-quoted LLM semantics to eliminate silent scientific failures",
        ha="center", va="center", fontsize=8.4, color="#566573",
    )

    # Lane 1: Top Fast Path (Zero-LLM Deterministic Reuse)
    fast_lane = FancyBboxPatch(
        (0.215, 0.625), 0.770, 0.285,
        boxstyle="round,pad=0.008,rounding_size=0.018",
        facecolor="#EBF5FB", edgecolor="#56B4E9", linewidth=1.2, linestyle="--", zorder=1,
    )
    ax.add_patch(fast_lane)
    ax.text(
        0.228, 0.892,
        "FAST PATH: Zero-LLM Deterministic Capsule Reuse (0 LLM calls, locked R 4.5.3 / DESeq2 1.50.2)",
        ha="left", va="center", fontsize=7.9, fontweight="bold", color="#005587", zorder=2,
    )

    # Lane 2: Bottom Slow Path (Evidence-Grounded Adaptation + 3-Layer Verification)
    slow_lane = FancyBboxPatch(
        (0.215, 0.035), 0.770, 0.340,
        boxstyle="round,pad=0.008,rounding_size=0.018",
        facecolor="#FEF9E7", edgecolor="#E69F00", linewidth=1.2, linestyle="--", zorder=1,
    )
    ax.add_patch(slow_lane)
    ax.text(
        0.370, 0.356,
        "SLOW PATH: Evidence-Grounded Adaptation & 3-Layer Oracle-Free Verification",
        ha="left", va="center", fontsize=7.9, fontweight="bold", color="#9A6300", zorder=2,
    )

    # ---- Left Column: Incoming Study + Deterministic Structural Probe ----
    draw_box(
        ax, 0.015, 0.635, 0.155, 0.235,
        "Incoming RNA-seq\nStudy Package",
        "Count matrix (raw ints)\nSample sheet metadata\nTarget contrast spec\nStudy description",
        facecolor="#F4F6F7", edgecolor="#34495E", badge="INPUT", badge_color="#34495E",
    )

    draw_box(
        ax, 0.015, 0.255, 0.155, 0.255,
        "M1: Deterministic\nStructural Probe",
        "ID alignment & int check\nContingency cross-tabs\n1:1 colinearity & nesting\nRank / estimability check",
        facecolor="#EAF2F8", edgecolor="#0072B2", badge="0 LLM", badge_color="#0072B2",
    )

    # ---- Top Row (Fast Path) ----
    draw_box(
        ax, 0.232, 0.662, 0.172, 0.195,
        "M2: Applicability\nContract Matcher",
        "Match structural signature,\nbound roles & schema map\nagainst verified Capsule\nRegistry (strict fail-closed)",
        facecolor="#FFFFFF", edgecolor="#0072B2", badge="0 LLM", badge_color="#0072B2",
    )

    draw_box(
        ax, 0.448, 0.662, 0.172, 0.195,
        "M3: Frozen Capsule\nExecution Engine",
        "Parameterized DESeq2\nLocked R + Bioconductor\nOptional run-aggregation\n& covariate/pairing formula",
        facecolor="#FFFFFF", edgecolor="#0072B2", badge="LOCKED", badge_color="#0072B2",
    )

    draw_box(
        ax, 0.660, 0.662, 0.145, 0.195,
        "Post-Execution\nAudit Gate",
        "Contrast direction check\nSample-set & rank check\nFinite padj / LFC sanity\nSHA-256 artifact digest",
        facecolor="#E8F8F5", edgecolor="#009E73", badge="AUDIT", badge_color="#009E73",
    )

    draw_box(
        ax, 0.842, 0.662, 0.128, 0.195,
        "Certified\nScientific\nDelivery",
        "DE table + manifest\nReproducible audit\n0% false delivery",
        facecolor="#D1F2EB", edgecolor="#009E73", title_color="#0B5345", lw=1.8,
        badge="PASS", badge_color="#009E73",
    )

    # ---- Middle Strip (Wide Clean Corridors at y=0.585..0.625 and x=0.55..0.64) ----
    draw_box(
        ax, 0.232, 0.435, 0.312, 0.122,
        "Epistemic Gate: Non-Identifiable / Under-Specified",
        "ABSTAIN: complete confounding, n=1/group, missing contrast\n"
        "INSUFFICIENT_INFO: unverified or ambiguous column roles",
        facecolor="#FDEDEC", edgecolor="#D55E00", title_color="#922B21", subtitle_color="#78281F",
        lw=1.5, title_size=8.0, sub_size=6.8, badge="SAFE STOP", badge_color="#D55E00",
        title_y_frac=0.69, sub_y_frac=0.28,
    )

    draw_box(
        ax, 0.655, 0.435, 0.315, 0.122,
        "Versioned Capsule & Schema-Map Registry",
        "Compiled capsules (v0..vk) + applicability contracts + schema maps\n"
        "Monotonic regression test suite (never degrades passed studies)",
        facecolor="#F4ECF7", edgecolor="#8E44AD", title_color="#5B2C6F", subtitle_color="#4A235A",
        lw=1.5, title_size=8.0, sub_size=6.8, badge="PERSISTENT", badge_color="#8E44AD",
        title_y_frac=0.69, sub_y_frac=0.28,
    )

    # ---- Bottom Row (Slow Path) ----
    draw_box(
        ax, 0.232, 0.068, 0.175, 0.252,
        "M4: Evidence-Quoted\nLLM Role Binding",
        "Maps unfamiliar columns\n(pairing / batch / tech_run)\nMUST cite verbatim quote\nfrom study description;\nhost verifies substring",
        facecolor="#FFFFFF", edgecolor="#E69F00", badge="LLM", badge_color="#E69F00",
        title_y_frac=0.74, sub_y_frac=0.32,
    )

    draw_box(
        ax, 0.448, 0.068, 0.168, 0.252,
        "M5: Guarded Branch\nSynthesis & Compilation",
        "Instantiate / adapt formula\n(e.g. ~patient+cond, run\ncollapse, batch covariate)\nBind strict applicability\ncontract (no relaxing)",
        facecolor="#FFFFFF", edgecolor="#E69F00", badge="COMPILE", badge_color="#E69F00",
        title_y_frac=0.74, sub_y_frac=0.32,
    )

    draw_box(
        ax, 0.655, 0.068, 0.315, 0.252,
        "M6: 3-Layer Oracle-Free Self-Verification Gate",
        "L1 Direction & Inversion: host anchors num/den + LFC(-c) = -LFC(c)\n"
        "L2 Invariance: independent row/col permutation + exact run-sum\n"
        "L3 Regression Replay: must preserve all prior accepted/stopped cases\n"
        "3/3 Pass -> Promote Capsule  |  Any Fail -> Reject & Keep v_prev",
        facecolor="#FFFDF5", edgecolor="#009E73", title_color="#0B5345", subtitle_color="#1B4F72",
        lw=1.7, title_size=8.2, sub_size=6.75, badge="ORACLE-FREE", badge_color="#009E73",
        title_y_frac=0.78, sub_y_frac=0.35,
    )

    # ---- CLEAN NON-CROSSING ARROWS ----
    # 1. Input -> M1 Probe
    draw_arrow(ax, (0.092, 0.625), (0.092, 0.522), color="#34495E", lw=1.6)

    # 2. M1 Probe -> M2 Matcher (clean polyline in the left gutter x=0.192!)
    draw_polyline_arrow(
        ax, [(0.180, 0.435), (0.195, 0.435), (0.195, 0.760), (0.222, 0.760)],
        color="#0072B2", lw=1.6,
        label="Known schema\n(0 LLM)", label_pos=(0.155, 0.578), label_color="#005587",
    )

    # 3. M1 Probe -> M4 LLM Role Binding (clean polyline in the left gutter!)
    draw_polyline_arrow(
        ax, [(0.180, 0.310), (0.195, 0.310), (0.195, 0.195), (0.222, 0.195)],
        color="#B9770E", lw=1.6,
        label="Unseen cols /\nnovel design", label_pos=(0.145, 0.165), label_color="#9A6300",
    )

    # 4. Fast Path Horizontal Chain
    draw_arrow(ax, (0.414, 0.760), (0.438, 0.760), color="#0072B2", lw=1.7, label="Match", label_pos=(0.426, 0.793))
    draw_arrow(ax, (0.630, 0.760), (0.650, 0.760), color="#0072B2", lw=1.7)
    draw_arrow(ax, (0.815, 0.760), (0.832, 0.760), color="#009E73", lw=1.8, label="Valid", label_pos=(0.823, 0.793))

    # 5. M2 Matcher -> Epistemic Gate (straight down on left side x=0.315)
    draw_arrow(
        ax, (0.315, 0.652), (0.315, 0.567), color="#D55E00", lw=1.5,
        label="Non-identifiable", label_pos=(0.268, 0.606),
    )

    # 6. M2 Matcher -> M4 Slow Path ("Cache miss") routed cleanly AROUND Epistemic Gate via x=0.588 -> x=0.335 (left of LLM pill, clear of SLOW PATH banner)!
    draw_polyline_arrow(
        ax,
        [(0.382, 0.652), (0.382, 0.596), (0.588, 0.596), (0.588, 0.398), (0.335, 0.398), (0.335, 0.330)],
        color="#B9770E", lw=1.45, ls="--",
        label="Cache miss", label_pos=(0.588, 0.495), label_color="#9A6300",
    )

    # 7. M4 LLM Role Binding -> Epistemic Gate (straight UP on left side x=0.295, never crossing anything!)
    draw_arrow(
        ax, (0.295, 0.330), (0.295, 0.425), color="#D55E00", lw=1.6,
        label="Unverified /\nConfounded", label_pos=(0.248, 0.400),
    )

    # 8. Slow Path Horizontal Chain
    draw_arrow(ax, (0.417, 0.195), (0.438, 0.195), color="#B9770E", lw=1.7, label="Bound", label_pos=(0.427, 0.228))
    draw_arrow(ax, (0.626, 0.195), (0.645, 0.195), color="#B9770E", lw=1.7)

    # 9. M6 3-Layer Verification -> Registry (straight UP at x=0.812)
    draw_arrow(
        ax, (0.812, 0.330), (0.812, 0.425), color="#009E73", lw=1.9,
        label="3/3 Pass: Promote", label_pos=(0.885, 0.398),
    )

    # 10. Registry -> M2 Matcher ("Reuse on future studies") routed cleanly through horizontal corridor y=0.614!
    draw_polyline_arrow(
        ax,
        [(0.695, 0.567), (0.695, 0.614), (0.355, 0.614), (0.355, 0.652)],
        color="#8E44AD", lw=1.55, ls="-.",
        label="Reuse on future studies (0 LLM)", label_pos=(0.525, 0.614), label_color="#6C3483",
    )

    # 11. Registry -> Post-Execution Audit Gate ("Deliver verified run") straight UP at x=0.735!
    draw_arrow(
        ax, (0.735, 0.567), (0.735, 0.652), color="#009E73", lw=1.55,
        label="Deliver", label_pos=(0.768, 0.606),
    )

    fig.tight_layout(pad=0.25)
    for ext in ("png", "pdf"):
        out = FIG_DIR / f"fig1_architecture_overview.{ext}"
        fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved polished Fig 1 to {FIG_DIR}/fig1_architecture_overview.{{png,pdf}}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
