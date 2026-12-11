#!/usr/bin/env python3
"""Phase R1-1: True External ERCC92 Spike-In Calibration on R1 (SEQC / GSE49712).

Evaluates R1 DESeq2 output directly against the official Thermo Fisher / Ambion
ERCC ExFold RNA Spike-In Mix 1 vs Mix 2 theoretical ratios (cms_095046.txt:
subgroups A=4:1 [log2FC=+2], B=1:1 [0], C=1:1.5 [-0.585], D=1:2 [-1.0]).

Reports BOTH:
  (1) Standard joint endogenous+ERCC DESeq2 normalization (exact frozen R1 capsule output),
      quantifying the known UHRR vs HBRR global mRNA-fraction intercept shift (Risso et al. 2014);
  (2) ERCC-only control-gene size-factor normalization (estimateSizeFactors controlGenes=ERCC),
      quantifying unshifted external log2FC calibration (slope, intercept, Pearson r, MAE,
      direction accuracy, and subgroup-B 1:1 null specificity).
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import pathlib
import subprocess
import numpy as np
from scipy import stats

ROOT = pathlib.Path("/Users/lichen/.gemini/antigravity/scratch/bioseeki-validity-paper")
ERCC_REF = ROOT / "data/raw/ERCC_Controls_Analysis_cms_095046.txt"
R1_DIR = ROOT / "data/audited/R1_SEQC_GSE49712"
OUT_JSON = ROOT / "audit_reports/28_ercc_external_calibration.json"
OUT_CSV = ROOT / "audit_reports/28_ercc_external_calibration_points.csv"


def sha256_file(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load_ercc_truth() -> dict[str, dict]:
    truth = {}
    with ERCC_REF.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            eid = r["ERCC ID"].strip()
            truth[eid] = {
                "subgroup": r["subgroup"].strip(),
                "mix1": float(r["concentration in Mix 1 (attomoles/ul)"]),
                "mix2": float(r["concentration in Mix 2 (attomoles/ul)"]),
                "expected_ratio": float(r["expected fold-change ratio"]),
                "expected_log2fc": float(r["log2(Mix 1/Mix 2)"]),
            }
    return truth


def run_ercc_control_norm_deseq2(control_ids: list[str], out_name: str) -> pathlib.Path:
    """Run DESeq2 1.50.2 on R1 with size factors estimated from specified ERCC control genes."""
    out_csv = ROOT / f"audit_reports/{out_name}"
    ids_r = ",".join(f'"{x}"' for x in control_ids)
    r_code = f"""
r_lib <- "{ROOT / 'r_lib'}"
if (dir.exists(r_lib)) .libPaths(c(r_lib, .libPaths()))
suppressPackageStartupMessages(library(DESeq2))
counts_df <- read.csv("{R1_DIR / 'counts.csv'}", check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- as.character(counts_df[[1]])
htseq_meta <- c("no_feature","ambiguous","too_low_aQual","not_aligned","alignment_not_unique",
                "__no_feature","__ambiguous","__too_low_aQual","__not_aligned","__alignment_not_unique")
keep_nm <- !(gene_ids %in% htseq_meta)
counts_df <- counts_df[keep_nm, , drop = FALSE]
gene_ids <- gene_ids[keep_nm]
mat <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(mat) <- gene_ids
storage.mode(mat) <- "integer"
samples_df <- read.csv("{R1_DIR / 'samples.csv'}", check.names = FALSE, stringsAsFactors = FALSE)
rownames(samples_df) <- as.character(samples_df[[1]])
samples_df <- samples_df[colnames(mat), , drop = FALSE]
samples_df$group <- relevel(factor(samples_df$group), ref = "B")
keep <- rowSums(mat >= 10L) >= 5L
mat_f <- mat[keep, , drop = FALSE]
dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = samples_df, design = ~ group)
ctrl_idx <- rownames(dds) %in% c({ids_r})
dds <- estimateSizeFactors(dds, controlGenes = ctrl_idx)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("group", "A", "B"), independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
out_df <- cbind(gene_id = rownames(res), as.data.frame(res))
write.csv(out_df, "{out_csv}", row.names = FALSE)
"""
    subprocess.run(["Rscript", "-e", r_code], check=True)
    return out_csv


def evaluate_csv(csv_path: pathlib.Path, truth: dict[str, dict]) -> tuple[dict, list[dict]]:
    pts = []
    with csv_path.open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            gid = r["gene_id"].strip()
            if gid not in truth:
                continue
            if r["log2FoldChange"] in ("", "NA", "NaN"):
                continue
            obs_lfc = float(r["log2FoldChange"])
            padj = None if r["padj"] in ("", "NA", "NaN") else float(r["padj"])
            base_mean = float(r["baseMean"])
            t = truth[gid]
            pts.append({
                "ercc_id": gid,
                "subgroup": t["subgroup"],
                "expected_ratio": t["expected_ratio"],
                "expected_log2fc": t["expected_log2fc"],
                "observed_log2fc": obs_lfc,
                "baseMean": base_mean,
                "padj": padj,
                "sig_005": (padj is not None and padj < 0.05),
            })

    exp = np.array([p["expected_log2fc"] for p in pts])
    obs = np.array([p["observed_log2fc"] for p in pts])
    lin = stats.linregress(exp, obs)
    pear_r, pear_p = stats.pearsonr(exp, obs)
    spear_r, spear_p = stats.spearmanr(exp, obs)

    raw_mae = float(np.mean(np.abs(obs - exp)))
    raw_rmse = float(np.sqrt(np.mean((obs - exp) ** 2)))
    # Shift-adjusted (subtracting subgroup-B 1:1 median/mean offset for joint-norm comparison)
    sub_b = [p for p in pts if p["subgroup"] == "B"]
    b_shift = float(np.mean([p["observed_log2fc"] for p in sub_b]))
    shift_adj_mae = float(np.mean(np.abs((obs - b_shift) - exp)))

    # Direction accuracy on non-null ERCC subgroups (A, C, D)
    non_null = [p for p in pts if p["subgroup"] != "B"]
    dir_ok = sum(1 for p in non_null if math.copysign(1.0, p["observed_log2fc"]) == math.copysign(1.0, p["expected_log2fc"]))
    dir_ok_shifted = sum(
        1 for p in non_null if math.copysign(1.0, p["observed_log2fc"] - b_shift) == math.copysign(1.0, p["expected_log2fc"])
    )

    by_sub = {}
    for sg in ("A", "B", "C", "D"):
        rows = [p for p in pts if p["subgroup"] == sg]
        e0 = rows[0]["expected_log2fc"]
        vals = np.array([p["observed_log2fc"] for p in rows])
        by_sub[sg] = {
            "n_detected": len(rows),
            "expected_ratio": rows[0]["expected_ratio"],
            "expected_log2fc": round(e0, 4),
            "mean_obs_log2fc": round(float(np.mean(vals)), 4),
            "sd_obs_log2fc": round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else 0.0,
            "mae_vs_expected": round(float(np.mean(np.abs(vals - e0))), 4),
            "n_sig_padj_005": int(sum(1 for p in rows if p["sig_005"])),
            "frac_sig_padj_005": round(sum(1 for p in rows if p["sig_005"]) / len(rows), 4),
        }

    summary = {
        "n_ercc_evaluated": len(pts),
        "pearson_r": round(float(pear_r), 6),
        "pearson_p": float(pear_p),
        "spearman_rho": round(float(spear_r), 6),
        "ols_slope": round(float(lin.slope), 4),
        "ols_intercept": round(float(lin.intercept), 4),
        "ols_r2": round(float(lin.rvalue ** 2), 6),
        "raw_mae_log2fc": round(raw_mae, 4),
        "raw_rmse_log2fc": round(raw_rmse, 4),
        "subgroup_B_mean_shift": round(b_shift, 4),
        "shift_adjusted_mae_log2fc": round(shift_adj_mae, 4),
        "non_null_direction_acc_raw": f"{dir_ok}/{len(non_null)} ({100*dir_ok/len(non_null):.1f}%)",
        "non_null_direction_acc_shift_adj": f"{dir_ok_shifted}/{len(non_null)} ({100*dir_ok_shifted/len(non_null):.1f}%)",
        "subgroup_B_1to1_fp_rate": by_sub["B"]["frac_sig_padj_005"],
        "subgroup_B_1to1_specificity": round(1.0 - by_sub["B"]["frac_sig_padj_005"], 4),
        "by_subgroup": by_sub,
    }
    return summary, pts


def main():
    truth = load_ercc_truth()
    joint_csv = R1_DIR / "ref_deseq2.csv"
    all_ercc_ids = sorted(truth.keys())
    sub_b_ids = sorted([k for k, v in truth.items() if v["subgroup"] == "B"])
    ctrl_csv = run_ercc_control_norm_deseq2(all_ercc_ids, "28_r1_deseq2_ercc_all_norm.csv")
    sub_b_csv = run_ercc_control_norm_deseq2(sub_b_ids, "28_r1_deseq2_ercc_subB_1to1_norm.csv")

    # Verify exact bit-for-bit match against BioSeeki Arm 5 actual R1 run output
    arm5_r1 = ROOT / "results/phase1_heldout/real_independent/work_real_ind_arm5_full/arm5_full_real_ind_s01_R1_SEQC_GSE49712/deseq2_results.csv"
    arm5_max_lfc_diff = None
    if arm5_r1.exists():
        ref_map = {r["gene_id"]: float(r["log2FoldChange"]) for r in csv.DictReader(joint_csv.open()) if r["log2FoldChange"] not in ("", "NA", "NaN")}
        a5_map = {r["gene_id"]: float(r["log2FoldChange"]) for r in csv.DictReader(arm5_r1.open()) if r["log2FoldChange"] not in ("", "NA", "NaN")}
        common = set(ref_map) & set(a5_map)
        arm5_max_lfc_diff = max(abs(ref_map[g] - a5_map[g]) for g in common)

    joint_sum, joint_pts = evaluate_csv(joint_csv, truth)
    ctrl_sum, ctrl_pts = evaluate_csv(ctrl_csv, truth)
    sub_b_sum, sub_b_pts = evaluate_csv(sub_b_csv, truth)

    # Save paired per-ERCC table for Fig 4 plotting
    ctrl_by_id = {p["ercc_id"]: p for p in ctrl_pts}
    sub_b_by_id = {p["ercc_id"]: p for p in sub_b_pts}
    with OUT_CSV.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([
            "ercc_id", "subgroup", "expected_ratio", "expected_log2fc",
            "joint_obs_log2fc", "joint_padj", "subB_norm_obs_log2fc", "subB_norm_padj",
            "all_ercc_obs_log2fc", "baseMean"
        ])
        for p in sorted(joint_pts, key=lambda x: (x["subgroup"], -x["baseMean"])):
            cp = ctrl_by_id[p["ercc_id"]]
            bp = sub_b_by_id[p["ercc_id"]]
            w.writerow([
                p["ercc_id"], p["subgroup"], p["expected_ratio"], p["expected_log2fc"],
                round(p["observed_log2fc"], 6), p["padj"],
                round(bp["observed_log2fc"], 6), bp["padj"],
                round(cp["observed_log2fc"], 6), round(p["baseMean"], 2)
            ])

    report = {
        "ercc_reference_file": str(ERCC_REF.relative_to(ROOT)),
        "ercc_reference_sha256": sha256_file(ERCC_REF),
        "r1_study": "R1_SEQC_GSE49712 (Rapaport et al. 2013 Genome Biology; SEQC/MAQC-III 2014)",
        "contrast": "A (UHRR + ERCC Mix 1) vs B (HBRR + ERCC Mix 2)",
        "arm5_vs_ref_max_abs_lfc_diff": arm5_max_lfc_diff,
        "joint_endogenous_plus_ercc_norm": joint_sum,
        "ercc_subgroupB_1to1_control_norm": sub_b_sum,
        "ercc_all64_control_norm": ctrl_sum,
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
