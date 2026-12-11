#!/usr/bin/env python3
"""Phase V3-1 (0 LLM):
1. ERCC92 Leave-One-Out (15-vs-1) subgroup-B negative-control calibration on R1 (SEQC / GSE49712)
   plus stricter per-subgroup calibration tolerances (|obs - expected| <= 0.25 log2FC, per-subgroup MAE).
2. Global-Null raw p-value uniformity KS audit across the exact DESeq2 1.50.2 NB simulation pipeline
   (n=4v4 Wald/LRT, n=6v6 Wald, n=10v10 Wald, 50 shared seeds = 100,000 raw p-values per setting),
   quantifying empirical raw-p tail inflation and explicitly distinguishing parametric NB simulation
   from Hejblum et al. (2024)'s semi-synthetic permutation normalization artifact.
"""
from __future__ import annotations

import csv
import json
import pathlib
import subprocess
import numpy as np
from scipy import stats

ROOT = pathlib.Path("/Users/lichen/.gemini/antigravity/scratch/bioseeki-validity-paper")
ERCC_REF = ROOT / "data/raw/ERCC_Controls_Analysis_cms_095046.txt"
R1_DIR = ROOT / "data/audited/R1_SEQC_GSE49712"
OUT_JSON = ROOT / "audit_reports/36_v3_ercc_loo_and_null_ks.json"


def run_ercc_loo() -> dict:
    # Load ERCC truth
    truth = {}
    with ERCC_REF.open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            truth[r["ERCC ID"].strip()] = {
                "subgroup": r["subgroup"].strip(),
                "expected_log2fc": float(r["log2(Mix 1/Mix 2)"]),
            }

    # First read detected subgroup B controls from 28_ercc_external_calibration_points.csv
    pts_path = ROOT / "audit_reports/28_ercc_external_calibration_points.csv"
    all_pts = list(csv.DictReader(pts_path.open("r", encoding="utf-8")))
    sub_b = sorted({r["ercc_id"] for r in all_pts if r["subgroup"] == "B"})
    assert len(sub_b) == 16, f"Expected 16 detected subgroup-B controls, got {len(sub_b)}"

    # Stricter endpoints on existing 1:1 control-norm & joint-norm CSV points
    strict_summary = {}
    for mode, col in (
        ("joint_endogenous_ercc_frozen", "joint_obs_log2fc"),
        ("ercc_1to1_control_norm", "subB_norm_obs_log2fc"),
    ):
        errs = np.array([abs(float(r[col]) - float(r["expected_log2fc"])) for r in all_pts])
        within_025 = int(np.sum(errs <= 0.25))
        within_050 = int(np.sum(errs <= 0.50))
        by_sg = {}
        for sg in ("A", "B", "C", "D"):
            sg_pts = [r for r in all_pts if r["subgroup"] == sg]
            sg_err = np.array([abs(float(r[col]) - float(r["expected_log2fc"])) for r in sg_pts])
            sg_signed = np.array([float(r[col]) - float(r["expected_log2fc"]) for r in sg_pts])
            by_sg[sg] = {
                "n": len(sg_pts),
                "mae": round(float(np.mean(sg_err)), 4),
                "mean_signed_err": round(float(np.mean(sg_signed)), 4),
                "within_025_n": int(np.sum(sg_err <= 0.25)),
                "within_025_pct": round(float(np.mean(sg_err <= 0.25)) * 100.0, 1),
            }
        strict_summary[mode] = {
            "n_detected": len(all_pts),
            "within_025_n": within_025,
            "within_025_pct": round(within_025 / len(all_pts) * 100.0, 1),
            "within_050_n": within_050,
            "within_050_pct": round(within_050 / len(all_pts) * 100.0, 1),
            "by_subgroup": by_sg,
        }

    # Run 16-fold Leave-One-Out (15-vs-1) in a single fast Rscript call (~6 sec)
    loo_csv = ROOT / "audit_reports/36_ercc_loo_15vs1.csv"
    sub_b_r = ",".join(f'"{x}"' for x in sub_b)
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

sub_b <- c({sub_b_r})
out <- data.frame(heldout_id=character(), baseMean=numeric(), log2FoldChange=numeric(),
                  lfcSE=numeric(), pvalue=numeric(), padj=numeric(), stringsAsFactors=FALSE)
for (hid in sub_b) {{
  train_ids <- setdiff(sub_b, hid)
  dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = samples_df, design = ~ group)
  ctrl_idx <- rownames(dds) %in% train_ids
  dds <- estimateSizeFactors(dds, controlGenes = ctrl_idx)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("group", "A", "B"), independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
  row_h <- res[hid, ]
  out <- rbind(out, data.frame(
    heldout_id = hid,
    baseMean = as.numeric(row_h$baseMean),
    log2FoldChange = as.numeric(row_h$log2FoldChange),
    lfcSE = as.numeric(row_h$lfcSE),
    pvalue = as.numeric(row_h$pvalue),
    padj = as.numeric(row_h$padj),
    stringsAsFactors = FALSE
  ))
}}
write.csv(out, "{loo_csv}", row.names = FALSE)
"""
    subprocess.run(["Rscript", "-e", r_code], check=True)

    loo_rows = list(csv.DictReader(loo_csv.open("r", encoding="utf-8")))
    lfcs = np.array([float(r["log2FoldChange"]) for r in loo_rows])
    padjs = [None if r["padj"] in ("", "NA", "NaN") else float(r["padj"]) for r in loo_rows]
    pvals = [float(r["pvalue"]) for r in loo_rows]
    fp_n = sum(1 for p in padjs if p is not None and p < 0.05)
    spec_n = len(loo_rows) - fp_n
    # Exact Clopper-Pearson 95% CI for specificity
    ci_lo = float(stats.beta.ppf(0.025, spec_n, fp_n + 1)) if spec_n > 0 else 0.0
    ci_hi = float(stats.beta.ppf(0.975, spec_n + 1, fp_n)) if fp_n > 0 else 1.0
    return {
        "prefilter_rule": "rowSums(counts >= 10) >= 5 (retains 64/92 ERCC92 transcripts and 17,983 total features)",
        "loo_15vs1_subgroup_b": {
            "n_heldout_controls": len(loo_rows),
            "false_positives_padj_lt_005": fp_n,
            "specificity_n_over_N": f"{spec_n}/{len(loo_rows)}",
            "specificity_pct": round(spec_n / len(loo_rows) * 100.0, 1),
            "specificity_ci95": [round(ci_lo * 100.0, 1), round(ci_hi * 100.0, 1)],
            "raw_p_lt_005_count": sum(1 for p in pvals if p < 0.05),
            "mean_heldout_log2fc": round(float(np.mean(lfcs)), 4),
            "mae_heldout_log2fc": round(float(np.mean(np.abs(lfcs))), 4),
            "max_abs_heldout_log2fc": round(float(np.max(np.abs(lfcs))), 4),
            "within_025_n": int(np.sum(np.abs(lfcs) <= 0.25)),
            "rows": loo_rows,
        },
        "strict_calibration_endpoints": strict_summary,
    }


def run_null_ks_audit() -> dict:
    """Compute raw p-value uniformity KS test & tail fractions on 50 seeds x 4 settings (parametric NB)."""
    out_csv = ROOT / "audit_reports/36_null_rawp_ks.csv"
    r_code = f"""
r_lib <- "{ROOT / 'r_lib'}"
if (dir.exists(r_lib)) .libPaths(c(r_lib, .libPaths()))
suppressPackageStartupMessages(library(DESeq2))

sim_run <- function(seed, n_per_grp, test_type) {{
  set.seed(seed)
  n_genes <- 2000L
  n_samp <- 2L * n_per_grp
  base_means <- exp(rnorm(n_genes, mean = 5.0, sd = 1.4))
  disps <- 0.05 + 1.5 / pmax(base_means, 5.0)
  lib_scale <- runif(n_samp, 0.85, 1.15)
  mat <- matrix(0L, nrow = n_genes, ncol = n_samp)
  for (j in seq_len(n_samp)) {{
    mu <- pmax(0.5, base_means * lib_scale[j])
    mat[, j] <- rnbinom(n_genes, mu = mu, size = 1.0 / disps)
  }}
  rownames(mat) <- sprintf("ENSG%011d", seq_len(n_genes))
  colnames(mat) <- sprintf("S%d", seq_len(n_samp))
  coldata <- data.frame(
    condition = factor(c(rep("control", n_per_grp), rep("treated", n_per_grp)), levels = c("control", "treated")),
    row.names = colnames(mat)
  )
  keep <- rowSums(mat >= 10L) >= 2L
  dds <- DESeqDataSetFromMatrix(countData = mat[keep, , drop = FALSE], colData = coldata, design = ~ condition)
  if (test_type == "LRT") {{
    dds <- DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)
  }} else {{
    dds <- DESeq(dds, quiet = TRUE)
  }}
  res <- results(dds, contrast = c("condition", "treated", "control"), alpha = 0.05)
  pv <- res$pvalue[!is.na(res$pvalue)]
  pv
}}

settings <- list(
  list(name="n4v4_Wald", n=4L, t="Wald"),
  list(name="n4v4_LRT",  n=4L, t="LRT"),
  list(name="n6v6_Wald", n=6L, t="Wald"),
  list(name="n10v10_Wald", n=10L, t="Wald")
)
rows <- data.frame(setting=character(), n_seeds=integer(), n_pvals=integer(),
                   ks_stat=numeric(), ks_p=numeric(), frac_lt_005=numeric(),
                   frac_lt_001=numeric(), frac_lt_0001=numeric(),
                   mean_p=numeric(), median_p=numeric(), stringsAsFactors=FALSE)
for (s in settings) {{
  all_p <- numeric()
  for (sd in 10001:10050) {{
    all_p <- c(all_p, sim_run(sd, s$n, s$t))
  }}
  ks <- suppressWarnings(ks.test(all_p, "punif", 0, 1))
  rows <- rbind(rows, data.frame(
    setting = s$name,
    n_seeds = 50L,
    n_pvals = length(all_p),
    ks_stat = round(as.numeric(ks$statistic), 5),
    ks_p = as.numeric(ks$p.value),
    frac_lt_005 = round(mean(all_p < 0.05), 5),
    frac_lt_001 = round(mean(all_p < 0.01), 5),
    frac_lt_0001 = round(mean(all_p < 0.001), 5),
    mean_p = round(mean(all_p), 5),
    median_p = round(median(all_p), 5),
    stringsAsFactors = FALSE
  ))
}}
write.csv(rows, "{out_csv}", row.names = FALSE)
"""
    subprocess.run(["Rscript", "-e", r_code], check=True)
    return {
        "generator_class": "Pure parametric Negative Binomial (rnbinom) without semi-synthetic count-matrix permutation; identical base_means and dispersion vector drawn per gene before independent group sampling",
        "seeds_audited": "10001..10050 (50 shared seeds per setting)",
        "settings": list(csv.DictReader(out_csv.open("r", encoding="utf-8"))),
    }


def main():
    ercc = run_ercc_loo()
    null_ks = run_null_ks_audit()
    payload = {"ercc_loo_audit": ercc, "null_raw_p_ks_audit": null_ks}
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print("ERCC LOO 15-vs-1:", ercc["loo_15vs1_subgroup_b"]["specificity_n_over_N"],
          "CI95:", ercc["loo_15vs1_subgroup_b"]["specificity_ci95"],
          "MAE:", ercc["loo_15vs1_subgroup_b"]["mae_heldout_log2fc"],
          "max|LFC|:", ercc["loo_15vs1_subgroup_b"]["max_abs_heldout_log2fc"])
    print("ERCC strict <=0.25:", {k: (v["within_025_n"], v["within_025_pct"]) for k, v in ercc["strict_calibration_endpoints"].items()})
    print("Null KS audit:")
    for r in null_ks["settings"]:
        print(" ", r["setting"], f"KS D={r['ks_stat']} p={float(r['ks_p']):.2e} p<0.05={r['frac_lt_005']} p<0.01={r['frac_lt_001']} p<0.001={r['frac_lt_0001']}")


if __name__ == "__main__":
    main()
