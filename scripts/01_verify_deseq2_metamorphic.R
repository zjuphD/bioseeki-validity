#!/usr/bin/env Rscript
# Phase 0 Gate Test: Empirical Verification of Metamorphic Properties on Locked R DESeq2
# Runs on Bioconductor `airway` (GSE52778) to establish exact numerical tolerances BEFORE building the system.

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)][1])
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
r_lib <- file.path(root_dir, "r_lib")
.libPaths(c(r_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(jsonlite)
  library(digest)
})

data("airway")
counts_orig <- assay(airway)
coldata_orig <- as.data.frame(colData(airway))
coldata_orig$cell <- factor(coldata_orig$cell)
coldata_orig$dex <- relevel(factor(coldata_orig$dex), ref = "untrt")

# Standard pre-filter locked for audit
keep <- rowSums(counts_orig >= 10) >= 4
counts_f <- counts_orig[keep, , drop = FALSE]

cat(sprintf("DESeq2 version: %s | R: %s\n", packageVersion("DESeq2"), R.version.string))
cat(sprintf("airway filtered matrix: %d genes x %d samples\n", nrow(counts_f), ncol(counts_f)))

# ── 1. Design comparison: ~ dex (df=6) vs ~ cell + dex (df=3) ───────────────────
dds_paired <- DESeqDataSetFromMatrix(countData = counts_f, colData = coldata_orig, design = ~ cell + dex)
dds_paired <- DESeq(dds_paired, quiet = TRUE)
res_paired <- results(dds_paired, contrast = c("dex", "trt", "untrt"),
                      independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)

dds_unpaired <- DESeqDataSetFromMatrix(countData = counts_f, colData = coldata_orig, design = ~ dex)
dds_unpaired <- DESeq(dds_unpaired, quiet = TRUE)
res_unpaired <- results(dds_unpaired, contrast = c("dex", "trt", "untrt"),
                        independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)

mm_p <- model.matrix(~ cell + dex, data = coldata_orig)
mm_u <- model.matrix(~ dex, data = coldata_orig)
deg_p <- rownames(res_paired)[!is.na(res_paired$padj) & res_paired$padj < 0.05]
deg_u <- rownames(res_unpaired)[!is.na(res_unpaired$padj) & res_unpaired$padj < 0.05]
jaccard_pu <- length(intersect(deg_p, deg_u)) / length(union(deg_p, deg_u))

# ── 2. Metamorphic Test A: Contrast Reversal Symmetry (Unshrunk Wald) ───────────
res_rev <- results(dds_paired, contrast = c("dex", "untrt", "trt"),
                   independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)

na_lfc_same <- identical(is.na(res_paired$log2FoldChange), is.na(res_rev$log2FoldChange))
na_p_same <- identical(is.na(res_paired$pvalue), is.na(res_rev$pvalue))
na_padj_same <- identical(is.na(res_paired$padj), is.na(res_rev$padj))

ok_lfc <- !is.na(res_paired$log2FoldChange) & !is.na(res_rev$log2FoldChange)
ok_p <- !is.na(res_paired$pvalue) & !is.na(res_rev$pvalue)
ok_padj <- !is.na(res_paired$padj) & !is.na(res_rev$padj)

max_lfc_sum_err <- max(abs(res_paired$log2FoldChange[ok_lfc] + res_rev$log2FoldChange[ok_lfc]))
max_se_diff <- max(abs(res_paired$lfcSE[ok_lfc] - res_rev$lfcSE[ok_lfc]))
max_stat_sum_err <- max(abs(res_paired$stat[ok_p] + res_rev$stat[ok_p]))
max_p_diff <- max(abs(res_paired$pvalue[ok_p] - res_rev$pvalue[ok_p]))
max_padj_diff <- max(abs(res_paired$padj[ok_padj] - res_rev$padj[ok_padj]))

# Also check normal shrinkage contrast reversal behavior if available
shrink_note <- list(tested = FALSE)
tryCatch({
  sh_fwd <- lfcShrink(dds_paired, contrast = c("dex", "trt", "untrt"), type = "normal", quiet = TRUE)
  sh_rev <- lfcShrink(dds_paired, contrast = c("dex", "untrt", "trt"), type = "normal", quiet = TRUE)
  ok_sh <- !is.na(sh_fwd$log2FoldChange) & !is.na(sh_rev$log2FoldChange)
  shrink_note <- list(
    tested = TRUE,
    type = "normal",
    max_abs_lfc_sum_err = max(abs(sh_fwd$log2FoldChange[ok_sh] + sh_rev$log2FoldChange[ok_sh])),
    max_abs_se_diff = max(abs(sh_fwd$lfcSE[ok_sh] - sh_rev$lfcSE[ok_sh]))
  )
}, error = function(e) {
  shrink_note <<- list(tested = FALSE, error = conditionMessage(e))
})

# ── 3. Metamorphic Test B: Independent Column & Row Permutation Invariance ──────
set.seed(20261209)
col_perm <- sample(colnames(counts_f))
row_perm <- sample(rownames(coldata_orig))
# Ensure permutations are non-identical to each other and to original
while (identical(col_perm, row_perm) || identical(col_perm, colnames(counts_f))) {
  col_perm <- sample(colnames(counts_f))
  row_perm <- sample(rownames(coldata_orig))
}
counts_perm <- counts_f[, col_perm, drop = FALSE]
coldata_perm <- coldata_orig[row_perm, , drop = FALSE]

# Strict ID alignment inside tested runner (never silent intersection)
if (!setequal(colnames(counts_perm), rownames(coldata_perm)) ||
    length(colnames(counts_perm)) != nrow(coldata_perm)) {
  stop("Sample ID mismatch in permutation test")
}
coldata_aligned <- coldata_perm[colnames(counts_perm), , drop = FALSE]
dds_perm <- DESeqDataSetFromMatrix(countData = counts_perm, colData = coldata_aligned, design = ~ cell + dex)
dds_perm <- DESeq(dds_perm, quiet = TRUE)
res_perm <- results(dds_perm, contrast = c("dex", "trt", "untrt"),
                    independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)

ok_perm <- !is.na(res_paired$log2FoldChange) & !is.na(res_perm$log2FoldChange)
deg_perm <- rownames(res_perm)[!is.na(res_perm$padj) & res_perm$padj < 0.05]
perm_lfc_max_diff <- max(abs(res_paired$log2FoldChange[ok_perm] - res_perm$log2FoldChange[ok_perm]))
perm_padj_max_diff <- max(abs(res_paired$padj[!is.na(res_paired$padj)] - res_perm$padj[!is.na(res_perm$padj)]))
perm_deg_exact <- setequal(deg_p, deg_perm)

# ── 4. Metamorphic Test C: Element-wise Technical Run Collapse Recovery ─────────
set.seed(20261210)
n_genes <- nrow(counts_f)
n_samps <- ncol(counts_f)
run1 <- matrix(rbinom(n_genes * n_samps, size = as.vector(counts_f), prob = 0.43),
               nrow = n_genes, ncol = n_samps,
               dimnames = list(rownames(counts_f), paste0(colnames(counts_f), "_L001")))
run2 <- counts_f - run1
colnames(run2) <- paste0(colnames(counts_f), "_L002")

counts_runs <- cbind(run1, run2)
# Shuffle run columns to prevent positional assumptions
run_order <- sample(colnames(counts_runs))
counts_runs <- counts_runs[, run_order, drop = FALSE]

coldata_runs <- rbind(coldata_orig, coldata_orig)
coldata_runs$library_id <- c(rownames(coldata_orig), rownames(coldata_orig))
coldata_runs$run_id <- c(paste0(rownames(coldata_orig), "_L001"), paste0(rownames(coldata_orig), "_L002"))
rownames(coldata_runs) <- coldata_runs$run_id
coldata_runs <- coldata_runs[colnames(counts_runs), , drop = FALSE]

dds_runs <- DESeqDataSetFromMatrix(countData = counts_runs, colData = coldata_runs, design = ~ cell + dex)
dds_collapsed <- collapseReplicates(dds_runs, groupby = dds_runs$library_id, run = dds_runs$run_id)
collapsed_mat <- assay(dds_collapsed)[rownames(counts_f), colnames(counts_f), drop = FALSE]
max_elementwise_err <- max(abs(collapsed_mat - counts_f))

dds_collapsed <- DESeq(dds_collapsed, quiet = TRUE)
res_collapsed <- results(dds_collapsed, contrast = c("dex", "trt", "untrt"),
                         independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
ok_col <- !is.na(res_paired$log2FoldChange) & !is.na(res_collapsed$log2FoldChange)
collapse_lfc_max_diff <- max(abs(res_paired$log2FoldChange[ok_col] - res_collapsed$log2FoldChange[ok_col]))

# ── Save empirical verification report ──────────────────────────────────────────
report <- list(
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  dataset = "airway (GSE52778)",
  filtered_genes = nrow(counts_f),
  samples = ncol(counts_f),
  design_comparison = list(
    paired_formula = "~ cell + dex",
    paired_rank = qr(mm_p)$rank,
    paired_residual_df = nrow(mm_p) - qr(mm_p)$rank,
    paired_deg_padj_005 = length(deg_p),
    unpaired_formula = "~ dex",
    unpaired_rank = qr(mm_u)$rank,
    unpaired_residual_df = nrow(mm_u) - qr(mm_u)$rank,
    unpaired_deg_padj_005 = length(deg_u),
    only_in_paired = length(setdiff(deg_p, deg_u)),
    only_in_unpaired = length(setdiff(deg_u, deg_p)),
    deg_jaccard = jaccard_pu
  ),
  contrast_reversal_unshrunk_wald = list(
    na_lfc_identical = na_lfc_same,
    na_pvalue_identical = na_p_same,
    na_padj_identical = na_padj_same,
    max_abs_lfc_sum_err = max_lfc_sum_err,
    max_abs_se_diff = max_se_diff,
    max_abs_stat_sum_err = max_stat_sum_err,
    max_abs_pvalue_diff = max_p_diff,
    max_abs_padj_diff = max_padj_diff,
    pass_tol_1e10 = (na_lfc_same && na_p_same && na_padj_same && max_lfc_sum_err < 1e-10 && max_p_diff < 1e-10)
  ),
  contrast_reversal_shrink_normal = shrink_note,
  independent_permutation_invariance = list(
    max_abs_lfc_diff = perm_lfc_max_diff,
    max_abs_padj_diff = perm_padj_max_diff,
    deg_set_exact_match = perm_deg_exact,
    pass_tol_1e10 = (perm_deg_exact && perm_lfc_max_diff < 1e-10)
  ),
  elementwise_run_collapse_recovery = list(
    max_elementwise_count_err = max_elementwise_err,
    max_abs_lfc_diff = collapse_lfc_max_diff,
    pass_exact = (max_elementwise_err == 0 && collapse_lfc_max_diff < 1e-10)
  )
)

out_path <- file.path(root_dir, "audit_reports", "01_deseq2_metamorphic_verification.json")
write_json(report, out_path, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("\n=== Phase 0 Metamorphic Verification Summary ===\n")
cat(toJSON(report, auto_unbox = TRUE, pretty = TRUE, digits = 12), "\n")
cat("Saved to:", out_path, "\n")
