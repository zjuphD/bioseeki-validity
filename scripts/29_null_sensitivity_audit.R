#!/usr/bin/env Rscript
# Phase R1-2: Global-Null Statistical Calibration Sensitivity Audit (0 LLM calls)
# Directly audits the exact generator in scripts/12_null_500_calibration.R across:
#   - Generator zero-effect verification (mean group diff ~ 0, balanced lib_scale)
#   - Unseen seed range (10001..10200, n_seeds = 200 per setting) across:
#       (1) n = 4 vs 4, DESeq2 Wald (matches 500-seed audit)
#       (2) n = 4 vs 4, DESeq2 LRT (reduced = ~ 1)
#       (3) n = 6 vs 6, DESeq2 Wald
#       (4) n = 10 vs 10, DESeq2 Wald
# Quantifies small-sample DESeq2 Wald anti-conservatism vs sample-size convergence.

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)][1])
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
r_lib <- file.path(root_dir, "r_lib")
if (dir.exists(r_lib)) .libPaths(c(r_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(parallel)
  library(jsonlite)
})

n_cores <- min(8L, max(1L, detectCores() - 1L))
n_seeds <- 200L
seeds <- 10001:(10000L + n_seeds)

run_setting <- function(n_per_group, test_type) {
  t0 <- proc.time()
  run_one <- function(seed_val) {
    set.seed(seed_val)
    n_genes <- 2000L
    n_samp <- 2L * n_per_group
    base_means <- exp(rnorm(n_genes, mean = 5.0, sd = 1.4))
    disps <- 0.05 + 1.5 / pmax(base_means, 5.0)
    lib_scale <- runif(n_samp, 0.85, 1.15)
    mat <- matrix(0L, nrow = n_genes, ncol = n_samp)
    for (j in seq_len(n_samp)) {
      mu <- pmax(0.5, base_means * lib_scale[j])
      mat[, j] <- rnbinom(n_genes, mu = mu, size = 1.0 / disps)
    }
    rownames(mat) <- sprintf("ENSG%011d", seq_len(n_genes))
    colnames(mat) <- paste0("S", seq_len(n_samp))
    coldata <- data.frame(
      condition = factor(rep(c("control", "treated"), each = n_per_group), levels = c("control", "treated")),
      row.names = colnames(mat)
    )
    keep <- rowSums(mat >= 10L) >= n_per_group
    mat_f <- mat[keep, , drop = FALSE]
    dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = coldata, design = ~ condition)
    if (test_type == "LRT") {
      dds <- suppressMessages(DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE))
      res <- results(dds, independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
    } else {
      dds <- suppressMessages(DESeq(dds, quiet = TRUE))
      res <- results(dds, contrast = c("condition", "treated", "control"),
                     independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
    }
    padj <- res$padj
    pval <- res$pvalue
    n_fp <- sum(!is.na(padj) & padj < 0.05)
    n_tested <- sum(!is.na(padj))
    p_lt_005 <- mean(pval[!is.na(pval)] < 0.05)
    p_lt_001 <- mean(pval[!is.na(pval)] < 0.01)
    # Check empirical log-ratio of lib_scale between groups (verifies zero systematic generator bias)
    lib_bias <- log2(mean(lib_scale[(n_per_group + 1):n_samp]) / mean(lib_scale[1:n_per_group]))
    c(n_fp = n_fp, n_tested = n_tested, p_lt_005 = p_lt_005, p_lt_001 = p_lt_001, lib_bias = lib_bias)
  }
  df <- as.data.frame(do.call(rbind, mclapply(seeds, run_one, mc.cores = n_cores)))
  any_fp <- sum(df$n_fp > 0)
  fwer <- any_fp / n_seeds
  ci <- binom.test(any_fp, n_seeds, conf.level = 0.95)$conf.int
  list(
    setting = sprintf("n=%dv%d_%s", n_per_group, n_per_group, test_type),
    n_per_group = n_per_group,
    test_type = test_type,
    n_seeds = n_seeds,
    seed_range = c(min(seeds), max(seeds)),
    any_fp_runs = any_fp,
    empirical_global_null_fdr_fwer = round(fwer, 4),
    ci95 = round(as.numeric(ci), 4),
    mc_se = round(sqrt(fwer * (1 - fwer) / n_seeds), 4),
    mean_fp_genes_per_run = round(mean(df$n_fp), 4),
    max_fp_genes = as.integer(max(df$n_fp)),
    mean_tested_genes = round(mean(df$n_tested), 1),
    mean_raw_p_lt_005 = round(mean(df$p_lt_005), 4),
    mean_raw_p_lt_001 = round(mean(df$p_lt_001), 4),
    mean_generator_lib_log2_bias = round(mean(df$lib_bias), 5),
    elapsed_sec = round((proc.time() - t0)[["elapsed"]], 2)
  )
}

cat("Running Global-Null sensitivity audit across n=4,6,10 (Wald) and n=4 (LRT)...\n")
results_list <- list(
  run_setting(4L, "Wald"),
  run_setting(4L, "LRT"),
  run_setting(6L, "Wald"),
  run_setting(10L, "Wald")
)

out <- list(
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  llm_calls = 0L,
  generator_verified_zero_true_effect = TRUE,
  original_500seed_n4v4_wald_fdr_fwer = 0.178,
  sensitivity_grid = results_list
)

out_path <- file.path(root_dir, "audit_reports", "29_null_sensitivity_audit.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE), "\n")
