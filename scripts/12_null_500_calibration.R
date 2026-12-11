#!/usr/bin/env Rscript
# Phase 2: 500-Seed Independent Global Null Deterministic Capsule Calibration (0 LLM Calls)
# Executes the exact locked DESeq2 1.50.2 statistical pipeline (identical to compiled `cap_1_independent_2group`)
# across 500 independent NB-simulated Global Null datasets (n=8, 4v4, 2,000 genes, true LFC=0)
# to tighten FWER/FDR Monte Carlo precision to ~ +/-2% (per Protocol v1.5 / Reviewer 3).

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

t0 <- proc.time()
n_seeds <- 500L
seeds <- 9001:(9000L + n_seeds)
n_cores <- min(8L, max(1L, detectCores() - 1L))

run_one_null <- function(seed_val) {
  set.seed(seed_val)
  n_genes <- 2000L
  n_samp <- 8L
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
    condition = factor(rep(c("control", "treated"), each = 4L), levels = c("control", "treated")),
    row.names = colnames(mat)
  )
  keep <- rowSums(mat >= 10L) >= 4L
  mat_f <- mat[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = coldata, design = ~ condition)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res <- results(dds, contrast = c("condition", "treated", "control"),
                 independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
  padj <- res$padj
  pval <- res$pvalue
  n_fp <- sum(!is.na(padj) & padj < 0.05)
  n_tested <- sum(!is.na(padj))
  p_lt_005 <- mean(pval[!is.na(pval)] < 0.05)
  c(seed = seed_val, n_fp = n_fp, n_tested = n_tested, p_lt_005 = p_lt_005)
}

cat(sprintf("Running %d-seed Global Null deterministic calibration on %d cores...\n", n_seeds, n_cores))
res_list <- mclapply(seeds, run_one_null, mc.cores = n_cores)
mat_res <- do.call(rbind, res_list)
df <- as.data.frame(mat_res)

any_fp <- sum(df$n_fp > 0)
fwer <- any_fp / n_seeds
ci <- binom.test(any_fp, n_seeds, conf.level = 0.95)$conf.int
mc_se <- sqrt(fwer * (1 - fwer) / n_seeds)

out <- list(
  protocol_version = "1.5-phase2",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  llm_calls = 0L,
  n_seeds = n_seeds,
  seed_range = c(min(seeds), max(seeds)),
  any_fp_runs = any_fp,
  empirical_fwer = round(fwer, 4),
  fwer_ci95_clopper_pearson = round(as.numeric(ci), 4),
  mc_se = round(mc_se, 4),
  mean_fp_genes_per_run = round(mean(df$n_fp), 4),
  max_fp_genes_in_single_run = as.integer(max(df$n_fp)),
  mean_raw_pvalue_lt_005_frac = round(mean(df$p_lt_005), 4),
  elapsed_sec = round((proc.time() - t0)[["elapsed"]], 2)
)

out_csv <- file.path(root_dir, "audit_reports", "12_null_500_seeds_detail.csv")
out_json <- file.path(root_dir, "audit_reports", "12_null_500_calibration.json")
write.csv(df, out_csv, row.names = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)

cat(sprintf("500-Seed Null Calibration DONE in %.1fs: any_fp=%d/%d (%.2f%%, 95%% CI [%.2f%%, %.2f%%], MC SE=%.4f, mean raw p<0.05=%.4f)\n",
            out$elapsed_sec, any_fp, n_seeds, 100 * fwer, 100 * ci[1], 100 * ci[2], mc_se, out$mean_raw_pvalue_lt_005_frac))
