#!/usr/bin/env Rscript
# Locked R DESeq2 1.50.2 Parameterized Capsule Executor
# Strict rules:
#   - NEVER silently drops or intersects mismatched sample IDs
#   - Supports explicit library-level technical run collapse via DESeq2::collapseReplicates
#   - Supports optional recoverable Ensembl version stripping ONLY when explicitly enabled
#   - Reads actual fitted model metadata (design, contrast, reference level, included samples,
#     DESeq2 settings, and read-only diagnostics) directly from the fitted `dds` object so
#     downstream direction anchoring & metamorphic verifiers do NOT rely on self-reported LLM JSON.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript run_deseq2_capsule.R <config.json> <output_dir>")
}
config_path <- normalizePath(args[1], mustWork = TRUE)
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Locate project-local locked R library relative to this script
script_args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", script_args[grep("--file=", script_args)][1])
root_dir <- normalizePath(file.path(dirname(script_path), "..", "..", ".."), mustWork = TRUE)
r_lib <- file.path(root_dir, "r_lib")
if (dir.exists(r_lib)) .libPaths(c(r_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
  library(digest)
})

cfg <- fromJSON(config_path, simplifyVector = TRUE)

# 1. Load counts & sample metadata strictly by ID (never positional, never silent intersection)
counts_df <- read.csv(cfg$counts_csv, check.names = FALSE, stringsAsFactors = FALSE)
gene_col <- colnames(counts_df)[1]
gene_ids <- as.character(counts_df[[gene_col]])
htseq_meta <- c("no_feature", "ambiguous", "too_low_aQual", "not_aligned", "alignment_not_unique",
                "__no_feature", "__ambiguous", "__too_low_aQual", "__not_aligned", "__alignment_not_unique")
if (isTRUE(cfg$drop_htseq_summary_rows)) {
  keep_non_htseq <- !(gene_ids %in% htseq_meta)
  counts_df <- counts_df[keep_non_htseq, , drop = FALSE]
  gene_ids <- gene_ids[keep_non_htseq]
}
if (any(duplicated(gene_ids))) stop("Duplicate gene IDs in count matrix")
if (isTRUE(cfg$strip_ensembl_version)) {
  gene_ids <- sub("\\.[0-9]+$", "", gene_ids)
  if (any(duplicated(gene_ids))) stop("Stripping Ensembl version suffixes created duplicate gene IDs")
}
counts_mat <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts_mat) <- gene_ids
storage.mode(counts_mat) <- "integer"
if (any(is.na(counts_mat)) || any(counts_mat < 0)) stop("Non-integer, NA, or negative counts detected")

samples_df <- read.csv(cfg$samples_csv, check.names = FALSE, stringsAsFactors = FALSE)
sample_id_col <- if (!is.null(cfg$sample_id_col) && nzchar(cfg$sample_id_col)) cfg$sample_id_col else colnames(samples_df)[1]
sample_ids <- as.character(samples_df[[sample_id_col]])
if (any(duplicated(sample_ids))) stop("Duplicate sample IDs in sample sheet")
rownames(samples_df) <- sample_ids

count_cols <- colnames(counts_mat)
if (any(duplicated(count_cols))) stop("Duplicate sample columns in count matrix")
missing_in_meta <- setdiff(count_cols, sample_ids)
missing_in_counts <- setdiff(sample_ids, count_cols)
if (length(missing_in_meta) > 0 || length(missing_in_counts) > 0) {
  stop(sprintf("Sample ID mismatch (no silent intersection): counts_only=[%s] meta_only=[%s]",
               paste(missing_in_meta, collapse = ","), paste(missing_in_counts, collapse = ",")))
}
# Align colData explicitly to counts column order by ID
samples_df <- samples_df[count_cols, , drop = FALSE]

# 2. Optional validated technical sequencing run collapse (same library only!)
collapsed_flag <- FALSE
collapse_col <- cfg$collapse_group_col
run_col <- cfg$run_id_col
if (!is.null(collapse_col) && nzchar(collapse_col)) {
  if (!(collapse_col %in% colnames(samples_df))) stop(sprintf("collapse_group_col '%s' not in sample sheet", collapse_col))
  if (is.null(run_col) || !nzchar(run_col) || !(run_col %in% colnames(samples_df))) run_col <- sample_id_col
  # Verify every variable used in design is invariant within each collapsed library
  formula_vars <- all.vars(as.formula(cfg$design_formula))
  for (v in formula_vars) {
    if (!(v %in% colnames(samples_df))) stop(sprintf("Design variable '%s' missing from sample sheet", v))
    per_grp <- tapply(as.character(samples_df[[v]]), as.character(samples_df[[collapse_col]]), function(x) length(unique(x)))
    if (any(per_grp > 1)) stop(sprintf("Variable '%s' varies within collapsed library '%s' (refusing invalid collapse)", v, collapse_col))
  }
  dds_pre <- DESeqDataSetFromMatrix(countData = counts_mat, colData = samples_df, design = ~ 1)
  dds_col <- collapseReplicates(dds_pre, groupby = samples_df[[collapse_col]], run = samples_df[[run_col]])
  counts_mat <- assay(dds_col)
  samples_df <- as.data.frame(colData(dds_col), stringsAsFactors = FALSE)
  rownames(samples_df) <- colnames(counts_mat)
  collapsed_flag <- TRUE
}

# 3. Prepare factors, anchor reference level explicitly, verify full rank & residual df
design_formula <- as.formula(cfg$design_formula)
contrast_vec <- as.character(cfg$contrast)
if (length(contrast_vec) != 3) stop("contrast must be length-3 vector [variable, numerator, denominator]")
target_var <- contrast_vec[1]
num_lvl <- contrast_vec[2]
den_lvl <- contrast_vec[3]

design_vars <- all.vars(design_formula)
for (v in unique(c(design_vars, target_var))) {
  if (!(v %in% colnames(samples_df))) stop(sprintf("Required variable '%s' missing from sample sheet", v))
  if (any(is.na(samples_df[[v]]) | trimws(as.character(samples_df[[v]])) == "")) {
    stop(sprintf("Missing/empty values in design column '%s' (no silent sample dropping)", v))
  }
  samples_df[[v]] <- factor(as.character(samples_df[[v]]))
}
if (!(num_lvl %in% levels(samples_df[[target_var]])) || !(den_lvl %in% levels(samples_df[[target_var]]))) {
  stop(sprintf("Contrast levels (%s, %s) not found in '%s'", num_lvl, den_lvl, target_var))
}
samples_df[[target_var]] <- relevel(samples_df[[target_var]], ref = den_lvl)

# Hard biological replicate floor check (unless explicitly flagged technical_reference_calibration)
if (!isTRUE(cfg$allow_technical_calibration)) {
  lvl_counts <- table(samples_df[[target_var]])
  if (lvl_counts[[num_lvl]] < 2 || lvl_counts[[den_lvl]] < 2) {
    stop(sprintf("Insufficient biological replicates for contrast (%s=%d, %s=%d)",
                 num_lvl, lvl_counts[[num_lvl]], den_lvl, lvl_counts[[den_lvl]]))
  }
}

mm <- model.matrix(design_formula, data = samples_df)
mm_rank <- qr(mm)$rank
if (mm_rank != ncol(mm)) {
  stop(sprintf("Design matrix is not full rank (%d/%d): target effect is not identifiable", mm_rank, ncol(mm)))
}
resid_df <- nrow(mm) - mm_rank
if (resid_df < 1) {
  stop("Design matrix has 0 residual degrees of freedom")
}

# 4. Pre-filtering & locked DESeq2 Wald execution (unshrunk LFC for exact contrast anchoring)
min_count <- if (!is.null(cfg$min_count)) as.integer(cfg$min_count) else 10L
min_samples <- if (!is.null(cfg$min_samples)) as.integer(cfg$min_samples) else max(2L, floor(ncol(counts_mat) / 2))
keep <- rowSums(counts_mat >= min_count) >= min_samples
counts_f <- counts_mat[keep, , drop = FALSE]
if (nrow(counts_f) < 10) stop(sprintf("Too few genes (%d) passed pre-filter", nrow(counts_f)))

dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = samples_df, design = design_formula)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = contrast_vec, independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)

# Optional reverse contrast on SAME fitted dds for oracle-free metamorphic self-check
rev_meta <- NULL
if (isTRUE(cfg$emit_reverse_contrast)) {
  rev_vec <- c(target_var, den_lvl, num_lvl)
  res_rev <- results(dds, contrast = rev_vec, independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
  rev_csv <- file.path(out_dir, "deseq2_results_reversed.csv")
  write.csv(cbind(gene_id = rownames(res_rev), as.data.frame(res_rev)), rev_csv, row.names = FALSE)
  rev_meta <- list(contrast = rev_vec, csv_path = rev_csv)
}

# 5. Save results CSV + read-only diagnostics + fitted-object ground-truth audit JSON
res_csv <- file.path(out_dir, "deseq2_results.csv")
res_df <- cbind(gene_id = rownames(res), as.data.frame(res))
write.csv(res_df, res_csv, row.names = FALSE)

# Read-only statistical diagnostics (NEVER triggers sample dropping or threshold mutation)
lib_sizes <- colSums(counts_mat)
pvals <- res_df$pvalue[!is.na(res_df$pvalue)]
pval_low_frac <- if (length(pvals) > 0) mean(pvals < 0.05) else NA_real_
deg_n <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)

# Extract actual fitted metadata directly from `dds` and `res` (tamper-evident direction anchor!)
fitted_audit <- list(
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  fitted_design_formula = paste(deparse(design(dds)), collapse = ""),
  fitted_design_columns = colnames(model.matrix(design(dds), data = as.data.frame(colData(dds)))),
  fitted_rank = mm_rank,
  fitted_residual_df = resid_df,
  actual_contrast = contrast_vec,
  actual_contrast_description = mcols(res)$description[colnames(res) == "log2FoldChange"],
  actual_reference_level = levels(colData(dds)[[target_var]])[1],
  actual_samples_included = colnames(dds),
  actual_samples_count = ncol(dds),
  collapsed_technical_runs = collapsed_flag,
  raw_genes = nrow(counts_mat),
  filtered_genes = nrow(counts_f),
  filter_rule = sprintf("rowSums(counts >= %d) >= %d", min_count, min_samples),
  deseq2_settings = list(
    test = "Wald",
    lfc_shrinkage = "none",
    independentFiltering = TRUE,
    cooksCutoff = TRUE,
    alpha = 0.05
  ),
  diagnostics_readonly = list(
    min_library_size = min(lib_sizes),
    max_library_size = max(lib_sizes),
    library_size_ratio = round(max(lib_sizes) / max(1, min(lib_sizes)), 3),
    deg_padj_005 = deg_n,
    deg_up = sum(!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange > 0),
    deg_down = sum(!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange < 0),
    na_padj_count = sum(is.na(res_df$padj)),
    raw_pvalue_lt_005_frac = round(pval_low_frac, 4)
  ),
  reverse_contrast = rev_meta,
  result_csv_path = res_csv,
  result_csv_sha256 = digest::digest(file = res_csv, algo = "sha256")
)

write_json(fitted_audit, file.path(out_dir, "fitted_audit.json"), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("DESeq2 capsule completed: %d genes, %d samples, formula=%s, DEGs=%d\n",
            nrow(counts_f), ncol(dds), fitted_audit$fitted_design_formula, deg_n))
