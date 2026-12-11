#!/usr/bin/env Rscript
# BioSeeki Cross-Modality Single-Cell Pseudobulk DESeq2 Capsule Template
#
# Aggregates raw single-cell UMI counts to donor-level pseudobulk strictly within
# `target_cell_type`, verifies exact elementwise count conservation and design
# matrix full rank, and executes locked DESeq2 1.50.2.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: run_sc_pseudobulk_deseq2.R <config.json> <output_dir>")
}

ROOT <- "/Users/lichen/.gemini/antigravity/scratch/bioseeki-validity-paper"
.libPaths(c(file.path(ROOT, "r_lib"), .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

cfg <- fromJSON(args[1], simplifyVector = TRUE)
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Read cell count matrix and cell metadata
cnt_df <- read.csv(cfg$counts_csv, check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- as.character(cnt_df[[1]])
cnt_mat <- as.matrix(cnt_df[, -1, drop = FALSE])
rownames(cnt_mat) <- gene_ids
storage.mode(cnt_mat) <- "integer"

meta <- read.csv(cfg$meta_csv, check.names = FALSE, stringsAsFactors = FALSE)
cell_id_col <- colnames(meta)[1]
meta_ids <- as.character(meta[[cell_id_col]])
cnt_ids <- colnames(cnt_mat)

if (!setequal(cnt_ids, meta_ids) || length(cnt_ids) != length(meta_ids)) {
  stop(sprintf("Cell ID alignment failed: counts=%d, meta=%d", length(cnt_ids), length(meta_ids)))
}
# Align strictly by cell ID (never by positional order!)
meta <- meta[match(cnt_ids, meta_ids), , drop = FALSE]
rownames(meta) <- cnt_ids

ct_col <- cfg$cell_type_column
target_ct <- cfg$target_cell_type
cond_col <- cfg$condition_column
donor_col <- cfg$donor_column
batch_col <- if (!is.null(cfg$batch_column) && nzchar(cfg$batch_column)) cfg$batch_column else NULL
paired <- isTRUE(cfg$paired)
numerator <- cfg$numerator
denominator <- cfg$denominator

# 2. Subset strictly to target cell type
keep <- as.character(meta[[ct_col]]) == target_ct
if (sum(keep) < 2L) {
  stop(sprintf("Insufficient cells in target_cell_type=%s (n=%d)", target_ct, sum(keep)))
}
sub_cnt <- cnt_mat[, keep, drop = FALSE]
sub_meta <- meta[keep, , drop = FALSE]

# 3. Aggregate cells to donor-level pseudobulk
if (paired) {
  pb_key <- paste0(as.character(sub_meta[[donor_col]]), "__", as.character(sub_meta[[cond_col]]))
} else {
  pb_key <- as.character(sub_meta[[donor_col]])
}
uniq_keys <- sort(unique(pb_key))
pb_mat <- matrix(0L, nrow = nrow(sub_cnt), ncol = length(uniq_keys),
                 dimnames = list(rownames(sub_cnt), uniq_keys))
pb_meta_rows <- list()
for (k in uniq_keys) {
  idx <- which(pb_key == k)
  pb_mat[, k] <- as.integer(rowSums(sub_cnt[, idx, drop = FALSE]))
  row1 <- sub_meta[idx[1], , drop = FALSE]
  # Verify consistency within pseudobulk unit
  if (length(unique(as.character(sub_meta[[cond_col]][idx]))) != 1L) {
    stop(sprintf("Pseudobulk unit %s spans multiple conditions without pairing!", k))
  }
  m <- data.frame(
    pseudobulk_id = k,
    stringsAsFactors = FALSE
  )
  m[[donor_col]] <- as.character(row1[[donor_col]])
  m[[cond_col]] <- as.character(row1[[cond_col]])
  if (!is.null(batch_col)) {
    m[[batch_col]] <- as.character(row1[[batch_col]])
  }
  pb_meta_rows[[length(pb_meta_rows) + 1L]] <- m
}
pb_meta <- do.call(rbind, pb_meta_rows)
rownames(pb_meta) <- pb_meta$pseudobulk_id

# Verify exact elementwise count conservation sum(pb_mat) == sum(sub_cnt)
conservation_max_err <- max(abs(rowSums(pb_mat) - rowSums(sub_cnt)))
if (conservation_max_err != 0) {
  stop(sprintf("Pseudobulk conservation violated: max_err=%g", conservation_max_err))
}

# Verify donor-level replication per condition (>= 2 donors/group)
grp_tab <- table(pb_meta[[cond_col]])
if (!(numerator %in% names(grp_tab)) || !(denominator %in% names(grp_tab))) {
  stop("Target contrast levels missing after pseudobulk aggregation")
}
if (min(as.integer(grp_tab[c(numerator, denominator)])) < 2L) {
  stop(sprintf("Pseudoreplication detected: donor counts=%s", paste(names(grp_tab), grp_tab, sep="=", collapse=",")))
}

# 4. Build design formula & check full rank
pb_meta[[cond_col]] <- factor(pb_meta[[cond_col]], levels = c(denominator, numerator))
if (paired) {
  pb_meta[[donor_col]] <- factor(pb_meta[[donor_col]])
  fml_str <- sprintf("~ %s + %s", donor_col, cond_col)
} else if (!is.null(batch_col)) {
  pb_meta[[batch_col]] <- factor(pb_meta[[batch_col]])
  fml_str <- sprintf("~ %s + %s", batch_col, cond_col)
} else {
  fml_str <- sprintf("~ %s", cond_col)
}
fml <- as.formula(fml_str)
mm <- model.matrix(fml, data = pb_meta)
if (qr(mm)$rank < ncol(mm)) {
  stop(sprintf("Design matrix not full rank for formula %s (rank=%d < ncol=%d)", fml_str, qr(mm)$rank, ncol(mm)))
}

# 5. Run DESeq2
suppressMessages({
  dds <- DESeqDataSetFromMatrix(countData = pb_mat, colData = pb_meta, design = fml)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c(cond_col, numerator, denominator))
})
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
res_df <- res_df[order(res_df$gene_id), ]
out_csv <- file.path(out_dir, "deseq2_results.csv")
write.csv(res_df, out_csv, row.names = FALSE, quote = FALSE)

# Optional contrast inversion verification inside same fitted dds object
inv_pass <- NA
inv_max_err <- NA
if (isTRUE(cfg$run_inversion_check)) {
  res_inv <- results(dds, contrast = c(cond_col, denominator, numerator))
  ok_g <- !is.na(res$log2FoldChange) & !is.na(res_inv$log2FoldChange)
  inv_max_err <- max(abs(res$log2FoldChange[ok_g] + res_inv$log2FoldChange[ok_g]))
  inv_pass <- is.finite(inv_max_err) && (inv_max_err < 1e-6)
}

# Save pseudobulk matrix summary for L2 conservation check
pb_out <- cbind(data.frame(gene_id = rownames(pb_mat), stringsAsFactors = FALSE), as.data.frame(pb_mat))
write.csv(pb_out, file.path(out_dir, "pseudobulk_counts.csv"), row.names = FALSE, quote = FALSE)

meta_out <- list(
  engine_version = as.character(packageVersion("DESeq2")),
  target_cell_type = target_ct,
  n_target_cells = ncol(sub_cnt),
  n_pseudobulk_samples = ncol(pb_mat),
  pseudobulk_sample_ids = colnames(pb_mat),
  design_formula = fml_str,
  contrast_used = c(cond_col, numerator, denominator),
  reference_level = denominator,
  conservation_max_err = conservation_max_err,
  inversion_check_passed = inv_pass,
  inversion_max_err = inv_max_err,
  n_genes_tested = nrow(res_df),
  n_deg_padj05 = sum(!is.na(res_df$padj) & res_df$padj < 0.05)
)
write_json(meta_out, file.path(out_dir, "run_metadata.json"), auto_unbox = TRUE, pretty = TRUE)
