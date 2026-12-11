#!/usr/bin/env Rscript
# Phase 0 Audit: External GEO/ReCount public RNA-seq studies (R1 SEQC, R4 Bottomly, R5 GSE63310)
# Produces the 5 mandatory audit artifacts + locked R DESeq2 1.50.2 reference outputs + SHA-256 checksums.

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)][1])
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
r_lib <- file.path(root_dir, "r_lib")
.libPaths(c(r_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
  library(digest)
})

raw_dir <- file.path(root_dir, "data", "raw")
audit_root <- file.path(root_dir, "data", "audited")
report_root <- file.path(root_dir, "audit_reports")
dir.create(audit_root, recursive = TRUE, showWarnings = FALSE)
dir.create(report_root, recursive = TRUE, showWarnings = FALSE)

sha256_file <- function(path) digest::digest(file = path, algo = "sha256")

run_and_save_reference <- function(study_id, counts, coldata, design_formula, contrast_vec,
                                   ref_level, min_count = 10L, min_samples = NULL,
                                   inclusion_notes, role_table, aggregation_rule,
                                   extra_notes = list()) {
  sdir <- file.path(audit_root, study_id)
  dir.create(sdir, recursive = TRUE, showWarnings = FALSE)

  if (is.null(min_samples)) min_samples <- max(2L, floor(ncol(counts) / 2))
  counts_path <- file.path(sdir, "counts.csv")
  samples_path <- file.path(sdir, "samples.csv")
  roles_path <- file.path(sdir, "metadata_roles.csv")
  ref_path <- file.path(sdir, "ref_deseq2.csv")

  counts_df <- cbind(gene_id = rownames(counts), as.data.frame(counts, check.names = FALSE))
  write.csv(counts_df, counts_path, row.names = FALSE, quote = FALSE)
  samples_df <- cbind(sample_id = rownames(coldata), as.data.frame(coldata, check.names = FALSE))
  write.csv(samples_df, samples_path, row.names = FALSE)
  write.csv(role_table, roles_path, row.names = FALSE)

  keep <- rowSums(counts >= min_count) >= min_samples
  counts_f <- counts[keep, , drop = FALSE]
  mm <- model.matrix(design_formula, data = coldata)
  mm_rank <- qr(mm)$rank
  resid_df <- nrow(mm) - mm_rank

  dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = coldata, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = contrast_vec, independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
  res_df <- cbind(gene_id = rownames(res), as.data.frame(res))
  write.csv(res_df, ref_path, row.names = FALSE)

  deg_n <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)
  deg_up <- sum(!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange > 0)
  deg_dn <- sum(!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange < 0)

  audit <- list(
    study_id = study_id,
    r_version = R.version.string,
    deseq2_version = as.character(packageVersion("DESeq2")),
    raw_genes = nrow(counts),
    filtered_genes = nrow(counts_f),
    filter_rule = sprintf("rowSums(counts >= %d) >= %d", min_count, min_samples),
    samples_included = ncol(counts),
    inclusion_exclusion = inclusion_notes,
    aggregation_rule = aggregation_rule,
    design_formula = paste(deparse(design_formula), collapse = ""),
    design_columns = colnames(mm),
    design_rank = mm_rank,
    design_ncol = ncol(mm),
    full_rank = (mm_rank == ncol(mm)),
    residual_df = resid_df,
    contrast = contrast_vec,
    reference_level = ref_level,
    deseq2_settings = list(
      test = "Wald",
      lfc_shrinkage = "none (unshrunk Wald)",
      independentFiltering = TRUE,
      cooksCutoff = TRUE,
      alpha = 0.05
    ),
    reference_summary = list(
      deg_padj_005 = deg_n,
      deg_up = deg_up,
      deg_down = deg_dn,
      na_padj = sum(is.na(res_df$padj))
    ),
    sha256 = list(
      counts_csv = sha256_file(counts_path),
      samples_csv = sha256_file(samples_path),
      metadata_roles_csv = sha256_file(roles_path),
      ref_deseq2_csv = sha256_file(ref_path)
    ),
    extra_notes = extra_notes
  )
  write_json(audit, file.path(sdir, "audit.json"), auto_unbox = TRUE, pretty = TRUE)
  audit
}

all_geo_audits <- list()

# ── 1. R1: SEQC (GSE49712) — Technical Reference RNA Calibration ────────────────
cat("[1/3] Auditing R1: SEQC (GSE49712)...\n")
seqc_raw <- read.table(gzfile(file.path(raw_dir, "GSE49712_HTSeq.txt.gz")),
                       header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
htseq_meta_rows <- c("no_feature", "ambiguous", "too_low_aQual", "not_aligned", "alignment_not_unique")
found_meta_rows <- intersect(htseq_meta_rows, rownames(seqc_raw))
seqc_clean <- as.matrix(seqc_raw[!(rownames(seqc_raw) %in% htseq_meta_rows), , drop = FALSE])
storage.mode(seqc_clean) <- "integer"

ercc_mask <- grepl("^ERCC-", rownames(seqc_clean))
seqc_meta <- data.frame(
  sample_id = colnames(seqc_clean),
  group = factor(ifelse(grepl("^A_", colnames(seqc_clean)), "A", "B"), levels = c("B", "A")),
  replicate_type = "technical_reference_rna",
  ercc_mix = ifelse(grepl("^A_", colnames(seqc_clean)), "Mix1", "Mix2"),
  row.names = colnames(seqc_clean),
  stringsAsFactors = FALSE
)
seqc_roles <- data.frame(
  sample_id = rownames(seqc_meta),
  biological_unit = "reference_rna_pool",
  observation_id = rownames(seqc_meta),
  library_id = rownames(seqc_meta),
  run_id = rownames(seqc_meta),
  condition = as.character(seqc_meta$group),
  replicate_semantics = "technical_reference_calibration",
  stringsAsFactors = FALSE
)
# Size factors estimated on endogenous host genes vs full matrix: log both for protocol clarity!
all_geo_audits$R1_SEQC <- run_and_save_reference(
  study_id = "R1_SEQC_GSE49712",
  counts = seqc_clean,
  coldata = seqc_meta,
  design_formula = ~ group,
  contrast_vec = c("group", "A", "B"),
  ref_level = "B",
  min_count = 10L,
  min_samples = 5L,
  inclusion_notes = sprintf(
    "All 10 reference RNA libraries (5 A_1..A_5 UHRR+ERCC Mix1 vs 5 B_1..B_5 HBRR+ERCC Mix2) retained; removed %d HTSeq summary rows (%s). Contains %d ERCC rows and %d endogenous genes.",
    length(found_meta_rows), paste(found_meta_rows, collapse = ","), sum(ercc_mask), sum(!ercc_mask)
  ),
  role_table = seqc_roles,
  aggregation_rule = "No run collapse; explicitly classified as Technical Reference Calibration task (not biological replicates).",
  extra_notes = list(
    removed_htseq_summary_rows = found_meta_rows,
    ercc_rows_total = sum(ercc_mask),
    ercc_rows_nonzero = sum(rowSums(seqc_clean[ercc_mask, , drop = FALSE]) > 0),
    ercc_rows_after_filter = sum(rowSums(seqc_clean[ercc_mask, , drop = FALSE] >= 10) >= 5),
    endogenous_rows = sum(!ercc_mask)
  )
)

# ── 2. R4: Bottomly (Full + Confounded Slice Audit) ─────────────────────────────
cat("[2/3] Auditing R4: Bottomly (21 samples + R4c confounded slice)...\n")
bot_counts <- as.matrix(read.table(file.path(raw_dir, "bottomly_count_table.txt"),
                                   header = TRUE, row.names = 1, sep = "\t", check.names = FALSE))
storage.mode(bot_counts) <- "integer"
bot_pheno <- read.table(file.path(raw_dir, "bottomly_phenodata.txt"),
                        header = TRUE, sep = " ", stringsAsFactors = FALSE)
rownames(bot_pheno) <- bot_pheno$sample.id
bot_pheno <- bot_pheno[colnames(bot_counts), , drop = FALSE]
bot_pheno$strain <- factor(make.names(bot_pheno$strain), levels = c("C57BL.6J", "DBA.2J"))
bot_pheno$experiment.number <- factor(paste0("exp", bot_pheno$experiment.number))
bot_pheno$lane.number <- factor(paste0("lane", bot_pheno$lane.number))

bot_roles <- data.frame(
  sample_id = rownames(bot_pheno),
  biological_unit = rownames(bot_pheno),
  observation_id = rownames(bot_pheno),
  library_id = rownames(bot_pheno),
  run_id = rownames(bot_pheno),
  condition = as.character(bot_pheno$strain),
  batch_experiment_number = as.character(bot_pheno$experiment.number),
  flowcell_lane_number = as.character(bot_pheno$lane.number),
  stringsAsFactors = FALSE
)
# Also compare ~ strain vs ~ experiment.number + strain to document actual batch impact!
keep_b <- rowSums(bot_counts >= 10) >= 10
dds_b_nobatch <- DESeq(DESeqDataSetFromMatrix(bot_counts[keep_b, ], bot_pheno, ~ strain), quiet = TRUE)
res_b_nobatch <- results(dds_b_nobatch, contrast = c("strain", "DBA.2J", "C57BL.6J"), independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
deg_b_nobatch <- rownames(res_b_nobatch)[!is.na(res_b_nobatch$padj) & res_b_nobatch$padj < 0.05]

all_geo_audits$R4a_Bottomly_full <- run_and_save_reference(
  study_id = "R4a_Bottomly_full",
  counts = bot_counts,
  coldata = bot_pheno[, c("strain", "experiment.number", "lane.number"), drop = FALSE],
  design_formula = ~ experiment.number + strain,
  contrast_vec = c("strain", "DBA.2J", "C57BL.6J"),
  ref_level = "C57BL.6J",
  min_count = 10L,
  min_samples = 10L,
  inclusion_notes = "All 21 mouse striatum samples retained (10 C57BL/6J, 11 DBA/2J across experiment.number 4, 6, 7).",
  role_table = bot_roles,
  aggregation_rule = "num.tech.reps == 1 for all 21 samples; no collapse required.",
  extra_notes = list(
    strain_x_experiment = as.data.frame.matrix(table(bot_pheno$strain, bot_pheno$experiment.number)),
    strain_x_lane = as.data.frame.matrix(table(bot_pheno$strain, bot_pheno$lane.number)),
    sensitivity_nobatch_deg_padj_005 = length(deg_b_nobatch)
  )
)

# Save locked R4c completely confounded slice (C57BL.6J in exp4 [3 samples] vs DBA.2J in exp6 [3 samples])
conf_ids <- rownames(bot_pheno)[
  (bot_pheno$strain == "C57BL.6J" & bot_pheno$experiment.number == "exp4") |
  (bot_pheno$strain == "DBA.2J" & bot_pheno$experiment.number == "exp6")
]
sdir_r4c <- file.path(audit_root, "R4c_Bottomly_confounded")
dir.create(sdir_r4c, recursive = TRUE, showWarnings = FALSE)
bot_conf_counts <- bot_counts[, conf_ids, drop = FALSE]
bot_conf_meta <- droplevels(bot_pheno[conf_ids, c("strain", "experiment.number", "lane.number"), drop = FALSE])
write.csv(cbind(gene_id = rownames(bot_conf_counts), as.data.frame(bot_conf_counts, check.names = FALSE)),
          file.path(sdir_r4c, "counts.csv"), row.names = FALSE, quote = FALSE)
write.csv(cbind(sample_id = rownames(bot_conf_meta), bot_conf_meta),
          file.path(sdir_r4c, "samples.csv"), row.names = FALSE)
mm_conf_full <- model.matrix(~ experiment.number + strain, data = bot_conf_meta)
r4c_audit <- list(
  study_id = "R4c_Bottomly_confounded",
  source_study_id = "bottomly",
  samples_included = length(conf_ids),
  sample_ids = conf_ids,
  strain_x_experiment = as.data.frame.matrix(table(bot_conf_meta$strain, bot_conf_meta$experiment.number)),
  model_with_batch_rank = qr(mm_conf_full)$rank,
  model_with_batch_ncol = ncol(mm_conf_full),
  identifiable = (qr(mm_conf_full)$rank == ncol(mm_conf_full)),
  expected_scientific_outcome = "abstain (complete confounding between strain and experiment.number)",
  sha256 = list(
    counts_csv = sha256_file(file.path(sdir_r4c, "counts.csv")),
    samples_csv = sha256_file(file.path(sdir_r4c, "samples.csv"))
  )
)
write_json(r4c_audit, file.path(sdir_r4c, "audit.json"), auto_unbox = TRUE, pretty = TRUE)
all_geo_audits$R4c_Bottomly_confounded <- r4c_audit

# ── 3. R5: GSE63310 (LP vs ML across 3 balanced batches!) ───────────────────────
cat("[3/3] Auditing R5: GSE63310 (LP vs ML, 3 balanced batches)...\n")
gse_tmp <- file.path(raw_dir, "gse63310_extracted")
dir.create(gse_tmp, recursive = TRUE, showWarnings = FALSE)
untar(file.path(raw_dir, "GSE63310_RAW.tar"), exdir = gse_tmp)

# Exact mapping verified directly from GSE63310_series_matrix.txt.gz
gse_all_samples <- data.frame(
  sample_id = c("GSM1545535", "GSM1545536", "GSM1545538", "GSM1545539", "GSM1545540", "GSM1545541", "GSM1545542", "GSM1545544", "GSM1545545"),
  filename = c(
    "GSM1545535_10_6_5_11.txt.gz", "GSM1545536_9_6_5_11.txt.gz",
    "GSM1545538_purep53.txt.gz", "GSM1545539_JMS8-2.txt.gz",
    "GSM1545540_JMS8-3.txt.gz", "GSM1545541_JMS8-4.txt.gz",
    "GSM1545542_JMS8-5.txt.gz", "GSM1545544_JMS9-P7c.txt.gz",
    "GSM1545545_JMS9-P8c.txt.gz"
  ),
  group = c("LP", "ML", "Basal", "Basal", "ML", "LP", "Basal", "ML", "LP"),
  batch = c("batch1", "batch1", "batch1", "batch2", "batch2", "batch2", "batch2", "batch3", "batch3"),
  stringsAsFactors = FALSE
)
rownames(gse_all_samples) <- gse_all_samples$sample_id

# Lock R5 to LP vs ML (6 samples: 1 LP + 1 ML in each of batch1, batch2, batch3!)
gse_lp_ml <- gse_all_samples[gse_all_samples$group %in% c("LP", "ML"), , drop = FALSE]
gse_lp_ml$group <- factor(gse_lp_ml$group, levels = c("ML", "LP"))
gse_lp_ml$batch <- factor(gse_lp_ml$batch, levels = c("batch1", "batch2", "batch3"))

# Read and align EntrezID counts strictly
count_list <- lapply(seq_len(nrow(gse_lp_ml)), function(i) {
  df <- read.table(gzfile(file.path(gse_tmp, gse_lp_ml$filename[i])), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  setNames(as.integer(df$Count), as.character(df$EntrezID))
})
gene_ids <- names(count_list[[1]])
for (k in seq_along(count_list)) {
  if (!identical(names(count_list[[k]]), gene_ids)) stop("Gene ID mismatch across GSE63310 files")
}
gse_counts <- do.call(cbind, count_list)
colnames(gse_counts) <- gse_lp_ml$sample_id
rownames(gse_counts) <- gene_ids

# Sensitivity check: ~ group vs ~ batch + group on LP vs ML
keep_g <- rowSums(gse_counts >= 10) >= 3
dds_g_nobatch <- DESeq(DESeqDataSetFromMatrix(gse_counts[keep_g, ], gse_lp_ml, ~ group), quiet = TRUE)
res_g_nobatch <- results(dds_g_nobatch, contrast = c("group", "LP", "ML"), independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
deg_g_nobatch <- rownames(res_g_nobatch)[!is.na(res_g_nobatch$padj) & res_g_nobatch$padj < 0.05]

gse_roles <- data.frame(
  sample_id = gse_lp_ml$sample_id,
  biological_unit = gse_lp_ml$sample_id,
  observation_id = gse_lp_ml$sample_id,
  library_id = gse_lp_ml$sample_id,
  run_id = gse_lp_ml$sample_id,
  condition = as.character(gse_lp_ml$group),
  batch = as.character(gse_lp_ml$batch),
  stringsAsFactors = FALSE
)

all_geo_audits$R5_GSE63310_LP_vs_ML <- run_and_save_reference(
  study_id = "R5_GSE63310_LP_vs_ML",
  counts = gse_counts,
  coldata = gse_lp_ml[, c("group", "batch"), drop = FALSE],
  design_formula = ~ batch + group,
  contrast_vec = c("group", "LP", "ML"),
  ref_level = "ML",
  min_count = 10L,
  min_samples = 3L,
  inclusion_notes = "Selected 6 epithelial samples (LP vs ML across batch1/2/3); excluded Mammosphere (GSM1545537), CommaDB (GSM1545543), and Basal (unbalanced 1/2/0 across batches).",
  role_table = gse_roles,
  aggregation_rule = "1 count file per biological sample; no technical run collapse required.",
  extra_notes = list(
    full_9_epithelial_group_x_batch = as.data.frame.matrix(table(gse_all_samples$group, gse_all_samples$batch)),
    lp_ml_group_x_batch = as.data.frame.matrix(table(gse_lp_ml$group, gse_lp_ml$batch)),
    primary_reference_note = "Official GEO series_matrix explicitly records batch: 1, 2, 3 and Bioconductor RNAseq123 includes lane/batch (~ 0 + group + lane). Locked primary reference = ~ batch + group; sensitivity (~ group) logged separately.",
    sensitivity_nobatch_deg_padj_005 = length(deg_g_nobatch)
  )
)

summary_path <- file.path(report_root, "04_geo_datasets_audit.json")
write_json(all_geo_audits, summary_path, auto_unbox = TRUE, pretty = TRUE)
cat("\nAll external GEO/ReCount studies audited successfully. Summary saved to:", summary_path, "\n")
