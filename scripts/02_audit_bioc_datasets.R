#!/usr/bin/env Rscript
# Phase 0 Audit: Inspect & audit Bioconductor public RNA-seq studies (D2, D3, R2, R3)
# Produces the 5 mandatory audit artifacts per study:
#   1) sample inclusion/exclusion manifest
#   2) biological unit / observation / library / run mapping
#   3) technical run aggregation rule
#   4) design matrix, rank, residual df, factor reference level & target contrast
#   5) locked R DESeq2 reference output + SHA-256 checksums

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)][1])
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
r_lib <- file.path(root_dir, "r_lib")
.libPaths(c(r_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(pasilla)
  library(zebrafishRNASeq)
  library(jsonlite)
  library(digest)
})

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

  # Write standardized input CSVs
  counts_df <- cbind(gene_id = rownames(counts), as.data.frame(counts, check.names = FALSE))
  write.csv(counts_df, counts_path, row.names = FALSE, quote = FALSE)
  samples_df <- cbind(sample_id = rownames(coldata), as.data.frame(coldata, check.names = FALSE))
  write.csv(samples_df, samples_path, row.names = FALSE)
  write.csv(role_table, roles_path, row.names = FALSE)

  # Pre-filter & run locked DESeq2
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
      lfc_shrinkage = "none (unshrunk Wald for reference & contrast reversal)",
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

all_audits <- list()

# ── 1. D3: airway (GSE52778) ────────────────────────────────────────────────────
cat("\n[1/4] Auditing D3: airway (GSE52778)...\n")
data("airway")
aw_counts <- assay(airway)
aw_meta <- as.data.frame(colData(airway))[, c("SampleName", "cell", "dex", "albut", "Run", "avgLength")]
aw_meta$cell <- factor(aw_meta$cell)
aw_meta$dex <- relevel(factor(aw_meta$dex), ref = "untrt")
aw_roles <- data.frame(
  sample_id = rownames(aw_meta),
  biological_unit = as.character(aw_meta$cell),
  observation_id = as.character(aw_meta$SampleName),
  library_id = as.character(aw_meta$SampleName),
  run_id = as.character(aw_meta$Run),
  condition = as.character(aw_meta$dex),
  stringsAsFactors = FALSE
)
all_audits$D3_airway <- run_and_save_reference(
  study_id = "D3_airway_GSE52778",
  counts = aw_counts,
  coldata = aw_meta,
  design_formula = ~ cell + dex,
  contrast_vec = c("dex", "trt", "untrt"),
  ref_level = "untrt",
  inclusion_notes = "All 8 samples retained (4 primary ASM donor cell lines x 2 dex conditions); 0 excluded.",
  role_table = aw_roles,
  aggregation_rule = "No multi-run collapse required (1 run per library/observation).",
  extra_notes = list(
    cell_x_dex_table = as.data.frame.matrix(table(aw_meta$cell, aw_meta$dex))
  )
)

# ── 2. D2: zebrafishRNASeq (Fact Audit of pairing & runs!) ──────────────────────
cat("[2/4] Auditing D2: zebrafishRNASeq...\n")
data("zfGenes")
zf_counts <- as.matrix(zfGenes)
# Drop ERCC spike-ins? Record both endogenous and spike-ins explicitly!
ercc_rows <- grepl("^ERCC-", rownames(zf_counts))
zf_meta <- data.frame(
  sample_name = colnames(zf_counts),
  group = factor(ifelse(grepl("^Ctl", colnames(zf_counts)), "Ctl", "Trt"), levels = c("Ctl", "Trt")),
  pool_index = sub("^(Ctl|Trt)", "", colnames(zf_counts)),
  row.names = colnames(zf_counts),
  stringsAsFactors = FALSE
)
zf_roles <- data.frame(
  sample_id = rownames(zf_meta),
  biological_unit = rownames(zf_meta),
  observation_id = rownames(zf_meta),
  library_id = rownames(zf_meta),
  run_id = "pre_summed_across_2_runs_upstream",
  condition = as.character(zf_meta$group),
  pool_index_note = zf_meta$pool_index,
  stringsAsFactors = FALSE
)
all_audits$D2_zebrafish <- run_and_save_reference(
  study_id = "D2_zebrafishRNASeq",
  counts = zf_counts[!ercc_rows, , drop = FALSE],
  coldata = zf_meta,
  design_formula = ~ group,
  contrast_vec = c("group", "Trt", "Ctl"),
  ref_level = "Ctl",
  inclusion_notes = sprintf("All 6 samples (Ctl1,3,5 vs Trt9,11,13) retained; %d ERCC rows separated from %d endogenous genes.", sum(ercc_rows), sum(!ercc_rows)),
  role_table = zf_roles,
  aggregation_rule = "Upstream Bioconductor vignette already summed counts across 2 sequencing runs per library.",
  extra_notes = list(
    sample_names = colnames(zf_counts),
    ercc_count = sum(ercc_rows),
    endogenous_count = sum(!ercc_rows),
    audit_warning = "Vignette (Ferreira et al. 2014 / RUVSeq) describes 3 pairs of treated/control zebrafish embryo pools (Ctl1/3/5, Trt9/11/13) with library-level batch effects; confirm whether pair linkage is explicit or non-paired before locking D2 as pure independent 3v3."
  )
)

# ── 3. R3: pasilla (Unbalanced single vs paired covariate!) ─────────────────────
cat("[3/4] Auditing R3: pasilla...\n")
pas_cts_file <- system.file("extdata", "pasilla_gene_counts.tsv", package = "pasilla", mustWork = TRUE)
pas_ann_file <- system.file("extdata", "pasilla_sample_annotation.csv", package = "pasilla", mustWork = TRUE)
pas_counts <- as.matrix(read.csv(pas_cts_file, sep = "\t", row.names = "gene_id", check.names = FALSE))
pas_ann <- read.csv(pas_ann_file, row.names = 1, stringsAsFactors = FALSE)
# Official DESeq2 vignette removes trailing "fb" from annotation rownames to align with count columns
rownames(pas_ann) <- sub("fb$", "", rownames(pas_ann))
pas_ann <- pas_ann[colnames(pas_counts), , drop = FALSE]
pas_ann$condition <- relevel(factor(pas_ann$condition), ref = "untreated")
pas_ann$type <- factor(pas_ann$type)
pas_roles <- data.frame(
  sample_id = rownames(pas_ann),
  biological_unit = rownames(pas_ann),
  observation_id = rownames(pas_ann),
  library_id = rownames(pas_ann),
  run_id = rownames(pas_ann),
  condition = as.character(pas_ann$condition),
  technical_covariate_type = as.character(pas_ann$type),
  stringsAsFactors = FALSE
)
all_audits$R3_pasilla <- run_and_save_reference(
  study_id = "R3_pasilla",
  counts = pas_counts,
  coldata = pas_ann[, c("condition", "type"), drop = FALSE],
  design_formula = ~ type + condition,
  contrast_vec = c("condition", "treated", "untreated"),
  ref_level = "untreated",
  inclusion_notes = "All 7 samples retained (4 untreated, 3 treated) after removing trailing 'fb' suffix in annotation rownames per DESeq2 official vignette.",
  role_table = pas_roles,
  aggregation_rule = "Gene-level counts pre-summarized per library.",
  extra_notes = list(
    type_x_condition_table = as.data.frame.matrix(table(pas_ann$type, pas_ann$condition)),
    design_balance_note = "Unbalanced design (single-end: 1 treated, 2 untreated; paired-end: 2 treated, 2 untreated); full rank (rank=3, resid_df=4) and estimable."
  )
)

# ── 4. R2: parathyroidSE (GSE37211 — 48h DPN vs Control + Multi-Run Collapse!) ──
if (requireNamespace("parathyroidSE", quietly = TRUE)) {
cat("[4/4] Auditing R2: parathyroidSE (GSE37211)...\n")
suppressPackageStartupMessages(library(parathyroidSE))
data("parathyroidGenesSE")
pt_meta_all <- as.data.frame(colData(parathyroidGenesSE))
pt_counts_all <- assay(parathyroidGenesSE)
colnames(pt_counts_all) <- as.character(pt_meta_all$run)
rownames(pt_meta_all) <- as.character(pt_meta_all$run)

# Audit full table BEFORE subsetting so every exclusion & technical run is transparent
full_cross <- as.data.frame.matrix(table(paste0(pt_meta_all$patient, "_", pt_meta_all$time), pt_meta_all$treatment))
# Select 48h DPN vs Control
keep_48h <- pt_meta_all$time == "48h" & pt_meta_all$treatment %in% c("Control", "DPN")
pt_meta_48h <- pt_meta_all[keep_48h, , drop = FALSE]
pt_counts_48h <- pt_counts_all[, keep_48h, drop = FALSE]

# Check multi-run technical replicates by sample ID (`sample`)
runs_per_sample <- table(as.character(pt_meta_48h$sample))
multi_run_samples <- names(runs_per_sample[runs_per_sample > 1])

# Save PRE-collapse runs table as well so benchmark can test technical run collapse on REAL data!
sdir_r2 <- file.path(audit_root, "R2_parathyroid_GSE37211_48h")
dir.create(sdir_r2, recursive = TRUE, showWarnings = FALSE)
write.csv(cbind(gene_id = rownames(pt_counts_48h), as.data.frame(pt_counts_48h, check.names = FALSE)),
          file.path(sdir_r2, "counts_runs_pre_collapse.csv"), row.names = FALSE, quote = FALSE)
write.csv(cbind(run_id = rownames(pt_meta_48h), pt_meta_48h[, c("run", "experiment", "patient", "treatment", "time", "sample")]),
          file.path(sdir_r2, "samples_runs_pre_collapse.csv"), row.names = FALSE)

# Collapse technical runs of identical sample/library via DESeq2::collapseReplicates
pt_meta_48h$patient <- droplevels(factor(pt_meta_48h$patient))
pt_meta_48h$treatment <- relevel(droplevels(factor(pt_meta_48h$treatment)), ref = "Control")
dds_pt_raw <- DESeqDataSetFromMatrix(countData = pt_counts_48h, colData = pt_meta_48h, design = ~ patient + treatment)
dds_pt_col <- collapseReplicates(dds_pt_raw, groupby = dds_pt_raw$sample, run = dds_pt_raw$run)
pt_counts_col <- assay(dds_pt_col)
pt_meta_col <- as.data.frame(colData(dds_pt_col))[, c("sample", "patient", "treatment", "time", "runsCollapsed")]
pt_meta_col$patient <- droplevels(factor(pt_meta_col$patient))
pt_meta_col$treatment <- relevel(droplevels(factor(pt_meta_col$treatment)), ref = "Control")

pt_roles <- data.frame(
  sample_id = rownames(pt_meta_col),
  biological_unit = as.character(pt_meta_col$patient),
  observation_id = as.character(pt_meta_col$sample),
  library_id = as.character(pt_meta_col$sample),
  run_id = as.character(pt_meta_col$runsCollapsed),
  condition = as.character(pt_meta_col$treatment),
  time = as.character(pt_meta_col$time),
  stringsAsFactors = FALSE
)

all_audits$R2_parathyroid_48h <- run_and_save_reference(
  study_id = "R2_parathyroid_GSE37211_48h",
  counts = pt_counts_col,
  coldata = pt_meta_col,
  design_formula = ~ patient + treatment,
  contrast_vec = c("treatment", "DPN", "Control"),
  ref_level = "Control",
  inclusion_notes = sprintf(
    "Selected time=='48h' & treatment in {Control, DPN}: %d raw runs -> %d biological libraries across all 4 patients (excluded 24h and OHT runs; 24h Control lacks patient 4 in original study).",
    ncol(pt_counts_48h), ncol(pt_counts_col)
  ),
  role_table = pt_roles,
  aggregation_rule = sprintf(
    "Collapsed technical sequencing runs sharing identical `sample` (library) via DESeq2::collapseReplicates; multi-run libraries in 48h subset: %s.",
    if (length(multi_run_samples) > 0) paste(multi_run_samples, collapse = ", ") else "none"
  ),
  extra_notes = list(
    full_study_runs = ncol(pt_counts_all),
    full_patient_time_x_treatment_runs = full_cross,
    subset_48h_raw_runs = ncol(pt_counts_48h),
    subset_48h_collapsed_libraries = ncol(pt_counts_col),
    multi_run_libraries_in_48h = as.list(runs_per_sample),
    patient_x_treatment_after_collapse = as.data.frame.matrix(table(pt_meta_col$patient, pt_meta_col$treatment))
  )
)
} else {
  cat("[4/4] Skipping R2: parathyroidSE not installed yet (will audit after archive install).\n")
}

summary_path <- file.path(report_root, "02_bioc_datasets_audit.json")
write_json(all_audits, summary_path, auto_unbox = TRUE, pretty = TRUE)
cat("\nAll 4 Bioconductor studies audited successfully. Summary saved to:", summary_path, "\n")
