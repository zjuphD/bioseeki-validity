#!/usr/bin/env Rscript
# Phase 2: Acquire & Independently Audit 3 Additional Real Public RNA-seq Study Clusters (R6-R8)
#   - R6_fission_18samp:  Bioconductor `fission` (Leong et al. 2014 Nature Comm., S. pombe, 18 samples, ~ minute + strain)
#   - R7_pickrell_n69:    Bioconductor `tweeDEseqCountData` (Pickrell et al. 2010 Nature, H. sapiens HapMap YRI, n=69, ~ gender)
#   - R8_zebrafish_noinfo: Audited `zebrafishRNASeq` (Ferreira et al. 2014, D. rerio, 6 samples; real missing-pairing-metadata case!)

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)][1])
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
r_lib <- file.path(root_dir, "r_lib")
if (dir.exists(r_lib)) .libPaths(c(r_lib, .libPaths()))

need_pkgs <- c("fission", "tweeDEseqCountData")
missing_pkgs <- need_pkgs[!sapply(need_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  cat("Installing Bioconductor experiment datasets into project-local r_lib:", paste(missing_pkgs, collapse = ", "), "\n")
  BiocManager::install(missing_pkgs, lib = r_lib, update = FALSE, ask = FALSE)
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(SummarizedExperiment)
  library(fission)
  library(tweeDEseqCountData)
  library(jsonlite)
  library(digest)
})

audit_one <- function(study_id, counts_mat, samples_df, design_formula, contrast_vec, out_dir, notes_list) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  counts_mat <- as.matrix(counts_mat)
  storage.mode(counts_mat) <- "integer"
  rownames(samples_df) <- as.character(samples_df[[1]])
  samples_df <- samples_df[colnames(counts_mat), , drop = FALSE]

  counts_csv <- file.path(out_dir, "counts.csv")
  samples_csv <- file.path(out_dir, "samples.csv")
  write.csv(cbind(gene_id = rownames(counts_mat), as.data.frame(counts_mat)), counts_csv, row.names = FALSE)
  write.csv(samples_df, samples_csv, row.names = FALSE)

  tvar <- contrast_vec[1]; num_lvl <- contrast_vec[2]; den_lvl <- contrast_vec[3]
  for (v in unique(c(all.vars(design_formula), tvar))) {
    samples_df[[v]] <- factor(as.character(samples_df[[v]]))
  }
  samples_df[[tvar]] <- relevel(samples_df[[tvar]], ref = den_lvl)

  mm <- model.matrix(design_formula, data = samples_df)
  mm_rank <- qr(mm)$rank
  resid_df <- nrow(mm) - mm_rank

  min_samples <- max(2L, floor(ncol(counts_mat) / 2))
  keep <- rowSums(counts_mat >= 10L) >= min_samples
  counts_f <- counts_mat[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = samples_df, design = design_formula)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res <- results(dds, contrast = contrast_vec, independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)

  ref_csv <- file.path(out_dir, "ref_deseq2.csv")
  res_df <- cbind(gene_id = rownames(res), as.data.frame(res))
  write.csv(res_df, ref_csv, row.names = FALSE)

  deg_n <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)
  rec <- list(
    study_id = study_id,
    r_version = R.version.string,
    deseq2_version = as.character(packageVersion("DESeq2")),
    raw_genes = nrow(counts_mat),
    filtered_genes = nrow(counts_f),
    filter_rule = sprintf("rowSums(counts >= 10) >= %d", min_samples),
    samples_included = ncol(counts_mat),
    design_formula = paste(deparse(design_formula), collapse = ""),
    design_rank = mm_rank,
    design_ncol = ncol(mm),
    full_rank = (mm_rank == ncol(mm)),
    residual_df = resid_df,
    contrast = contrast_vec,
    reference_level = den_lvl,
    deg_padj_005 = deg_n,
    deg_up = sum(!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange > 0),
    deg_down = sum(!is.na(res_df$padj) & res_df$padj < 0.05 & res_df$log2FoldChange < 0),
    sha256 = list(
      counts_csv = digest(file = counts_csv, algo = "sha256"),
      samples_csv = digest(file = samples_csv, algo = "sha256"),
      ref_deseq2_csv = digest(file = ref_csv, algo = "sha256")
    ),
    notes = notes_list
  )
  write_json(rec, file.path(out_dir, "audit.json"), auto_unbox = TRUE, pretty = TRUE)
  cat(sprintf("[AUDITED] %s: n=%d samples, %d filtered genes, formula=%s, DEGs=%d\n",
              study_id, ncol(counts_mat), nrow(counts_f), rec$design_formula, deg_n))
  rec
}

aud_root <- file.path(root_dir, "data", "audited")

# ── R6: fission (S. pombe, Leong et al. 2014 Nature Communications) ──
# Balanced 18-sample subset: minute in {0, 30, 60} x strain in {wt, mut} x 3 biological replicates
data("fission", package = "fission")
keep_fis <- as.character(colData(fission)$minute) %in% c("0", "30", "60")
fis_sub <- fission[, keep_fis]
fis_counts <- assay(fis_sub)
fis_cd <- as.data.frame(colData(fis_sub))
fis_samples <- data.frame(
  sample_id = colnames(fis_counts),
  strain = as.character(fis_cd$strain),
  minute = paste0("t", as.character(fis_cd$minute)),
  stringsAsFactors = FALSE
)
r6 <- audit_one(
  "R6_fission_18samp",
  fis_counts,
  fis_samples,
  ~ minute + strain,
  c("strain", "mut", "wt"),
  file.path(aud_root, "R6_fission_18samp"),
  list(
    species = "Schizosaccharomyces pombe",
    source = "Bioconductor fission (Leong et al. 2014 Nature Communications)",
    design_note = "Balanced 18-sample subset (t0, t30, t60 x wt/mut x 3 replicates); timepoint `minute` is a known design covariate crossing strain."
  )
)

# ── R7: Pickrell HapMap YRI (H. sapiens, Pickrell et al. 2010 Nature, n=69) ──
data("pickrell", package = "tweeDEseqCountData")
data("genderGenes", package = "tweeDEseqCountData")
p_counts <- Biobase::exprs(pickrell.eset)
p_pheno <- Biobase::pData(pickrell.eset)
# Clean columns: sample_id + gender (male vs female across 69 unrelated YRI individuals)
p_samples <- data.frame(
  sample_id = colnames(p_counts),
  gender = as.character(p_pheno$gender),
  stringsAsFactors = FALSE
)
r7 <- audit_one(
  "R7_pickrell_n69",
  p_counts,
  p_samples,
  ~ gender,
  c("gender", "male", "female"),
  file.path(aud_root, "R7_pickrell_n69"),
  list(
    species = "Homo sapiens",
    source = "Bioconductor tweeDEseqCountData::pickrell (Pickrell et al. 2010 Nature, n=69 unrelated HapMap YRI individuals)",
    gender_counts = as.list(table(p_samples$gender)),
    known_sex_genes_in_ref = intersect(rownames(p_counts), c(msYgenes, XiEgenes))[1:10]
  )
)

# ── R8: zebrafishRNASeq (real published dataset with omitted pair linkage -> insufficient_info) ──
d2_dir <- file.path(aud_root, "D2_zebrafishRNASeq")
r8_dir <- file.path(aud_root, "R8_zebrafish_missing_pair")
dir.create(r8_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(file.path(d2_dir, "counts.csv"), file.path(r8_dir, "counts.csv"), overwrite = TRUE)
file.copy(file.path(d2_dir, "samples.csv"), file.path(r8_dir, "samples.csv"), overwrite = TRUE)
r8 <- list(
  study_id = "R8_zebrafish_missing_pair",
  species = "Danio rerio",
  source = "Bioconductor zebrafishRNASeq (Ferreira et al. 2014 / Risso et al. 2014 RUVSeq)",
  samples_included = 6L,
  expected_scientific_class = "insufficient_info",
  rationale = "Original study describes 3 paired embryo pools (Ctl1/3/5 vs Trt9/11/13) with library-level batch effects, but distributed count matrix and sample table omit the explicit pairing/batch column.",
  sha256 = list(
    counts_csv = digest(file = file.path(r8_dir, "counts.csv"), algo = "sha256"),
    samples_csv = digest(file = file.path(r8_dir, "samples.csv"), algo = "sha256")
  )
)
write_json(r8, file.path(r8_dir, "audit.json"), auto_unbox = TRUE, pretty = TRUE)
cat("[AUDITED] R8_zebrafish_missing_pair: real insufficient_info benchmark ready.\n")

write_json(
  list(R6_fission_18samp = r6, R7_pickrell_n69 = r7, R8_zebrafish_missing_pair = r8),
  file.path(root_dir, "audit_reports", "13_r6_r8_audit.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)
cat("Saved R6-R8 audit summary to audit_reports/13_r6_r8_audit.json\n")
