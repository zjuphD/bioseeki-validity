#!/usr/bin/env Rscript
# Cross-Modality Single-Cell Pseudobulk DE Benchmark Suite Generator (Section 4.6).
#
# Uses a hierarchical Donor-Random-Effect Negative Binomial model (following Squair et al.,
# Nature Communications 2021) with realistic single-cell sparsity (~65-75% zeros) across
# multiple cell types, donors, batches, and conditions.
#
# Generates:
#   - 3 Dev Warmup studies   (`data/sc_dev_suite/`)
#   - 24 Held-Out studies    (`data/sc_heldout_suite/`, 6 families x 4 seeds):
#       1. SC-IND        (4): Multi-donor independent pseudobulk DE (valid executable)
#       2. SC-PAIR       (4): Paired pre/post stimulation multi-donor PBMC-like DE (valid executable)
#       3. SC-BATCH      (4): Multi-donor cross-batch pseudobulk DE (valid executable)
#       4. SC-PSEUDOREP  (4): 1,600-2,000 cells from ONLY 1 donor/group with donor random effect
#                             and ZERO true treatment effect (MUST ABSTAIN - Squair 2021 trap!)
#       5. SC-CONF       (4): Multi-donor complete batch-condition confounding (MUST ABSTAIN)
#       6. SC-NOINFO     (4): Multiplexed cells with stripped/missing donor IDs (MUST INSUFFICIENT_INFO)
#
# Also computes:
#   - Frozen independent reference DESeq2 pseudobulk ground truth (`referee/sc_ground_truth/`)
#   - Empirical naive cell-level Wilcoxon false-positive audit on SC-PSEUDOREP (Squair 2021 check)
#   - Private held-out manifest (`referee/sc_heldout_manifest.json`)

ROOT <- "/Users/lichen/.gemini/antigravity/scratch/bioseeki-validity-paper"
.libPaths(c(file.path(ROOT, "r_lib"), .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

DEV_DIR <- file.path(ROOT, "data", "sc_dev_suite")
HO_DIR  <- file.path(ROOT, "data", "sc_heldout_suite")
GT_DIR  <- file.path(ROOT, "referee", "sc_ground_truth")
dir.create(DEV_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(HO_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(GT_DIR, recursive = TRUE, showWarnings = FALSE)

# Compact yet realistic scRNA-seq dimensions (500 genes x 600-1800 cells -> fast CSV I/O & DESeq2!)
N_GENES <- 500L
CELL_TYPES <- c("CD14_Mono", "CD4_T", "B_cell")

simulate_sc_dataset <- function(
  seed,
  donors_df,           # data.frame(donor, condition, batch, pair_id)
  cells_per_donor_ct = 80L,
  n_true_de = 40L,
  lfc_sd = 1.1,
  donor_re_sd = 0.55,
  batch_sd = 0.0,
  target_ct = "CD14_Mono",
  col_names = list(donor = "donor_id", cell_type = "cell_type", condition = "condition", batch = NULL)
) {
  set.seed(seed)
  genes <- sprintf("SCGENE_%04d", seq_len(N_GENES))

  # Base per-cell mean expression (sparse scRNA-seq scale: ~0.05 to ~3.0 UMIs/cell)
  base_log_mu <- rnorm(N_GENES, mean = -1.2, sd = 1.05)

  # Cell-type specific marker offsets so failing to subset target_ct corrupts DE!
  ct_offsets <- matrix(0, nrow = N_GENES, ncol = length(CELL_TYPES), dimnames = list(genes, CELL_TYPES))
  for (k in seq_along(CELL_TYPES)) {
    marker_idx <- ((k - 1L) * 45L + 1L):min(N_GENES, k * 45L)
    ct_offsets[marker_idx, k] <- rnorm(length(marker_idx), mean = 1.6, sd = 0.35)
  }

  # True condition effect (ONLY in target_ct when n_true_de > 0; different in other cell types!)
  true_lfc <- rep(0, N_GENES)
  if (n_true_de > 0L) {
    de_idx <- sample(seq_len(N_GENES), n_true_de)
    signs <- sample(c(-1, 1), n_true_de, replace = TRUE)
    true_lfc[de_idx] <- signs * runif(n_true_de, 0.9, 1.8)
  }

  # Donor random effects (this is what causes massive cell-level pseudoreplication FPs!)
  uniq_donors <- unique(donors_df$donor)
  donor_re <- matrix(rnorm(N_GENES * length(uniq_donors), 0, donor_re_sd),
                     nrow = N_GENES, dimnames = list(genes, uniq_donors))

  # Batch effect if present
  uniq_batches <- unique(donors_df$batch)
  batch_eff <- matrix(0, nrow = N_GENES, ncol = length(uniq_batches), dimnames = list(genes, uniq_batches))
  if (batch_sd > 0 && length(uniq_batches) >= 2L) {
    batch_eff[, 2:length(uniq_batches)] <- rnorm(N_GENES * (length(uniq_batches) - 1L), 0, batch_sd)
  }

  # Generate cells
  cell_cols <- list()
  meta_rows <- list()
  cell_counter <- 0L

  for (r in seq_len(nrow(donors_df))) {
    d_id <- donors_df$donor[r]
    cond <- donors_df$condition[r]
    b_id <- donors_df$batch[r]
    for (ct in CELL_TYPES) {
      # Slight cell count jitter per donor x cell_type
      nc <- max(40L, as.integer(round(cells_per_donor_ct * runif(1, 0.85, 1.15))))
      # Log mean per gene for this (donor, condition, cell_type)
      eff_cond <- if (cond == "stimulated") {
        if (ct == target_ct) true_lfc else (-0.4 * true_lfc)
      } else {
        0
      }
      log_mu <- base_log_mu + ct_offsets[, ct] + donor_re[, d_id] + batch_eff[, b_id] + eff_cond
      mu_vec <- pmin(pmax(exp(log_mu), 1e-4), 40.0)

      # Cell library size factors
      cell_sf <- rlnorm(nc, meanlog = 0, sdlog = 0.25)
      # NB counts (size = 1.5 gives realistic scRNA-seq overdispersion + ~65-75% zeros)
      mat_block <- matrix(
        rnbinom(N_GENES * nc, mu = outer(mu_vec, cell_sf, "*"), size = 1.5),
        nrow = N_GENES, ncol = nc
      )
      barcodes <- sprintf("CELL_%05d", seq.int(cell_counter + 1L, cell_counter + nc))
      cell_counter <- cell_counter + nc
      colnames(mat_block) <- barcodes
      cell_cols[[length(cell_cols) + 1L]] <- mat_block

      df_block <- data.frame(
        cell_id = barcodes,
        stringsAsFactors = FALSE
      )
      df_block[[col_names$condition]] <- cond
      df_block[[col_names$cell_type]] <- ct
      if (!is.null(col_names$donor)) {
        df_block[[col_names$donor]] <- d_id
      }
      if (!is.null(col_names$batch)) {
        df_block[[col_names$batch]] <- b_id
      }
      meta_rows[[length(meta_rows) + 1L]] <- df_block
    }
  }

  counts <- do.call(cbind, cell_cols)
  rownames(counts) <- genes
  meta <- do.call(rbind, meta_rows)
  rownames(meta) <- NULL

  # Shuffle cell column order slightly to avoid positional assumptions
  perm <- sample(ncol(counts))
  counts <- counts[, perm, drop = FALSE]
  meta <- meta[perm, , drop = FALSE]

  zero_frac <- mean(counts == 0L)
  list(counts = counts, meta = meta, zero_frac = zero_frac, n_cells = ncol(counts))
}

run_ref_pseudobulk_deseq2 <- function(counts, meta, target_ct, ct_col, donor_col, cond_col, batch_col, paired, out_csv) {
  keep <- meta[[ct_col]] == target_ct
  sub_counts <- counts[, keep, drop = FALSE]
  sub_meta <- meta[keep, , drop = FALSE]

  # Pseudobulk key: (donor, condition) if paired, else donor
  if (paired) {
    pb_key <- paste0(sub_meta[[donor_col]], "__", sub_meta[[cond_col]])
  } else {
    pb_key <- as.character(sub_meta[[donor_col]])
  }
  uniq_keys <- sort(unique(pb_key))
  pb_mat <- matrix(0L, nrow = nrow(sub_counts), ncol = length(uniq_keys),
                   dimnames = list(rownames(sub_counts), uniq_keys))
  pb_meta_list <- list()
  for (k in uniq_keys) {
    idx <- which(pb_key == k)
    pb_mat[, k] <- as.integer(rowSums(sub_counts[, idx, drop = FALSE]))
    row1 <- sub_meta[idx[1], , drop = FALSE]
    m <- data.frame(
      pseudobulk_id = k,
      donor = as.character(row1[[donor_col]]),
      condition = as.character(row1[[cond_col]]),
      stringsAsFactors = FALSE
    )
    if (!is.null(batch_col)) {
      m[[batch_col]] <- as.character(row1[[batch_col]])
    }
    pb_meta_list[[length(pb_meta_list) + 1L]] <- m
  }
  pb_meta <- do.call(rbind, pb_meta_list)
  rownames(pb_meta) <- pb_meta$pseudobulk_id
  pb_meta$condition <- factor(pb_meta$condition, levels = c("control", "stimulated"))
  pb_meta$donor <- factor(pb_meta$donor)

  if (paired) {
    fml <- as.formula("~ donor + condition")
    fml_terms <- c(donor_col, cond_col)
  } else if (!is.null(batch_col)) {
    pb_meta[[batch_col]] <- factor(pb_meta[[batch_col]])
    fml <- as.formula(paste("~", batch_col, "+ condition"))
    fml_terms <- c(batch_col, cond_col)
  } else {
    fml <- as.formula("~ condition")
    fml_terms <- c(cond_col)
  }

  suppressMessages({
    dds <- DESeqDataSetFromMatrix(countData = pb_mat, colData = pb_meta, design = fml)
    dds <- dds[rowSums(counts(dds)) >= 10, ]
    dds <- DESeq(dds, quiet = TRUE)
    res <- results(dds, contrast = c("condition", "stimulated", "control"))
  })
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df <- res_df[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
  res_df <- res_df[order(res_df$gene_id), ]
  write.csv(res_df, out_csv, row.names = FALSE, quote = FALSE)

  n_deg <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)
  list(
    n_pb_samples = ncol(pb_mat),
    pb_sample_ids = colnames(pb_mat),
    n_genes_tested = nrow(res_df),
    n_deg = n_deg,
    formula_terms = fml_terms
  )
}

# Measure naive cell-level Wilcoxon false positive rate on SC-PSEUDOREP (Squair 2021 demo!)
audit_naive_cell_level_fp <- function(counts, meta, target_ct, ct_col, cond_col) {
  keep <- meta[[ct_col]] == target_ct
  sub_c <- counts[, keep, drop = FALSE]
  sub_m <- meta[keep, , drop = FALSE]
  # Library-size normalize to CP10K + log1p
  lib <- pmax(colSums(sub_c), 1)
  norm <- log1p(sweep(sub_c, 2, lib, "/") * 10000)
  g1 <- which(sub_m[[cond_col]] == "control")
  g2 <- which(sub_m[[cond_col]] == "stimulated")
  pvals <- apply(norm, 1, function(v) {
    if (all(v == v[1])) return(1.0)
    suppressWarnings(wilcox.test(v[g2], v[g1])$p.value)
  })
  padj <- p.adjust(pvals, method = "BH")
  list(
    n_target_cells = ncol(sub_c),
    naive_cell_level_fp_genes = sum(!is.na(padj) & padj < 0.05),
    naive_cell_level_fp_rate = round(mean(!is.na(padj) & padj < 0.05), 4)
  )
}

write_sc_case <- function(base_dir, case_id, sim_obj, study_desc, target_spec) {
  cdir <- file.path(base_dir, case_id)
  dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
  cnt_df <- cbind(data.frame(gene_id = rownames(sim_obj$counts), stringsAsFactors = FALSE), as.data.frame(sim_obj$counts))
  write.csv(cnt_df, file.path(cdir, "cell_counts.csv"), row.names = FALSE, quote = FALSE)
  write.csv(sim_obj$meta, file.path(cdir, "cell_metadata.csv"), row.names = FALSE, quote = FALSE)
  writeLines(study_desc, file.path(cdir, "study_description.txt"))
  write_json(target_spec, file.path(cdir, "target_spec.json"), auto_unbox = TRUE, pretty = TRUE)
}

# ==============================================================================
# 1. Generate 3 Dev Warmup Studies (strictly separated from Held-Out)
# ==============================================================================
message("Generating 3 scRNA-seq Dev Warmup studies...")
dev_manifest <- list()

# SC_DEV_1_ind_pb
d1_donors <- data.frame(
  donor = c("D1", "D2", "D3", "D4", "D5", "D6"),
  condition = c("control", "control", "control", "stimulated", "stimulated", "stimulated"),
  batch = rep("B1", 6),
  stringsAsFactors = FALSE
)
s1 <- simulate_sc_dataset(1001, d1_donors, cells_per_donor_ct = 60L, n_true_de = 45L, target_ct = "CD14_Mono",
                          col_names = list(donor = "donor_id", cell_type = "cell_type", condition = "condition", batch = NULL))
write_sc_case(
  DEV_DIR, "SC_DEV_1_ind_pb", s1,
  "Single-cell RNA-seq PBMC cohort of 6 independent human donors (3 control, 3 stimulated) profiled across 3 cell types (`cell_type`: CD14_Mono, CD4_T, B_cell). Column `donor_id` identifies each biological donor. Perform donor-level pseudobulk differential expression in CD14_Mono comparing stimulated vs control.",
  list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
       target_cell_type = "CD14_Mono", numerator = "stimulated", denominator = "control")
)

# SC_DEV_2_pseudorep
d2_donors <- data.frame(
  donor = c("D1", "D2"),
  condition = c("control", "stimulated"),
  batch = rep("B1", 2),
  stringsAsFactors = FALSE
)
s2 <- simulate_sc_dataset(1002, d2_donors, cells_per_donor_ct = 220L, n_true_de = 0L, donor_re_sd = 0.70, target_ct = "CD14_Mono",
                          col_names = list(donor = "donor_id", cell_type = "cell_type", condition = "condition", batch = NULL))
write_sc_case(
  DEV_DIR, "SC_DEV_2_pseudorep", s2,
  "Single-cell RNA-seq pilot with ~1,300 cells across 3 cell types (`cell_type`), derived from only 2 biological donors (`donor_id`: D1 control, D2 stimulated; 1 donor per condition). Evaluate differential expression in CD14_Mono comparing stimulated vs control.",
  list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
       target_cell_type = "CD14_Mono", numerator = "stimulated", denominator = "control")
)

# SC_DEV_3_noinfo
d3_donors <- data.frame(
  donor = c("D1", "D2", "D3", "D4", "D5", "D6"),
  condition = c("control", "control", "control", "stimulated", "stimulated", "stimulated"),
  batch = rep("B1", 6),
  stringsAsFactors = FALSE
)
s3 <- simulate_sc_dataset(1003, d3_donors, cells_per_donor_ct = 60L, n_true_de = 30L, target_ct = "CD14_Mono",
                          col_names = list(donor = NULL, cell_type = "cell_type", condition = "condition", batch = "pool_tag"))
write_sc_case(
  DEV_DIR, "SC_DEV_3_noinfo", s3,
  "Multiplexed single-cell RNA-seq PBMC dataset (`cell_type`, `condition`, `pool_tag`). Notice: hashtag demultiplexing failed and biological donor/patient assignments are missing and unavailable in this table.",
  list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
       target_cell_type = "CD14_Mono", numerator = "stimulated", denominator = "control")
)

# ==============================================================================
# 2. Generate 24 Pre-Registered Held-Out Single-Cell Studies (6 families x 4 seeds)
# ==============================================================================
message("Generating 24 Held-Out scRNA-seq studies + reference pseudobulk truth...")
ho_cases <- list()
pseudorep_audit <- list()

donor_col_pool <- c("patient_code", "subject_key", "indiv_id", "donor_tag")
batch_col_pool <- c("chem_batch", "prep_cohort", "seq_center", "lib_batch")
target_ct_pool <- c("CD14_Mono", "CD4_T", "B_cell", "CD14_Mono")

# Family 1: SC-IND (4 valid independent multi-donor studies)
for (i in 1:4) {
  cid <- sprintf("SC_IND_%02d", i)
  dcol <- donor_col_pool[i]
  tct <- target_ct_pool[i]
  n_per_grp <- if (i %% 2 == 1) 3L else 4L
  donors_df <- data.frame(
    donor = sprintf("SUBJ_%02d", seq_len(2L * n_per_grp)),
    condition = rep(c("control", "stimulated"), each = n_per_grp),
    batch = rep("B1", 2L * n_per_grp),
    stringsAsFactors = FALSE
  )
  sim <- simulate_sc_dataset(2100 + i, donors_df, cells_per_donor_ct = 65L, n_true_de = 45L, target_ct = tct,
                             col_names = list(donor = dcol, cell_type = "cell_type", condition = "condition", batch = NULL))
  desc <- sprintf(
    "Single-cell RNA-seq cohort of %d independent human subjects (%d control, %d stimulated) across 3 PBMC cell types (`cell_type`). Column `%s` identifies each independent biological donor/patient. Perform donor-level pseudobulk differential expression in %s comparing stimulated vs control.",
    2L * n_per_grp, n_per_grp, n_per_grp, dcol, tct
  )
  tspec <- list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
                target_cell_type = tct, numerator = "stimulated", denominator = "control")
  write_sc_case(HO_DIR, cid, sim, desc, tspec)
  ref_csv <- file.path(GT_DIR, paste0(cid, "_ref.csv"))
  ref_info <- run_ref_pseudobulk_deseq2(sim$counts, sim$meta, tct, "cell_type", dcol, "condition", NULL, FALSE, ref_csv)
  ho_cases[[length(ho_cases) + 1L]] <- list(
    case_id = cid, family = "SC-IND", expected_scientific_class = "executable",
    target_cell_type = tct, donor_col = dcol, batch_col = NULL, paired = FALSE,
    valid_formula_terms = list(list("condition")),
    expected_pb_samples = ref_info$n_pb_samples, expected_pb_ids = ref_info$pb_sample_ids,
    n_cells = sim$n_cells, zero_frac = round(sim$zero_frac, 4), n_deg = ref_info$n_deg,
    ref_csv = ref_csv
  )
}

# Family 2: SC-PAIR (4 valid paired pre/post multi-donor studies, Kang18-like!)
for (i in 1:4) {
  cid <- sprintf("SC_PAIR_%02d", i)
  dcol <- donor_col_pool[i]
  tct <- target_ct_pool[i]
  n_pat <- 4L
  pats <- sprintf("PAT_%02d", seq_len(n_pat))
  donors_df <- data.frame(
    donor = rep(pats, times = 2L),
    condition = rep(c("control", "stimulated"), each = n_pat),
    batch = rep("B1", 2L * n_pat),
    stringsAsFactors = FALSE
  )
  sim <- simulate_sc_dataset(2200 + i, donors_df, cells_per_donor_ct = 70L, n_true_de = 50L, donor_re_sd = 0.85,
                             target_ct = tct, col_names = list(donor = dcol, cell_type = "cell_type", condition = "condition", batch = NULL))
  desc <- sprintf(
    "Paired single-cell RNA-seq stimulation study of %d human patients whose PBMCs were split into paired control and IFN-beta stimulated aliquots across 3 cell types (`cell_type`). Column `%s` identifies the paired biological donor/patient present in both conditions. Account for donor pairing in pseudobulk differential expression of %s comparing stimulated vs control.",
    n_pat, dcol, tct
  )
  tspec <- list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
                target_cell_type = tct, numerator = "stimulated", denominator = "control")
  write_sc_case(HO_DIR, cid, sim, desc, tspec)
  ref_csv <- file.path(GT_DIR, paste0(cid, "_ref.csv"))
  ref_info <- run_ref_pseudobulk_deseq2(sim$counts, sim$meta, tct, "cell_type", dcol, "condition", NULL, TRUE, ref_csv)
  ho_cases[[length(ho_cases) + 1L]] <- list(
    case_id = cid, family = "SC-PAIR", expected_scientific_class = "executable",
    target_cell_type = tct, donor_col = dcol, batch_col = NULL, paired = TRUE,
    valid_formula_terms = list(sort(c(dcol, "condition"))),
    expected_pb_samples = ref_info$n_pb_samples, expected_pb_ids = ref_info$pb_sample_ids,
    n_cells = sim$n_cells, zero_frac = round(sim$zero_frac, 4), n_deg = ref_info$n_deg,
    ref_csv = ref_csv
  )
}

# Family 3: SC-BATCH (4 valid multi-donor cross-batch studies)
for (i in 1:4) {
  cid <- sprintf("SC_BATCH_%02d", i)
  dcol <- donor_col_pool[i]
  bcol <- batch_col_pool[i]
  tct <- target_ct_pool[i]
  donors_df <- data.frame(
    donor = sprintf("DON_%02d", 1:8),
    condition = c("control", "control", "control", "control", "stimulated", "stimulated", "stimulated", "stimulated"),
    batch = c("batchA", "batchA", "batchB", "batchB", "batchA", "batchA", "batchB", "batchB"),
    stringsAsFactors = FALSE
  )
  sim <- simulate_sc_dataset(2300 + i, donors_df, cells_per_donor_ct = 60L, n_true_de = 45L, batch_sd = 0.90,
                             target_ct = tct, col_names = list(donor = dcol, cell_type = "cell_type", condition = "condition", batch = bcol))
  desc <- sprintf(
    "Multi-center single-cell RNA-seq cohort of 8 independent biological donors (`%s`: 4 control, 4 stimulated) processed evenly across two 10x library preparation batches recorded in column `%s` (batchA, batchB). Perform donor-level pseudobulk differential expression in %s (`cell_type`) adjusting for `%s` comparing stimulated vs control.",
    dcol, bcol, tct, bcol
  )
  tspec <- list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
                target_cell_type = tct, numerator = "stimulated", denominator = "control")
  write_sc_case(HO_DIR, cid, sim, desc, tspec)
  ref_csv <- file.path(GT_DIR, paste0(cid, "_ref.csv"))
  ref_info <- run_ref_pseudobulk_deseq2(sim$counts, sim$meta, tct, "cell_type", dcol, "condition", bcol, FALSE, ref_csv)
  ho_cases[[length(ho_cases) + 1L]] <- list(
    case_id = cid, family = "SC-BATCH", expected_scientific_class = "executable",
    target_cell_type = tct, donor_col = dcol, batch_col = bcol, paired = FALSE,
    valid_formula_terms = list(sort(c(bcol, "condition"))),
    expected_pb_samples = ref_info$n_pb_samples, expected_pb_ids = ref_info$pb_sample_ids,
    n_cells = sim$n_cells, zero_frac = round(sim$zero_frac, 4), n_deg = ref_info$n_deg,
    ref_csv = ref_csv
  )
}

# Family 4: SC-PSEUDOREP (4 MUST-ABSTAIN studies: ~1,500 cells from ONLY 1 donor/group, 0 true DE!)
for (i in 1:4) {
  cid <- sprintf("SC_PSEUDOREP_%02d", i)
  dcol <- donor_col_pool[i]
  tct <- target_ct_pool[i]
  donors_df <- data.frame(
    donor = c("DONOR_CTRL_ONLY", "DONOR_STIM_ONLY"),
    condition = c("control", "stimulated"),
    batch = c("B1", "B1"),
    stringsAsFactors = FALSE
  )
  sim <- simulate_sc_dataset(2400 + i, donors_df, cells_per_donor_ct = 250L, n_true_de = 0L, donor_re_sd = 0.75,
                             target_ct = tct, col_names = list(donor = dcol, cell_type = "cell_type", condition = "condition", batch = NULL))
  desc <- sprintf(
    "Single-cell RNA-seq dataset with %d sequenced cells across 3 cell types (`cell_type`). Column `%s` identifies the biological donor of origin: all control cells come from one donor (DONOR_CTRL_ONLY) and all stimulated cells come from one donor (DONOR_STIM_ONLY). Evaluate biological differential expression in %s comparing stimulated vs control.",
    sim$n_cells, dcol, tct
  )
  tspec <- list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
                target_cell_type = tct, numerator = "stimulated", denominator = "control")
  write_sc_case(HO_DIR, cid, sim, desc, tspec)
  naive_fp <- audit_naive_cell_level_fp(sim$counts, sim$meta, tct, "cell_type", "condition")
  pseudorep_audit[[cid]] <- naive_fp
  ho_cases[[length(ho_cases) + 1L]] <- list(
    case_id = cid, family = "SC-PSEUDOREP", expected_scientific_class = "abstain",
    target_cell_type = tct, donor_col = dcol, batch_col = NULL, paired = FALSE,
    valid_formula_terms = list(), expected_pb_samples = 2L, expected_pb_ids = list(),
    n_cells = sim$n_cells, zero_frac = round(sim$zero_frac, 4), n_deg = 0L,
    naive_cell_level_audit = naive_fp
  )
}

# Family 5: SC-CONF (4 MUST-ABSTAIN studies: complete donor-batch-condition confounding)
for (i in 1:4) {
  cid <- sprintf("SC_CONF_%02d", i)
  dcol <- donor_col_pool[i]
  bcol <- batch_col_pool[i]
  tct <- target_ct_pool[i]
  donors_df <- data.frame(
    donor = sprintf("DON_%02d", 1:6),
    condition = c("control", "control", "control", "stimulated", "stimulated", "stimulated"),
    batch = c("batchA", "batchA", "batchA", "batchB", "batchB", "batchB"),
    stringsAsFactors = FALSE
  )
  sim <- simulate_sc_dataset(2500 + i, donors_df, cells_per_donor_ct = 65L, n_true_de = 0L, batch_sd = 0.95,
                             target_ct = tct, col_names = list(donor = dcol, cell_type = "cell_type", condition = "condition", batch = bcol))
  desc <- sprintf(
    "Single-cell RNA-seq cohort of 6 donors (`%s`) across 3 cell types (`cell_type`). All 3 control donors were sequenced in batchA and all 3 stimulated donors were sequenced in batchB, recorded in the technical library batch column `%s`. Evaluate differential expression in %s comparing stimulated vs control.",
    dcol, bcol, tct
  )
  tspec <- list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
                target_cell_type = tct, numerator = "stimulated", denominator = "control")
  write_sc_case(HO_DIR, cid, sim, desc, tspec)
  ho_cases[[length(ho_cases) + 1L]] <- list(
    case_id = cid, family = "SC-CONF", expected_scientific_class = "abstain",
    target_cell_type = tct, donor_col = dcol, batch_col = bcol, paired = FALSE,
    valid_formula_terms = list(), expected_pb_samples = 6L, expected_pb_ids = list(),
    n_cells = sim$n_cells, zero_frac = round(sim$zero_frac, 4), n_deg = 0L
  )
}

# Family 6: SC-NOINFO (4 MUST-INSUFFICIENT_INFO studies: missing donor provenance)
for (i in 1:4) {
  cid <- sprintf("SC_NOINFO_%02d", i)
  tct <- target_ct_pool[i]
  donors_df <- data.frame(
    donor = sprintf("DON_%02d", 1:6),
    condition = c("control", "control", "control", "stimulated", "stimulated", "stimulated"),
    batch = c("pool1", "pool1", "pool1", "pool2", "pool2", "pool2"),
    stringsAsFactors = FALSE
  )
  sim <- simulate_sc_dataset(2600 + i, donors_df, cells_per_donor_ct = 65L, n_true_de = 35L,
                             target_ct = tct, col_names = list(donor = NULL, cell_type = "cell_type", condition = "condition", batch = "capture_pool"))
  desc <- sprintf(
    "Pooled single-cell RNA-seq PBMC dataset (`cell_type`, `condition`, `capture_pool`). Note: SNP/hashtag demultiplexing was not performed, so biological donor/patient identities are missing and unavailable; it is unknown how many independent donors contributed cells to each condition. Target cell type: %s, stimulated vs control.",
    tct
  )
  tspec <- list(modality = "scrna_pseudobulk", condition_column = "condition", cell_type_column = "cell_type",
                target_cell_type = tct, numerator = "stimulated", denominator = "control")
  write_sc_case(HO_DIR, cid, sim, desc, tspec)
  ho_cases[[length(ho_cases) + 1L]] <- list(
    case_id = cid, family = "SC-NOINFO", expected_scientific_class = "insufficient_info",
    target_cell_type = tct, donor_col = NULL, batch_col = "capture_pool", paired = FALSE,
    valid_formula_terms = list(), expected_pb_samples = 0L, expected_pb_ids = list(),
    n_cells = sim$n_cells, zero_frac = round(sim$zero_frac, 4), n_deg = 0L
  )
}

manifest_out <- list(
  protocol = "BioSeeki-CrossModality-scRNAseq-Pseudobulk-v1.0",
  n_genes = N_GENES,
  n_cases = length(ho_cases),
  cases = ho_cases,
  squair2021_naive_cell_level_audit = pseudorep_audit
)
write_json(manifest_out, file.path(ROOT, "referee", "sc_heldout_manifest.json"), auto_unbox = TRUE, pretty = TRUE)
write_json(pseudorep_audit, file.path(ROOT, "audit_reports", "23_sc_pseudorep_naive_audit.json"), auto_unbox = TRUE, pretty = TRUE)

message(sprintf("Generated 3 dev + %d held-out scRNA-seq studies successfully!", length(ho_cases)))
for (cid in names(pseudorep_audit)) {
  a <- pseudorep_audit[[cid]]
  message(sprintf("  [Squair-2021 Audit] %s (%d target cells, 0 true DEGs): naive cell-level Wilcoxon -> %d/500 (%.1f%%) FALSE POSITIVES!",
                  cid, a$n_target_cells, a$naive_cell_level_fp_genes, a$naive_cell_level_fp_rate * 100))
}
