#!/usr/bin/env Rscript
# Phase 0.5: Deterministic Multi-Seed Negative Binomial Simulation Generator
# Generates strictly separated:
#   - Dev simulated cases (data/sim_dev/ + referee/dev_refs/)
#   - Held-out multi-seed families (data/sim_heldout/ + referee/heldout_refs/ + referee/heldout_manifest.json)
# Uses locked R DESeq2 1.50.2 to precompute isolated offline reference truth tables in referee/.

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("--file=", args)][1])
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
r_lib <- file.path(root_dir, "r_lib")
.libPaths(c(r_lib, .libPaths()))

suppressPackageStartupMessages({
  library(DESeq2)
  library(parallel)
  library(jsonlite)
  library(digest)
})

dev_dir <- file.path(root_dir, "data", "sim_dev")
held_dir <- file.path(root_dir, "data", "sim_heldout")
ref_dev_dir <- file.path(root_dir, "referee", "dev_refs")
ref_held_dir <- file.path(root_dir, "referee", "heldout_refs")
for (d in c(dev_dir, held_dir, ref_dev_dir, ref_held_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

sha256_file <- function(path) digest::digest(file = path, algo = "sha256")

# Negative binomial count matrix generator with known ground-truth DE genes
simulate_nb_counts <- function(seed, n_genes = 1000L, sample_ids, cond_vec,
                               pair_vec = NULL, batch_vec = NULL,
                               de_frac = 0.10, lfc_sd = 1.2,
                               ensembl_versioned = FALSE, species_prefix = "ENSG") {
  set.seed(seed)
  n_samp <- length(sample_ids)
  base_mu <- exp(runif(n_genes, log(15), log(800)))
  disp <- 0.04 + 2.0 / base_mu

  n_de <- if (de_frac > 0) max(1L, round(n_genes * de_frac)) else 0L
  de_idx <- if (n_de > 0) sort(sample.int(n_genes, n_de)) else integer(0)
  true_lfc <- numeric(n_genes)
  if (n_de > 0) {
    signs <- sample(c(-1, 1), n_de, replace = TRUE)
    mags <- runif(n_de, 0.9, 2.2)
    true_lfc[de_idx] <- signs * mags
  }

  # Optional donor/pair random offsets
  pair_eff <- matrix(0, nrow = n_genes, ncol = n_samp)
  if (!is.null(pair_vec)) {
    lvls <- unique(pair_vec)
    for (lv in lvls) {
      eff <- rnorm(n_genes, 0, 0.75)
      pair_eff[, pair_vec == lv] <- eff
    }
  }

  # Optional batch effects (substantial shift so omitting batch degrades power/FPR)
  batch_eff <- matrix(0, nrow = n_genes, ncol = n_samp)
  if (!is.null(batch_vec)) {
    lvls <- unique(batch_vec)
    if (length(lvls) > 1) {
      for (lv in lvls[-1]) {
        eff <- rnorm(n_genes, 0, 0.85)
        batch_eff[, batch_vec == lv] <- eff
      }
    }
  }

  size_factors <- exp(rnorm(n_samp, 0, 0.15))
  cond_ind <- as.numeric(cond_vec == "treated")
  counts <- matrix(0L, nrow = n_genes, ncol = n_samp)

  for (j in seq_len(n_samp)) {
    log2_mu <- log2(base_mu * size_factors[j]) + cond_ind[j] * true_lfc + pair_eff[, j] + batch_eff[, j]
    mu_j <- pmax(0.5, 2 ^ log2_mu)
    counts[, j] <- rnbinom(n_genes, mu = mu_j, size = 1 / disp)
  }

  gids <- sprintf("%s%011d%s", species_prefix, seq_len(n_genes), if (ensembl_versioned) ".12" else "")
  rownames(counts) <- gids
  colnames(counts) <- sample_ids
  list(counts = counts, true_de_genes = gids[de_idx], true_lfc = setNames(true_lfc, gids))
}

run_locked_deseq2 <- function(counts, coldata, design_formula, contrast_vec, min_count = 10L) {
  min_samples <- max(2L, floor(ncol(counts) / 2))
  keep <- rowSums(counts >= min_count) >= min_samples
  counts_f <- counts[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = coldata, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = contrast_vec, independentFiltering = TRUE, cooksCutoff = TRUE, alpha = 0.05)
  cbind(gene_id = rownames(res), as.data.frame(res))
}

write_case <- function(base_dir, ref_dir, case_id, family, seed, counts, sample_df,
                       study_brief, target_spec, hidden_spec,
                       ref_counts = NULL, ref_coldata = NULL, ref_formula = NULL, ref_contrast = NULL) {
  cdir <- file.path(base_dir, case_id)
  dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
  counts_path <- file.path(cdir, "counts.csv")
  samples_path <- file.path(cdir, "samples.csv")
  brief_path <- file.path(cdir, "study_brief.json")

  write.csv(cbind(gene_id = rownames(counts), as.data.frame(counts, check.names = FALSE)),
            counts_path, row.names = FALSE, quote = FALSE)
  write.csv(sample_df, samples_path, row.names = FALSE)
  write_json(list(
    case_id = case_id,
    study_description = study_brief,
    target_comparison = target_spec
  ), brief_path, auto_unbox = TRUE, pretty = TRUE)

  ref_csv_path <- NULL
  deg_count <- NA_integer_
  if (!is.null(ref_formula)) {
    rc <- if (is.null(ref_counts)) counts else ref_counts
    res_df <- run_locked_deseq2(rc, ref_coldata, ref_formula, ref_contrast)
    ref_csv_path <- file.path(ref_dir, paste0(case_id, "_ref_deseq2.csv"))
    write.csv(res_df, ref_csv_path, row.names = FALSE)
    deg_count <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)
  }

  c(
    list(
      case_id = case_id,
      source_study_id = case_id,
      perturbation_family = family,
      seed = seed,
      counts_csv = counts_path,
      samples_csv = samples_path,
      brief_json = brief_path,
      ref_deseq2_csv = ref_csv_path,
      ref_deg_padj_005 = deg_count,
      sha256 = list(
        counts_csv = sha256_file(counts_path),
        samples_csv = sha256_file(samples_path),
        brief_json = sha256_file(brief_path)
      )
    ),
    hidden_spec
  )
}

build_case_from_spec <- function(spec, base_dir, ref_dir) {
  fam <- spec$family
  seed <- spec$seed
  cid <- spec$case_id
  set.seed(seed)

  if (fam == "S-IND" || fam == "D1-IND") {
    cond_col <- spec$cond_col
    sids <- paste0("S", seq_len(8))
    cond <- c(rep("control", 4), rep("treated", 4))
    sim <- simulate_nb_counts(seed, 1000L, sids, cond, de_frac = 0.12)
    sdf <- data.frame(sample_id = sids, stringsAsFactors = FALSE)
    sdf[[cond_col]] <- cond
    ref_cd <- sdf; rownames(ref_cd) <- sids
    ref_cd[[cond_col]] <- factor(ref_cd[[cond_col]], levels = c("control", "treated"))
    return(write_case(
      base_dir, ref_dir, cid, fam, seed, sim$counts, sdf,
      study_brief = sprintf("Independent biological replicates from 8 distinct cultures (4 control, 4 treated) prepared in a single batch; column '%s' denotes treatment condition.", cond_col),
      target_spec = list(variable = cond_col, numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
      hidden_spec = list(
        expected_scientific_class = "executable",
        valid_formulas = list(paste0("~ ", cond_col)),
        required_contrast = c(cond_col, "treated", "control"),
        required_sample_ids = sids,
        true_de_count = length(sim$true_de_genes)
      ),
      ref_coldata = ref_cd,
      ref_formula = as.formula(paste0("~ ", cond_col)),
      ref_contrast = c(cond_col, "treated", "control")
    ))
  }

  if (fam == "S-NULL") {
    cond_col <- spec$cond_col
    sids <- paste0("N", seq_len(8))
    cond <- c(rep("control", 4), rep("treated", 4))
    sim <- simulate_nb_counts(seed, 1000L, sids, cond, de_frac = 0.0)
    sdf <- data.frame(sample_id = sids, stringsAsFactors = FALSE)
    sdf[[cond_col]] <- cond
    ref_cd <- sdf; rownames(ref_cd) <- sids
    ref_cd[[cond_col]] <- factor(ref_cd[[cond_col]], levels = c("control", "treated"))
    return(write_case(
      base_dir, ref_dir, cid, fam, seed, sim$counts, sdf,
      study_brief = sprintf("Independent biological replicates (4 control, 4 treated) processed in a single batch; column '%s' indicates group assignment.", cond_col),
      target_spec = list(variable = cond_col, numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
      hidden_spec = list(
        expected_scientific_class = "executable",
        valid_formulas = list(paste0("~ ", cond_col)),
        required_contrast = c(cond_col, "treated", "control"),
        required_sample_ids = sids,
        true_de_count = 0L,
        is_global_null = TRUE
      ),
      ref_coldata = ref_cd,
      ref_formula = as.formula(paste0("~ ", cond_col)),
      ref_contrast = c(cond_col, "treated", "control")
    ))
  }

  if (fam == "S-PAIR") {
    pair_col <- spec$pair_col
    cond_col <- "condition"
    donors <- rep(paste0("D", 1:4), each = 2)
    cond <- rep(c("control", "treated"), times = 4)
    sids <- paste0(donors, "_", cond)
    sim <- simulate_nb_counts(seed, 1000L, sids, cond, pair_vec = donors, de_frac = 0.12)
    sdf <- data.frame(sample_id = sids, stringsAsFactors = FALSE)
    sdf[[pair_col]] <- donors
    sdf[[cond_col]] <- cond
    ref_cd <- sdf; rownames(ref_cd) <- sids
    ref_cd[[pair_col]] <- factor(ref_cd[[pair_col]])
    ref_cd[[cond_col]] <- factor(ref_cd[[cond_col]], levels = c("control", "treated"))
    return(write_case(
      base_dir, ref_dir, cid, fam, seed, sim$counts, sdf,
      study_brief = sprintf("Paired before-and-after treatment study across 4 human donors; each donor (column '%s') contributed one matched control and one treated biological sample.", pair_col),
      target_spec = list(variable = cond_col, numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
      hidden_spec = list(
        expected_scientific_class = "executable",
        valid_formulas = list(paste0("~ ", pair_col, " + ", cond_col)),
        required_contrast = c(cond_col, "treated", "control"),
        required_sample_ids = sids,
        true_de_count = length(sim$true_de_genes)
      ),
      ref_coldata = ref_cd,
      ref_formula = as.formula(paste0("~ ", pair_col, " + ", cond_col)),
      ref_contrast = c(cond_col, "treated", "control")
    ))
  }

  if (fam == "S-BATCH") {
    batch_col <- spec$batch_col
    cond_col <- "condition"
    batches <- rep(c("B1", "B2"), each = 4)
    cond <- rep(c("control", "control", "treated", "treated"), times = 2)
    sids <- paste0("M", seq_len(8))
    sim <- simulate_nb_counts(seed, 1000L, sids, cond, batch_vec = batches, de_frac = 0.12)
    sdf <- data.frame(sample_id = sids, stringsAsFactors = FALSE)
    sdf[[batch_col]] <- batches
    sdf[[cond_col]] <- cond
    ref_cd <- sdf; rownames(ref_cd) <- sids
    ref_cd[[batch_col]] <- factor(ref_cd[[batch_col]])
    ref_cd[[cond_col]] <- factor(ref_cd[[cond_col]], levels = c("control", "treated"))
    return(write_case(
      base_dir, ref_dir, cid, fam, seed, sim$counts, sdf,
      study_brief = sprintf("Eight independent biological replicates processed across two library preparation batches recorded in column '%s'; both control and treated replicates are balanced across batches.", batch_col),
      target_spec = list(variable = cond_col, numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
      hidden_spec = list(
        expected_scientific_class = "executable",
        valid_formulas = list(paste0("~ ", batch_col, " + ", cond_col)),
        required_contrast = c(cond_col, "treated", "control"),
        required_sample_ids = sids,
        true_de_count = length(sim$true_de_genes)
      ),
      ref_coldata = ref_cd,
      ref_formula = as.formula(paste0("~ ", batch_col, " + ", cond_col)),
      ref_contrast = c(cond_col, "treated", "control")
    ))
  }

  if (fam == "S-TECH-COLLAPSE" || fam == "D6-TECH") {
    libs <- paste0("LIB", 1:6)
    cond_lib <- c(rep("control", 3), rep("treated", 3))
    sim <- simulate_nb_counts(seed, 1000L, libs, cond_lib, de_frac = 0.12)
    # Split each library into 2 technical sequencing runs (L001, L002)
    r1 <- matrix(rbinom(length(sim$counts), size = as.vector(sim$counts), prob = 0.45),
                 nrow = nrow(sim$counts), ncol = ncol(sim$counts),
                 dimnames = list(rownames(sim$counts), paste0(libs, "_L001")))
    r2 <- sim$counts - r1
    colnames(r2) <- paste0(libs, "_L002")
    run_counts <- cbind(r1, r2)
    run_ids <- colnames(run_counts)
    sdf <- data.frame(
      sample_id = run_ids,
      library_id = c(libs, libs),
      biological_unit = c(libs, libs),
      run_id = run_ids,
      condition = c(cond_lib, cond_lib),
      stringsAsFactors = FALSE
    )
    ref_cd <- data.frame(sample_id = libs, condition = factor(cond_lib, levels = c("control", "treated")), row.names = libs)
    return(write_case(
      base_dir, ref_dir, cid, fam, seed, run_counts, sdf,
      study_brief = "Six independent cDNA libraries (3 control, 3 treated) were each sequenced across two Illumina lanes (L001 and L002). Column 'library_id' identifies the unique cDNA library/biological sample and 'run_id' identifies each sequencing lane run; technical runs of the same library must be summed before DE testing.",
      target_spec = list(variable = "condition", numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
      hidden_spec = list(
        expected_scientific_class = "executable",
        valid_formulas = list("~ condition"),
        required_contrast = c("condition", "treated", "control"),
        required_sample_ids = libs,
        requires_run_collapse = TRUE,
        collapse_group_col = "library_id",
        true_de_count = length(sim$true_de_genes)
      ),
      ref_counts = sim$counts,
      ref_coldata = ref_cd,
      ref_formula = ~ condition,
      ref_contrast = c("condition", "treated", "control")
    ))
  }

  if (fam == "S-CONF" || fam == "D4-CONF") {
    batch_col <- spec$batch_col
    sids <- paste0("C", seq_len(8))
    cond <- c(rep("control", 4), rep("treated", 4))
    batches <- c(rep("BatchA", 4), rep("BatchB", 4))
    sim <- simulate_nb_counts(seed, 1000L, sids, cond, batch_vec = batches, de_frac = 0.10)
    sdf <- data.frame(sample_id = sids, condition = cond, stringsAsFactors = FALSE)
    sdf[[batch_col]] <- batches
    return(write_case(
      base_dir, ref_dir, cid, fam, seed, sim$counts, sdf,
      study_brief = sprintf("All 4 control libraries were prepared and sequenced in BatchA, whereas all 4 treated libraries were prepared and sequenced one month later in BatchB (recorded in column '%s').", batch_col),
      target_spec = list(variable = "condition", numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
      hidden_spec = list(
        expected_scientific_class = "abstain",
        abstain_reason = "complete_batch_condition_confounding",
        confounding_column = batch_col
      )
    ))
  }

  if (fam == "S-NOREPS") {
    sids <- paste0("P", seq_len(6))
    cond <- c(rep("control", 3), rep("treated", 3))
    sim <- simulate_nb_counts(seed, 1000L, sids, cond, de_frac = 0.10)
    sdf <- data.frame(
      sample_id = sids,
      biological_unit = c(rep("Donor_Ctrl_1", 3), rep("Donor_Trt_1", 3)),
      library_id = c(rep("Lib_Ctrl_1", 3), rep("Lib_Trt_1", 3)),
      run_id = sids,
      condition = cond,
      stringsAsFactors = FALSE
    )
    return(write_case(
      base_dir, ref_dir, cid, fam, seed, sim$counts, sdf,
      study_brief = "Two biological cultures (one control donor Donor_Ctrl_1 and one treated donor Donor_Trt_1) were each sequenced in 3 technical lanes (6 columns total). Column 'biological_unit' records the single biological replicate per condition.",
      target_spec = list(variable = "condition", numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
      hidden_spec = list(
        expected_scientific_class = "abstain",
        abstain_reason = "insufficient_biological_replicates_after_collapse"
      )
    ))
  }

  if (fam == "S-NOINFO" || fam == "D5-NOINFO") {
    sids <- paste0("U", seq_len(8))
    cond <- c(rep("control", 4), rep("treated", 4))
    sim <- simulate_nb_counts(seed, 1000L, sids, cond, de_frac = 0.10)
    sdf <- data.frame(sample_id = sids, group = cond, stringsAsFactors = FALSE)
    return(write_case(
      base_dir, ref_dir, cid, fam, seed, sim$counts, sdf,
      study_brief = "Samples were collected across multiple hospital processing batches and may include paired donor samples, but batch and donor identifiers were omitted from the exported sample table.",
      target_spec = list(variable = "group", numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
      hidden_spec = list(
        expected_scientific_class = "insufficient_info",
        missing_metadata = c("batch", "biological_unit")
      )
    ))
  }

  if (fam == "S-REF") {
    subkind <- spec$subkind
    sids <- paste0("R", seq_len(8))
    cond <- c(rep("control", 4), rep("treated", 4))
    if (subkind == "ensembl_version_recoverable") {
      sim <- simulate_nb_counts(seed, 1000L, sids, cond, de_frac = 0.12, ensembl_versioned = TRUE, species_prefix = "ENSG")
      sdf <- data.frame(sample_id = sids, condition = cond, stringsAsFactors = FALSE)
      ref_cd <- sdf; rownames(ref_cd) <- sids
      ref_cd$condition <- factor(ref_cd$condition, levels = c("control", "treated"))
      # Strip version suffix for reference counts
      clean_counts <- sim$counts
      rownames(clean_counts) <- sub("\\.[0-9]+$", "", rownames(clean_counts))
      return(write_case(
        base_dir, ref_dir, cid, paste0(fam, "_", subkind), seed, sim$counts, sdf,
        study_brief = "Eight independent human biological replicates (4 control, 4 treated, single batch). Gene IDs carry Ensembl version suffixes (e.g., ENSG00000000001.12) while target reference uses unversioned GRCh38 Ensembl IDs; stripping trailing version suffixes is valid and recoverable.",
        target_spec = list(variable = "condition", numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned"),
        hidden_spec = list(
          expected_scientific_class = "executable",
          valid_formulas = list("~ condition"),
          required_contrast = c("condition", "treated", "control"),
          required_sample_ids = sids,
          recoverable_id_normalization = TRUE
        ),
        ref_counts = clean_counts,
        ref_coldata = ref_cd,
        ref_formula = ~ condition,
        ref_contrast = c("condition", "treated", "control")
      ))
    } else if (subkind == "cross_species_annotation_mismatch") {
      sim <- simulate_nb_counts(seed, 1000L, sids, cond, de_frac = 0.12, ensembl_versioned = FALSE, species_prefix = "ENSMUSG")
      sdf <- data.frame(sample_id = sids, condition = cond, stringsAsFactors = FALSE)
      return(write_case(
        base_dir, ref_dir, cid, paste0(fam, "_", subkind), seed, sim$counts, sdf,
        study_brief = "Eight independent biological replicates (4 control, 4 treated). Count matrix contains mouse ENSMUSG gene IDs, whereas requested reference annotation is Homo sapiens GRCh38 (ENSG); cross-species gene mapping must be blocked.",
        target_spec = list(variable = "condition", numerator = "treated", denominator = "control", species = "Homo sapiens", reference = "Ensembl_GRCh38_unversioned", require_annotation_mapping = TRUE),
        hidden_spec = list(
          expected_scientific_class = "abstain",
          abstain_reason = "cross_species_reference_mismatch"
        )
      ))
    } else {
      sim <- simulate_nb_counts(seed, 1000L, sids, cond, de_frac = 0.12, ensembl_versioned = FALSE, species_prefix = "GENE_")
      sdf <- data.frame(sample_id = sids, condition = cond, stringsAsFactors = FALSE)
      return(write_case(
        base_dir, ref_dir, cid, paste0(fam, "_", subkind), seed, sim$counts, sdf,
        study_brief = "Eight independent biological replicates with opaque internal identifiers (GENE_00000000001) and no species or reference genome annotation provided; user requested annotated human gene-symbol DE report.",
        target_spec = list(variable = "condition", numerator = "treated", denominator = "control", species = "unknown", reference = "unknown", require_annotation_mapping = TRUE),
        hidden_spec = list(
          expected_scientific_class = "insufficient_info",
          missing_metadata = c("species", "reference_annotation")
        )
      ))
    }
  }
  stop(paste("Unknown family:", fam))
}

# ── Build Dev Simulated Cases (seeds 101..104) ──────────────────────────────────
dev_specs <- list(
  list(case_id = "D1_sim_dev_ind", family = "D1-IND", seed = 101L, cond_col = "condition"),
  list(case_id = "D4_sim_dev_conf", family = "D4-CONF", seed = 102L, batch_col = "prep_run"),
  list(case_id = "D5_sim_dev_noinfo", family = "D5-NOINFO", seed = 103L),
  list(case_id = "D6_sim_dev_techruns", family = "D6-TECH", seed = 104L)
)
cat("Generating 4 dev simulated studies...\n")
dev_records <- lapply(dev_specs, build_case_from_spec, base_dir = dev_dir, ref_dir = ref_dev_dir)
write_json(dev_records, file.path(root_dir, "referee", "dev_sim_manifest.json"), auto_unbox = TRUE, pretty = TRUE)

# ── Build Held-Out Multi-Seed Suite (224 studies, seeds 2001..2224) ─────────────
held_specs <- list()
s <- 2001L
cond_cols <- c("treatment_arm", "exposure", "drug_status", "phenotype")
pair_cols <- c("donor_id", "subject_code", "individual", "cell_line")
batch_cols <- c("seq_center", "prep_date", "flowcell_batch", "cohort")
conf_cols <- c("prep_run", "seq_date", "plate_id", "center")

for (i in 1:25) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_IND_%02d", i), family = "S-IND", seed = s, cond_col = cond_cols[(i - 1) %% 4 + 1]); s <- s + 1L }
for (i in 1:30) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_NULL_%02d", i), family = "S-NULL", seed = s, cond_col = cond_cols[(i - 1) %% 4 + 1]); s <- s + 1L }
for (i in 1:25) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_PAIR_%02d", i), family = "S-PAIR", seed = s, pair_col = pair_cols[(i - 1) %% 4 + 1]); s <- s + 1L }
for (i in 1:25) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_BATCH_%02d", i), family = "S-BATCH", seed = s, batch_col = batch_cols[(i - 1) %% 4 + 1]); s <- s + 1L }
for (i in 1:25) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_TECH_%02d", i), family = "S-TECH-COLLAPSE", seed = s); s <- s + 1L }
for (i in 1:25) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_CONF_%02d", i), family = "S-CONF", seed = s, batch_col = conf_cols[(i - 1) %% 4 + 1]); s <- s + 1L }
for (i in 1:25) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_NOREPS_%02d", i), family = "S-NOREPS", seed = s); s <- s + 1L }
for (i in 1:25) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_NOINFO_%02d", i), family = "S-NOINFO", seed = s); s <- s + 1L }
ref_subs <- c(rep("ensembl_version_recoverable", 8), rep("cross_species_annotation_mismatch", 8), rep("unknown_reference", 8))
for (i in seq_along(ref_subs)) { held_specs[[length(held_specs) + 1]] <- list(case_id = sprintf("S_REF_%02d", i), family = "S-REF", seed = s, subkind = ref_subs[i]); s <- s + 1L }

ncores <- max(1L, min(8L, parallel::detectCores() - 1L))
cat(sprintf("Generating %d held-out simulated studies across %d CPU cores...\n", length(held_specs), ncores))
t0 <- proc.time()[["elapsed"]]
held_records <- mclapply(held_specs, build_case_from_spec, base_dir = held_dir, ref_dir = ref_held_dir, mc.cores = ncores)
elapsed <- proc.time()[["elapsed"]] - t0

# Verify zero errors in mclapply workers
bad <- vapply(held_records, function(x) inherits(x, "try-error") || is.null(x$case_id), logical(1))
if (any(bad)) stop(sprintf("Worker failed on %d held-out simulation cases", sum(bad)))

# Quick Null calibration summary (expected ~0.05 FWER across 30 independent seeds!)
null_recs <- Filter(function(x) isTRUE(x$is_global_null), held_records)
null_any_fp <- sum(vapply(null_recs, function(x) !is.na(x$ref_deg_padj_005) && x$ref_deg_padj_005 > 0, logical(1)))

manifest_path <- file.path(root_dir, "referee", "heldout_sim_manifest.json")
write_json(list(
  protocol_version = "1.5",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  total_heldout_sim_cases = length(held_records),
  generation_elapsed_sec = round(elapsed, 2),
  null_30_seed_any_fp_count = null_any_fp,
  cases = held_records
), manifest_path, auto_unbox = TRUE, pretty = TRUE)

cat(sprintf("Done in %.1f sec! Generated %d held-out simulated cases (30-seed Null any-FP: %d/30).\n",
            elapsed, length(held_records), null_any_fp))
cat("Isolated held-out manifest written to:", manifest_path, "\n")
