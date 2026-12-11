#!/usr/bin/env Rscript
# Project-local isolated R environment installer for BioSeeki Validity-Aware Compilation study
# Installs locked DESeq2 + Bioconductor reference datasets into ./r_lib without touching system R libs.

args <- commandArgs(trailingOnly = FALSE)
script_flag <- "--file="
script_path <- sub(script_flag, "", args[grep(script_flag, args)][1])
root_dir <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
r_lib <- file.path(root_dir, "r_lib")
dir.create(r_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(r_lib, .libPaths()))

options(
  repos = c(CRAN = "https://cloud.r-project.org"),
  pkgType = "both",
  install.packages.check.source = "no",
  Ncpus = max(1L, parallel::detectCores() - 1L),
  timeout = 600
)

cat("Workspace root:", root_dir, "\n")
cat("Project-local R lib:", r_lib, "\n")
cat("R version:", R.version.string, "\n")

cran_pkgs <- c("BiocManager", "renv", "jsonlite", "digest")
missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) {
  cat("Installing CRAN packages:", paste(missing_cran, collapse = ", "), "\n")
  install.packages(missing_cran, lib = r_lib, type = "both")
}

bioc_pkgs <- c(
  "DESeq2",
  "edgeR",
  "limma",
  "airway",
  "pasilla",
  "zebrafishRNASeq"
)
missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) {
  cat("Installing Bioconductor packages:", paste(missing_bioc, collapse = ", "), "\n")
  BiocManager::install(
    missing_bioc,
    lib = r_lib,
    update = FALSE,
    ask = FALSE,
    type = "both"
  )
}

# Verify all required packages load cleanly
all_pkgs <- c(cran_pkgs, bioc_pkgs)
versions <- vapply(all_pkgs, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop(sprintf("Package failed to install: %s", pkg))
  as.character(packageVersion(pkg))
}, character(1))

cat("\nInstalled locked package versions:\n")
for (pkg in names(versions)) {
  cat(sprintf("  %-18s %s\n", pkg, versions[[pkg]]))
}

# Save explicit lock snapshot + session info JSON
lock_info <- list(
  r_version = R.version.string,
  platform = R.version$platform,
  bioc_version = as.character(BiocManager::version()),
  recorded_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  packages = as.list(versions)
)
jsonlite::write_json(
  lock_info,
  path = file.path(root_dir, "r_env_lock.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)

# Also write renv.lock for standard R reproducibility
renv::snapshot(
  project = root_dir,
  library = r_lib,
  lockfile = file.path(root_dir, "renv.lock"),
  prompt = FALSE,
  type = "all"
)

cat("\nWrote r_env_lock.json and renv.lock successfully.\n")
