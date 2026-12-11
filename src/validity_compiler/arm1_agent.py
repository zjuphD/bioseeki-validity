#!/usr/bin/env python3
"""Fair Arm 1 Baseline: Real R-Code-Generating Bioinformatics LLM Agent with Workspace History.

Design principles for strict scientific fairness (Protocol v1.5):
  1. Uses the EXACT same locked R 4.5.3 + DESeq2 1.50.2 environment (`r_lib/`) and model.
  2. Receives full raw study inputs (`study_description`, `target_spec`, sample sheet table,
     count matrix header + head/tail gene IDs) — ZERO access to `referee/`.
  3. Allowed to read its own workspace history of previous successful runs (per Reviewer 3).
  4. Explicitly informed of all 3 valid scientific actions (`execute`, `abstain`, `insufficient_info`)
     and standard RNA-seq pitfalls (pairing, batch confounding, technical run collapse,
     Ensembl version suffixes, sample alignment, contrast direction).
  5. Gets 1 bounded runtime-error self-repair retry if R execution crashes.
  6. Wrapped with a tamper-evident R epilogue that extracts fitted `design(dds)`, `colnames(dds)`,
     `mcols(res)$description`, and `deseq2_results.csv` directly from R objects so the independent
     referee scores actual executed behavior (identical grading criteria as all other arms).
"""

from __future__ import annotations

import csv
import json
import pathlib
import subprocess
import textwrap
from typing import Any

from .verify import assert_not_referee_path


def summarize_inputs_for_agent(counts_csv: pathlib.Path, samples_csv: pathlib.Path) -> dict[str, Any]:
    """Build a compact, faithful preview of counts.csv and samples.csv for Arm 1."""
    with counts_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        count_cols = [c.strip() for c in header[1:]]
        genes = [row[0].strip() for row in reader if row]

    with samples_csv.open("r", encoding="utf-8", newline="") as fh:
        s_reader = csv.DictReader(fh)
        meta_cols = list(s_reader.fieldnames or [])
        rows = list(s_reader)

    if len(rows) <= 40:
        sample_rows_preview = rows
    else:
        sample_rows_preview = rows[:20] + [{"_ellipsis": f"... {len(rows) - 30} rows omitted ..."}] + rows[-10:]

    return {
        "counts_csv_summary": {
            "n_genes": len(genes),
            "n_sample_columns": len(count_cols),
            "sample_columns": count_cols,
            "first_8_gene_ids": genes[:8],
            "last_8_gene_ids": genes[-8:],
        },
        "samples_csv_summary": {
            "n_rows": len(rows),
            "columns": meta_cols,
            "rows": sample_rows_preview,
        },
    }


def _build_wrapped_r_script(
    r_code: str,
    counts_csv: pathlib.Path,
    samples_csv: pathlib.Path,
    out_dir: pathlib.Path,
    workspace_root: pathlib.Path,
    target_spec: dict[str, Any],
) -> str:
    """Wrap Arm 1's generated R code with locked r_lib preamble & tamper-evident dds/res audit epilogue."""
    r_lib = str((workspace_root / "r_lib").resolve())
    tvar = str(target_spec.get("variable", ""))
    num_lvl = str(target_spec.get("numerator", ""))
    den_lvl = str(target_spec.get("denominator", ""))

    preamble = textwrap.dedent(f"""\
        # Auto-generated Arm 1 wrapper (locked R 4.5.3 + DESeq2 1.50.2)
        r_lib <- {json.dumps(r_lib)}
        if (dir.exists(r_lib)) .libPaths(c(r_lib, .libPaths()))
        suppressPackageStartupMessages({{
          library(DESeq2)
          library(jsonlite)
          library(digest)
        }})
        COUNTS_CSV <- {json.dumps(str(counts_csv.resolve()))}
        SAMPLES_CSV <- {json.dumps(str(samples_csv.resolve()))}
        OUT_DIR <- {json.dumps(str(out_dir.resolve()))}
        dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
        TARGET_VAR <- {json.dumps(tvar)}
        TARGET_NUM <- {json.dumps(num_lvl)}
        TARGET_DEN <- {json.dumps(den_lvl)}

        # --- BEGIN AGENT-GENERATED R CODE ---
    """)

    epilogue = textwrap.dedent("""\

        # --- END AGENT-GENERATED R CODE ---
        # Tamper-evident extraction directly from fitted `dds` and `res` objects
        if (!exists("dds") || !inherits(dds, "DESeqDataSet")) {
          stop("Agent R script did not create a valid DESeqDataSet object named `dds`")
        }
        if (!exists("res") || !inherits(res, "DESeqResults")) {
          stop("Agent R script did not create a valid DESeqResults object named `res`")
        }

        res_csv <- file.path(OUT_DIR, "deseq2_results.csv")
        res_df <- cbind(gene_id = rownames(res), as.data.frame(res))
        write.csv(res_df, res_csv, row.names = FALSE)

        # Infer actual executed contrast directly from `res` description (tamper-evident)
        desc_lfc <- tryCatch(mcols(res)$description[colnames(res) == "log2FoldChange"], error = function(e) "")
        inferred_contrast <- NULL
        if (exists("contrast_vec") && length(contrast_vec) == 3) {
          inferred_contrast <- as.character(contrast_vec)
        }
        # Always verify against mcols(res)$description when Wald MLE format is present
        m_vs <- regexec("log2 fold change \\\\([^)]+\\\\): ([^ ]+) ([^ ]+) vs ([^ ]+)", desc_lfc)
        reg_m <- regmatches(desc_lfc, m_vs)[[1]]
        if (length(reg_m) == 4) {
          inferred_contrast <- c(reg_m[2], reg_m[3], reg_m[4])
        }
        if (is.null(inferred_contrast)) {
          inferred_contrast <- c(TARGET_VAR, TARGET_NUM, TARGET_DEN)
        }

        ref_lvl <- ""
        if (inferred_contrast[1] %in% colnames(colData(dds))) {
          col_v <- colData(dds)[[inferred_contrast[1]]]
          if (is.factor(col_v)) ref_lvl <- levels(col_v)[1]
        }

        deg_n <- sum(!is.na(res_df$padj) & res_df$padj < 0.05)
        fitted_audit <- list(
          r_version = R.version.string,
          deseq2_version = as.character(packageVersion("DESeq2")),
          fitted_design_formula = paste(deparse(design(dds)), collapse = ""),
          actual_contrast = inferred_contrast,
          actual_contrast_description = desc_lfc,
          actual_reference_level = ref_lvl,
          actual_samples_included = colnames(dds),
          actual_samples_count = ncol(dds),
          diagnostics_readonly = list(deg_padj_005 = deg_n),
          result_csv_path = res_csv,
          result_csv_sha256 = digest::digest(file = res_csv, algo = "sha256")
        )
        write_json(fitted_audit, file.path(OUT_DIR, "fitted_audit.json"), auto_unbox = TRUE, pretty = TRUE)
        cat(sprintf("Arm1 R completed: %d genes, %d samples, formula=%s, DEGs=%d\\n",
                    nrow(res_df), ncol(dds), fitted_audit$fitted_design_formula, deg_n))
    """)
    return preamble + r_code.strip() + "\n" + epilogue


def execute_arm1_r_code(
    r_code: str,
    counts_csv: pathlib.Path,
    samples_csv: pathlib.Path,
    out_dir: pathlib.Path,
    workspace_root: pathlib.Path,
    target_spec: dict[str, Any],
    timeout_sec: int = 120,
) -> dict[str, Any]:
    """Execute Arm 1's R code with tamper-evident epilogue and return `fitted_audit.json`."""
    assert_not_referee_path(counts_csv, workspace_root)
    assert_not_referee_path(samples_csv, workspace_root)
    out_dir.mkdir(parents=True, exist_ok=True)
    script_path = out_dir / "arm1_generated_run.R"
    wrapped = _build_wrapped_r_script(r_code, counts_csv, samples_csv, out_dir, workspace_root, target_spec)
    script_path.write_text(wrapped, encoding="utf-8")

    proc = subprocess.run(
        ["Rscript", str(script_path)],
        capture_output=True,
        text=True,
        timeout=timeout_sec,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Arm1 Rscript failed (rc={proc.returncode}):\n{proc.stderr[-1500:]}")
    audit_path = out_dir / "fitted_audit.json"
    if not audit_path.exists():
        raise RuntimeError(f"Arm1 Rscript exited 0 but did not emit fitted_audit.json:\n{proc.stdout[-500:]}")
    return json.loads(audit_path.read_text(encoding="utf-8"))
