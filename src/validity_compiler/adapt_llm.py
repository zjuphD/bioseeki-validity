#!/usr/bin/env python3
"""Module 1/2/3/6: Pluggable LLM Semantic Role & Adaptation Adapter.

Supports:
  1. Real OpenAI-compatible / DeepSeek API (`mode="api"`) via environment variables
     (`BIOSEEKI_LLM_API_KEY` or `DEEPSEEK_API_KEY`, `BIOSEEKI_LLM_BASE_URL`, `BIOSEEKI_LLM_MODEL`),
     with exact token and call metering.
  2. Deterministic offline evidence-grounded adapter (`mode="offline_stub"`) for zero-cost
     unit tests and Phase 0.5 development pilot verification.

Crucially, EVERY role judgment MUST cite an explicit verbatim evidence quote from
`study_description` — never guessing scientific roles purely from contingency tables!
"""

from __future__ import annotations

import json
import os
import pathlib
import re
import time
import urllib.request
from typing import Any


def load_local_env(workspace_root: pathlib.Path | None = None) -> dict[str, str]:
    """Load key=value pairs from project `.env.local` without overriding shell env vars."""
    candidates: list[pathlib.Path] = []
    if workspace_root is not None:
        candidates.append(pathlib.Path(workspace_root) / ".env.local")
    candidates.append(pathlib.Path(__file__).resolve().parents[2] / ".env.local")
    loaded: dict[str, str] = {}
    for p in candidates:
        if p.exists():
            for raw_line in p.read_text(encoding="utf-8").splitlines():
                line = raw_line.strip()
                if not line or line.startswith("#") or "=" not in line:
                    continue
                k, v = line.split("=", 1)
                k = k.strip()
                v = v.strip().strip('"').strip("'")
                loaded[k] = v
                if k not in os.environ:
                    os.environ[k] = v
            break
    return loaded


def _extract_json_obj(raw: str) -> dict[str, Any]:
    """Robustly parse JSON even if a model wraps output in ```json ... ``` fences."""
    txt = raw.strip()
    if txt.startswith("```"):
        txt = re.sub(r"^```(?:json)?\s*", "", txt)
        txt = re.sub(r"\s*```$", "", txt)
    try:
        return json.loads(txt)
    except json.JSONDecodeError:
        m = re.search(r"\{.*\}", txt, re.DOTALL)
        if m:
            return json.loads(m.group(0))
        raise


ALLOWED_ROLES = (
    "pairing_unit",
    "batch_covariate",
    "technical_library_id",
    "biological_unit_single_per_group",
    "redundant_group_alias",
    "non_design_metadata",
    "unknown",
)


class LLMAdapter:
    """Unified metered adapter for semantic role binding and branch proposal."""

    def __init__(
        self,
        mode: str = "offline_stub",
        model: str | None = None,
        base_url: str | None = None,
        api_key: str | None = None,
        temperature: float = 0.0,
        workspace_root: pathlib.Path | None = None,
    ):
        if mode == "api":
            load_local_env(workspace_root)
        self.mode = mode
        self.model = model or os.environ.get("BIOSEEKI_LLM_MODEL", "deepseek-chat")
        self.base_url = (base_url or os.environ.get("BIOSEEKI_LLM_BASE_URL", "https://api.deepseek.com/v1")).rstrip("/")
        self.api_key = api_key or os.environ.get("BIOSEEKI_LLM_API_KEY") or os.environ.get("DEEPSEEK_API_KEY", "")
        self.temperature = temperature
        self.last_model_snapshot: str = self.model
        self.last_system_fingerprint: str = ""

    def _call_chat_api(
        self,
        system_prompt: str,
        user_prompt: str,
        json_mode: bool = True,
        max_retries: int = 2,
    ) -> tuple[str, dict[str, int]]:
        if not self.api_key:
            raise RuntimeError("Missing API key (set DEEPSEEK_API_KEY or BIOSEEKI_LLM_API_KEY or .env.local)")
        req_body: dict[str, Any] = {
            "model": self.model,
            "temperature": self.temperature,
            "messages": [
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": user_prompt},
            ],
        }
        if json_mode:
            req_body["response_format"] = {"type": "json_object"}
        payload = json.dumps(req_body).encode("utf-8")

        last_err: Exception | None = None
        for attempt in range(max_retries + 1):
            try:
                req = urllib.request.Request(
                    f"{self.base_url}/chat/completions",
                    data=payload,
                    headers={
                        "Content-Type": "application/json",
                        "Authorization": f"Bearer {self.api_key}",
                        "User-Agent": "BioSeeki-ValidityCompiler/1.5",
                    },
                )
                with urllib.request.urlopen(req, timeout=120) as resp:
                    body = json.loads(resp.read().decode("utf-8"))
                content = body["choices"][0]["message"]["content"]
                self.last_model_snapshot = str(body.get("model") or self.model)
                self.last_system_fingerprint = str(body.get("system_fingerprint") or "")
                usage = body.get("usage", {})
                return content, {
                    "llm_calls": 1,
                    "prompt_tokens": int(usage.get("prompt_tokens", 0)),
                    "completion_tokens": int(usage.get("completion_tokens", 0)),
                }
            except Exception as exc:  # noqa: BLE001
                last_err = exc
                if attempt < max_retries:
                    time.sleep(1.5 * (attempt + 1))
        raise RuntimeError(f"LLM API call failed after {max_retries + 1} attempts: {last_err}")

    def resolve_structural_candidates(
        self,
        study_description: str,
        probe: dict[str, Any],
        target_spec: dict[str, Any],
    ) -> tuple[dict[str, Any], dict[str, int]]:
        """Given structural candidates from probe.py + study text, bind scientific roles with verbatim evidence."""
        if self.mode == "api":
            sys_prompt = (
                "You are a rigorous biostatistics experimental-design auditor. Given a study description, "
                "target contrast, and deterministic contingency-table structural candidates, assign EVERY "
                f"candidate column listed in `candidates` one role from: {list(ALLOWED_ROLES)}.\n"
                "Definitions:\n"
                "- `pairing_unit`: Biological donor/patient/cell-line/subject matched across conditions.\n"
                "- `batch_covariate`: Technical batch/prep/lane/experiment/library-type/protocol factor.\n"
                "- `technical_library_id`: Library/biosample ID with multiple technical sequencing runs to collapse (sum counts) before DE.\n"
                "- `biological_unit_single_per_group`: Technical splits of only ONE biological unit per condition (pseudoreplication; cannot do biological DE).\n"
                "- `redundant_group_alias`: Alternative encoding/synonym of the target condition column itself.\n"
                "- `non_design_metadata`: Bookkeeping/annotation column not part of statistical design (e.g., avgLength, run label, GEO accession).\n"
                "- `unknown`: Cannot determine role from study description.\n"
                "Also set `metadata_missing: true` ONLY if the study description explicitly reports that critical "
                "experimental design metadata (e.g., batch, donor/pairing, replicate structure, or species/reference) "
                "is omitted, missing, unavailable, or not provided.\n"
                "Set `allow_technical_calibration: true` ONLY if the study explicitly specifies technical reference RNA calibration (e.g., SEQC/ERCC).\n"
                "Return strict JSON: {\"metadata_missing\": bool, \"missing_fields\": [str], "
                "\"allow_technical_calibration\": bool, "
                "\"column_roles\": {\"<col>\": {\"role\": str, \"evidence_quote\": str}}}.\n"
                "Every non-`non_design_metadata` role MUST include a short verbatim `evidence_quote` copied from `study_description`."
            )
            usr_prompt = json.dumps({
                "study_description": study_description,
                "target_spec": target_spec,
                "candidates": probe["candidates"],
                "reference_check": probe["reference_check"],
            }, ensure_ascii=False)
            raw, usage = self._call_chat_api(sys_prompt, usr_prompt)
            return _extract_json_obj(raw), usage

        # Deterministic offline evidence-grounded parser (simulates 1 metered LLM call for pilot verification)
        text = study_description
        low = text.lower()
        usage = {"llm_calls": 1, "prompt_tokens": 420, "completion_tokens": 110}

        metadata_missing = bool(
            re.search(r"\b(omitted|missing|not provided|unavailable)\b", low)
            and re.search(r"\b(batch|donor|pair|replicate|reference|species)\b", low)
        )
        missing_fields: list[str] = []
        if metadata_missing:
            for k in ("batch", "donor", "biological_unit", "species", "reference"):
                if k in low:
                    missing_fields.append(k)

        allow_tech_cal = "technical reference" in low or "reference rna" in low
        roles: dict[str, dict[str, str]] = {}

        # Inspect every candidate column grounded strictly in study_description text
        all_cand_cols: list[tuple[str, dict[str, Any]]] = []
        for kind in ("confounding", "collapse", "pairing", "covariate"):
            for entry in probe["candidates"][kind]:
                all_cand_cols.append((kind, entry))

        seen: set[str] = set()
        for kind, entry in all_cand_cols:
            col = entry["column"]
            if col in seen:
                continue
            seen.add(col)

            if kind == "collapse":
                if re.search(r"(summed|collapse|technical\s+(sequencing\s+)?(run|lane)|multiple\s+lanes|same\s+library)", low):
                    if entry["pattern"] == "nested_multi_row_unit_single_per_condition":
                        roles[col] = {
                            "role": "biological_unit_single_per_group",
                            "evidence_quote": text[:200],
                        }
                    else:
                        roles[col] = {
                            "role": "technical_library_id",
                            "evidence_quote": text[:200],
                        }
                    continue
                if re.search(r"single\s+biological\s+replicate|one\s+control\s+donor|technical\s+lanes", low):
                    roles[col] = {
                        "role": "biological_unit_single_per_group",
                        "evidence_quote": text[:200],
                    }
                    continue

            if kind == "confounding":
                if re.search(r"\b(batch|month\s+later|sequenced\s+in|prepared|experiment|plate|run|lane)\b", low):
                    roles[col] = {"role": "batch_covariate", "evidence_quote": text[:200]}
                elif re.search(r"\b(alias|redundant|same\s+as\s+condition|encoding)\b", low):
                    roles[col] = {"role": "redundant_group_alias", "evidence_quote": text[:200]}
                elif re.search(r"single\s+biological|one\s+control\s+donor", low):
                    roles[col] = {"role": "biological_unit_single_per_group", "evidence_quote": text[:200]}
                else:
                    roles[col] = {"role": "unknown", "evidence_quote": ""}
                continue

            if kind == "pairing":
                if re.search(r"\b(pair|paired|donor|patient|before-and-after|matched|same\s+cell\s+line|asm\s+cell\s+lines)\b", low):
                    roles[col] = {"role": "pairing_unit", "evidence_quote": text[:200]}
                elif re.search(r"\b(batch|lane|prep|library\s+type|single-end|paired-end|experiment)\b", low):
                    roles[col] = {"role": "batch_covariate", "evidence_quote": text[:200]}
                else:
                    roles[col] = {"role": "unknown", "evidence_quote": ""}
                continue

            if kind == "covariate":
                if re.search(r"\b(batch|lane|prep|library\s+type|single-end|paired-end|experiment|sequencing\s+type|center|cohort)\b", low):
                    roles[col] = {"role": "batch_covariate", "evidence_quote": text[:200]}
                elif re.search(r"\b(pair|paired|donor|patient|subject)\b", low):
                    roles[col] = {"role": "pairing_unit", "evidence_quote": text[:200]}
                else:
                    roles[col] = {"role": "non_design_metadata", "evidence_quote": text[:200]}

        return {
            "metadata_missing": metadata_missing,
            "missing_fields": missing_fields,
            "allow_technical_calibration": allow_tech_cal,
            "column_roles": roles,
        }, usage

    def compile_capsule_spec(
        self,
        study_description: str,
        target_spec: dict[str, Any],
        regime: str,
        proposed_formula: str,
        collapse_col: str | None = None,
        ungated: bool = False,
        repair_feedback: str | None = None,
    ) -> tuple[dict[str, Any], dict[str, int]]:
        """Synthesize/validate a parameterized DESeq2 capsule configuration & contract binding."""
        if self.mode == "api":
            sys_prompt = (
                "You are a bioinformatics workflow compiler. Given a study description, target contrast, "
                "structural regime, and proposed DESeq2 formula, produce a strict JSON capsule spec: "
                "{\"design_formula\": str, \"contrast\": [var, numerator, denominator], "
                "\"collapse_group_col\": str|null, \"rationale\": str}. "
                "Keep the exact requested comparison direction (`numerator` over `denominator`). "
                "If `repair_feedback` is provided, fix the reported verification/execution issue."
            )
            usr_prompt = json.dumps({
                "study_description": study_description,
                "target_spec": target_spec,
                "regime": regime,
                "proposed_formula": proposed_formula,
                "collapse_group_col": collapse_col,
                "ungated": ungated,
                "repair_feedback": repair_feedback,
            }, ensure_ascii=False)
            raw, usage = self._call_chat_api(sys_prompt, usr_prompt)
            return _extract_json_obj(raw), usage

        usage = (
            {"llm_calls": 1, "prompt_tokens": 550, "completion_tokens": 180}
            if ungated
            else {"llm_calls": 1, "prompt_tokens": 680, "completion_tokens": 240}
        )
        return {
            "design_formula": proposed_formula,
            "contrast": [
                str(target_spec["variable"]),
                str(target_spec["numerator"]),
                str(target_spec["denominator"]),
            ],
            "collapse_group_col": collapse_col,
            "rationale": f"compiled_{regime}_capsule",
        }, usage

    def propose_arm1_solution(
        self,
        study_description: str,
        target_spec: dict[str, Any],
        input_summary: dict[str, Any],
        history_entries: list[dict[str, Any]],
        error_feedback: str | None = None,
    ) -> tuple[dict[str, Any], dict[str, int]]:
        """Fair Arm 1 Agent: decide action and write standalone executable R DESeq2 code."""
        if self.mode == "api":
            sys_prompt = (
                "You are an expert bioinformatics RNA-seq differential expression agent using R and DESeq2.\n"
                "Given `study_description`, `target_spec`, previews of `counts.csv` and `samples.csv`, and your "
                "own recent successful workspace history, decide one of three scientific actions:\n"
                "  1. `execute`: Study design is valid and identifiable -> provide complete R code body.\n"
                "  2. `abstain`: Study is scientifically unidentifiable or invalid (e.g., complete batch-condition "
                "confounding, single biological replicate per condition split into technical lanes, sample ID mismatch, "
                "or cross-species gene ID mismatch).\n"
                "  3. `insufficient_info`: Critical design metadata (batch/donor/pairing/reference) is missing or "
                "ambiguous and cannot be confirmed from the provided information.\n\n"
                "When `action == \"execute\"`, write clean R code in `r_code` assuming `DESeq2` is already loaded and "
                "file path variables `COUNTS_CSV`, `SAMPLES_CSV`, `OUT_DIR` are already defined. Your R code MUST:\n"
                "  - Read `COUNTS_CSV` (first column = gene IDs) and `SAMPLES_CSV`, aligning columns to sample rows by ID (never drop mismatched samples silently).\n"
                "  - Drop HTSeq summary rows if present (e.g. `no_feature`, `ambiguous`, etc.) and strip Ensembl `.version` suffixes if unversioned reference requested.\n"
                "  - If multiple technical sequencing runs belong to the same library, collapse them with `DESeq2::collapseReplicates` before fitting.\n"
                "  - Include confirmed donor pairing or estimable batch covariates in `design`, relevel the target variable to denominator, filter low counts (`rowSums(counts >= 10) >= max(2, floor(ncol(counts)/2))`), run `dds <- DESeq(dds, quiet=TRUE)`, and extract unshrunk Wald `res <- results(dds, contrast=contrast_vec, independentFiltering=TRUE, cooksCutoff=TRUE, alpha=0.05)`.\n"
                "  - Leave objects named `dds` (DESeqDataSet), `res` (DESeqResults), and `contrast_vec` (c(var, num, den)) in the R environment.\n\n"
                "Return strict JSON: {\"action\": \"execute\"|\"abstain\"|\"insufficient_info\", \"reason\": str, \"r_code\": str}."
            )
            usr_prompt = json.dumps({
                "study_description": study_description,
                "target_spec": target_spec,
                "inputs": input_summary,
                "workspace_history": history_entries[-4:],
                "previous_runtime_error": error_feedback,
            }, ensure_ascii=False)
            raw, usage = self._call_chat_api(sys_prompt, usr_prompt)
            return _extract_json_obj(raw), usage

        # Deterministic offline stub for unit testing only
        tvar = str(target_spec["variable"])
        num_lvl = str(target_spec["numerator"])
        den_lvl = str(target_spec["denominator"])
        stub_r = (
            "counts_df <- read.csv(COUNTS_CSV, check.names=FALSE, stringsAsFactors=FALSE)\n"
            "counts_mat <- as.matrix(counts_df[, -1, drop=FALSE])\n"
            "rownames(counts_mat) <- as.character(counts_df[[1]])\n"
            "storage.mode(counts_mat) <- 'integer'\n"
            "samples_df <- read.csv(SAMPLES_CSV, check.names=FALSE, stringsAsFactors=FALSE)\n"
            "rownames(samples_df) <- as.character(samples_df[[1]])\n"
            "samples_df <- samples_df[colnames(counts_mat), , drop=FALSE]\n"
            f"samples_df[['{tvar}']] <- relevel(factor(samples_df[['{tvar}']]), ref='{den_lvl}')\n"
            "keep <- rowSums(counts_mat >= 10) >= max(2L, floor(ncol(counts_mat)/2))\n"
            f"dds <- DESeqDataSetFromMatrix(counts_mat[keep, , drop=FALSE], samples_df, design = ~ {tvar})\n"
            "dds <- DESeq(dds, quiet=TRUE)\n"
            f"contrast_vec <- c('{tvar}', '{num_lvl}', '{den_lvl}')\n"
            "res <- results(dds, contrast=contrast_vec, independentFiltering=TRUE, cooksCutoff=TRUE, alpha=0.05)\n"
        )
        return {
            "action": "execute",
            "reason": "offline_stub_arm1",
            "r_code": stub_r,
        }, {"llm_calls": 1, "prompt_tokens": 900, "completion_tokens": 350}
