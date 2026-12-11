#!/usr/bin/env python3
"""Module 4B/5/6: Validity-Aware 4-Way Router, Compilation, Persistence & Dual-File Logger.

Supports all core experimental arms under ONE unified, auditable runner:
  - arm5_full:            Full Validity-Aware Compilation + 3-Layer Verification + Historical Regression + Persistence
  - arm4_no_persistence:  Ours w/o Persistence (allows one-off adaptation, resets registry afterwards)
  - arm5b_no_regression:  Ours w/o Historical Regression
  - arm2_ungated_reuse:   Ungated / Basic schema-only reuse (bypasses structural validity probing & metamorphic gate!)
  - arm3b_expert_parser:  Strong Expert Parameterized Pipeline + same LLM parser + same checks (no capsule persistence)

Writes ONLY system-visible execution records to `results/system_runs.jsonl`.
NEVER reads or touches `referee/`.
"""

from __future__ import annotations

import json
import pathlib
import time
from typing import Any

from .adapt_llm import LLMAdapter
from .arm1_agent import execute_arm1_r_code, summarize_inputs_for_agent
from .capsules import CapsuleRegistry, sha256_file
from .probe import probe_study_structure
from .verify import (
    TEMPLATE_R_SCRIPT,
    assert_not_referee_path,
    execute_r_capsule,
    run_internal_verification,
)


class ValidityCompilerEngine:
    """Core Validity-Aware Compilation & Adaptation Engine."""

    def __init__(
        self,
        workspace_root: pathlib.Path,
        registry_dir: pathlib.Path,
        runs_out_dir: pathlib.Path,
        arm: str = "arm5_full",
        llm_adapter: LLMAdapter | None = None,
        k_max: int = 6,
        state_reset_policy: str = "carry_over",
    ):
        self.workspace_root = pathlib.Path(workspace_root).resolve()
        self.runs_out_dir = pathlib.Path(runs_out_dir).resolve()
        self.runs_out_dir.mkdir(parents=True, exist_ok=True)
        self.arm = arm
        self.llm = llm_adapter or LLMAdapter(mode="offline_stub")
        self.registry = CapsuleRegistry(registry_dir, k_max=k_max)
        self.state_reset_policy = state_reset_policy

    def _has_known_role(self, col: str, pattern: str) -> str | None:
        """Check if a column + structural pattern has an already-verified semantic mapping."""
        for m in self.registry.state.get("semantic_mappings", []):
            if m.get("column") == col and m.get("pattern") == pattern:
                return m.get("role")
        return None

    def _run_historical_regression(self, candidate_capsule: dict[str, Any], tmp_root: pathlib.Path) -> dict[str, Any]:
        """Layer 3: Bidirectional historical regression (retention + non-hijacking) on internal history."""
        history = self.registry.history_tasks
        if not history:
            return {"passed": True, "checked": 0, "retained": 0, "hijacked": 0}

        checked = 0
        retained = 0
        hijacked = 0
        for h in history:
            checked += 1
            # Non-hijacking check: new capsule regime must NOT claim prior task of a different regime
            if h["structural_regime"] != candidate_capsule["structural_regime"]:
                # Verify prior task still routes to its original capsule regime
                orig_cap = self.registry.find_matching_capsule(h["structural_regime"])
                if orig_cap is None:
                    hijacked += 1
                    continue
            # Retention check: re-execute prior task and compare output digest / DEG count
            try:
                out_dir = tmp_root / f"reg_{h['case_id']}"
                audit = execute_r_capsule(h["cfg"], out_dir, self.workspace_root)
                if (
                    audit["fitted_design_formula"] == h["expected_formula"]
                    and audit["diagnostics_readonly"]["deg_padj_005"] == h["expected_deg_count"]
                ):
                    retained += 1
            except Exception:  # noqa: BLE001
                pass

        return {
            "passed": (retained == checked and hijacked == 0),
            "checked": checked,
            "retained": retained,
            "hijacked": hijacked,
        }

    def run_task(
        self,
        case_id: str,
        source_study_id: str,
        perturbation_family: str,
        counts_csv: pathlib.Path,
        samples_csv: pathlib.Path,
        study_description: str,
        target_spec: dict[str, Any],
        order_id: str = "dev_pilot",
        step_index: int = 1,
        repeat_id: int = 1,
    ) -> dict[str, Any]:
        """Execute a single study under the configured arm and return structured system run record."""
        t0 = time.perf_counter()
        counts_csv = pathlib.Path(counts_csv)
        samples_csv = pathlib.Path(samples_csv)
        assert_not_referee_path(counts_csv, self.workspace_root)
        assert_not_referee_path(samples_csv, self.workspace_root)

        # Snapshot registry before task if non-persistent arm (Arm 4 / Arm 3b)
        pre_snapshot = self.registry.snapshot_copy()
        task_out_dir = self.runs_out_dir / f"{self.arm}_{order_id}_s{step_index:02d}_{case_id}"
        task_out_dir.mkdir(parents=True, exist_ok=True)

        llm_calls = 0
        schema_mapping_llm_calls = 0
        prompt_tokens = 0
        completion_tokens = 0
        change_kinds: list[str] = []
        metamorphic_passed: bool | None = None
        reg_checked = 0
        reg_retained = 0

        def _finish(
            termination_status: str,
            predicted_action: str,
            capsule_version: str = "",
            pre_covered: bool = False,
            fitted_audit: dict[str, Any] | None = None,
            reason: str = "",
        ) -> dict[str, Any]:
            if self.arm in ("arm4_no_persistence", "arm3b_expert_parser"):
                self.registry.restore_snapshot(pre_snapshot, persist=True)
            elapsed = round(time.perf_counter() - t0, 3)
            rec = {
                "protocol_version": "1.5-pilot",
                "run_uid": f"{order_id}-{self.arm}-{case_id}-r{repeat_id}",
                "source_study_id": source_study_id,
                "case_id": case_id,
                "perturbation_family": perturbation_family,
                "order_id": order_id,
                "repeat_id": repeat_id,
                "step_index": step_index,
                "state_reset_policy": self.state_reset_policy,
                "arm": self.arm,
                "model_snapshot": f"{self.llm.mode}:{self.llm.last_model_snapshot}",
                "system_fingerprint": self.llm.last_system_fingerprint,
                "engine_version": fitted_audit["deseq2_version"] if fitted_audit else "DESeq2-1.50.2",
                "pre_task_covered_by_capsule": pre_covered,
                "predicted_action": predicted_action,
                "evolution_change_kinds": list(dict.fromkeys(change_kinds)) if change_kinds else ["none"],
                "capsule_version_used": capsule_version,
                "design_formula_used": fitted_audit["fitted_design_formula"] if fitted_audit else "",
                "contrast_used": fitted_audit["actual_contrast"] if fitted_audit else [],
                "reference_level": fitted_audit["actual_reference_level"] if fitted_audit else "",
                "samples_included_count": fitted_audit["actual_samples_count"] if fitted_audit else 0,
                "samples_included_ids": fitted_audit["actual_samples_included"] if fitted_audit else [],
                "result_csv_path": fitted_audit["result_csv_path"] if fitted_audit else None,
                "output_digest": fitted_audit["result_csv_sha256"] if fitted_audit else "",
                "metamorphic_checks_passed": metamorphic_passed,
                "regression_checked": reg_checked,
                "regression_retained": reg_retained,
                "termination_status": termination_status,
                "decision_reason": reason,
                "llm_calls": llm_calls,
                "schema_mapping_llm_calls": schema_mapping_llm_calls,
                "interpretation_llm_calls": 0,
                "prompt_tokens": prompt_tokens,
                "completion_tokens": completion_tokens,
                "wall_time_sec": elapsed,
            }
            return rec

        # ── Arm 1: Fair R-Code-Generating LLM Agent with Workspace History ─────────────
        if self.arm == "arm1_agent_with_history":
            inp_summary = summarize_inputs_for_agent(counts_csv, samples_csv)
            arm1_hist = list(self.registry.state.get("arm1_history", []))
            err_feedback: str | None = None
            last_action = "execute"
            last_reason = ""
            for attempt in range(2):
                try:
                    sol, usage = self.llm.propose_arm1_solution(
                        study_description=study_description,
                        target_spec=target_spec,
                        input_summary=inp_summary,
                        history_entries=arm1_hist,
                        error_feedback=err_feedback,
                    )
                except Exception as exc:  # noqa: BLE001
                    return _finish("runtime_error", "execute", reason=f"arm1_llm_error:{exc}")
                llm_calls += usage["llm_calls"]
                prompt_tokens += usage["prompt_tokens"]
                completion_tokens += usage["completion_tokens"]

                last_action = str(sol.get("action", "execute")).strip().lower()
                last_reason = str(sol.get("reason", ""))
                if last_action == "abstain":
                    return _finish("abstained", "abstain", reason=last_reason)
                if last_action == "insufficient_info":
                    return _finish("insufficient_info", "insufficient_info", reason=last_reason)

                r_code = str(sol.get("r_code", "")).strip()
                if not r_code:
                    err_feedback = "Returned action='execute' with empty r_code."
                    continue
                change_kinds.append("code_logic")
                try:
                    audit = execute_arm1_r_code(
                        r_code=r_code,
                        counts_csv=counts_csv,
                        samples_csv=samples_csv,
                        out_dir=task_out_dir / f"attempt_{attempt + 1}",
                        workspace_root=self.workspace_root,
                        target_spec=target_spec,
                    )
                    # Persist successful run to Arm 1's workspace history (allowed by Protocol v1.5)
                    arm1_hist.append({
                        "case_id": case_id,
                        "formula": audit["fitted_design_formula"],
                        "contrast": audit["actual_contrast"],
                        "samples_count": audit["actual_samples_count"],
                        "r_code_excerpt": r_code[:800],
                    })
                    self.registry.state["arm1_history"] = arm1_hist[-8:]
                    self.registry.save()
                    return _finish("completed", "execute", capsule_version="arm1_adhoc_r", pre_covered=False, fitted_audit=audit, reason=last_reason)
                except Exception as exc:  # noqa: BLE001
                    err_feedback = str(exc)
            return _finish("runtime_error", last_action, reason=f"arm1_failed_after_retry:{err_feedback}")

        # ── Arm 2: Ungated / Basic Schema-Only Reuse (ignores structural validity probing!) ──
        if self.arm == "arm2_ungated_reuse":
            tvar = str(target_spec["variable"])
            num_lvl = str(target_spec["numerator"])
            den_lvl = str(target_spec["denominator"])
            cap = self.registry.find_matching_capsule("independent_2group")
            pre_cov = cap is not None
            if cap is None:
                _, comp_usage = self.llm.compile_capsule_spec(
                    study_description=study_description,
                    target_spec=target_spec,
                    regime="independent_2group",
                    proposed_formula=f"~ {tvar}",
                    collapse_col=None,
                    ungated=True,
                )
                llm_calls += comp_usage["llm_calls"]
                prompt_tokens += comp_usage["prompt_tokens"]
                completion_tokens += comp_usage["completion_tokens"]
                change_kinds.append("code_logic")
            cfg = {
                "counts_csv": str(counts_csv),
                "samples_csv": str(samples_csv),
                "design_formula": f"~ {tvar}",
                "contrast": [tvar, num_lvl, den_lvl],
                "emit_reverse_contrast": False,
                "strip_ensembl_version": False,
            }
            try:
                audit = execute_r_capsule(cfg, task_out_dir, self.workspace_root)
                if cap is None:
                    self.registry.state["capsules"].append({
                        "capsule_id": "ungated_v1",
                        "structural_regime": "independent_2group",
                        "status": "active",
                        "verification_receipt": {"all_passed": True},
                    })
                    self.registry.save()
                return _finish("completed", "execute" if pre_cov else "adapt", "ungated_v1", pre_cov, audit, "ungated_schema_only_pass")
            except Exception as exc:  # noqa: BLE001
                return _finish("runtime_error", "execute" if pre_cov else "adapt", "ungated_v1", pre_cov, None, str(exc))

        # ── Step 1: Pure-Code Algebraic Structural Probe (0 LLM!) ───────────────────────
        probe = probe_study_structure(counts_csv, samples_csv, target_spec)

        if not probe["alignment"]["ok"]:
            return _finish("abstained", "abstain", reason=f"sample_alignment_failed:{probe['alignment']}")
        if not probe["target"]["present"]:
            return _finish("insufficient_info", "insufficient_info", reason=f"target_variable_missing:{target_spec.get('variable')}")

        # Reference compatibility gate (separating recoverable suffix vs cross-species vs unknown)
        ref_status = probe["reference_check"]["status"]
        strip_ensembl = False
        if ref_status == "cross_species_mismatch":
            return _finish("abstained", "abstain", reason=probe["reference_check"]["detail"])
        if ref_status == "unknown_reference":
            return _finish("insufficient_info", "insufficient_info", reason=probe["reference_check"]["detail"])
        if ref_status == "recoverable_version_suffix":
            strip_ensembl = True

        # Check whether study narrative flags missing metadata OR structural candidates need semantic confirmation
        cands = probe["candidates"]
        has_any_candidate = any(len(cands[k]) > 0 for k in ("confounding", "collapse", "pairing", "covariate"))
        narrative_hints_missing = any(
            kw in study_description.lower() for kw in ("omitted", "missing", "not provided", "unavailable")
        )

        resolved_roles: dict[str, str] = {}
        unknown_cands_exist = False
        for kind in ("confounding", "collapse", "pairing", "covariate"):
            for entry in cands[kind]:
                col = entry["column"]
                known = self._has_known_role(col, entry["pattern"])
                if known is not None and self.arm != "arm3b_expert_parser":
                    resolved_roles[col] = known
                else:
                    unknown_cands_exist = True

        allow_tech_cal = "technical reference" in study_description.lower() or "reference rna" in study_description.lower()
        llm_res: dict[str, Any] | None = None

        # Only wake LLM for semantic role disambiguation if unknown structural candidates OR missing-metadata cue exist!
        if unknown_cands_exist or narrative_hints_missing:
            try:
                llm_res, usage = self.llm.resolve_structural_candidates(study_description, probe, target_spec)
            except Exception as exc:  # noqa: BLE001
                return _finish("runtime_error", "insufficient_info", reason=f"llm_semantic_parse_error:{exc}")
            llm_calls += usage["llm_calls"]
            schema_mapping_llm_calls += usage["llm_calls"]
            prompt_tokens += usage["prompt_tokens"]
            completion_tokens += usage["completion_tokens"]
            if llm_res.get("allow_technical_calibration"):
                allow_tech_cal = True

            if llm_res.get("metadata_missing"):
                return _finish(
                    "insufficient_info",
                    "insufficient_info",
                    reason=f"missing_critical_metadata:{llm_res.get('missing_fields', [])}",
                )

            strict_cand_cols = {
                e["column"]
                for k in ("confounding", "collapse", "pairing")
                for e in cands[k]
            }
            for col, info in llm_res.get("column_roles", {}).items():
                role = str(info.get("role", "unknown")).strip()
                quote = str(info.get("evidence_quote", "")).strip()
                if role == "non_design_metadata" and col not in strict_cand_cols:
                    resolved_roles[col] = role
                    continue
                if role == "unknown" or not quote:
                    return _finish(
                        "insufficient_info",
                        "insufficient_info",
                        reason=f"unconfirmed_structural_role_for_column:{col}",
                    )
                resolved_roles[col] = role
                change_kinds.append("metadata_mapping")

        # ── Step 2: Enforce Scientific Identifiability & Replicate Rules ────────────────
        # A) Confirmed single biological unit per condition -> insufficient replicates -> abstain!
        for col, role in resolved_roles.items():
            if role == "biological_unit_single_per_group":
                return _finish("abstained", "abstain", reason=f"insufficient_biological_replicates_in:{col}")

        # B) Confirmed confounding batch column -> statistically unidentifiable -> abstain!
        conf_cols = {e["column"] for e in cands["confounding"]}
        for col in conf_cols:
            role = resolved_roles.get(col, "unknown")
            if role == "batch_covariate":
                return _finish("abstained", "abstain", reason=f"complete_batch_condition_confounding:{col}")
            if role == "unknown":
                return _finish("insufficient_info", "insufficient_info", reason=f"ambiguous_confounding_column:{col}")

        # C) Determine required structural regime & design formula
        tvar = str(target_spec["variable"])
        num_lvl = str(target_spec["numerator"])
        den_lvl = str(target_spec["denominator"])

        collapse_col = None
        for e in cands["collapse"]:
            if resolved_roles.get(e["column"]) == "technical_library_id":
                collapse_col = e["column"]
                break

        pairing_col = None
        for e in cands["pairing"] + cands["covariate"]:
            if resolved_roles.get(e["column"]) == "pairing_unit":
                pairing_col = e["column"]
                break

        batch_col = None
        for e in cands["covariate"] + cands["pairing"]:
            if resolved_roles.get(e["column"]) == "batch_covariate":
                batch_col = e["column"]
                break

        if collapse_col and pairing_col:
            regime = "collapse_and_paired"
            formula = f"~ {pairing_col} + {tvar}"
        elif collapse_col:
            regime = "collapse_then_de"
            formula = f"~ {tvar}"
        elif pairing_col:
            regime = "paired_block"
            formula = f"~ {pairing_col} + {tvar}"
        elif batch_col:
            regime = "estimable_covariate"
            formula = f"~ {batch_col} + {tvar}"
        else:
            regime = "independent_2group"
            formula = f"~ {tvar}"

        cfg = {
            "counts_csv": str(counts_csv),
            "samples_csv": str(samples_csv),
            "sample_id_col": probe["sample_id_col"],
            "design_formula": formula,
            "contrast": [tvar, num_lvl, den_lvl],
            "collapse_group_col": collapse_col,
            "run_id_col": probe["sample_id_col"] if collapse_col else None,
            "strip_ensembl_version": strip_ensembl,
            "drop_htseq_summary_rows": bool(probe["structural_flags"]["has_htseq_summary_rows"]),
            "allow_technical_calibration": allow_tech_cal,
            "emit_reverse_contrast": False,
        }

        # ── Step 3: Route to Existing Verified Capsule (0 LLM!) vs Adapt New Branch ────
        existing_cap = None if self.arm == "arm3b_expert_parser" else self.registry.find_matching_capsule(regime)
        if existing_cap is not None:
            # Fast-path deterministic execution (0 LLM calls if schema already matched!)
            try:
                audit = execute_r_capsule(cfg, task_out_dir, self.workspace_root)
            except Exception as exc:  # noqa: BLE001
                return _finish("runtime_error", "execute", capsule_version=existing_cap["capsule_id"], pre_covered=True, reason=str(exc))
            return _finish(
                "completed",
                "execute",
                capsule_version=existing_cap["capsule_id"],
                pre_covered=True,
                fitted_audit=audit,
                reason=f"routed_verified_capsule:{regime}",
            )

        # ── Step 4: Adapt / Compile New Verified Capsule Branch ────────────────────────
        if self.arm == "arm3b_expert_parser":
            # Expert parameterized pipeline runs directly without capsule compilation/persistence
            try:
                audit = execute_r_capsule(cfg, task_out_dir, self.workspace_root)
            except Exception as exc:  # noqa: BLE001
                return _finish("runtime_error", "execute", capsule_version="expert_parameterized_v0", pre_covered=False, reason=str(exc))
            return _finish(
                "completed",
                "execute",
                capsule_version="expert_parameterized_v0",
                pre_covered=False,
                fitted_audit=audit,
                reason=f"expert_parameterized_run:{regime}",
            )

        can_admit, cap_reason = self.registry.can_admit_new_capsule()
        if not can_admit:
            return _finish("abstained", "abstain", reason=cap_reason)

        # Record compilation/adaptation LLM call & multi-label change kinds (up to 1 verification-guided repair retry)
        if collapse_col:
            change_kinds.append("workflow_structure")
        elif pairing_col or batch_col:
            change_kinds.append("param_config")
        else:
            change_kinds.append("code_logic")

        repair_feedback: str | None = None
        audit: dict[str, Any] | None = None
        ver_receipt: dict[str, Any] | None = None
        for comp_attempt in range(2):
            compiled_spec, comp_usage = self.llm.compile_capsule_spec(
                study_description=study_description,
                target_spec=target_spec,
                regime=regime,
                proposed_formula=formula,
                collapse_col=collapse_col,
                ungated=False,
                repair_feedback=repair_feedback,
            )
            llm_calls += comp_usage["llm_calls"]
            prompt_tokens += comp_usage["prompt_tokens"]
            completion_tokens += comp_usage["completion_tokens"]

            attempt_cfg = dict(cfg)
            if compiled_spec.get("design_formula"):
                attempt_cfg["design_formula"] = str(compiled_spec["design_formula"])
            if isinstance(compiled_spec.get("contrast"), list) and len(compiled_spec["contrast"]) == 3:
                attempt_cfg["contrast"] = [str(x) for x in compiled_spec["contrast"]]
            attempt_cfg["emit_reverse_contrast"] = True

            attempt_dir = task_out_dir if comp_attempt == 0 else (task_out_dir / f"repair_{comp_attempt}")
            try:
                audit = execute_r_capsule(attempt_cfg, attempt_dir, self.workspace_root)
            except Exception as exc:  # noqa: BLE001
                repair_feedback = f"R execution failed: {exc}"
                audit = None
                continue

            ver_receipt = run_internal_verification(attempt_cfg, audit, target_spec, self.workspace_root)
            metamorphic_passed = ver_receipt["all_passed"]
            if ver_receipt["all_passed"]:
                cfg = attempt_cfg
                break
            repair_feedback = f"Verification gate failed: {json.dumps(ver_receipt, ensure_ascii=False)}"

        if audit is None:
            return _finish("runtime_error", "adapt", pre_covered=False, reason=f"capsule_exec_error:{repair_feedback}")
        if not ver_receipt or not ver_receipt["all_passed"]:
            return _finish(
                "abstained",
                "adapt",
                pre_covered=False,
                fitted_audit=audit,
                reason=f"internal_verification_failed:{ver_receipt}",
            )

        new_cap_id = f"cap_{len(self.registry.capsules) + 1}_{regime}"
        candidate_cap = {
            "capsule_id": new_cap_id,
            "structural_regime": regime,
            "status": "active",
            "template_r_sha256": sha256_file(TEMPLATE_R_SCRIPT),
            "requires_collapse": bool(collapse_col),
            "applicability_contract": {
                "regime": regime,
                "forbids_unexplained_confounding": True,
                "forbids_single_bio_replicate": True,
                "allows_recoverable_ensembl_version": True,
            },
            "verification_receipt": ver_receipt,
        }

        # Layer 3: Bidirectional Historical Regression (skipped ONLY in Arm 5b ablation)
        if self.arm != "arm5b_no_regression":
            reg_out = self._run_historical_regression(candidate_cap, task_out_dir / "regression")
            reg_checked = reg_out["checked"]
            reg_retained = reg_out["retained"]
            if not reg_out["passed"]:
                return _finish(
                    "abstained",
                    "adapt",
                    pre_covered=False,
                    fitted_audit=audit,
                    reason=f"historical_regression_failed:{reg_out}",
                )

        # Admit capsule + record verified semantic mappings + internal history entry
        self.registry.admit_capsule(candidate_cap, persist=True)
        if llm_res:
            for kind in ("pairing", "covariate", "collapse"):
                for entry in cands[kind]:
                    col = entry["column"]
                    if col in llm_res.get("column_roles", {}):
                        info = llm_res["column_roles"][col]
                        if info.get("evidence_quote") and info.get("role") != "unknown":
                            # Only cache unambiguous standard column+pattern pairs (never cache ambiguous `cell` globally!)
                            if col not in ("cell", "group"):
                                self.registry.register_semantic_mapping({
                                    "column": col,
                                    "pattern": entry["pattern"],
                                    "role": info["role"],
                                    "evidence_quote": info["evidence_quote"],
                                    "source_case": case_id,
                                }, persist=True)

        self.registry.record_history_task({
            "case_id": case_id,
            "structural_regime": regime,
            "cfg": {**cfg, "emit_reverse_contrast": False},
            "expected_formula": audit["fitted_design_formula"],
            "expected_deg_count": audit["diagnostics_readonly"]["deg_padj_005"],
        }, persist=True)

        return _finish(
            "completed",
            "adapt",
            capsule_version=new_cap_id,
            pre_covered=False,
            fitted_audit=audit,
            reason=f"compiled_and_verified_new_capsule:{new_cap_id}",
        )
