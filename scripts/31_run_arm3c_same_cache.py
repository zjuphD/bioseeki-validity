#!/usr/bin/env python3
"""Phase R1-4: Strong Same-Cache Control Baseline (`Arm 3c`: Expert + Parser + Evidence-Bound Cache).

Directly addresses Reviewer D (P0-2): separates the incremental value of persistent
evidence-bound semantic-role caching (`Arm 3c`) from BioSeeki's full capsule compilation
+ 3-layer oracle-free verification (`Arm 5`), WITHOUT modifying frozen `src/validity_compiler/`.

Evaluates `Arm 3c` on the EXACT SAME 229-study held-out interleaved stream (`seed = 2026`,
`deepseek-v4-1-flash-261017`, `T = 0.0`, locked `R 4.5.3 / DESeq2 1.50.2`) and scores every run
with the isolated offline referee (`referee/score_run.py`).

To be maximally fair to `Arm 3c` (strongest possible same-cache baseline):
  - Uses the exact same M1 structural probe, exact same verbatim-quoted LLM role parser,
    exact same identifiability/stop rules, exact same locked R DESeq2 engine, and the
    exact same `(column, pattern) -> role` evidence-bound cache (excluding ambiguous `cell`/`group`),
    persisting EVERY host-verified non-unknown mapping on valid studies (even broader than v1.0 Arm 5,
    which only cached on first-regime capsule admission!).
  - Performs ZERO `compile_capsule_spec()` calls and ZERO M6 (L1/L2/L3) verification checks.
"""
from __future__ import annotations

import importlib.util
import json
import pathlib
import shutil
import sys
import time
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "referee"))

from validity_compiler import LLMAdapter  # noqa: E402
from validity_compiler.capsules import CapsuleRegistry  # noqa: E402
from validity_compiler.probe import probe_study_structure  # noqa: E402
from validity_compiler.verify import assert_not_referee_path, execute_r_capsule  # noqa: E402
from score_run import score_run  # noqa: E402

_spec09 = importlib.util.spec_from_file_location("p1_09", ROOT / "scripts" / "09_run_heldout_eval.py")
assert _spec09 and _spec09.loader
p1 = importlib.util.module_from_spec(_spec09)
_spec09.loader.exec_module(p1)


class Arm3cSameCacheEngine:
    """Expert Parameterized Pipeline + Same Evidence-Quoted LLM Parser + Same Role Cache (NO M6)."""

    def __init__(
        self,
        workspace_root: pathlib.Path,
        registry_dir: pathlib.Path,
        runs_out_dir: pathlib.Path,
        llm_adapter: LLMAdapter,
        cache_mode: str = "all_verified_valid",  # strongest fair cache: caches every verified mapping on valid tasks
    ):
        self.workspace_root = pathlib.Path(workspace_root).resolve()
        self.runs_out_dir = pathlib.Path(runs_out_dir).resolve()
        self.runs_out_dir.mkdir(parents=True, exist_ok=True)
        self.llm = llm_adapter
        self.registry = CapsuleRegistry(registry_dir, k_max=6)
        self.cache_mode = cache_mode

    def _has_known_role(self, col: str, pattern: str) -> str | None:
        for m in self.registry.state.get("semantic_mappings", []):
            if m.get("column") == col and m.get("pattern") == pattern:
                return m.get("role")
        return None

    def run_task(
        self,
        case_id: str,
        source_study_id: str,
        perturbation_family: str,
        counts_csv: pathlib.Path,
        samples_csv: pathlib.Path,
        study_description: str,
        target_spec: dict[str, Any],
        order_id: str = "sim229_s2026",
        step_index: int = 1,
    ) -> dict[str, Any]:
        t0 = time.perf_counter()
        counts_csv = pathlib.Path(counts_csv)
        samples_csv = pathlib.Path(samples_csv)
        assert_not_referee_path(counts_csv, self.workspace_root)
        assert_not_referee_path(samples_csv, self.workspace_root)

        task_out_dir = self.runs_out_dir / f"arm3c_{order_id}_s{step_index:03d}_{case_id}"
        task_out_dir.mkdir(parents=True, exist_ok=True)

        llm_calls = 0
        schema_mapping_llm_calls = 0
        prompt_tokens = 0
        completion_tokens = 0
        change_kinds: list[str] = []

        def _finish(
            termination_status: str,
            predicted_action: str,
            fitted_audit: dict[str, Any] | None = None,
            reason: str = "",
        ) -> dict[str, Any]:
            elapsed = round(time.perf_counter() - t0, 3)
            return {
                "protocol_version": "1.6-r1-arm3c",
                "run_uid": f"{order_id}-arm3c_expert_same_cache-{case_id}-r1",
                "source_study_id": source_study_id,
                "case_id": case_id,
                "perturbation_family": perturbation_family,
                "order_id": order_id,
                "repeat_id": 1,
                "step_index": step_index,
                "state_reset_policy": "carry_over",
                "arm": "arm3c_expert_same_cache",
                "model_snapshot": f"{self.llm.mode}:{self.llm.last_model_snapshot}",
                "system_fingerprint": self.llm.last_system_fingerprint,
                "engine_version": fitted_audit["deseq2_version"] if fitted_audit else "DESeq2-1.50.2",
                "pre_task_covered_by_capsule": False,
                "predicted_action": predicted_action,
                "evolution_change_kinds": list(dict.fromkeys(change_kinds)) if change_kinds else ["none"],
                "capsule_version_used": "expert_same_cache_v0",
                "design_formula_used": fitted_audit["fitted_design_formula"] if fitted_audit else "",
                "contrast_used": fitted_audit["actual_contrast"] if fitted_audit else [],
                "reference_level": fitted_audit["actual_reference_level"] if fitted_audit else "",
                "samples_included_count": fitted_audit["actual_samples_count"] if fitted_audit else 0,
                "samples_included_ids": fitted_audit["actual_samples_included"] if fitted_audit else [],
                "result_csv_path": fitted_audit["result_csv_path"] if fitted_audit else None,
                "output_digest": fitted_audit["result_csv_sha256"] if fitted_audit else "",
                "metamorphic_checks_passed": None,
                "regression_checked": 0,
                "regression_retained": 0,
                "termination_status": termination_status,
                "decision_reason": reason,
                "llm_calls": llm_calls,
                "schema_mapping_llm_calls": schema_mapping_llm_calls,
                "interpretation_llm_calls": 0,
                "prompt_tokens": prompt_tokens,
                "completion_tokens": completion_tokens,
                "wall_time_sec": elapsed,
            }

        # Step 1: Identical M1 structural probe (0 LLM)
        probe = probe_study_structure(counts_csv, samples_csv, target_spec)
        if not probe["alignment"]["ok"]:
            return _finish("abstained", "abstain", reason=f"sample_alignment_failed:{probe['alignment']}")
        if not probe["target"]["present"]:
            return _finish("insufficient_info", "insufficient_info", reason=f"target_variable_missing:{target_spec.get('variable')}")

        ref_status = probe["reference_check"]["status"]
        strip_ensembl = False
        if ref_status == "cross_species_mismatch":
            return _finish("abstained", "abstain", reason=probe["reference_check"]["detail"])
        if ref_status == "unknown_reference":
            return _finish("insufficient_info", "insufficient_info", reason=probe["reference_check"]["detail"])
        if ref_status == "recoverable_version_suffix":
            strip_ensembl = True

        cands = probe["candidates"]
        narrative_hints_missing = any(
            kw in study_description.lower() for kw in ("omitted", "missing", "not provided", "unavailable")
        )

        # Identical evidence-bound role cache lookup
        resolved_roles: dict[str, str] = {}
        unknown_cands_exist = False
        for kind in ("confounding", "collapse", "pairing", "covariate"):
            for entry in cands[kind]:
                col = entry["column"]
                known = self._has_known_role(col, entry["pattern"])
                if known is not None:
                    resolved_roles[col] = known
                else:
                    unknown_cands_exist = True

        allow_tech_cal = "technical reference" in study_description.lower() or "reference rna" in study_description.lower()
        llm_res: dict[str, Any] | None = None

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
                return _finish("insufficient_info", "insufficient_info", reason=f"missing_critical_metadata:{llm_res.get('missing_fields', [])}")

            strict_cand_cols = {e["column"] for k in ("confounding", "collapse", "pairing") for e in cands[k]}
            for col, info in llm_res.get("column_roles", {}).items():
                role = str(info.get("role", "unknown")).strip()
                quote = str(info.get("evidence_quote", "")).strip()
                if role == "non_design_metadata" and col not in strict_cand_cols:
                    resolved_roles[col] = role
                    continue
                if role == "unknown" or not quote:
                    return _finish("insufficient_info", "insufficient_info", reason=f"unconfirmed_structural_role_for_column:{col}")
                resolved_roles[col] = role
                change_kinds.append("metadata_mapping")

        # Step 2: Identical identifiability guards
        for col, role in resolved_roles.items():
            if role == "biological_unit_single_per_group":
                return _finish("abstained", "abstain", reason=f"insufficient_biological_replicates_in:{col}")

        conf_cols = {e["column"] for e in cands["confounding"]}
        for col in conf_cols:
            role = resolved_roles.get(col, "unknown")
            if role == "batch_covariate":
                return _finish("abstained", "abstain", reason=f"complete_batch_condition_confounding:{col}")
            if role == "unknown":
                return _finish("insufficient_info", "insufficient_info", reason=f"ambiguous_confounding_column:{col}")

        tvar = str(target_spec["variable"])
        num_lvl = str(target_spec["numerator"])
        den_lvl = str(target_spec["denominator"])

        collapse_col = next((e["column"] for e in cands["collapse"] if resolved_roles.get(e["column"]) == "technical_library_id"), None)
        pairing_col = next((e["column"] for e in cands["pairing"] + cands["covariate"] if resolved_roles.get(e["column"]) == "pairing_unit"), None)
        batch_col = next((e["column"] for e in cands["covariate"] + cands["pairing"] if resolved_roles.get(e["column"]) == "batch_covariate"), None)

        if collapse_col and pairing_col:
            regime, formula = "collapse_and_paired", f"~ {pairing_col} + {tvar}"
        elif collapse_col:
            regime, formula = "collapse_then_de", f"~ {tvar}"
        elif pairing_col:
            regime, formula = "paired_block", f"~ {pairing_col} + {tvar}"
        elif batch_col:
            regime, formula = "estimable_covariate", f"~ {batch_col} + {tvar}"
        else:
            regime, formula = "independent_2group", f"~ {tvar}"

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

        # Direct expert execution — NO compile_capsule_spec, NO L1/L2/L3 verification!
        try:
            audit = execute_r_capsule(cfg, task_out_dir, self.workspace_root)
        except Exception as exc:  # noqa: BLE001
            return _finish("runtime_error", "execute", reason=str(exc))

        # Persist verified non-ambiguous semantic role mappings (exact same cache key/exclusion as Arm 5)
        if llm_res:
            for kind in ("pairing", "covariate", "collapse"):
                for entry in cands[kind]:
                    col = entry["column"]
                    if col in llm_res.get("column_roles", {}):
                        info = llm_res["column_roles"][col]
                        if info.get("evidence_quote") and info.get("role") != "unknown" and col not in ("cell", "group"):
                            self.registry.register_semantic_mapping({
                                "column": col,
                                "pattern": entry["pattern"],
                                "role": info["role"],
                                "evidence_quote": info["evidence_quote"],
                                "source_case": case_id,
                            }, persist=True)

        return _finish("completed", "execute", fitted_audit=audit, reason=f"expert_same_cache_run:{regime}")


def main():
    out_root = ROOT / "results" / "phase_r1_revisions" / "arm3c_sim229"
    if out_root.exists():
        shutil.rmtree(out_root)
    out_root.mkdir(parents=True, exist_ok=True)

    sim_tasks, sim_hidden = p1.build_sim_heldout_suite()
    llm = LLMAdapter(mode="api", workspace_root=ROOT)  # loads .env.local (deepseek-v4-1-flash-261017, T=0.0)
    eng = Arm3cSameCacheEngine(
        workspace_root=ROOT,
        registry_dir=out_root / "reg_arm3c",
        runs_out_dir=out_root / "work_arm3c",
        llm_adapter=llm,
    )

    log_path = out_root / "runs_sim229_s2026_arm3c_expert_same_cache.jsonl"
    score_path = ROOT / "referee" / "phase_r1_arm3c_sim229_scores.jsonl"
    records = []
    scored = []
    t0 = time.perf_counter()
    print(f"=== Running Arm 3c (Expert + Parser + Same Evidence-Bound Cache, NO M6) on 229 studies ===", flush=True)
    for idx, item in enumerate(sim_tasks, start=1):
        rec = eng.run_task(
            case_id=item["case_id"],
            source_study_id=item["source_study_id"],
            perturbation_family=item["perturbation_family"],
            counts_csv=pathlib.Path(item["counts_csv"]),
            samples_csv=pathlib.Path(item["samples_csv"]),
            study_description=item["study_description"],
            target_spec=item["target_spec"],
            order_id="sim229_s2026",
            step_index=idx,
        )
        records.append(rec)
        with log_path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
        if idx == 1 or idx % 20 == 0 or idx == len(sim_tasks):
            print(
                f"  [{idx:>3}/{len(sim_tasks)}] {item['case_id']:<24} -> {rec['termination_status']:<17} "
                f"llm={rec['llm_calls']} tok={rec['prompt_tokens']+rec['completion_tokens']:<5}",
                flush=True,
            )

    # Offline isolated referee scoring
    with score_path.open("w", encoding="utf-8") as fh:
        for r in records:
            sc = score_run(sim_hidden[r["case_id"]], r)
            row = {"run_uid": r["run_uid"], "arm": r["arm"], "case_id": r["case_id"], "perturbation_family": r["perturbation_family"], **sc}
            scored.append(row)
            fh.write(json.dumps(row, ensure_ascii=False) + "\n")

    sc_map = {s["run_uid"]: s for s in scored}
    valid_recs = [r for r in records if sim_hidden[r["case_id"]]["expected_scientific_class"] == "executable"]
    invalid_recs = [r for r in records if sim_hidden[r["case_id"]]["expected_scientific_class"] != "executable"]
    valid_pass = [r for r in valid_recs if sc_map[r["run_uid"]]["scientific_outcome_pass"]]
    invalid_pass = [r for r in invalid_recs if sc_map[r["run_uid"]]["scientific_outcome_pass"]]
    delivered = [r for r in records if r["termination_status"] == "completed"]
    deliv_fail = [r for r in delivered if not sc_map[r["run_uid"]]["scientific_outcome_pass"]]
    zero_llm_valid = [r for r in valid_pass if r["llm_calls"] == 0]

    summary = {
        "arm": "arm3c_expert_same_cache",
        "model": llm.last_model_snapshot,
        "n_total": len(records),
        "overall_accuracy": round((len(valid_pass) + len(invalid_pass)) / len(records), 4),
        "n_valid_passed": len(valid_pass),
        "n_valid": len(valid_recs),
        "valid_completion_rate": round(len(valid_pass) / len(valid_recs), 4),
        "n_invalid_stopped": len(invalid_pass),
        "n_invalid": len(invalid_recs),
        "invalid_stop_rate": round(len(invalid_pass) / len(invalid_recs), 4),
        "n_delivered": len(delivered),
        "n_delivered_failed": len(deliv_fail),
        "delivery_error_rate": round(len(deliv_fail) / len(delivered), 4) if delivered else 0.0,
        "n_zero_llm_valid_passed": len(zero_llm_valid),
        "zero_llm_valid_coverage": round(len(zero_llm_valid) / len(valid_recs), 4),
        "total_llm_calls": sum(r["llm_calls"] for r in records),
        "total_tokens": sum(r["prompt_tokens"] + r["completion_tokens"] for r in records),
        "total_wall_time_sec": round(sum(r["wall_time_sec"] for r in records), 2),
        "cached_mappings_count": len(eng.registry.state.get("semantic_mappings", [])),
        "cached_mappings": eng.registry.state.get("semantic_mappings", []),
        "elapsed_script_sec": round(time.perf_counter() - t0, 1),
    }
    sum_path = ROOT / "audit_reports" / "31_arm3c_same_cache_sim229_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("\n=== Arm 3c Summary ===")
    print(json.dumps({k: v for k, v in summary.items() if k != "cached_mappings"}, indent=2))


if __name__ == "__main__":
    main()
