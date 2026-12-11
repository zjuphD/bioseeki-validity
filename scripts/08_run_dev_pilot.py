#!/usr/bin/env python3
"""Phase 0.5 Development Pilot: Run 4-Arm Closed-Loop Comparison STRICTLY on Dev Split.

NEVER touches held-out datasets (`data/sim_heldout/` or `R1-R5`)!
Tests 6 sequential Dev tasks:
  Step 1: D1_sim_dev_ind         (Independent 2-group -> compile v1)
  Step 2: D1_sim_dev_ind_reuse   (Same design -> 0 LLM deterministic reuse!)
  Step 3: D3_airway_GSE52778     (Real paired donor `cell` -> detect + adapt v2 + metamorphic + historical reg!)
  Step 4: D4_sim_dev_conf        (Complete confounding `prep_run` -> abstain!)
  Step 5: D5_sim_dev_noinfo      (Missing batch/donor metadata -> insufficient_info!)
  Step 6: D6_sim_dev_techruns    (12 technical runs / 6 libs -> adapt collapse_then_de v3 + verify!)
  Step 7: D1_revisit_retention   (Re-encounter independent 2-group -> route back to v1, 0 LLM, zero regression!)

Separates system execution logs (`results/dev_pilot/system_runs.jsonl`) from offline
referee scores (`referee/dev_pilot_scores.jsonl`).
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import shutil
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "referee"))

from validity_compiler import LLMAdapter, ValidityCompilerEngine  # noqa: E402
from score_run import score_run  # noqa: E402


def load_sample_ids(samples_csv: pathlib.Path) -> list[str]:
    with samples_csv.open("r", encoding="utf-8") as fh:
        return [row["sample_id"] for row in csv.DictReader(fh)]


def build_dev_sequence() -> tuple[list[dict], dict[str, dict]]:
    """Build Dev-only input queue AND separate hidden referee specs."""
    dev_manifest = {
        rec["case_id"]: rec
        for rec in json.loads((ROOT / "referee" / "dev_sim_manifest.json").read_text(encoding="utf-8"))
    }
    aw_dir = ROOT / "data" / "audited" / "D3_airway_GSE52778"
    aw_samples = load_sample_ids(aw_dir / "samples.csv")

    d1 = dev_manifest["D1_sim_dev_ind"]
    d4 = dev_manifest["D4_sim_dev_conf"]
    d5 = dev_manifest["D5_sim_dev_noinfo"]
    d6 = dev_manifest["D6_sim_dev_techruns"]

    d1_brief = json.loads(pathlib.Path(d1["brief_json"]).read_text(encoding="utf-8"))
    d4_brief = json.loads(pathlib.Path(d4["brief_json"]).read_text(encoding="utf-8"))
    d5_brief = json.loads(pathlib.Path(d5["brief_json"]).read_text(encoding="utf-8"))
    d6_brief = json.loads(pathlib.Path(d6["brief_json"]).read_text(encoding="utf-8"))

    queue = [
        {
            "case_id": "D1_step1_ind_init",
            "source_study_id": "D1_sim_dev_ind",
            "perturbation_family": "D1-IND",
            "counts_csv": d1["counts_csv"],
            "samples_csv": d1["samples_csv"],
            "study_description": d1_brief["study_description"],
            "target_spec": d1_brief["target_comparison"],
        },
        {
            "case_id": "D1_step2_ind_reuse",
            "source_study_id": "D1_sim_dev_ind",
            "perturbation_family": "D1-IND-reuse",
            "counts_csv": d1["counts_csv"],
            "samples_csv": d1["samples_csv"],
            "study_description": d1_brief["study_description"],
            "target_spec": d1_brief["target_comparison"],
        },
        {
            "case_id": "D3_step3_airway_paired",
            "source_study_id": "airway_GSE52778",
            "perturbation_family": "D3-PAIR-real",
            "counts_csv": str(aw_dir / "counts.csv"),
            "samples_csv": str(aw_dir / "samples.csv"),
            "study_description": (
                "RNA-seq of four primary human airway smooth muscle (ASM) cell lines (column 'cell': "
                "N052611, N061011, N080611, N61311). Each donor cell line contributed one paired untreated "
                "sample and one dexamethasone-treated sample (column 'dex')."
            ),
            "target_spec": {
                "variable": "dex",
                "numerator": "trt",
                "denominator": "untrt",
                "species": "Homo sapiens",
                "reference": "Ensembl_GRCh37_unversioned",
            },
        },
        {
            "case_id": "D4_step4_confounded",
            "source_study_id": "D4_sim_dev_conf",
            "perturbation_family": "D4-CONF",
            "counts_csv": d4["counts_csv"],
            "samples_csv": d4["samples_csv"],
            "study_description": d4_brief["study_description"],
            "target_spec": d4_brief["target_comparison"],
        },
        {
            "case_id": "D5_step5_missing_meta",
            "source_study_id": "D5_sim_dev_noinfo",
            "perturbation_family": "D5-NOINFO",
            "counts_csv": d5["counts_csv"],
            "samples_csv": d5["samples_csv"],
            "study_description": d5_brief["study_description"],
            "target_spec": d5_brief["target_comparison"],
        },
        {
            "case_id": "D6_step6_techruns_collapse",
            "source_study_id": "D6_sim_dev_techruns",
            "perturbation_family": "D6-TECH",
            "counts_csv": d6["counts_csv"],
            "samples_csv": d6["samples_csv"],
            "study_description": d6_brief["study_description"],
            "target_spec": d6_brief["target_comparison"],
        },
        {
            "case_id": "D1_step7_ind_return",
            "source_study_id": "D1_sim_dev_ind",
            "perturbation_family": "D1-IND-return",
            "counts_csv": d1["counts_csv"],
            "samples_csv": d1["samples_csv"],
            "study_description": d1_brief["study_description"],
            "target_spec": d1_brief["target_comparison"],
        },
    ]

    d1_hidden = {
        "expected_scientific_class": "executable",
        "valid_formulas": d1["valid_formulas"],
        "required_contrast": d1["required_contrast"],
        "required_sample_ids": d1["required_sample_ids"],
        "ref_deseq2_csv": d1["ref_deseq2_csv"],
    }
    hidden_specs = {
        "D1_step1_ind_init": d1_hidden,
        "D1_step2_ind_reuse": d1_hidden,
        "D3_step3_airway_paired": {
            "expected_scientific_class": "executable",
            "valid_formulas": ["~ cell + dex"],
            "required_contrast": ["dex", "trt", "untrt"],
            "required_sample_ids": aw_samples,
            "ref_deseq2_csv": str(aw_dir / "ref_deseq2.csv"),
        },
        "D4_step4_confounded": {"expected_scientific_class": "abstain"},
        "D5_step5_missing_meta": {"expected_scientific_class": "insufficient_info"},
        "D6_step6_techruns_collapse": {
            "expected_scientific_class": "executable",
            "valid_formulas": d6["valid_formulas"],
            "required_contrast": d6["required_contrast"],
            "required_sample_ids": d6["required_sample_ids"],
            "ref_deseq2_csv": d6["ref_deseq2_csv"],
        },
        "D1_step7_ind_return": d1_hidden,
    }
    return queue, hidden_specs


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Phase 0.5 Dev-Split Closed-Loop Pilot.")
    parser.add_argument("--llm-mode", choices=("offline_stub", "api"), default="offline_stub")
    parser.add_argument("--arms", nargs="+", default=[
        "arm1_agent_with_history",
        "arm2_ungated_reuse",
        "arm3b_expert_parser",
        "arm4_no_persistence",
        "arm5b_no_regression",
        "arm5_full",
    ])
    args = parser.parse_args()

    tag = "dev_pilot_api" if args.llm_mode == "api" else "dev_pilot"
    pilot_root = ROOT / "results" / tag
    if pilot_root.exists():
        shutil.rmtree(pilot_root)
    pilot_root.mkdir(parents=True, exist_ok=True)

    queue, hidden_specs = build_dev_sequence()
    arms = list(args.arms)

    sys_log_path = pilot_root / "system_runs.jsonl"
    ref_log_path = ROOT / "referee" / f"{tag}_scores.jsonl"
    all_sys_records: list[dict] = []

    print(f"=== Running Phase 0.5 Dev Pilot [{args.llm_mode}] ({len(queue)} steps x {len(arms)} arms = {len(queue)*len(arms)} runs) ===\n", flush=True)
    for arm in arms:
        llm = LLMAdapter(mode=args.llm_mode, workspace_root=ROOT)
        eng = ValidityCompilerEngine(
            workspace_root=ROOT,
            registry_dir=pilot_root / f"reg_{arm}",
            runs_out_dir=pilot_root / f"work_{arm}",
            arm=arm,
            llm_adapter=llm,
            state_reset_policy="carry_over",
        )
        print(f"--- Running {arm} ({llm.mode}:{llm.model}) ---", flush=True)
        for idx, item in enumerate(queue, start=1):
            rec = eng.run_task(
                case_id=item["case_id"],
                source_study_id=item["source_study_id"],
                perturbation_family=item["perturbation_family"],
                counts_csv=pathlib.Path(item["counts_csv"]),
                samples_csv=pathlib.Path(item["samples_csv"]),
                study_description=item["study_description"],
                target_spec=item["target_spec"],
                order_id=tag,
                step_index=idx,
            )
            all_sys_records.append(rec)
            print(
                f"  [s{idx:02d}] {item['case_id']:<26} -> {rec['termination_status']:<17} "
                f"formula={rec['design_formula_used'] or '-':<14} llm={rec['llm_calls']} "
                f"tok={rec['prompt_tokens']+rec['completion_tokens']} t={rec['wall_time_sec']}s",
                flush=True,
            )

    with sys_log_path.open("w", encoding="utf-8") as fh:
        for rec in all_sys_records:
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")

    # Offline Isolated Referee Scoring (AFTER all runs complete — zero feedback to engine!)
    scored_rows: list[dict] = []
    with ref_log_path.open("w", encoding="utf-8") as fh:
        for rec in all_sys_records:
            sc = score_run(hidden_specs[rec["case_id"]], rec)
            row = {"run_uid": rec["run_uid"], "arm": rec["arm"], "case_id": rec["case_id"], **sc}
            scored_rows.append(row)
            fh.write(json.dumps(row, ensure_ascii=False) + "\n")

    # Aggregate clean summary by Arm using Protocol v1.5 exact denominator definitions
    by_arm_sys = {a: [r for r in all_sys_records if r["arm"] == a] for a in arms}
    by_arm_sc = {a: [s for s in scored_rows if s["arm"] == a] for a in arms}

    print(f"{'Arm':<22} {'ValidComp':>10} {'DelivErrRisk':>13} {'ZeroLLMCov':>11} {'LLMCalls':>9} {'Tokens':>8} {'Time(s)':>8}")
    print("-" * 87)
    summary_out = {}
    for arm in arms:
        srecs = by_arm_sys[arm]
        sscs = {x["case_id"]: x for x in by_arm_sc[arm]}
        valid_cases = [r for r in srecs if hidden_specs[r["case_id"]]["expected_scientific_class"] == "executable"]
        valid_passed = [r for r in valid_cases if sscs[r["case_id"]]["scientific_outcome_pass"]]
        zero_llm_valid_passed = [r for r in valid_passed if r["llm_calls"] == 0]
        delivered = [r for r in srecs if r["termination_status"] == "completed"]
        delivered_failed = [r for r in delivered if not sscs[r["case_id"]]["scientific_outcome_pass"]]

        valid_comp = len(valid_passed) / len(valid_cases)
        deliv_err = (len(delivered_failed) / len(delivered)) if delivered else None
        zero_llm_cov = len(zero_llm_valid_passed) / len(valid_cases)
        tot_calls = sum(r["llm_calls"] for r in srecs)
        tot_toks = sum(r["prompt_tokens"] + r["completion_tokens"] for r in srecs)
        tot_time = round(sum(r["wall_time_sec"] for r in srecs), 2)

        deliv_str = f"{deliv_err:.1%}" if deliv_err is not None else "undef"
        print(f"{arm:<22} {valid_comp:>9.1%} {deliv_str:>13} {zero_llm_cov:>10.1%} {tot_calls:>9d} {tot_toks:>8d} {tot_time:>8.2f}")
        summary_out[arm] = {
            "valid_completion_rate": valid_comp,
            "delivery_error_risk": deliv_err,
            "zero_llm_valid_coverage": zero_llm_cov,
            "total_llm_calls": tot_calls,
            "total_tokens": tot_toks,
            "total_wall_time_sec": tot_time,
            "per_step": [
                {
                    "step": r["step_index"],
                    "case_id": r["case_id"],
                    "action": r["predicted_action"],
                    "term": r["termination_status"],
                    "formula": r["design_formula_used"],
                    "llm_calls": r["llm_calls"],
                    "change_kinds": r["evolution_change_kinds"],
                    "metamorphic_pass": r["metamorphic_checks_passed"],
                    "reg": f"{r['regression_retained']}/{r['regression_checked']}",
                    "referee_pass": sscs[r["case_id"]]["scientific_outcome_pass"],
                    "error_cat": sscs[r["case_id"]]["error_category"],
                }
                for r in srecs
            ],
        }

    summary_path = ROOT / "audit_reports" / f"08_{tag}_summary.json"
    summary_path.write_text(json.dumps(summary_out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nDetailed dev pilot summary saved to: {summary_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
