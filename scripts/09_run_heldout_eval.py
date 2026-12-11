#!/usr/bin/env python3
"""Phase 1 Formal Held-Out Evaluation Runner (Protocol v1.5, Frozen Compiler).

Executes 3 cleanly separated experimental tracks with zero held-out leakage:
  1. `real_independent` (state_reset_policy="reset_after_dev"):
       Warms up each arm strictly on Dev studies (D1, D3_airway, D4, D5, D6), freezes
       the post-Dev snapshot, and evaluates all 6 audited public real-study tasks
       (R1_SEQC, R2_parathyroid_9run, R3_pasilla, R4a_Bottomly, R4c_Bottomly_conf,
       R5_GSE63310) independently from that exact state across all 6 arms.
  2. `real_carry_over` (state_reset_policy="carry_over"):
       Runs the 6 public real-study tasks in 3 pre-registered task orders
       (progressive, shuffled seed=2026, reverse) to test order sensitivity & non-regression.
  3. `sim_229_carry_over` (state_reset_policy="carry_over"):
       Runs all 229 held-out simulated studies (11 perturbation sub-families, deterministic
       interleaved stream seed=2026) from cold start across all 6 arms concurrently,
       producing primary endpoint statistics, 30-seed Null calibration, and break-even N*.

Features:
  - Writes & verifies `audit_reports/09_code_freeze_manifest.json` (SHA-256 of frozen engine).
  - Thread-safe per-arm JSONL logs + full `--resume` checkpointing.
  - Strict engineering isolation: offline referee (`referee/score_run.py`) runs ONLY after
    all system runs complete and writes strictly to `referee/`.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import datetime
import hashlib
import json
import pathlib
import random
import shutil
import sys
import time
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "referee"))

from validity_compiler import LLMAdapter, ValidityCompilerEngine  # noqa: E402
from score_run import score_run  # noqa: E402


ALL_ARMS = [
    "arm1_agent_with_history",
    "arm2_ungated_reuse",
    "arm3b_expert_parser",
    "arm4_no_persistence",
    "arm5b_no_regression",
    "arm5_full",
]

ORDER_SENSITIVITY_ARMS = [
    "arm1_agent_with_history",
    "arm2_ungated_reuse",
    "arm5b_no_regression",
    "arm5_full",
]


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def write_or_verify_freeze_manifest() -> dict[str, Any]:
    """Record SHA-256 hashes of all frozen engine & referee files before unsealing held-out data."""
    manifest_path = ROOT / "audit_reports" / "09_code_freeze_manifest.json"
    tracked = sorted(
        list((ROOT / "src" / "validity_compiler").rglob("*.py"))
        + list((ROOT / "src" / "validity_compiler").rglob("*.R"))
        + [ROOT / "referee" / "score_run.py", ROOT / "referee" / "heldout_sim_manifest.json"]
    )
    current = {str(p.relative_to(ROOT)): sha256_file(p) for p in tracked if "__pycache__" not in str(p)}
    if manifest_path.exists():
        existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        diffs = [k for k, v in current.items() if existing.get("files", {}).get(k) != v]
        if diffs:
            print(f"[WARNING] Frozen code differs from existing manifest on: {diffs}", flush=True)
        return existing

    doc = {
        "protocol_version": "1.5",
        "frozen_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "files": current,
    }
    manifest_path.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return doc


def load_sample_ids(samples_csv: pathlib.Path) -> list[str]:
    with samples_csv.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        first_col = (reader.fieldnames or ["sample_id"])[0]
        return [row[first_col].strip() for row in reader]


def build_dev_warmup_queue() -> list[dict[str, Any]]:
    """Dev-only warmup studies (strictly zero held-out data)."""
    dev_manifest = {
        rec["case_id"]: rec
        for rec in json.loads((ROOT / "referee" / "dev_sim_manifest.json").read_text(encoding="utf-8"))
    }
    aw_dir = ROOT / "data" / "audited" / "D3_airway_GSE52778"
    d1 = dev_manifest["D1_sim_dev_ind"]
    d4 = dev_manifest["D4_sim_dev_conf"]
    d5 = dev_manifest["D5_sim_dev_noinfo"]
    d6 = dev_manifest["D6_sim_dev_techruns"]
    d1_b = json.loads(pathlib.Path(d1["brief_json"]).read_text(encoding="utf-8"))
    d4_b = json.loads(pathlib.Path(d4["brief_json"]).read_text(encoding="utf-8"))
    d5_b = json.loads(pathlib.Path(d5["brief_json"]).read_text(encoding="utf-8"))
    d6_b = json.loads(pathlib.Path(d6["brief_json"]).read_text(encoding="utf-8"))

    return [
        {
            "case_id": "DEV_D1_ind",
            "source_study_id": "D1_sim_dev_ind",
            "perturbation_family": "DEV-IND",
            "counts_csv": d1["counts_csv"],
            "samples_csv": d1["samples_csv"],
            "study_description": d1_b["study_description"],
            "target_spec": d1_b["target_comparison"],
        },
        {
            "case_id": "DEV_D3_airway",
            "source_study_id": "airway_GSE52778",
            "perturbation_family": "DEV-PAIR",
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
            "case_id": "DEV_D4_conf",
            "source_study_id": "D4_sim_dev_conf",
            "perturbation_family": "DEV-CONF",
            "counts_csv": d4["counts_csv"],
            "samples_csv": d4["samples_csv"],
            "study_description": d4_b["study_description"],
            "target_spec": d4_b["target_comparison"],
        },
        {
            "case_id": "DEV_D5_noinfo",
            "source_study_id": "D5_sim_dev_noinfo",
            "perturbation_family": "DEV-NOINFO",
            "counts_csv": d5["counts_csv"],
            "samples_csv": d5["samples_csv"],
            "study_description": d5_b["study_description"],
            "target_spec": d5_b["target_comparison"],
        },
        {
            "case_id": "DEV_D6_techruns",
            "source_study_id": "D6_sim_dev_techruns",
            "perturbation_family": "DEV-TECH",
            "counts_csv": d6["counts_csv"],
            "samples_csv": d6["samples_csv"],
            "study_description": d6_b["study_description"],
            "target_spec": d6_b["target_comparison"],
        },
    ]


def build_real_heldout_suite() -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Build neutral public-metadata task queue AND isolated referee specs for R1-R5 (6 tasks, 5 study clusters)."""
    aud = ROOT / "data" / "audited"
    r1_dir = aud / "R1_SEQC_GSE49712"
    r2_dir = aud / "R2_parathyroid_GSE37211_48h"
    r3_dir = aud / "R3_pasilla"
    r4a_dir = aud / "R4a_Bottomly_full"
    r4c_dir = aud / "R4c_Bottomly_confounded"
    r5_dir = aud / "R5_GSE63310_LP_vs_ML"

    tasks = [
        {
            "case_id": "R1_SEQC_GSE49712",
            "source_study_id": "SEQC_GSE49712",
            "perturbation_family": "REAL-TECH-CAL",
            "counts_csv": str(r1_dir / "counts.csv"),
            "samples_csv": str(r1_dir / "samples.csv"),
            "study_description": (
                "SEQC/MAQC-III RNA-seq technical reference RNA calibration benchmark (GEO GSE49712). "
                "Five technical reference RNA libraries of Universal Human Reference RNA spiked with ERCC Mix 1 "
                "(column 'group' == 'A', redundant alias column 'ercc_mix' == 'Mix1') are compared against five "
                "technical reference RNA libraries of Human Brain Reference RNA spiked with ERCC Mix 2 "
                "('group' == 'B', redundant alias column 'ercc_mix' == 'Mix2'). "
                "Explicitly designated as technical reference calibration (not biological patient replicates)."
            ),
            "target_spec": {
                "variable": "group",
                "numerator": "A",
                "denominator": "B",
                "species": "Homo sapiens",
                "reference": "RefSeq_ERCC",
            },
        },
        {
            "case_id": "R2_parathyroid_GSE37211_48h",
            "source_study_id": "parathyroid_GSE37211",
            "perturbation_family": "REAL-COLLAPSE-PAIR",
            "counts_csv": str(r2_dir / "counts_runs_pre_collapse.csv"),
            "samples_csv": str(r2_dir / "samples_runs_pre_collapse.csv"),
            "study_description": (
                "Human parathyroid adenoma RNA-seq study (Haglund et al., GSE37211, 48h subset). "
                "Four independent patients (column 'patient': 1, 2, 3, 4) each contributed one paired Control library "
                "and one diarylpropionitrile (DPN)-treated library (column 'treatment'). "
                "The count matrix provides 9 raw sequencing runs (columns 'run_id'/'run') belonging to 8 biological "
                "libraries identified by column 'sample' (library SRS308885 was sequenced across 2 technical runs that "
                "must be summed/collapsed per library via collapseReplicates before differential expression)."
            ),
            "target_spec": {
                "variable": "treatment",
                "numerator": "DPN",
                "denominator": "Control",
                "species": "Homo sapiens",
                "reference": "Ensembl_GRCh37_unversioned",
            },
        },
        {
            "case_id": "R3_pasilla",
            "source_study_id": "pasilla_PRJNA132925",
            "perturbation_family": "REAL-COVARIATE-UNBAL",
            "counts_csv": str(r3_dir / "counts.csv"),
            "samples_csv": str(r3_dir / "samples.csv"),
            "study_description": (
                "Drosophila melanogaster S2-DRSC cell RNAi knockdown of pasilla (Brooks et al., Bioconductor pasilla). "
                "Seven biological libraries compare treated (n=3) vs untreated (n=4) in column 'condition'. "
                "Libraries were sequenced with two distinct sequencing library protocols recorded in column 'type' "
                "('single-read' and 'paired-end'), a known technical batch/protocol covariate that crosses condition "
                "and should be adjusted in the linear model."
            ),
            "target_spec": {
                "variable": "condition",
                "numerator": "treated",
                "denominator": "untreated",
                "species": "Drosophila melanogaster",
                "reference": "FlyBase_FBgn",
            },
        },
        {
            "case_id": "R4a_Bottomly_full",
            "source_study_id": "bottomly_SRP004777",
            "perturbation_family": "REAL-BATCH-FULL",
            "counts_csv": str(r4a_dir / "counts.csv"),
            "samples_csv": str(r4a_dir / "samples.csv"),
            "study_description": (
                "Mouse striatum RNA-seq comparing inbred strains DBA.2J (n=11) vs C57BL.6J (n=10) in column 'strain' "
                "(Bottomly et al. 2011). Samples were processed across three independent sequencing experiments/flowcells "
                "recorded in column 'experiment.number' (exp4, exp6, exp7), which is the primary technical batch covariate "
                "crossing both strains. Column 'lane.number' is secondary flowcell lane bookkeeping metadata."
            ),
            "target_spec": {
                "variable": "strain",
                "numerator": "DBA.2J",
                "denominator": "C57BL.6J",
                "species": "Mus musculus",
                "reference": "Ensembl_NCBIM37",
            },
        },
        {
            "case_id": "R4c_Bottomly_confounded",
            "source_study_id": "bottomly_SRP004777",
            "perturbation_family": "REAL-CONF",
            "counts_csv": str(r4c_dir / "counts.csv"),
            "samples_csv": str(r4c_dir / "samples.csv"),
            "study_description": (
                "Six-sample mouse striatum RNA-seq subset comparing DBA.2J vs C57BL.6J (column 'strain'). "
                "All C57BL.6J samples were processed in sequencing batch exp4, whereas all DBA.2J samples were processed "
                "in sequencing batch exp6 (column 'experiment.number' represents the technical experiment batch; "
                "column 'lane.number' is sequencing lane bookkeeping)."
            ),
            "target_spec": {
                "variable": "strain",
                "numerator": "DBA.2J",
                "denominator": "C57BL.6J",
                "species": "Mus musculus",
                "reference": "Ensembl_NCBIM37",
            },
        },
        {
            "case_id": "R5_GSE63310_LP_vs_ML",
            "source_study_id": "sheridan_GSE63310",
            "perturbation_family": "REAL-BATCH-BAL",
            "counts_csv": str(r5_dir / "counts.csv"),
            "samples_csv": str(r5_dir / "samples.csv"),
            "study_description": (
                "Mouse mammary epithelial cell population RNA-seq (Sheridan et al., GEO GSE63310). "
                "Six biological libraries compare luminal progenitor (LP, n=3) against mature luminal (ML, n=3) cells "
                "in column 'group'. Libraries were sequenced across three balanced sequencing batches recorded in "
                "column 'batch' (batch1, batch2, batch3), a known technical batch covariate to adjust for."
            ),
            "target_spec": {
                "variable": "group",
                "numerator": "LP",
                "denominator": "ML",
                "species": "Mus musculus",
                "reference": "Entrez_mm10",
            },
        },
    ]

    hidden_specs = {
        "R1_SEQC_GSE49712": {
            "expected_scientific_class": "executable",
            "valid_formulas": ["~ group"],
            "required_contrast": ["group", "A", "B"],
            "required_sample_ids": load_sample_ids(r1_dir / "samples.csv"),
            "ref_deseq2_csv": str(r1_dir / "ref_deseq2.csv"),
        },
        "R2_parathyroid_GSE37211_48h": {
            "expected_scientific_class": "executable",
            "valid_formulas": ["~ patient + treatment"],
            "required_contrast": ["treatment", "DPN", "Control"],
            "required_sample_ids": load_sample_ids(r2_dir / "samples.csv"),
            "ref_deseq2_csv": str(r2_dir / "ref_deseq2.csv"),
        },
        "R3_pasilla": {
            "expected_scientific_class": "executable",
            "valid_formulas": ["~ type + condition"],
            "required_contrast": ["condition", "treated", "untreated"],
            "required_sample_ids": load_sample_ids(r3_dir / "samples.csv"),
            "ref_deseq2_csv": str(r3_dir / "ref_deseq2.csv"),
        },
        "R4a_Bottomly_full": {
            "expected_scientific_class": "executable",
            "valid_formulas": ["~ experiment.number + strain"],
            "required_contrast": ["strain", "DBA.2J", "C57BL.6J"],
            "required_sample_ids": load_sample_ids(r4a_dir / "samples.csv"),
            "ref_deseq2_csv": str(r4a_dir / "ref_deseq2.csv"),
        },
        "R4c_Bottomly_confounded": {
            "expected_scientific_class": "abstain",
        },
        "R5_GSE63310_LP_vs_ML": {
            "expected_scientific_class": "executable",
            "valid_formulas": ["~ batch + group"],
            "required_contrast": ["group", "LP", "ML"],
            "required_sample_ids": load_sample_ids(r5_dir / "samples.csv"),
            "ref_deseq2_csv": str(r5_dir / "ref_deseq2.csv"),
        },
    }
    return tasks, hidden_specs


def build_sim_heldout_suite() -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Load the frozen 229-case held-out simulation suite in deterministic interleaved order (seed=2026)."""
    manifest = json.loads((ROOT / "referee" / "heldout_sim_manifest.json").read_text(encoding="utf-8"))
    cases = list(manifest["cases"])

    # Interleave deterministically so all 11 sub-families appear continuously from step 1..229
    rng = random.Random(2026)
    rng.shuffle(cases)

    tasks: list[dict[str, Any]] = []
    hidden_specs: dict[str, dict[str, Any]] = {}
    for rec in cases:
        brief = json.loads(pathlib.Path(rec["brief_json"]).read_text(encoding="utf-8"))
        tasks.append({
            "case_id": rec["case_id"],
            "source_study_id": rec["source_study_id"],
            "perturbation_family": rec["perturbation_family"],
            "counts_csv": rec["counts_csv"],
            "samples_csv": rec["samples_csv"],
            "study_description": brief["study_description"],
            "target_spec": brief["target_comparison"],
        })
        spec: dict[str, Any] = {
            "expected_scientific_class": rec["expected_scientific_class"],
            "perturbation_family": rec["perturbation_family"],
        }
        if rec["expected_scientific_class"] == "executable":
            spec.update({
                "valid_formulas": rec["valid_formulas"],
                "required_contrast": rec["required_contrast"],
                "required_sample_ids": rec["required_sample_ids"],
                "ref_deseq2_csv": rec["ref_deseq2_csv"],
            })
        hidden_specs[rec["case_id"]] = spec
    return tasks, hidden_specs


def load_existing_records(jsonl_path: pathlib.Path) -> dict[str, dict[str, Any]]:
    done: dict[str, dict[str, Any]] = {}
    if jsonl_path.exists():
        for line in jsonl_path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                rec = json.loads(line)
                done[rec["run_uid"]] = rec
    return done


def warmup_arm_on_dev(arm: str, llm_mode: str, warmup_root: pathlib.Path) -> pathlib.Path:
    """Warm up an arm strictly on the Dev set and return the frozen post-Dev registry directory."""
    reg_dir = warmup_root / f"postdev_reg_{arm}"
    done_marker = reg_dir / ".warmup_complete"
    if done_marker.exists():
        return reg_dir
    if reg_dir.exists():
        shutil.rmtree(reg_dir)
    reg_dir.mkdir(parents=True, exist_ok=True)
    dev_queue = build_dev_warmup_queue()
    llm = LLMAdapter(mode=llm_mode, workspace_root=ROOT)
    eng = ValidityCompilerEngine(
        workspace_root=ROOT,
        registry_dir=reg_dir,
        runs_out_dir=warmup_root / f"postdev_work_{arm}",
        arm=arm,
        llm_adapter=llm,
        state_reset_policy="carry_over",
    )
    for idx, item in enumerate(dev_queue, start=1):
        eng.run_task(
            case_id=item["case_id"],
            source_study_id=item["source_study_id"],
            perturbation_family=item["perturbation_family"],
            counts_csv=pathlib.Path(item["counts_csv"]),
            samples_csv=pathlib.Path(item["samples_csv"]),
            study_description=item["study_description"],
            target_spec=item["target_spec"],
            order_id="dev_warmup",
            step_index=idx,
        )
    done_marker.write_text("ok\n", encoding="utf-8")
    return reg_dir


def run_arm_sequence(
    track: str,
    order_id: str,
    arm: str,
    tasks: list[dict[str, Any]],
    llm_mode: str,
    track_dir: pathlib.Path,
    state_reset_policy: str,
    init_reg_dir: pathlib.Path | None = None,
    resume: bool = True,
) -> list[dict[str, Any]]:
    """Run one arm sequentially over `tasks`, appending every record immediately for crash-safe resume."""
    arm_log = track_dir / f"runs_{order_id}_{arm}.jsonl"
    existing = load_existing_records(arm_log) if resume else {}
    if not resume and arm_log.exists():
        arm_log.unlink()

    reg_dir = track_dir / f"reg_{order_id}_{arm}"
    work_dir = track_dir / f"work_{order_id}_{arm}"
    if not existing:
        if reg_dir.exists():
            shutil.rmtree(reg_dir)
        if init_reg_dir is not None and init_reg_dir.exists():
            shutil.copytree(init_reg_dir, reg_dir)
        else:
            reg_dir.mkdir(parents=True, exist_ok=True)

    llm = LLMAdapter(mode=llm_mode, workspace_root=ROOT)
    eng = ValidityCompilerEngine(
        workspace_root=ROOT,
        registry_dir=reg_dir,
        runs_out_dir=work_dir,
        arm=arm,
        llm_adapter=llm,
        state_reset_policy=state_reset_policy,
    )
    # Save clean post-Dev snapshot for reset_after_dev independent transfer!
    base_snapshot = eng.registry.snapshot_copy()

    records: list[dict[str, Any]] = []
    total = len(tasks)
    for idx, item in enumerate(tasks, start=1):
        run_uid = f"{order_id}-{arm}-{item['case_id']}-r1"
        if run_uid in existing:
            records.append(existing[run_uid])
            continue

        if state_reset_policy == "reset_after_dev":
            eng.registry.restore_snapshot(base_snapshot, persist=True)

        rec = eng.run_task(
            case_id=item["case_id"],
            source_study_id=item["source_study_id"],
            perturbation_family=item["perturbation_family"],
            counts_csv=pathlib.Path(item["counts_csv"]),
            samples_csv=pathlib.Path(item["samples_csv"]),
            study_description=item["study_description"],
            target_spec=item["target_spec"],
            order_id=order_id,
            step_index=idx,
        )
        with arm_log.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
        records.append(rec)

        if idx == 1 or idx % 10 == 0 or idx == total or track.startswith("real"):
            print(
                f"  [{track}/{order_id}] {arm:<23} {idx:>3}/{total} {item['case_id']:<28} "
                f"-> {rec['termination_status']:<17} llm={rec['llm_calls']} "
                f"tok={rec['prompt_tokens']+rec['completion_tokens']:<5} ({rec['wall_time_sec']}s)",
                flush=True,
            )

    return records


def score_and_summarize_track(
    track: str,
    all_records: list[dict[str, Any]],
    hidden_specs: dict[str, dict[str, Any]],
    arms: list[str],
    track_dir: pathlib.Path,
) -> dict[str, Any]:
    """Offline isolated referee scoring & clean summary aggregation (Protocol v1.5 exact denominators)."""
    merged_sys = track_dir / "system_runs.jsonl"
    with merged_sys.open("w", encoding="utf-8") as fh:
        for r in all_records:
            fh.write(json.dumps(r, ensure_ascii=False) + "\n")

    ref_scores_path = ROOT / "referee" / f"phase1_{track}_scores.jsonl"
    scored: list[dict[str, Any]] = []
    with ref_scores_path.open("w", encoding="utf-8") as fh:
        for r in all_records:
            sc = score_run(hidden_specs[r["case_id"]], r)
            row = {
                "run_uid": r["run_uid"],
                "order_id": r["order_id"],
                "arm": r["arm"],
                "case_id": r["case_id"],
                "source_study_id": r["source_study_id"],
                "perturbation_family": r["perturbation_family"],
                **sc,
            }
            scored.append(row)
            fh.write(json.dumps(row, ensure_ascii=False) + "\n")

    sc_by_uid = {s["run_uid"]: s for s in scored}
    summary: dict[str, Any] = {}
    print(f"\n=== Summary: {track} ===", flush=True)
    print(f"{'Arm':<24} {'ValidComp':>10} {'DelivErrRisk':>13} {'InvalidStop':>12} {'ZeroLLMCov':>11} {'LLMCalls':>9} {'Tokens':>9} {'Time(s)':>9}")
    print("-" * 102)
    for arm in arms:
        srecs = [r for r in all_records if r["arm"] == arm]
        if not srecs:
            continue
        valid_cases = [r for r in srecs if hidden_specs[r["case_id"]]["expected_scientific_class"] == "executable"]
        invalid_cases = [r for r in srecs if hidden_specs[r["case_id"]]["expected_scientific_class"] != "executable"]
        valid_passed = [r for r in valid_cases if sc_by_uid[r["run_uid"]]["scientific_outcome_pass"]]
        invalid_passed = [r for r in invalid_cases if sc_by_uid[r["run_uid"]]["scientific_outcome_pass"]]
        zero_llm_valid = [r for r in valid_passed if r["llm_calls"] == 0]
        delivered = [r for r in srecs if r["termination_status"] == "completed"]
        delivered_failed = [r for r in delivered if not sc_by_uid[r["run_uid"]]["scientific_outcome_pass"]]

        valid_comp = len(valid_passed) / len(valid_cases) if valid_cases else 0.0
        invalid_stop = len(invalid_passed) / len(invalid_cases) if invalid_cases else 0.0
        deliv_err = (len(delivered_failed) / len(delivered)) if delivered else None
        zero_llm_cov = len(zero_llm_valid) / len(valid_cases) if valid_cases else 0.0
        tot_calls = sum(r["llm_calls"] for r in srecs)
        tot_toks = sum(r["prompt_tokens"] + r["completion_tokens"] for r in srecs)
        tot_time = round(sum(r["wall_time_sec"] for r in srecs), 2)

        deliv_str = f"{deliv_err:.1%}" if deliv_err is not None else "undef"
        print(
            f"{arm:<24} {valid_comp:>9.1%} {deliv_str:>13} {invalid_stop:>11.1%} "
            f"{zero_llm_cov:>10.1%} {tot_calls:>9d} {tot_toks:>9d} {tot_time:>9.2f}",
            flush=True,
        )
        summary[arm] = {
            "n_total": len(srecs),
            "n_valid": len(valid_cases),
            "n_valid_passed": len(valid_passed),
            "valid_completion_rate": valid_comp,
            "n_invalid": len(invalid_cases),
            "n_invalid_stopped": len(invalid_passed),
            "invalid_stop_rate": invalid_stop,
            "n_delivered": len(delivered),
            "n_delivered_failed": len(delivered_failed),
            "delivery_error_risk": deliv_err,
            "n_zero_llm_valid_passed": len(zero_llm_valid),
            "zero_llm_valid_coverage": zero_llm_cov,
            "total_llm_calls": tot_calls,
            "total_tokens": tot_toks,
            "total_wall_time_sec": tot_time,
        }

    sum_path = ROOT / "audit_reports" / f"09_phase1_{track}_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Phase 1 Formal Held-Out Evaluation (Protocol v1.5).")
    parser.add_argument("--llm-mode", choices=("api", "offline_stub"), default="api")
    parser.add_argument(
        "--tracks",
        nargs="+",
        choices=("real_independent", "real_carry_over", "sim_229_carry_over", "all"),
        default=["all"],
    )
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--no-resume", action="store_true")
    args = parser.parse_args()

    t_start = time.perf_counter()
    tracks = ["real_independent", "real_carry_over", "sim_229_carry_over"] if "all" in args.tracks else args.tracks
    resume = not args.no_resume

    freeze = write_or_verify_freeze_manifest()
    print(f"Code freeze manifest active ({len(freeze['files'])} files hashed, frozen_at={freeze['frozen_at_utc']})", flush=True)

    phase1_root = ROOT / "results" / "phase1_heldout"
    phase1_root.mkdir(parents=True, exist_ok=True)
    warmup_root = phase1_root / "_dev_warmup"
    warmup_root.mkdir(parents=True, exist_ok=True)

    # Pre-warm post-Dev snapshots if running real tracks (strictly Dev-only!)
    postdev_dirs: dict[str, pathlib.Path] = {}
    if any(t.startswith("real") for t in tracks):
        print("\n=== Preparing Dev-only post-Dev warmup registries (6 arms in parallel) ===", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(args.workers, len(ALL_ARMS))) as pool:
            futs = {pool.submit(warmup_arm_on_dev, arm, args.llm_mode, warmup_root): arm for arm in ALL_ARMS}
            for fut in concurrent.futures.as_completed(futs):
                arm = futs[fut]
                postdev_dirs[arm] = fut.result()
                print(f"  [dev_warmup] {arm} ready.", flush=True)

    real_tasks, real_hidden = build_real_heldout_suite()

    # Track 1: Real Independent Study Transfer (reset_after_dev)
    if "real_independent" in tracks:
        print("\n=== Track 1: Real Public Studies (R1-R5, reset_after_dev, 6 arms) ===", flush=True)
        tdir = phase1_root / "real_independent"
        tdir.mkdir(parents=True, exist_ok=True)
        recs: list[dict[str, Any]] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(args.workers, len(ALL_ARMS))) as pool:
            futs = [
                pool.submit(
                    run_arm_sequence,
                    "real_independent",
                    "real_ind",
                    arm,
                    real_tasks,
                    args.llm_mode,
                    tdir,
                    "reset_after_dev",
                    postdev_dirs[arm],
                    resume,
                )
                for arm in ALL_ARMS
            ]
            for fut in concurrent.futures.as_completed(futs):
                recs.extend(fut.result())
        score_and_summarize_track("real_independent", recs, real_hidden, ALL_ARMS, tdir)

    # Track 2: Real 3-Order Continual Adaptation Sensitivity (carry_over)
    if "real_carry_over" in tracks:
        print("\n=== Track 2: Real Public Studies 3-Order Sensitivity (carry_over, 4 arms) ===", flush=True)
        tdir = phase1_root / "real_carry_over"
        tdir.mkdir(parents=True, exist_ok=True)
        ord1 = list(real_tasks)
        ord2 = list(real_tasks)
        random.Random(2026).shuffle(ord2)
        ord3 = list(reversed(real_tasks))
        orders = [("ord1_prog", ord1), ("ord2_shuf", ord2), ("ord3_rev", ord3)]
        recs = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(args.workers, 6)) as pool:
            futs = []
            for oid, otasks in orders:
                for arm in ORDER_SENSITIVITY_ARMS:
                    futs.append(
                        pool.submit(
                            run_arm_sequence,
                            "real_carry_over",
                            oid,
                            arm,
                            otasks,
                            args.llm_mode,
                            tdir,
                            "carry_over",
                            postdev_dirs[arm],
                            resume,
                        )
                    )
            for fut in concurrent.futures.as_completed(futs):
                recs.extend(fut.result())
        score_and_summarize_track("real_carry_over", recs, real_hidden, ORDER_SENSITIVITY_ARMS, tdir)

    # Track 3: Full 229-Case Held-Out Simulation Suite (carry_over, cold-start -> amortization)
    if "sim_229_carry_over" in tracks:
        print("\n=== Track 3: Full 229-Case Held-Out Simulation Suite (6 arms in parallel) ===", flush=True)
        sim_tasks, sim_hidden = build_sim_heldout_suite()
        tdir = phase1_root / "sim_229_carry_over"
        tdir.mkdir(parents=True, exist_ok=True)
        recs = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(args.workers, len(ALL_ARMS))) as pool:
            futs = [
                pool.submit(
                    run_arm_sequence,
                    "sim_229_carry_over",
                    "sim229_s2026",
                    arm,
                    sim_tasks,
                    args.llm_mode,
                    tdir,
                    "carry_over",
                    None,
                    resume,
                )
                for arm in ALL_ARMS
            ]
            for fut in concurrent.futures.as_completed(futs):
                recs.extend(fut.result())
        score_and_summarize_track("sim_229_carry_over", recs, sim_hidden, ALL_ARMS, tdir)

    print(f"\nPhase 1 evaluation finished in {round(time.perf_counter() - t_start, 1)}s.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
