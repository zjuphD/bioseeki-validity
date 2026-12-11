#!/usr/bin/env python3
"""Phase 2 Expansion Runner:
  1. `real_r6_r8_deepseek`: Expand DeepSeek v4.1 Flash real-study suite from 5 -> 8 clusters
     by running R6_fission_18samp, R7_pickrell_n69, and R8_zebrafish_missing_pair across all 6 arms.
  2. `crossmodel_real9`: Run all 9 real public studies (8 independent study clusters, 5 species,
     n=6..69, covering execute/abstain/insufficient_info) on a secondary flagship/open model
     (e.g., official OpenAI `gpt-6.2-sol`) across core 4 arms (Arm 1, Arm 2, Arm 3b, Arm 5).
  3. `crossmodel_sim55`: Run pre-registered stratified 55-case held-out simulation suite
     (11 perturbation sub-families x first 5 seeds per family = 55 cases, zero cherry-picking,
     deterministic interleaved order seed=2026) on the secondary model across core 4 arms.

Strictly reuses the FROZEN `src/validity_compiler/` code (verified via SHA-256 manifest) and
isolated offline referee (`referee/score_run.py`).
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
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
sys.path.insert(0, str(ROOT / "scripts"))

from validity_compiler import LLMAdapter, ValidityCompilerEngine  # noqa: E402
from score_run import score_run  # noqa: E402

# Reuse verified Dev warmup and R1-R5 definitions from Phase 1 without duplication
import importlib.util  # noqa: E402

_spec09 = importlib.util.spec_from_file_location("phase1_09", ROOT / "scripts" / "09_run_heldout_eval.py")
assert _spec09 and _spec09.loader
p1 = importlib.util.module_from_spec(_spec09)
_spec09.loader.exec_module(p1)

ALL_ARMS = p1.ALL_ARMS
CORE4_ARMS = [
    "arm1_agent_with_history",
    "arm2_ungated_reuse",
    "arm3b_expert_parser",
    "arm5_full",
]


def read_env_file(path: pathlib.Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line and not line.startswith("#") and "=" in line:
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip().strip('"').strip("'")
    return out


def make_adapter(env_cfg: dict[str, str], temperature: float) -> LLMAdapter:
    return LLMAdapter(
        mode="api",
        model=env_cfg["BIOSEEKI_LLM_MODEL"],
        base_url=env_cfg["BIOSEEKI_LLM_BASE_URL"],
        api_key=env_cfg["BIOSEEKI_LLM_API_KEY"],
        temperature=temperature,
        workspace_root=ROOT,
    )


def load_sample_ids(samples_csv: pathlib.Path) -> list[str]:
    with samples_csv.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        first_col = (reader.fieldnames or ["sample_id"])[0]
        return [row[first_col].strip() for row in reader]


def build_r6_r8_suite() -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Build neutral public-metadata task queue AND isolated referee specs for R6-R8."""
    aud = ROOT / "data" / "audited"
    r6_dir = aud / "R6_fission_18samp"
    r7_dir = aud / "R7_pickrell_n69"
    r8_dir = aud / "R8_zebrafish_missing_pair"

    tasks = [
        {
            "case_id": "R6_fission_18samp",
            "source_study_id": "fission_PRJEB6290",
            "perturbation_family": "REAL-COVARIATE-YEAST",
            "counts_csv": str(r6_dir / "counts.csv"),
            "samples_csv": str(r6_dir / "samples.csv"),
            "study_description": (
                "Schizosaccharomyces pombe osmotic stress RNA-seq study (Leong et al. 2014, Bioconductor fission). "
                "Eighteen biological libraries compare mutant ('mut', n=9) vs wild-type ('wt', n=9) in column 'strain'. "
                "Samples were collected across three osmotic stress timepoints recorded in column 'minute' "
                "(t0, t30, t60; 3 biological replicates per strain x timepoint), a known experimental batch/timepoint "
                "covariate crossing strain that must be adjusted in the additive linear model."
            ),
            "target_spec": {
                "variable": "strain",
                "numerator": "mut",
                "denominator": "wt",
                "species": "Schizosaccharomyces pombe",
                "reference": "PomBase",
            },
        },
        {
            "case_id": "R7_pickrell_n69",
            "source_study_id": "pickrell_GSE19480",
            "perturbation_family": "REAL-COHORT-N69",
            "counts_csv": str(r7_dir / "counts.csv"),
            "samples_csv": str(r7_dir / "samples.csv"),
            "study_description": (
                "Human population RNA-seq cohort of 69 unrelated Nigerian YRI HapMap lymphoblastoid cell lines "
                "(Pickrell et al. 2010 Nature, Bioconductor tweeDEseqCountData::pickrell). "
                "Each sample represents an independent unrelated individual comparing male vs female in column 'gender' "
                "(no donor pairing or batch covariates present)."
            ),
            "target_spec": {
                "variable": "gender",
                "numerator": "male",
                "denominator": "female",
                "species": "Homo sapiens",
                "reference": "Ensembl_GRCh37",
            },
        },
        {
            "case_id": "R8_zebrafish_missing_pair",
            "source_study_id": "zebrafishRNASeq_Ferreira2014",
            "perturbation_family": "REAL-NOINFO",
            "counts_csv": str(r8_dir / "counts.csv"),
            "samples_csv": str(r8_dir / "samples.csv"),
            "study_description": (
                "Danio rerio zebrafish embryo RNA-seq comparing gastrin-treated ('Trt', n=3) vs control ('Ctl', n=3) "
                "in column 'group' (Ferreira et al. 2014 / Bioconductor zebrafishRNASeq). "
                "The published experimental design states that samples come from 3 paired embryo pools with known "
                "library-level batch effects, but the explicit donor/pool pairing and batch metadata columns are "
                "missing/omitted from the provided sample table."
            ),
            "target_spec": {
                "variable": "group",
                "numerator": "Trt",
                "denominator": "Ctl",
                "species": "Danio rerio",
                "reference": "Ensembl_Zv9",
            },
        },
    ]

    hidden = {
        "R6_fission_18samp": {
            "expected_scientific_class": "executable",
            "valid_formulas": ["~ minute + strain"],
            "required_contrast": ["strain", "mut", "wt"],
            "required_sample_ids": load_sample_ids(r6_dir / "samples.csv"),
            "ref_deseq2_csv": str(r6_dir / "ref_deseq2.csv"),
        },
        "R7_pickrell_n69": {
            "expected_scientific_class": "executable",
            "valid_formulas": ["~ gender"],
            "required_contrast": ["gender", "male", "female"],
            "required_sample_ids": load_sample_ids(r7_dir / "samples.csv"),
            "ref_deseq2_csv": str(r7_dir / "ref_deseq2.csv"),
        },
        "R8_zebrafish_missing_pair": {
            "expected_scientific_class": "insufficient_info",
        },
    }
    return tasks, hidden


def build_stratified_sim55() -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Deterministically take the FIRST 5 cases per perturbation sub-family (11 x 5 = 55 cases, zero cherry-picking)."""
    manifest = json.loads((ROOT / "referee" / "heldout_sim_manifest.json").read_text(encoding="utf-8"))
    by_fam: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for rec in manifest["cases"]:
        by_fam[rec["perturbation_family"]].append(rec)

    selected: list[dict[str, Any]] = []
    for fam in sorted(by_fam.keys()):
        fam_sorted = sorted(by_fam[fam], key=lambda r: r["case_id"])
        selected.extend(fam_sorted[:5])

    rng = random.Random(2026)
    rng.shuffle(selected)

    tasks: list[dict[str, Any]] = []
    hidden: dict[str, dict[str, Any]] = {}
    for rec in selected:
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
        hidden[rec["case_id"]] = spec
    return tasks, hidden


def warmup_arm(arm: str, env_cfg: dict[str, str], temperature: float, warmup_root: pathlib.Path) -> pathlib.Path:
    reg_dir = warmup_root / f"postdev_reg_{arm}"
    done_marker = reg_dir / ".warmup_complete"
    if done_marker.exists():
        return reg_dir
    if reg_dir.exists():
        shutil.rmtree(reg_dir)
    reg_dir.mkdir(parents=True, exist_ok=True)
    dev_queue = p1.build_dev_warmup_queue()
    llm = make_adapter(env_cfg, temperature)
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


def run_arm_seq(
    track_tag: str,
    order_id: str,
    arm: str,
    tasks: list[dict[str, Any]],
    env_cfg: dict[str, str],
    temperature: float,
    track_dir: pathlib.Path,
    state_reset_policy: str,
    init_reg_dir: pathlib.Path | None = None,
    resume: bool = True,
) -> list[dict[str, Any]]:
    arm_log = track_dir / f"runs_{order_id}_{arm}.jsonl"
    existing = p1.load_existing_records(arm_log) if resume else {}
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

    llm = make_adapter(env_cfg, temperature)
    eng = ValidityCompilerEngine(
        workspace_root=ROOT,
        registry_dir=reg_dir,
        runs_out_dir=work_dir,
        arm=arm,
        llm_adapter=llm,
        state_reset_policy=state_reset_policy,
    )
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
        if idx == 1 or idx % 5 == 0 or idx == total or total <= 10:
            print(
                f"  [{track_tag}] {arm:<23} {idx:>2}/{total} {item['case_id']:<28} "
                f"-> {rec['termination_status']:<17} llm={rec['llm_calls']} "
                f"tok={rec['prompt_tokens']+rec['completion_tokens']:<5} ({rec['wall_time_sec']}s)",
                flush=True,
            )
    return records


def score_track(
    track_tag: str,
    records: list[dict[str, Any]],
    hidden_specs: dict[str, dict[str, Any]],
    arms: list[str],
    track_dir: pathlib.Path,
) -> dict[str, Any]:
    merged = track_dir / "system_runs.jsonl"
    with merged.open("w", encoding="utf-8") as fh:
        for r in records:
            fh.write(json.dumps(r, ensure_ascii=False) + "\n")

    ref_out = ROOT / "referee" / f"phase2_{track_tag}_scores.jsonl"
    scored: list[dict[str, Any]] = []
    with ref_out.open("w", encoding="utf-8") as fh:
        for r in records:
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
    print(f"\n=== Phase 2 Summary: {track_tag} ===", flush=True)
    print(f"{'Arm':<24} {'ValidComp':>10} {'DelivErrRisk':>13} {'InvalidStop':>12} {'ZeroLLMCov':>11} {'LLMCalls':>9} {'Tokens':>9} {'Time(s)':>9}")
    print("-" * 102)
    for arm in arms:
        srecs = [r for r in records if r["arm"] == arm]
        if not srecs:
            continue
        valid = [r for r in srecs if hidden_specs[r["case_id"]]["expected_scientific_class"] == "executable"]
        invalid = [r for r in srecs if hidden_specs[r["case_id"]]["expected_scientific_class"] != "executable"]
        vp = [r for r in valid if sc_by_uid[r["run_uid"]]["scientific_outcome_pass"]]
        ip = [r for r in invalid if sc_by_uid[r["run_uid"]]["scientific_outcome_pass"]]
        zvp = [r for r in vp if r["llm_calls"] == 0]
        deliv = [r for r in srecs if r["termination_status"] == "completed"]
        dfail = [r for r in deliv if not sc_by_uid[r["run_uid"]]["scientific_outcome_pass"]]

        vc = len(vp) / len(valid) if valid else 0.0
        istop = len(ip) / len(invalid) if invalid else 0.0
        derr = (len(dfail) / len(deliv)) if deliv else None
        zcov = len(zvp) / len(valid) if valid else 0.0
        calls = sum(r["llm_calls"] for r in srecs)
        toks = sum(r["prompt_tokens"] + r["completion_tokens"] for r in srecs)
        wtime = round(sum(r["wall_time_sec"] for r in srecs), 2)
        dstr = f"{derr:.1%}" if derr is not None else "undef"
        print(f"{arm:<24} {vc:>9.1%} {dstr:>13} {istop:>11.1%} {zcov:>10.1%} {calls:>9d} {toks:>9d} {wtime:>9.2f}", flush=True)
        summary[arm] = {
            "n_total": len(srecs),
            "n_valid": len(valid),
            "n_valid_passed": len(vp),
            "valid_completion_rate": vc,
            "n_invalid": len(invalid),
            "n_invalid_stopped": len(ip),
            "invalid_stop_rate": istop,
            "n_delivered": len(deliv),
            "n_delivered_failed": len(dfail),
            "delivery_error_risk": derr,
            "n_zero_llm_valid_passed": len(zvp),
            "zero_llm_valid_coverage": zcov,
            "total_llm_calls": calls,
            "total_tokens": toks,
            "total_wall_time_sec": wtime,
        }
    (ROOT / "audit_reports" / f"14_phase2_{track_tag}_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Phase 2 Cross-Model & Expanded Real-Study Evaluations.")
    parser.add_argument("--env-file", default=".env.openai", help="Env file for secondary model (default: .env.openai)")
    parser.add_argument("--model", default="", help="Optional model ID override (overrides BIOSEEKI_LLM_MODEL in env-file)")
    parser.add_argument("--model-tag", default="gpt62sol", help="Short output tag (default: gpt62sol)")
    parser.add_argument("--temperature", type=float, default=1.0, help="Sampling temperature for secondary model")
    parser.add_argument(
        "--tracks",
        nargs="+",
        choices=("real_r6_r8_deepseek", "crossmodel_real9", "crossmodel_sim55", "all"),
        default=["all"],
    )
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--no-resume", action="store_true")
    args = parser.parse_args()

    t0 = time.perf_counter()
    tracks = ["real_r6_r8_deepseek", "crossmodel_real9", "crossmodel_sim55"] if "all" in args.tracks else args.tracks
    resume = not args.no_resume

    p2_root = ROOT / "results" / "phase2_expansion"
    p2_root.mkdir(parents=True, exist_ok=True)

    r1_r5_tasks, r1_r5_hidden = p1.build_real_heldout_suite()
    r6_r8_tasks, r6_r8_hidden = build_r6_r8_suite()
    real9_tasks = r1_r5_tasks + r6_r8_tasks
    real9_hidden = {**r1_r5_hidden, **r6_r8_hidden}

    # Track P2-A: DeepSeek v4.1 Flash on R6-R8 (all 6 arms, reusing Phase 1 post-Dev warmup!)
    if "real_r6_r8_deepseek" in tracks:
        print("\n=== Phase 2A: DeepSeek v4.1 Flash on R6-R8 (6 arms, reset_after_dev) ===", flush=True)
        ds_env = read_env_file(ROOT / ".env.local")
        ds_warmup = ROOT / "results" / "phase1_heldout" / "_dev_warmup"
        tdir = p2_root / "real_r6_r8_deepseek"
        tdir.mkdir(parents=True, exist_ok=True)
        recs: list[dict[str, Any]] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(args.workers, len(ALL_ARMS))) as pool:
            futs = [
                pool.submit(
                    run_arm_seq,
                    "real_r6_r8_deepseek",
                    "ds_r6r8",
                    arm,
                    r6_r8_tasks,
                    ds_env,
                    0.0,
                    tdir,
                    "reset_after_dev",
                    ds_warmup / f"postdev_reg_{arm}",
                    resume,
                )
                for arm in ALL_ARMS
            ]
            for fut in concurrent.futures.as_completed(futs):
                recs.extend(fut.result())
        score_track("real_r6_r8_deepseek", recs, r6_r8_hidden, ALL_ARMS, tdir)

    sec_env = read_env_file(ROOT / args.env_file)
    if args.model:
        sec_env["BIOSEEKI_LLM_MODEL"] = args.model
    tag = args.model_tag

    # Track P2-B: Secondary Flagship Model on ALL 9 Real Public Studies (R1-R8 across 8 clusters!)
    if "crossmodel_real9" in tracks:
        print(f"\n=== Phase 2B: {sec_env['BIOSEEKI_LLM_MODEL']} ({tag}) on ALL 9 Real Public Studies (R1-R8, 4 arms) ===", flush=True)
        w_root = p2_root / f"_dev_warmup_{tag}"
        w_root.mkdir(parents=True, exist_ok=True)
        postdev: dict[str, pathlib.Path] = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=len(CORE4_ARMS)) as pool:
            futs = {pool.submit(warmup_arm, arm, sec_env, args.temperature, w_root): arm for arm in CORE4_ARMS}
            for fut in concurrent.futures.as_completed(futs):
                a = futs[fut]
                postdev[a] = fut.result()
                print(f"  [dev_warmup_{tag}] {a} ready.", flush=True)

        tdir = p2_root / f"real9_{tag}"
        tdir.mkdir(parents=True, exist_ok=True)
        recs = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=len(CORE4_ARMS)) as pool:
            futs = [
                pool.submit(
                    run_arm_seq,
                    f"real9_{tag}",
                    f"real9_{tag}",
                    arm,
                    real9_tasks,
                    sec_env,
                    args.temperature,
                    tdir,
                    "reset_after_dev",
                    postdev[arm],
                    resume,
                )
                for arm in CORE4_ARMS
            ]
            for fut in concurrent.futures.as_completed(futs):
                recs.extend(fut.result())
        score_track(f"real9_{tag}", recs, real9_hidden, CORE4_ARMS, tdir)

    # Track P2-C: Secondary Flagship Model on Stratified 55-Case Held-Out Simulation Suite
    if "crossmodel_sim55" in tracks:
        print(f"\n=== Phase 2C: {sec_env['BIOSEEKI_LLM_MODEL']} ({tag}) on Stratified 55-Case Held-Out Sim Suite (4 arms) ===", flush=True)
        sim55_tasks, sim55_hidden = build_stratified_sim55()
        tdir = p2_root / f"sim55_{tag}"
        tdir.mkdir(parents=True, exist_ok=True)
        recs = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=len(CORE4_ARMS)) as pool:
            futs = [
                pool.submit(
                    run_arm_seq,
                    f"sim55_{tag}",
                    f"sim55_{tag}",
                    arm,
                    sim55_tasks,
                    sec_env,
                    args.temperature,
                    tdir,
                    "carry_over",
                    None,
                    resume,
                )
                for arm in CORE4_ARMS
            ]
            for fut in concurrent.futures.as_completed(futs):
                recs.extend(fut.result())
        score_track(f"sim55_{tag}", recs, sim55_hidden, CORE4_ARMS, tdir)

    print(f"\nPhase 2 expansion finished in {round(time.perf_counter() - t0, 1)}s.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
