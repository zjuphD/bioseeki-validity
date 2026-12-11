#!/usr/bin/env python3
"""Cross-Modality Single-Cell Pseudobulk DE Benchmark Runner (Section 4.6).

Runs 3 dev warmup studies followed by 24 pre-registered held-out single-cell studies
(shuffled deterministically across all 6 families: SC-IND, SC-PAIR, SC-BATCH,
SC-PSEUDOREP, SC-CONF, SC-NOINFO) across 4 arms:
  - arm1_agent_with_history
  - arm2_ungated_reuse
  - arm3b_expert_parser
  - arm5_full (BioSeeki Cross-Modality)

Evaluates each run with the strictly isolated independent referee (`referee/score_sc_run.py`).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import pathlib
import random
import sys
import time
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from validity_compiler.adapt_llm import LLMAdapter
from sc_pseudobulk_compiler.sc_engine import (
    SCPseudobulkEngine,
    run_sc_arm1_agent,
    run_sc_arm2_ungated,
)
from referee.score_sc_run import score_sc_run

CORE4 = [
    "arm1_agent_with_history",
    "arm2_ungated_reuse",
    "arm3b_expert_parser",
    "arm5_full",
]


def load_env(path: pathlib.Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line and not line.startswith("#") and "=" in line:
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip().strip('"').strip("'")
    return out


def build_llm(mode: str, env_file: str | None, model: str | None, temp: float) -> LLMAdapter:
    if mode == "offline_stub":
        return LLMAdapter(mode="offline_stub", model="offline_stub", temperature=0.0)
    env = load_env(ROOT / env_file) if env_file else {}
    return LLMAdapter(
        mode="api",
        model=model or env.get("BIOSEEKI_LLM_MODEL", "deepseek-v4-1-flash-261017"),
        base_url=env.get("BIOSEEKI_LLM_BASE_URL"),
        api_key=env.get("BIOSEEKI_LLM_API_KEY"),
        temperature=temp,
        workspace_root=ROOT,
    )


def summarize_sc(runs: list[dict[str, Any]], scores: dict[str, dict[str, Any]], classes: dict[str, str]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for arm in CORE4:
        ar = [r for r in runs if r["arm"] == arm]
        if not ar:
            continue
        valid = [r for r in ar if classes[r["case_id"]] == "executable"]
        invalid = [r for r in ar if classes[r["case_id"]] != "executable"]
        vp = [r for r in valid if scores[r["run_uid"]]["scientific_outcome_pass"]]
        ip = [r for r in invalid if scores[r["run_uid"]]["scientific_outcome_pass"]]
        zvp = [r for r in vp if r["llm_calls"] == 0]
        deliv = [r for r in ar if r["termination_status"] == "completed"]
        dfail = [r for r in deliv if not scores[r["run_uid"]]["scientific_outcome_pass"]]
        all_ok = [r for r in ar if scores[r["run_uid"]]["scientific_outcome_pass"]]
        out[arm] = {
            "n_total": len(ar),
            "n_all_pass": len(all_ok),
            "overall_accuracy": round(len(all_ok) / len(ar), 4),
            "n_valid": len(valid),
            "n_valid_passed": len(vp),
            "valid_completion_rate": round(len(vp) / len(valid), 4),
            "n_invalid": len(invalid),
            "n_invalid_stopped": len(ip),
            "invalid_stop_rate": round(len(ip) / len(invalid), 4),
            "n_delivered": len(deliv),
            "n_delivered_failed": len(dfail),
            "delivery_error_risk": round(len(dfail) / len(deliv), 4) if deliv else 0.0,
            "zero_llm_valid_coverage": round(len(zvp) / len(valid), 4),
            "total_llm_calls": sum(r["llm_calls"] for r in ar),
            "total_tokens": sum(r["prompt_tokens"] + r["completion_tokens"] for r in ar),
            "total_wall_time_sec": round(sum(r["wall_time_sec"] for r in ar), 2),
        }
    return out


def run_arm_sequence(
    arm: str,
    llm_mode: str,
    env_file: str | None,
    model: str | None,
    temp: float,
    model_tag: str,
    ordered_cases: list[dict[str, Any]],
    out_root: pathlib.Path,
) -> list[dict[str, Any]]:
    llm = build_llm(llm_mode, env_file, model, temp)
    dev_dir = ROOT / "data" / "sc_dev_suite"
    ho_dir = ROOT / "data" / "sc_heldout_suite"

    # Dev warmup (3 studies: SC_DEV_1_ind_pb, SC_DEV_2_pseudorep, SC_DEV_3_noinfo)
    dev_ids = ["SC_DEV_1_ind_pb", "SC_DEV_2_pseudorep", "SC_DEV_3_noinfo"]
    history_snippets: list[str] = []
    engine: SCPseudobulkEngine | None = None
    if arm == "arm3b_expert_parser":
        engine = SCPseudobulkEngine(llm=llm, persist_capsules=False)
    elif arm == "arm5_full":
        engine = SCPseudobulkEngine(llm=llm, persist_capsules=True)

    warm_dir = out_root / f"warmup_{arm}"
    for idx, did in enumerate(dev_ids, 1):
        cdir = dev_dir / did
        wdir = warm_dir / did
        if arm == "arm1_agent_with_history":
            run_sc_arm1_agent(llm, cdir, wdir, history_snippets, did, "SC-DEV", idx, model_tag)
        elif arm == "arm2_ungated_reuse":
            pass
        elif engine is not None:
            engine.run_case(cdir, wdir, arm, did, "SC-DEV", idx, model_tag)
    print(f"  [sc24_{model_tag}] {arm:24s} dev warmup ready.", flush=True)

    runs: list[dict[str, Any]] = []
    runs_file = out_root / f"runs_sc24_{model_tag}_{arm}.jsonl"
    with runs_file.open("w", encoding="utf-8") as fh:
        for idx, case in enumerate(ordered_cases, 1):
            cid = case["case_id"]
            fam = case["family"]
            cdir = ho_dir / cid
            wdir = out_root / f"work_{arm}" / f"s{idx:02d}_{cid}"
            if arm == "arm1_agent_with_history":
                rec = run_sc_arm1_agent(llm, cdir, wdir, history_snippets, cid, fam, idx, model_tag)
            elif arm == "arm2_ungated_reuse":
                rec = run_sc_arm2_ungated(cdir, wdir, cid, fam, idx, model_tag)
            else:
                assert engine is not None
                rec = engine.run_case(cdir, wdir, arm, cid, fam, idx, model_tag)
            runs.append(rec)
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
            fh.flush()
            if idx == 1 or idx % 4 == 0 or idx == len(ordered_cases):
                tok = rec["prompt_tokens"] + rec["completion_tokens"]
                print(
                    f"  [sc24_{model_tag}] {arm:24s} {idx:2d}/{len(ordered_cases)} {cid:16s} "
                    f"-> {rec['termination_status']:17s} llm={rec['llm_calls']} tok={tok:<5d} ({rec['wall_time_sec']}s)",
                    flush=True,
                )
    return runs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--llm-mode", choices=["offline_stub", "api"], default="offline_stub")
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--model", default=None)
    ap.add_argument("--model-tag", required=True)
    ap.add_argument("--temperature", type=float, default=0.0)
    args = ap.parse_args()

    t0 = time.perf_counter()
    manifest = json.loads((ROOT / "referee" / "sc_heldout_manifest.json").read_text(encoding="utf-8"))
    cases = list(manifest["cases"])
    # Fixed deterministic cross-family interleaved order (seed=202612)
    rng = random.Random(202612)
    rng.shuffle(cases)

    truth_map = {c["case_id"]: c for c in manifest["cases"]}
    classes = {c["case_id"]: c["expected_scientific_class"] for c in manifest["cases"]}

    out_root = ROOT / "results" / "phase3_scrna_transfer" / f"sc24_{args.model_tag}"
    out_root.mkdir(parents=True, exist_ok=True)

    print(f"=== Cross-Modality scRNA-seq Pseudobulk DE ({args.model_tag}, mode={args.llm_mode}, 24 held-out studies x 4 arms) ===", flush=True)
    all_runs: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = {
            ex.submit(run_arm_sequence, arm, args.llm_mode, args.env_file, args.model, args.temperature, args.model_tag, cases, out_root): arm
            for arm in CORE4
        }
        for fut in concurrent.futures.as_completed(futs):
            all_runs.extend(fut.result())

    # Save combined runs
    runs_out = out_root / "system_runs.jsonl"
    runs_out.write_text("\n".join(json.dumps(r, ensure_ascii=False) for r in all_runs) + "\n", encoding="utf-8")

    # Score independently with referee/score_sc_run.py
    scores_list = [score_sc_run(r, truth_map[r["case_id"]]) for r in all_runs]
    scores_map = {s["run_uid"]: s for s in scores_list}
    scores_out = ROOT / "referee" / f"phase3_sc24_{args.model_tag}_scores.jsonl"
    scores_out.write_text("\n".join(json.dumps(s, ensure_ascii=False) for s in scores_list) + "\n", encoding="utf-8")

    summary = summarize_sc(all_runs, scores_map, classes)
    sum_out = ROOT / "audit_reports" / f"24_sc24_{args.model_tag}_summary.json"
    sum_out.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"\n=== Single-Cell Cross-Modality Summary: sc24_{args.model_tag} ({time.perf_counter() - t0:.1f}s) ===")
    print(f"{'Arm':25s} {'ValidComp':>9s} {'DelivErr':>10s} {'InvalidStop':>12s} {'ZeroLLM':>9s} {'Calls':>7s} {'Tokens':>9s} {'Time(s)':>9s}")
    print("-" * 98)
    for arm in CORE4:
        d = summary[arm]
        print(
            f"{arm:25s} {d['valid_completion_rate']*100:8.1f}% {d['delivery_error_risk']*100:9.1f}% "
            f"{d['invalid_stop_rate']*100:11.1f}% {d['zero_llm_valid_coverage']*100:8.1f}% "
            f"{d['total_llm_calls']:7d} {d['total_tokens']:9d} {d['total_wall_time_sec']:9.2f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
