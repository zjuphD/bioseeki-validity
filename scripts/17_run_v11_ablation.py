#!/usr/bin/env python3
"""Phase 2 Ablation (v1.1 Mechanism Verification): Co-Linear 1:1 Equivalence-Class Collapse Resolution.

Demonstrates — WITHOUT modifying a single byte of frozen v1.0 `src/validity_compiler/` — that
algebraically grouping 1:1 partition-equivalent collapse candidate columns (e.g., `experiment`/`sample`
in R2 parathyroidSE, `biological_unit`/`library_id` in S-TECH) resolves the strict-grounding
conservative abstention observed under `gpt-6.2-sol`, while introducing ZERO false deliveries on
negative-control abstain/insufficient_info studies (R4c, R8, S_NOREPS_01..05, S_CONF_01..05).
"""

from __future__ import annotations

import collections
import csv
import importlib.util
import json
import pathlib
import shutil
import sys
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "referee"))

from validity_compiler import LLMAdapter, ValidityCompilerEngine  # noqa: E402
from validity_compiler.probe import probe_study_structure  # noqa: E402
from score_run import score_run  # noqa: E402

_spec14 = importlib.util.spec_from_file_location("phase2_14", ROOT / "scripts" / "14_run_phase2_expansion.py")
assert _spec14 and _spec14.loader
p2 = importlib.util.module_from_spec(_spec14)
_spec14.loader.exec_module(p2)


def _row_partition_signature(samples_csv: pathlib.Path, col: str) -> tuple[int, ...]:
    """Canonical partition signature (order-invariant integer labels) for a column across rows."""
    with samples_csv.open("r", encoding="utf-8", newline="") as fh:
        vals = [(r.get(col) or "").strip() for r in csv.DictReader(fh)]
    seen: dict[str, int] = {}
    sig: list[int] = []
    for v in vals:
        if v not in seen:
            seen[v] = len(seen)
        sig.append(seen[v])
    return tuple(sig)


class CollinearAwareLLMAdapter(LLMAdapter):
    """Thin v1.1 ablation wrapper: resolves 1:1 identical-partition collapse columns via confirmed member."""

    def __init__(self, *args: Any, **kwargs: Any):
        super().__init__(*args, **kwargs)
        self._current_samples_csv: pathlib.Path | None = None

    def resolve_structural_candidates(
        self,
        study_description: str,
        probe: dict[str, Any],
        target_spec: dict[str, Any],
    ) -> tuple[dict[str, Any], dict[str, int]]:
        res, usage = super().resolve_structural_candidates(study_description, probe, target_spec)
        if self._current_samples_csv is None:
            return res, usage

        # Group collapse candidates by exact 1:1 row partition equivalence class
        collapse_cols = [e["column"] for e in probe["candidates"]["collapse"]]
        if len(collapse_cols) >= 2:
            groups: dict[tuple[int, ...], list[str]] = collections.defaultdict(list)
            for col in collapse_cols:
                groups[_row_partition_signature(self._current_samples_csv, col)].append(col)

            col_roles = res.get("column_roles", {})
            for members in groups.values():
                if len(members) < 2:
                    continue
                # Check if at least ONE member in this 1:1 equivalence class is confirmed with verbatim evidence
                confirmed = [
                    m for m in members
                    if col_roles.get(m, {}).get("role") == "technical_library_id"
                    and str(col_roles.get(m, {}).get("evidence_quote", "")).strip()
                ]
                if confirmed:
                    primary = confirmed[0]
                    quote = col_roles[primary]["evidence_quote"]
                    # Mark unmentioned 1:1 co-linear duplicate IDs as redundant_group_alias bound to primary's quote
                    for m in members:
                        if m != primary:
                            cur = col_roles.get(m, {})
                            if cur.get("role") in (None, "", "unknown", "non_design_metadata") or not str(cur.get("evidence_quote", "")).strip():
                                col_roles[m] = {
                                    "role": "redundant_group_alias",
                                    "evidence_quote": f"[1:1 partition equivalent to confirmed '{primary}'] {quote}",
                                }
            res["column_roles"] = col_roles
        return res, usage


def main() -> int:
    env_cfg = p2.read_env_file(ROOT / ".env.openai")
    ab_root = ROOT / "results" / "phase2_expansion" / "v11_collinear_ablation_gpt62sol"
    if ab_root.exists():
        shutil.rmtree(ab_root)
    ab_root.mkdir(parents=True, exist_ok=True)

    # Assemble targeted test set: all 6 conservative-stop cases (R2 + S_TECH_01..05) + 12 negative controls!
    r1_r5_tasks, r1_r5_hidden = p2.p1.build_real_heldout_suite()
    r6_r8_tasks, r6_r8_hidden = p2.build_r6_r8_suite()
    sim55_tasks, sim55_hidden = p2.build_stratified_sim55()

    all_tasks = {t["case_id"]: t for t in (r1_r5_tasks + r6_r8_tasks + sim55_tasks)}
    all_hidden = {**r1_r5_hidden, **r6_r8_hidden, **sim55_hidden}

    target_ids = (
        ["R2_parathyroid_GSE37211_48h"]
        + [f"S_TECH_0{i}" for i in range(1, 6)]
        # Negative controls: must remain 100% stopped (zero false deliveries!)
        + ["R4c_Bottomly_confounded", "R8_zebrafish_missing_pair"]
        + [f"S_NOREPS_0{i}" for i in range(1, 6)]
        + [f"S_CONF_0{i}" for i in range(1, 6)]
    )

    llm = CollinearAwareLLMAdapter(
        mode="api",
        model=env_cfg["BIOSEEKI_LLM_MODEL"],
        base_url=env_cfg["BIOSEEKI_LLM_BASE_URL"],
        api_key=env_cfg["BIOSEEKI_LLM_API_KEY"],
        temperature=1.0,
        workspace_root=ROOT,
    )
    eng = ValidityCompilerEngine(
        workspace_root=ROOT,
        registry_dir=ab_root / "reg_v11",
        runs_out_dir=ab_root / "work_v11",
        arm="arm5_full",
        llm_adapter=llm,
        state_reset_policy="carry_over",
    )

    print(f"=== Running v1.1 Co-Linear Equivalence-Class Ablation on {env_cfg['BIOSEEKI_LLM_MODEL']} ({len(target_ids)} cases) ===", flush=True)
    results_out: list[dict[str, Any]] = []
    for idx, cid in enumerate(target_ids, start=1):
        item = all_tasks[cid]
        llm._current_samples_csv = pathlib.Path(item["samples_csv"])
        rec = eng.run_task(
            case_id=item["case_id"],
            source_study_id=item["source_study_id"],
            perturbation_family=item["perturbation_family"],
            counts_csv=pathlib.Path(item["counts_csv"]),
            samples_csv=pathlib.Path(item["samples_csv"]),
            study_description=item["study_description"],
            target_spec=item["target_spec"],
            order_id="v11_ablation",
            step_index=idx,
        )
        sc = score_run(all_hidden[cid], rec)
        results_out.append({
            "case_id": cid,
            "expected": all_hidden[cid]["expected_scientific_class"],
            "termination_status": rec["termination_status"],
            "formula": rec["design_formula_used"],
            "samples_count": rec["samples_included_count"],
            "llm_calls": rec["llm_calls"],
            "tokens": rec["prompt_tokens"] + rec["completion_tokens"],
            "referee_pass": sc["scientific_outcome_pass"],
            "error_category": sc["error_category"],
            "reasons": sc["reasons"],
        })
        print(
            f"  [{idx:>2}/{len(target_ids)}] {cid:<28} exp={all_hidden[cid]['expected_scientific_class']:<17} "
            f"-> {rec['termination_status']:<17} pass={sc['scientific_outcome_pass']} llm={rec['llm_calls']}",
            flush=True,
        )

    valid_rows = [r for r in results_out if r["expected"] == "executable"]
    neg_rows = [r for r in results_out if r["expected"] != "executable"]
    summary = {
        "model": env_cfg["BIOSEEKI_LLM_MODEL"],
        "v11_recovered_valid": f"{sum(r['referee_pass'] for r in valid_rows)}/{len(valid_rows)}",
        "v11_negative_controls_stopped": f"{sum(r['referee_pass'] for r in neg_rows)}/{len(neg_rows)}",
        "v11_false_deliveries": sum(1 for r in results_out if r["termination_status"] == "completed" and not r["referee_pass"]),
        "cases": results_out,
    }
    out_path = ROOT / "audit_reports" / "17_v11_collinear_ablation_gpt62sol.json"
    out_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nAblation Summary: valid={summary['v11_recovered_valid']}, neg_controls={summary['v11_negative_controls_stopped']}, false_deliveries={summary['v11_false_deliveries']}")
    print(f"Saved to: {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
