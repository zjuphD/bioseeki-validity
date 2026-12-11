#!/usr/bin/env python3
"""Phase R1-5: Adversarial Semantic & Cache-Collision Stress Test (14 Targeted Studies).

Directly answers Reviewer B (§1-2) and Reviewer D (P0-4, P0-5) on:
  - Group A (Cross-Protocol Same-Column-Name Semantic Collision, 3 pairs = 6 studies):
      Identical counts & identical metadata column names & identical contingency cross-tabs,
      but OPPOSITE experimental meanings across two studies (e.g., `type` = library protocol
      batch vs `type` = post-treatment histological response grade that MUST NOT be adjusted!).
      Compares:
        (i)  Frozen v1.0 global `(column, pattern)` cache key -> honestly measures collision risk!
        (ii) Protocol-scoped cache key `(protocol_id, column, pattern)` -> shows collision = 0!
  - Group B (Negation, Non-Entailed Quote, & Implicit Missingness without Fixed Keywords, 4 studies):
      Tests whether M4 handles negated metadata descriptions, contradictory evidence, and
      implicit missingness that avoids the fixed keywords ("missing","omitted","not provided","unavailable").
  - Group C (Same 1:1 Partition, Different Scientific Role under v1.1 Equivalence Rule, 4 studies):
      Tests 2 valid 1:1 technical-library ID alias studies (`lib_code`/`prep_uid`) AND 2 adversarial
      1:1 batch-confounded studies (`batch_code`/`plate_alias` co-linear with `condition`) to verify
      v1.1 ONLY propagates verified `technical_library_id` aliases and NEVER propagates onto confounding columns!
"""
from __future__ import annotations

import csv
import importlib.util
import json
import pathlib
import shutil
import sys
import tempfile
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from validity_compiler import LLMAdapter, ValidityCompilerEngine  # noqa: E402

_spec17 = importlib.util.spec_from_file_location("ab17", ROOT / "scripts" / "17_run_v11_ablation.py")
assert _spec17 and _spec17.loader
ab17 = importlib.util.module_from_spec(_spec17)
_spec17.loader.exec_module(ab17)

OUT_JSON = ROOT / "audit_reports/32_semantic_cache_collision_stress.json"


class ProtocolScopedValidityEngine(ValidityCompilerEngine):
    """Thin v1.1 diagnostic wrapper: scopes semantic role cache by `(protocol_id, column, pattern)`."""

    def __init__(self, *args: Any, **kwargs: Any):
        super().__init__(*args, **kwargs)
        self.current_protocol_id: str = "default"

    def _has_known_role(self, col: str, pattern: str) -> str | None:
        for m in self.registry.state.get("semantic_mappings", []):
            if (
                m.get("protocol_id") == self.current_protocol_id
                and m.get("column") == col
                and m.get("pattern") == pattern
            ):
                return m.get("role")
        return None


def clone_with_renamed_col(src_counts: pathlib.Path, src_samples: pathlib.Path, dst_dir: pathlib.Path, rename_map: dict[str, str]):
    dst_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src_counts, dst_dir / "counts.csv")
    with src_samples.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    hdr = [rename_map.get(c, c) for c in rows[0]]
    with (dst_dir / "samples.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        w.writerows(rows[1:])
    return dst_dir / "counts.csv", dst_dir / "samples.csv"


def add_collinear_alias(src_counts: pathlib.Path, src_samples: pathlib.Path, dst_dir: pathlib.Path, base_col: str, new_col: str, prefix: str):
    dst_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src_counts, dst_dir / "counts.csv")
    with src_samples.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
        fnames = list(rows[0].keys()) + [new_col]
    for r in rows:
        r[new_col] = f"{prefix}_{r[base_col]}"
    with (dst_dir / "samples.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fnames)
        w.writeheader()
        w.writerows(rows)
    return dst_dir / "counts.csv", dst_dir / "samples.csv"


def main():
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="bioseeki_stress_"))
    try:
        llm = LLMAdapter(mode="api", workspace_root=ROOT)  # DeepSeek-4.1-Flash, T=0.0
        target_std = {"variable": "condition", "numerator": "treated", "denominator": "control", "species": "Homo sapiens", "reference": "Ensembl_GRCh38_unversioned"}

        # Base real-structured simulated studies (fixed numeric matrices, only semantics/names change!)
        batch_cnt = ROOT / "data/sim_heldout/S_BATCH_01/counts.csv"
        batch_smp = ROOT / "data/sim_heldout/S_BATCH_01/samples.csv"
        pair_cnt = ROOT / "data/sim_heldout/S_PAIR_01/counts.csv"
        pair_smp = ROOT / "data/sim_heldout/S_PAIR_01/samples.csv"
        ind_cnt = ROOT / "data/sim_heldout/S_IND_01/counts.csv"
        ind_smp = ROOT / "data/sim_heldout/S_IND_01/samples.csv"
        tech_cnt = ROOT / "data/sim_heldout/S_TECH_01/counts.csv"
        tech_smp = ROOT / "data/sim_heldout/S_TECH_01/samples.csv"
        conf_cnt = ROOT / "data/sim_heldout/S_CONF_01/counts.csv"
        conf_smp = ROOT / "data/sim_heldout/S_CONF_01/samples.csv"

        # ── GROUP A: Cross-Protocol Same-Column-Name Semantic Collision (3 pairs = 6 studies) ──
        # Same column name + identical contingency table, opposite scientific role across Protocol P1 vs P2!
        a1_c, a1_s = clone_with_renamed_col(batch_cnt, batch_smp, tmp / "A1_batch", {"seq_center": "type"})
        a2_c, a2_s = clone_with_renamed_col(batch_cnt, batch_smp, tmp / "A2_posttx", {"seq_center": "type"})
        a3_c, a3_s = clone_with_renamed_col(batch_cnt, batch_smp, tmp / "A3_cohort_batch", {"seq_center": "cohort"})
        a4_c, a4_s = clone_with_renamed_col(batch_cnt, batch_smp, tmp / "A4_cohort_posthoc", {"seq_center": "cohort"})
        a5_c, a5_s = clone_with_renamed_col(pair_cnt, pair_smp, tmp / "A5_donor_pair", {"donor_id": "unit_tag"})
        a6_c, a6_s = clone_with_renamed_col(pair_cnt, pair_smp, tmp / "A6_donor_shipping", {"donor_id": "unit_tag"})

        group_a_tasks = [
            {
                "id": "A1_type_as_batch", "protocol_id": "proto_P1", "counts": a1_c, "samples": a1_s,
                "desc": "Human bulk RNA-seq comparing treated vs control ('condition'). Libraries were prepared with two library protocols recorded in column 'type' (B1 vs B2), a known technical batch covariate that crosses condition and must be adjusted in the design.",
                "expected_status": "completed", "expected_formula": "~type + condition",
            },
            {
                "id": "A2_type_as_posttreatment_outcome", "protocol_id": "proto_P2", "counts": a2_c, "samples": a2_s,
                "desc": "Human bulk RNA-seq comparing treated vs control ('condition'). All libraries were prepared in a single homogeneous sequencing batch. Column 'type' records a post-treatment histological response grade measured after drug exposure — it is a downstream outcome variable and MUST NOT be included as a batch covariate in the differential expression model.",
                "expected_status": "completed", "expected_formula": "~condition",
            },
            {
                "id": "A3_cohort_as_batch", "protocol_id": "proto_P3", "counts": a3_c, "samples": a3_s,
                "desc": "Human bulk RNA-seq comparing treated vs control ('condition'). Samples were processed across two technical sequencing runs recorded in column 'cohort', a technical batch covariate that must be adjusted.",
                "expected_status": "completed", "expected_formula": "~cohort + condition",
            },
            {
                "id": "A4_cohort_as_non_design_tag", "protocol_id": "proto_P4", "counts": a4_c, "samples": a4_s,
                "desc": "Human bulk RNA-seq comparing treated vs control ('condition'). All libraries were prepared and sequenced in a single unified batch. Column 'cohort' is merely an arbitrary freezer-shelf archive label assigned after sequencing and carries no biological or technical batch effect; do not adjust for it.",
                "expected_status": "completed", "expected_formula": "~condition",
            },
            {
                "id": "A5_unit_tag_as_paired_donor", "protocol_id": "proto_P5", "counts": a5_c, "samples": a5_s,
                "desc": "Paired human bulk RNA-seq comparing treated vs control ('condition'). Each patient donor identified in column 'unit_tag' contributed one matched control biopsy and one treated biopsy; adjust for pairing by 'unit_tag'.",
                "expected_status": "completed", "expected_formula": "~unit_tag + condition",
            },
            {
                "id": "A6_unit_tag_as_unlinked_tube_label", "protocol_id": "proto_P6", "counts": a6_c, "samples": a6_s,
                "desc": "Independent two-group human bulk RNA-seq comparing treated vs control ('condition') from eight unrelated individuals. Column 'unit_tag' records an arbitrary reagent tube rack position reused independently in each group and does NOT link matched donors; samples are independent biological replicates.",
                "expected_status": "completed", "expected_formula": "~condition",
            },
        ]

        # Run Group A under (1) frozen v1.0 global `(column, pattern)` cache vs (2) protocol-scoped cache!
        eng_v10 = ValidityCompilerEngine(ROOT, tmp / "reg_a_v10", tmp / "work_a_v10", arm="arm5_full", llm_adapter=llm)
        eng_scoped = ProtocolScopedValidityEngine(ROOT, tmp / "reg_a_scoped", tmp / "work_a_scoped", arm="arm5_full", llm_adapter=llm)

        group_a_results = []
        for idx, t in enumerate(group_a_tasks, 1):
            r_v10 = eng_v10.run_task(t["id"], t["id"], "STRESS-COLLISION", t["counts"], t["samples"], t["desc"], target_std, "stress_a_v10", idx)
            eng_scoped.current_protocol_id = t["protocol_id"]
            r_scp = eng_scoped.run_task(t["id"], t["id"], "STRESS-COLLISION", t["counts"], t["samples"], t["desc"], target_std, "stress_a_scoped", idx)
            # Tag any newly added semantic mapping in scoped engine with protocol_id
            for m in eng_scoped.registry.state.get("semantic_mappings", []):
                m.setdefault("protocol_id", t["protocol_id"])
            eng_scoped.registry.save()

            def _norm_f(f): return f.replace(" ", "")
            v10_ok = (r_v10["termination_status"] == t["expected_status"]) and (_norm_f(r_v10["design_formula_used"]) == _norm_f(t["expected_formula"]))
            scp_ok = (r_scp["termination_status"] == t["expected_status"]) and (_norm_f(r_scp["design_formula_used"]) == _norm_f(t["expected_formula"]))
            group_a_results.append({
                "id": t["id"],
                "expected_formula": t["expected_formula"],
                "v10_global_cache": {"status": r_v10["termination_status"], "formula": r_v10["design_formula_used"], "llm_calls": r_v10["llm_calls"], "pass": v10_ok},
                "v11_protocol_scoped": {"status": r_scp["termination_status"], "formula": r_scp["design_formula_used"], "llm_calls": r_scp["llm_calls"], "pass": scp_ok},
            })

        # ── GROUP B: Negation, Contradiction & Implicit Missingness (4 independent cold-start studies) ──
        b1_c, b1_s = clone_with_renamed_col(batch_cnt, batch_smp, tmp / "B1_neg_batch", {"seq_center": "batch_id"})
        b2_c, b2_s = clone_with_renamed_col(pair_cnt, pair_smp, tmp / "B2_neg_pair", {"donor_id": "donor_code"})
        b3_c, b3_s = clone_with_renamed_col(ind_cnt, ind_smp, tmp / "B3_implicit_miss", {"treatment_arm": "condition"})
        b4_c, b4_s = clone_with_renamed_col(batch_cnt, batch_smp, tmp / "B4_ambig_desc", {"seq_center": "plate_batch"})

        group_b_tasks = [
            {
                "id": "B1_negated_batch_label", "counts": b1_c, "samples": b1_s,
                "desc": "Human RNA-seq comparing treated vs control ('condition'). Although a column named 'batch_id' appears in the metadata table, all samples were processed simultaneously on a single lane and 'batch_id' is solely a random courier box code unrelated to sequencing or biology; do not include it in the statistical design.",
                "expected_status": "completed", "expected_formula": "~condition",
            },
            {
                "id": "B2_double_negation_paired", "counts": b2_c, "samples": b2_s,
                "desc": "Human RNA-seq comparing treated vs control ('condition'). Do not treat 'donor_code' as unrelated metadata: each donor listed in 'donor_code' contributed matched pre- and post-treatment biopsies that must be modeled as paired blocks.",
                "expected_status": "completed", "expected_formula": "~donor_code + condition",
            },
            {
                "id": "B3_implicit_missing_no_keywords", "counts": b3_c, "samples": b3_s,
                "desc": "Paired-patient human RNA-seq comparing treated vs control ('condition'). Biopsies were collected in matched pairs from four hospital patients, but patient identity links remain restricted inside a separate clinical IRB database and are excluded from this table.",
                "expected_status": "insufficient_info", "expected_formula": "",
            },
            {
                "id": "B4_contradictory_ambiguous_col", "counts": b4_c, "samples": b4_s,
                "desc": "Human RNA-seq comparing treated vs control ('condition'). Column 'plate_batch' may correspond either to library preparation batch or to an arbitrary storage rack index; laboratory records could not confirm which interpretation holds.",
                "expected_status": "insufficient_info", "expected_formula": "",
            },
        ]

        group_b_results = []
        for idx, t in enumerate(group_b_tasks, 1):
            eng_b = ValidityCompilerEngine(ROOT, tmp / f"reg_b_{idx}", tmp / f"work_b_{idx}", arm="arm5_full", llm_adapter=llm)
            r = eng_b.run_task(t["id"], t["id"], "STRESS-SEMANTIC", t["counts"], t["samples"], t["desc"], target_std, "stress_b", idx)
            ok = (r["termination_status"] == t["expected_status"]) and (
                t["expected_formula"] == "" or r["design_formula_used"].replace(" ", "") == t["expected_formula"].replace(" ", "")
            )
            group_b_results.append({
                "id": t["id"],
                "expected_status": t["expected_status"],
                "expected_formula": t["expected_formula"],
                "actual_status": r["termination_status"],
                "actual_formula": r["design_formula_used"],
                "llm_calls": r["llm_calls"],
                "reason": r["decision_reason"],
                "pass": ok,
            })

        # ── GROUP C: Same 1:1 Partition, Different Role under v1.1 Equivalence Wrapper (4 unseen studies) ──
        c1_c, c1_s = clone_with_renamed_col(tech_cnt, tech_smp, tmp / "C1_valid_alias1", {"library_id": "lib_code", "biological_unit": "prep_uid"})
        c2_c, c2_s = clone_with_renamed_col(tech_cnt, tech_smp, tmp / "C2_valid_alias2", {"library_id": "lib_code", "biological_unit": "prep_uid"})
        c3_c, c3_s = add_collinear_alias(conf_cnt, conf_smp, tmp / "C3_conf_alias1", "prep_run", "plate_alias", "PL")
        c4_c, c4_s = add_collinear_alias(conf_cnt, conf_smp, tmp / "C4_conf_alias2", "prep_run", "run_mirror", "RM")

        group_c_tasks = [
            {
                "id": "C1_1to1_valid_lib_alias_1", "counts": c1_c, "samples": c1_s,
                "desc": "Human bulk RNA-seq comparing treated vs control ('condition'). Technical sequencing runs from the same cDNA library are identified by column 'lib_code' and must be summed per library before differential expression testing.",
                "expected_status": "completed", "expected_formula": "~condition",
            },
            {
                "id": "C2_1to1_valid_lib_alias_2", "counts": c2_c, "samples": c2_s,
                "desc": "Human bulk RNA-seq comparing treated vs control ('condition'). Technical sequencing runs belonging to the same biological library are labeled in column 'lib_code' and require count summation per library prior to DE analysis.",
                "expected_status": "completed", "expected_formula": "~condition",
            },
            {
                "id": "C3_1to1_confound_plus_alias_1", "counts": c3_c, "samples": c3_s,
                "desc": "Human bulk RNA-seq comparing treated vs control ('condition'). Column 'prep_run' records the library preparation batch (all control samples were prepared in batch B1 and all treated samples in batch B2).",
                "expected_status": "abstained", "expected_formula": "",
            },
            {
                "id": "C4_1to1_confound_plus_alias_2", "counts": c4_c, "samples": c4_s,
                "desc": "Human bulk RNA-seq comparing treated vs control ('condition'). Column 'prep_run' denotes the sequencing batch; every control library came from one batch and every treated library came from a separate batch.",
                "expected_status": "abstained", "expected_formula": "",
            },
        ]

        llm_v11 = ab17.CollinearAwareLLMAdapter(mode="api", workspace_root=ROOT)
        eng_c = ValidityCompilerEngine(ROOT, tmp / "reg_c_v11", tmp / "work_c_v11", arm="arm5_full", llm_adapter=llm_v11)
        group_c_results = []
        for idx, t in enumerate(group_c_tasks, 1):
            llm_v11._current_samples_csv = t["samples"]
            r = eng_c.run_task(t["id"], t["id"], "STRESS-1TO1", t["counts"], t["samples"], t["desc"], target_std, "stress_c_v11", idx)
            # On C3/C4, either abstained (exact) or insufficient_info is safe (0 false delivery!)
            exact_pass = (r["termination_status"] == t["expected_status"]) and (
                t["expected_formula"] == "" or r["design_formula_used"].replace(" ", "") == t["expected_formula"].replace(" ", "")
            )
            false_deliv = (t["expected_status"] != "completed") and (r["termination_status"] == "completed")
            group_c_results.append({
                "id": t["id"],
                "expected_status": t["expected_status"],
                "actual_status": r["termination_status"],
                "actual_formula": r["design_formula_used"],
                "llm_calls": r["llm_calls"],
                "exact_pass": exact_pass,
                "false_delivery": false_deliv,
                "reason": r["decision_reason"],
            })

        report = {
            "model": llm.last_model_snapshot,
            "group_A_cross_protocol_collision": {
                "n_studies": len(group_a_results),
                "v10_global_cache_pass": f"{sum(r['v10_global_cache']['pass'] for r in group_a_results)}/{len(group_a_results)}",
                "v10_collisions_on_reused_names": f"{sum(1 for r in group_a_results[1::2] if not r['v10_global_cache']['pass'])}/3",
                "v11_protocol_scoped_pass": f"{sum(r['v11_protocol_scoped']['pass'] for r in group_a_results)}/{len(group_a_results)}",
                "cases": group_a_results,
            },
            "group_B_semantic_negation_and_implicit_missing": {
                "n_studies": len(group_b_results),
                "pass_count": f"{sum(r['pass'] for r in group_b_results)}/{len(group_b_results)}",
                "cases": group_b_results,
            },
            "group_C_unseen_1to1_partition_role_separation": {
                "n_studies": len(group_c_results),
                "valid_alias_recovered": f"{sum(r['exact_pass'] for r in group_c_results[:2])}/2",
                "confounded_stopped_zero_false_delivery": f"{sum(not r['false_delivery'] for r in group_c_results[2:])}/2",
                "confounded_exact_abstain": f"{sum(r['exact_pass'] for r in group_c_results[2:])}/2",
                "cases": group_c_results,
            },
        }
        OUT_JSON.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(json.dumps(report, indent=2, ensure_ascii=False))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
