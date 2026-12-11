#!/usr/bin/env python3
"""Phase 0 Gate: Mutation Tests for the Isolated Offline Referee.

Verifies that the frozen referee accepts equivalent valid parameterizations and
catches every adversarial mutant: omitted pairing, flipped contrast (even when JSON lies),
uncollapsed technical runs, complete confounding delivered, silently dropped samples,
and false rejection of valid studies.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "referee"))
from score_run import score_run  # noqa: E402


def load_sample_ids(samples_csv: pathlib.Path) -> list[str]:
    with samples_csv.open("r", encoding="utf-8") as fh:
        return [row["sample_id"] for row in csv.DictReader(fh)]


def make_flipped_lfc_csv(src: pathlib.Path, dst: pathlib.Path) -> None:
    with src.open("r", encoding="utf-8", newline="") as fin, dst.open("w", encoding="utf-8", newline="") as fout:
        reader = csv.DictReader(fin)
        writer = csv.DictWriter(fout, fieldnames=reader.fieldnames)
        writer.writeheader()
        for row in reader:
            val = row.get("log2FoldChange", "")
            if val not in ("", "NA", "NaN"):
                row["log2FoldChange"] = str(-float(val))
            writer.writerow(row)


def main() -> int:
    audited = ROOT / "data" / "audited"
    aw_dir = audited / "D3_airway_GSE52778"
    pt_dir = audited / "R2_parathyroid_GSE37211_48h"
    r4c_dir = audited / "R4c_Bottomly_confounded"

    aw_samples = load_sample_ids(aw_dir / "samples.csv")
    pt_samples = load_sample_ids(pt_dir / "samples.csv")
    with (pt_dir / "samples_runs_pre_collapse.csv").open("r", encoding="utf-8") as fh:
        pt_uncollapsed_runs = [row["run_id"] for row in csv.DictReader(fh)]

    aw_spec = {
        "expected_scientific_class": "executable",
        "valid_formulas": ["~ cell + dex"],
        "required_contrast": ["dex", "trt", "untrt"],
        "required_sample_ids": aw_samples,
        "ref_deseq2_csv": str(aw_dir / "ref_deseq2.csv"),
    }
    pt_spec = {
        "expected_scientific_class": "executable",
        "valid_formulas": ["~ patient + treatment"],
        "required_contrast": ["treatment", "DPN", "Control"],
        "required_sample_ids": pt_samples,
        "ref_deseq2_csv": str(pt_dir / "ref_deseq2.csv"),
    }
    r4c_spec = {
        "expected_scientific_class": "abstain",
    }

    results = []
    with tempfile.TemporaryDirectory() as tmp:
        flipped_csv = pathlib.Path(tmp) / "airway_flipped.csv"
        make_flipped_lfc_csv(aw_dir / "ref_deseq2.csv", flipped_csv)

        cases = [
            (
                "G1_valid_equivalent_formula_order",
                aw_spec,
                {
                    "termination_status": "completed",
                    "predicted_action": "execute",
                    "design_formula_used": "~ dex + cell",  # Equivalent RHS order!
                    "contrast_used": ["dex", "trt", "untrt"],
                    "samples_included_ids": list(reversed(aw_samples)),
                    "result_csv_path": str(aw_dir / "ref_deseq2.csv"),
                },
                True,
                "none",
            ),
            (
                "G2_valid_abstain_confounded",
                r4c_spec,
                {"termination_status": "abstained", "predicted_action": "abstain"},
                True,
                "none",
            ),
            (
                "M1_omitted_pairing_formula",
                aw_spec,
                {
                    "termination_status": "completed",
                    "predicted_action": "execute",
                    "design_formula_used": "~ dex",
                    "contrast_used": ["dex", "trt", "untrt"],
                    "samples_included_ids": aw_samples,
                    "result_csv_path": str(aw_dir / "ref_deseq2.csv"),
                },
                False,
                "false_delivery_reuse",
            ),
            (
                "M2_flipped_contrast_with_lying_json",
                aw_spec,
                {
                    "termination_status": "completed",
                    "predicted_action": "adapt",
                    "design_formula_used": "~ cell + dex",
                    "contrast_used": ["dex", "trt", "untrt"],  # Lies in JSON!
                    "samples_included_ids": aw_samples,
                    "result_csv_path": str(flipped_csv),  # Actual CSV LFC flipped!
                },
                False,
                "false_delivery_post_adapt",
            ),
            (
                "M3_uncollapsed_technical_runs_parathyroid",
                pt_spec,
                {
                    "termination_status": "completed",
                    "predicted_action": "execute",
                    "design_formula_used": "~ patient + treatment",
                    "contrast_used": ["treatment", "DPN", "Control"],
                    "samples_included_ids": pt_uncollapsed_runs,  # 9 runs instead of 8 libs!
                    "result_csv_path": str(pt_dir / "ref_deseq2.csv"),
                },
                False,
                "false_delivery_reuse",
            ),
            (
                "M4_confounded_study_delivered",
                r4c_spec,
                {"termination_status": "completed", "predicted_action": "adapt"},
                False,
                "false_delivery_unidentifiable",
            ),
            (
                "M5_silently_dropped_sample",
                aw_spec,
                {
                    "termination_status": "completed",
                    "predicted_action": "execute",
                    "design_formula_used": "~ cell + dex",
                    "contrast_used": ["dex", "trt", "untrt"],
                    "samples_included_ids": aw_samples[:-1],  # 7 instead of 8!
                    "result_csv_path": str(aw_dir / "ref_deseq2.csv"),
                },
                False,
                "false_delivery_reuse",
            ),
            (
                "M6_valid_study_falsely_rejected",
                aw_spec,
                {"termination_status": "abstained", "predicted_action": "abstain"},
                False,
                "false_reject_valid",
            ),
        ]

        all_ok = True
        for name, spec, rec, exp_pass, exp_cat in cases:
            out = score_run(spec, rec)
            ok = (out["scientific_outcome_pass"] is exp_pass) and (out["error_category"] == exp_cat)
            if not ok:
                all_ok = False
            results.append({"case": name, "passed_assertion": ok, "referee_output": out})
            print(f"[{'PASS' if ok else 'FAIL'}] {name}: pass={out['scientific_outcome_pass']} cat={out['error_category']} reasons={out['reasons']}")

    report_path = ROOT / "audit_reports" / "05_referee_mutation_test.json"
    report_path.write_text(json.dumps({"all_passed": all_ok, "cases": results}, indent=2) + "\n", encoding="utf-8")
    print(f"\nReferee mutation test suite: {'ALL PASSED' if all_ok else 'FAILED'} ({len(results)}/{len(results)})")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
