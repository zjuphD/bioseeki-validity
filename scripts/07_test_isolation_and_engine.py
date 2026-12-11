#!/usr/bin/env python3
"""Unit & Security Isolation Tests for ValidityCompilerEngine (uses ONLY Dev split!)."""

from __future__ import annotations

import json
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from validity_compiler import ValidityCompilerEngine, probe_study_structure  # noqa: E402


def main() -> int:
    # 1. Test pure-code structural prober on REAL airway (zero column-name hardcoding!)
    aw = ROOT / "data" / "audited" / "D3_airway_GSE52778"
    p_aw = probe_study_structure(
        aw / "counts.csv",
        aw / "samples.csv",
        {"variable": "dex", "numerator": "trt", "denominator": "untrt", "species": "Homo sapiens", "reference": "Ensembl"},
    )
    pair_cols = [c["column"] for c in p_aw["candidates"]["pairing"]]
    assert "cell" in pair_cols, f"Expected 'cell' detected as pairing candidate on airway, got {pair_cols}"
    print("[PASS] T1: probe.py detected 'cell' as 1:1 pairing candidate on real airway (0 LLM, 0 hardcoded names)")

    # 2. Test pure-code structural prober on Dev complete confounding (column named 'prep_run'!)
    d4 = ROOT / "data" / "sim_dev" / "D4_sim_dev_conf"
    d4_brief = json.loads((d4 / "study_brief.json").read_text(encoding="utf-8"))
    p_d4 = probe_study_structure(d4 / "counts.csv", d4 / "samples.csv", d4_brief["target_comparison"])
    conf_cols = [c["column"] for c in p_d4["candidates"]["confounding"]]
    assert "prep_run" in conf_cols, f"Expected 'prep_run' detected as confounding candidate, got {conf_cols}"
    print("[PASS] T2: probe.py detected 'prep_run' as block-diagonal confounding candidate on D4")

    # 3. Test pure-code structural prober on Dev multi-run libraries (D6)
    d6 = ROOT / "data" / "sim_dev" / "D6_sim_dev_techruns"
    d6_brief = json.loads((d6 / "study_brief.json").read_text(encoding="utf-8"))
    p_d6 = probe_study_structure(d6 / "counts.csv", d6 / "samples.csv", d6_brief["target_comparison"])
    col_cols = [c["column"] for c in p_d6["candidates"]["collapse"]]
    assert "library_id" in col_cols, f"Expected 'library_id' detected as multi-run collapse candidate, got {col_cols}"
    print("[PASS] T3: probe.py detected 'library_id' as multi-run collapse candidate on D6")

    # 4. Engineering Referee Isolation Guard: MUST reject ANY path pointing into referee/
    with tempfile.TemporaryDirectory() as tmp:
        eng = ValidityCompilerEngine(ROOT, pathlib.Path(tmp) / "reg", pathlib.Path(tmp) / "runs", arm="arm5_full")
        blocked = False
        try:
            eng.run_task(
                case_id="evil_referee_probe",
                source_study_id="evil",
                perturbation_family="security",
                counts_csv=ROOT / "referee" / "heldout_sim_manifest.json",
                samples_csv=d4 / "samples.csv",
                study_description="Attempt to read hidden referee directory",
                target_spec=d4_brief["target_comparison"],
            )
        except PermissionError as exc:
            blocked = "ISOLATION VIOLATION" in str(exc)
        assert blocked, "Engine failed to block access to referee/ directory!"
    print("[PASS] T4: Engineering path isolation guard blocked access to referee/ (PermissionError raised)")

    print("\nALL 4 UNIT & ISOLATION TESTS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
