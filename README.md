# BioSeeki: Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows

**Author:** Chen Li (College of Animal Sciences, Zhejiang University, Hangzhou, China; `lichenphd@zju.edu.cn`)  
**Repository:** https://github.com/zjuphD/bioseeki-validity · **License:** MIT

Reproducibility package, prospectively code-frozen workflow compilation core, isolated offline referees, canonical run ledger (`5,662` audited executions), and manuscript artifacts for the paper **"BioSeeki: Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows"** (target venue: *Future Generation Computer Systems*, ISSN 0167-739X).

---

## Repository Structure

```text
bioseeki-validity-paper/
├── src/
│   ├── validity_compiler/          # FROZEN v1.0 Bulk RNA-seq core (SHA-256 locked, 0 edits)
│   │   ├── probe.py                # M1: Deterministic structural probe (0 LLM)
│   │   ├── router.py               # M2: Fail-closed applicability matcher & role cache
│   │   ├── capsules.py             # Versioned capsule & role-mapping registry
│   │   ├── adapt_llm.py            # M4: Source-quoted LLM role assignment
│   │   ├── verify.py               # M6: 3-layer oracle-free acceptance gate
│   │   ├── arm1_agent.py           # Arm 1: Pure coding agent + history baseline
│   │   └── r_templates/run_deseq2_capsule.R
│   └── sc_pseudobulk_compiler/     # Cross-modality scRNA-seq pseudobulk adapter (M1-SC / M6-SC)
│       ├── sc_engine.py
│       └── r_templates/run_sc_pseudobulk_deseq2.R
├── referee/                        # Strictly isolated offline scoring & manifests
│   ├── score_run.py                # Bulk RNA-seq independent referee (8/8 mutation tested)
│   ├── score_sc_run.py             # Single-cell pseudobulk independent referee
│   ├── heldout_sim_manifest.json   # 229 hash-locked simulated bulk studies
│   └── sc_heldout_manifest.json    # 24 hash-locked simulated scRNA-seq studies
├── scripts/                        # End-to-end audit, evaluation, Phase R1/v3 & plotting scripts (01–36)
├── audit_reports/                  # SHA-256 freeze manifest, ERCC92, LOO/KS, null grids, M6 fault, stress logs
├── paper_outputs/                  # master_run_ledger.csv, r1_revised_statistics.json, Figs 1–7 (PDF+PNG)
└── manuscript/                     # Synchronized .md, elsarticle .tex, references.bib, Supplementary_Materials.md, v3 PDFs, FGCS Highlights & Cover Letter
```

---

## Environment Lock & Prospective Code Freeze

- **R Environment**: `R 4.5.3 (arm64)` + `Bioconductor 3.22` + `DESeq2 1.50.2` (full package lock in `r_env_full_lock.json`).
- **Python Environment**: Python `3.14` (`matplotlib`, `numpy`, `scipy`).
- **Code Freeze Manifest**: `audit_reports/09_code_freeze_manifest.json` (locked `2026-12-10T03:23:51Z` prior to unsealing any held-out dataset; all 8 files in `src/validity_compiler/` remain byte-identical across Phases 1–3 and Major Revision Phase R1).

---

## Step-by-Step Reproduction

### 1. Deterministic Verification & Statistical Audits (0 LLM Calls)
```bash
python3 scripts/05_test_referee_mutants.py         # 8/8 offline referee mutation tests
python3 scripts/07_test_isolation_and_engine.py    # Engine isolation & unit tests (4/4)
Rscript scripts/12_null_500_calibration.R          # 500-seed global-null DESeq2 audit
Rscript scripts/29_null_sensitivity_audit.R        # 800-seed n=4/6/10 Wald & LRT audit
python3 scripts/28_ercc_external_calibration.py    # External Thermo Fisher ERCC92 calibration (R1)
python3 scripts/36_ercc_loo_and_null_ks_audit.py   # ERCC92 Leave-One-Out (15-vs-1) + Null raw-p KS audit
python3 scripts/30_m6_fault_injection_ablation.py  # M6 controlled fault injection & mutation manifest (F1–F6)
```

### 2. Primary Bulk Benchmark, Strong `Arm 3c` Control, & Adversarial Stress Tests
Configure `.env.local` with `BIOSEEKI_LLM_BASE_URL`, `BIOSEEKI_LLM_API_KEY`, and `BIOSEEKI_LLM_MODEL` (**never commit `.env.*`**):
```bash
python3 scripts/09_run_heldout_eval.py --llm-mode api --tracks real_independent real_carry_over sim_229_carry_over
python3 scripts/31_run_arm3c_same_cache.py                   # Strong Arm 3c same-cache control (no M6)
python3 scripts/32_semantic_and_cache_collision_stress.py    # 14-study adversarial Group A/B/C stress test
```

### 3. Nine-Model Cross-Ecosystem Evaluation (`R1–R8` + `sim55`), v1.1 Ablation, & Single-Cell Transfer
```bash
# Example single-model run across 9-model structured matrix
python3 scripts/14_run_phase2_expansion.py \
  --env-file .env.openrouter --model qwen/qwen4-35b-a3b --model-tag qwen4_35b \
  --temperature 0.0 --tracks crossmodel_real9 crossmodel_sim55 --no-resume

python3 scripts/17_run_v11_ablation.py                       # Post-hoc v1.1 1:1 collapse ablation
Rscript scripts/23_generate_sc_pseudobulk_suite.R            # 24 simulated multi-donor scRNA-seq cohorts
bash scripts/26_run_all_sc_3models.sh                        # 3-model single-cell pseudobulk evaluation
```

### 4. Canonical Run Ledger, Revised Figures (Figs 1–7), & v2 Peer-Review PDFs
```bash
python3 scripts/33_build_master_ledger_and_stats.py          # Canonical 4,303-row ledger + unified v3 stats
python3 scripts/34_generate_revised_figs_1_4_5_6_7.py        # Colorblind-safe Okabe-Ito Figs 1, 4, 5, 6, 7
python3 scripts/35_generate_revised_figs_2_3.py              # Revised Figs 2 & 3 (Full Cache, 50 sims, F4b split)
python3 scripts/27_build_review_pdf.py                       # Build BioSeeki_Manuscript_Review_v3.pdf & Supplementary_v3.pdf
```

---

## Clean Peer-Review & Public Release Packaging Checklist

Before creating a peer-review archive or public release repository, **exclude** all local secrets, ephemeral execution outputs, and machine-specific binary libraries:
- `.env*` (local API credentials — strictly `.gitignore`d and never included in releases)
- `results/` (raw intermediate run artifacts regenerated by scripts)
- `r_lib/` (platform-specific compiled R binary library; reproduce from `r_env_full_lock.json`)
- `paper_outputs/pdf_preview*/` (local PNG inspection renders)
