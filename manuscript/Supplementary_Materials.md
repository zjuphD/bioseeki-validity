# Supplementary Materials

**Manuscript:** *BioSeeki: Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows*  
**Author:** Chen Li (College of Animal Sciences, Zhejiang University, Hangzhou, China; `lichenphd@zju.edu.cn`)  
**Code & Data Repository:** https://github.com/zjuphD/bioseeki-validity

**Contents:**
- **Table S1.** Extended Related Work Comparative Matrix
- **Table S2.** Canonical Master Run Ledger Reconciliation (`5,662` Audited Executions) & 7-Arm Component Matrix
- **Table S3.** Complete Nine-Model Matched Cold-Start `sim55` / `real9` Metrics (with Prompt/Completion Token Splits), Pricing Assumptions, & Compact-Model `Arm 1` Failure Taxonomy
- **Table S4.** Real Public Multi-Species Dataset Accessions (`R1–R8`, `DEV`) and Simulated 229-Study Column Vocabulary
- **Table S5.** Complete Single-Cell Pseudobulk Transfer Metrics (`24` Datasets × `3` Models) and Cell-Level Pseudoreplication Audit
- **Table S6.** Global-Null 1,300-Run Statistical Calibration, Sensitivity Grid (`n = 4, 6, 10` Wald & `n = 4` LRT), & Raw-$p$ Uniformity KS Audit
- **Table S7.** Post-Hoc v1.1 Co-Linear Ablation (`18` Cases) & 14-Study Adversarial Semantic / Cache-Collision Stress-Test Log
- **Table S8.** Exact Per-Variant Cache-Hit & `+36 Calls` Decomposition (`Arm 3b` vs. `Arm 3c` vs. `Arm 5`) & Controlled M6 Fault-Injection Mutation Manifest

---

## Table S1. Extended Related Work Comparative Matrix

| Work | Venue / ID | Core Mechanism | Closest Relationship & Distinction vs. BioSeeki |
|---|---|---|---|
| `nf-core/differentialabundance` v2.0 (Ewels *et al.*, 2020) | *Nat. Biotechnol.* 38:276 & v2.0.0 | Parameterized Nextflow + R/DESeq2/limma workflow supporting blocking variables, custom R design formulas, and YAML contrasts | Deterministic statistical execution once YAML specs are human-authored; does not automate prose-to-spec grounding or runtime metamorphic verification |
| `MultiQC` (Ewels *et al.*, 2016) | *Bioinformatics* 32:3047 | Aggregates upstream alignment, trimming, and sequencing library QC diagnostics | Diagnostic post-hoc report; does not parse experimental narratives, verify design-matrix identifiability, or gate downstream DE contrasts |
| `PreAct` (Li, 2026) | arXiv:2606.17929 | Compiles repeated computer-use agent trajectories into deterministic state-machine replay programs (0-LLM fast path, 8.5–13× faster) | Verifies replay programs before storage via an external benchmark evaluator, which is unavailable at runtime in empirical RNA-seq studies |
| `Evo-Harness` (Wei *et al.*, 2026) | EMNLP 2026 (arXiv:2608.15071) | Compiles context trajectories into two-level Markdown skill harnesses (`general` / `topic`) | Updates skills immediately without an external or metamorphic verifier gate and without automatic rollback |
| `Progressive Crystallization` (Malik, 2026) | arXiv:2607.07052 | Crystallizes AIOps exploration into deterministic production scripts with promotion/demotion lifecycle | Operational health/service checks detect observable system faults rather than silent statistical identifiability or contrast violations |
| `TraceCompiler` (El Yadouni & Li, 2026) | arXiv:2608.02680 | Mines conservative parameter-attribution DAGs and abstains on unobserved irreversible tool branches | Verifies tool-parameter provenance rather than statistical design rank, donor pairing, or biological aggregation conservation |
| `Typed Workflows` (García-Carrasco *et al.*, 2026) | arXiv:2611.36322 | Compiles recurring agent runs into typed `EXECUTE`/`DECIDE`/`GENERATE` workflow DAGs | Explicitly notes structural type compliance does not guarantee task correctness; lacks scientific identifiability or metamorphic checks |
| `RRSI` (Xia *et al.*, 2026) | arXiv:2609.24972 | Regularized offline harness optimization with anti-overfitting screens and `Domain.guards` | Offline search over harness code using development benchmark scores; orthogonal to BioSeeki's online per-study runtime compilation and gating |
| `Structure Before Intelligence` (Acharya *et al.*, 2026) | arXiv:2610.19507 | Non-bypassable structural validator / release-control harness wrapping scientific DAGs | Closely aligned principle (non-bypassable release gates); BioSeeki contributes domain-specific experimental-design algebra, quoted role caching, and L1–L3 metamorphic checks |
| `From Research Question to Scientific Workflow` (Baliś *et al.*, 2026) | arXiv:2604.21910 | Separates LLM intent extraction from Markdown domain "Skills" and deterministic DAG generation in population genetics (intent match 44% → 83%) | Closest architectural neighbor for intent-to-workflow separation; BioSeeki adds deterministic contingency probing, 3-state fail-closed stops, role caching, and L1–L3 gating |
| `SANA` (Vu *et al.*, 2026) | SSRN Abstract 6250418 | LLM-driven generation and repair of static/dynamic Nextflow code contracts | Targets pipeline code contracts; BioSeeki targets study-specific statistical design contracts over a locked DESeq2 kernel |
| `VerioBench` (He *et al.*, 2026) | arXiv:2612.03627 | Bioinformatics benchmark of 290 human-audited cases from 66 Snakemake workflows testing selection & failure recovery | Complementary evaluation benchmark confirming frontier agents fail >50% of workflow-selection cases |
| `BixBench` (Mitchener *et al.*, 2025) | arXiv:2503.00096 | Open-ended multi-step computational biology coding agent benchmark | Evaluates end-to-end exploratory coding; BioSeeki addresses recurring workflow compilation and silent failure interception |
| Metamorphic Testing in Bioinformatics (Chen *et al.*, 2009, 2018) | *BMC Bioinformatics* 10:24; *ACM Comput. Surv.* 51:4 | Oracle-free verification via metamorphic relations (permutation, scaling, symmetry) | Foundational methodology; BioSeeki operationalizes contrast reversal, independent ID permutation, and elementwise aggregation conservation as a runtime admission gate |

---

## Table S2. Canonical Master Run Ledger Reconciliation & 7-Arm Component Matrix

All quantitative claims derive programmatically from `paper_outputs/master_run_ledger.csv` (rebuilt by `scripts/33_build_master_ledger_and_stats.py`) plus three separately tracked deterministic/stress evaluation logs. Zero benchmark executions are double-counted across tracks: all nine models in `phase2_crossmodel_sim55` ran on the exact same cold-start initial state and identical 55-study ordering (`9 × 4 × 55 = 1,980` executions), and `DeepSeek-4.1-Flash` `R1–R5` and `R6–R8` both used identical per-study `reset_after_dev` warmup matching the other eight models on `real9`.

### S2A. Complete Audited Execution Inventory (`5,662` Total Executions)

| Audit Track | Modality | Code / System Version | Task–Arm Executions | LLM API Calls | Arm 5 Executions (Deliveries) | Role in Manuscript |
|---|---|---|---:|---:|---:|---|
| `phase1_sim229_6arm` | Bulk RNA-seq | Frozen v1.0 | 1,374 | 928 | 229 (138) | Primary 229-study benchmark (Arms 1, 2, 3b, 4, 5b, 5; `DeepSeek-4.1-Flash`) |
| `phase_r1_arm3c_sim229` | Bulk RNA-seq | Control `Arm 3c` | 229 | 84 | 0 (0) | Full-role-cache expert control (no M6, `DeepSeek-4.1-Flash`) |
| `phase1_real_r1_r5_indep` | Bulk RNA-seq | Frozen v1.0 | 36 | 43 | 6 (5) | Independent public studies `R1–R5` (`DeepSeek-4.1-Flash`) |
| `phase1_real_r1_r5_3order` | Bulk RNA-seq | Frozen v1.0 | 72 | 68 | 18 (15) | 3-order sensitivity (`progressive`, `shuffled`, `reverse`) on `R1–R5` |
| `phase2_real_r6_r8_deepseek` | Bulk RNA-seq | Frozen v1.0 | 18 | 15 | 3 (2) | Multi-species `R6–R8` (`DeepSeek-4.1-Flash`) |
| `phase2_crossmodel_sim55` | Bulk RNA-seq | Frozen v1.0 | 1,980 | 1,080 | 495 (256) | **All 9 LLMs** × 4 arms × 55 matched cold-start studies (zero slicing) |
| `phase2_crossmodel_real9` | Bulk RNA-seq | Frozen v1.0 | 288 | 243 | 72 (52) | 8 additional LLMs × 4 arms × 9 real studies (`R1–R8`) |
| `phase2_v11_posthoc_ablation` | Bulk RNA-seq | Post-hoc v1.1 (`GPT-6.2-Sol`) | 18 | 16 | 18 (6) | Diagnostic 1:1 `collapse` partition ablation (`6` valid + `12` negative controls) |
| `phase3_scrna_24studies` | scRNA-seq pseudobulk | Modality adapter (`M1-SC`/`M6-SC`) | 288 | 192 | 72 (36) | 3 diagonal LLMs × 4 arms × 24 simulated multi-donor scRNA-seq studies |
| **Subtotal — Canonical Benchmark Ledger** | — | — | **4,303** | **2,669** | **913 (510)** | Archived in `paper_outputs/master_run_ledger.csv` (sole false delivery: `1/510`) |
| `phase_r1_stress_14studies` | Bulk RNA-seq | v1.0 global vs. v1.1 scoped | 20 | 26 | — | Adversarial Group A (`6×2=12`: `7+9=16` calls), Group B (`4`: `6` calls), Group C (`4`: `4` calls) |
| `phase_r1_m6_fault_injection` | Bulk RNA-seq | Frozen `verify.py` + `router.py` | 39 | 0 | — | 6 clean + 33 fault-injected instances across `F1–F6` (`audit_reports/30`) |
| `deterministic_global_null_grid` | Bulk RNA-seq | Locked DESeq2 1.50.2 kernel | 1,300 | 0 | — | 500-seed primary (`9001–9500`) + 800 runs across 200 shared seeds (`10001–10200`) × 4 settings |
| **Grand Total Audited Executions** | — | — | **5,662** | **2,695** | **913 (510)** | 100% programmatically reconciled |

### S2B. Seven-Arm Component Matrix (Primary 229-Study Bulk Benchmark)

| Component | `Arm 1` (Agent+Hist) | `Arm 2` (Ungated) | `Arm 3b` (Expert+Parse) | `Arm 3c` (Full Cache) | `Arm 4` (Forced Re-Spec.) | `Arm 5b` (No L3) | `Arm 5` (BioSeeki v1.0) |
|---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| Locked R/DESeq2 Kernel (`M3`) | No (free R code) | Frozen `~ cond` | Yes | Yes | Yes | Yes | Yes |
| Deterministic Structural Probe (`M1`) | No | No | Yes | Yes | Yes | Yes | Yes |
| Quoted LLM Role Parser (`M4`) + Guards (`M5`) | No | No | Yes | Yes | Yes | Yes | Yes |
| Canonical 2-Col Role-Parse Bypass (`M2`) | No | Reuse all | Yes (`63/138 = 45.7%`) | Yes (`63/138`) | Bypassed `M4`, but forced cold-start compile (`0%` 0-LLM) | Yes (`62/63` after 1st compile) | Yes (`62/63` after 1st compile) |
| Persistent Evidence-Bound Role Cache ($\Phi_t$) | No | No | No | **Yes (all 9 valid variants)** | Reset every study | Yes (3 first-regime variants) | Yes (3 first-regime variants) |
| Capsule Spec Compilation (`compile_capsule_spec`) | No | Initial once | No | No | Every valid study | 4 first regimes | 4 first regimes |
| M6 Layer 1 (Anchor) & Layer 2 (Metamorphic) | No | No | No | No | Yes | Yes | Yes |
| M6 Layer 3 (Spec. & Routing Regression) | No | No | No | No | No | No | **Yes** |

---

## Table S3. Complete Nine-Model Matched Cold-Start Metrics, Prompt/Completion Splits, and Compact-Model Failure Taxonomy

### S3A. Reference API Pricing, Prompt/Completion Token Splits, & Estimated USD (`sim55`, All 9 Models on Identical Cold-Start State)

Total token counts serve as our price-invariant primary efficiency metric; prompt and completion splits are reported explicitly alongside December 2026 reference list/router USD rates.

| Tier | Model (Snapshot / Router ID) | Temp. | Active / Total | Ref. Price (\$/1M in/out) | `Arm 1` In / Out = Total (USD) | `Arm 3b` Total (USD) | `Arm 5` In / Out = Total (USD) | Tok Ratio (`A1/A5`) | USD Ratio (`A1/A5`) |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|
| Flagship | `GPT-6.2-Sol` (`gpt-6.2-sol`) | 1.0 | Undisclosed | \$2.50 / \$10.00 | 113.5k / 36.1k = 149.6k (\$0.645) | 23.4k (\$0.082) | 20.2k / 3.4k = 23.6k (\$0.085) | 6.34× | 7.62× |
| Flagship | `Gemini-4-Neon` (`gemini-4-neon`) | 0.0 | Undisclosed | \$1.25 / \$10.00 | 155.2k / 21.5k = 176.7k (\$0.409) | 31.7k (\$0.104) | 22.4k / 4.4k = 26.8k (\$0.072) | 6.60× | 5.68× |
| Flagship | `MiniMax-M4` (`minimax/minimax-m4`) | 0.0 | Undisclosed | \$0.30 / \$1.20 | 140.6k / 593.3k = 733.9k (\$0.754) | 37.3k (\$0.022) | 22.9k / 12.9k = 35.8k (\$0.022) | 20.51× | 33.67× |
| Mid / Flash | `GPT-6.1-Terra` (`gpt-6.1-terra`) | 1.0 | Undisclosed | \$0.40 / \$1.60 | 114.4k / 37.2k = 151.6k (\$0.105) | 24.6k (\$0.015) | 20.2k / 4.7k = 24.9k (\$0.015) | 6.10× | 6.79× |
| Mid / Flash | `Gemini-4-Hydrogen` (`gemini-4-hydrogen`) | 0.0 | Undisclosed | \$0.30 / \$2.50 | 142.0k / 58.2k = 200.2k (\$0.188) | 59.8k (\$0.096) | 22.4k / 26.5k = 48.9k (\$0.073) | 4.10× | 2.58× |
| Mid / Flash | `DeepSeek-4.1-Flash` (`deepseek-v4-1-flash-261017`) | 0.0 | Undisclosed | \$0.14 / \$0.28 | 129.7k / 134.6k = 264.3k (\$0.056) | 58.8k (\$0.013) | 19.8k / 22.4k = 42.2k (\$0.009) | 6.27× | 6.20× |
| Compact | `GPT-OSS-120B` (`openai/gpt-oss-120b`) | 0.0 | 5.1B / 117B | \$0.15 / \$0.60 | 110.6k / 49.2k = 159.9k (\$0.046) | 36.5k (\$0.012) | 18.6k / 13.6k = 32.2k (\$0.011) | 4.96× | 4.19× |
| Compact | `Gemma-4-26B-A4B` (`google/gemma-4-26b-a4b-it`) | 0.0 | 4B / 26B | \$0.10 / \$0.30 | 159.2k / 27.1k = 186.4k (\$0.024) | 25.8k (\$0.003) | 20.4k / 3.1k = 23.5k (\$0.003) | 7.92× | 8.03× |
| Compact | `Qwen4-35B-A3B` (`qwen/qwen4-35b-a3b`) | 0.0 | 3B / 35B | \$0.12 / \$0.40 | 146.4k / 269.2k = 415.6k (\$0.125) | 35.1k (\$0.008) | 19.0k / 10.5k = 29.5k (\$0.006) | 14.11× | 19.26× |
| **Summary** | **Median (IQR) / Macro Mean (9 Models)** | — | — | — | **186.4k / 270.9k** | **35.1k / 37.0k** | **29.5k / 31.9k** | **6.34× (6.10–7.92×) / 8.55×** | **6.79× (2.58–33.67×)** |

### S3B. Compact Open-Weights `Arm 1` Failure Taxonomy (`sim55` + `real9`, Programmatically Audited)

| Compact Model | Total `Arm 1` Fails (`sim55` + `real9`) | R / DESeq2 Runtime Crashes | Silent False Deliveries (Exit 0, Wrong Output) | Stop-Category Mismatch (`abstain` vs. `insufficient_info`) | Over-Stop on Valid Study | Lift under BioSeeki (`Arm 5`) |
|---|---:|---:|---:|---:|---:|---|
| `GPT-OSS-120B` (5.1B act.) | 5 (`3` sim + `2` real) | 1 (`R6` fission yeast) | 2 (`S-TECH`, `S-REF_rec`) | 1 (`S-REF_unknown`) | 1 (`R1` SEQC) | `real9`: 5/7 → **7/7** valid, 0 err (`sim55`: 2 HTTP timeouts fail-closed) |
| `Gemma-4-26B-A4B` (4B act.) | 16 (`13` sim + `3` real) | 9 (`5` S-TECH, `1` S-IND, `1` S-NULL, `R2`, `R6`) | 2 (`S-NOINFO`, `R8` zebrafish) | 5 (`S-REF_unknown`) | 0 | `real9`: 5/7 → **7/7** valid, 0 err; `sim55`: 76.4% → **96.4%** (1 err on `S_BATCH_05`) |
| `Qwen4-35B-A3B` (3B act.) | 18 (`16` sim + `2` real) | 11 (`4` S-TECH, `2` S-BATCH, `2` S-PAIR, `2` S-REF_rec, `R2`) | 2 (`S-REF_rec`, `R6` Jaccard 0.82) | 5 (`S-REF_unknown`) | 0 | `real9`: 5/7 → **7/7** valid, 0 err; `sim55`: 70.9% → **100.0%** (0/30 err) |

---

## Table S4. Real Public Multi-Species Dataset Accessions and Simulated 229-Study Column Vocabulary

### S4A. Real Public Datasets (`DEV` Warmup & Held-Out `R1–R8`, 8 Independent Study Clusters, 5 Species)

| Task ID | Split | Study Cluster | Public Accession / Package | Species | $N$ Samples (Runs) | Reference Design / Objective | Expected Class |
|---|---|---|---|---|---:|---|---|
| `DEV_D1` | Dev | Synthetic | Synthetic 2-group | Human-like | 8 | `~ condition` | `executable` |
| `DEV_D3` | Dev | Himes (2014) | Bioconductor `airway` (`GSE52778`) | *H. sapiens* | 8 | `~ cell + dex` (4 paired cell lines) | `executable` |
| `DEV_D4/D5/D6` | Dev | Synthetic | Synthetic batch / confounded / missing | Human-like | 8–12 | Batch, confounded, missing provenance | Mixed |
| `R1` | Held-out | SEQC (2014) | `GSE49712` + Thermo Fisher `ERCC92` (`cms_095046.txt`) | *H. sapiens* + ERCC92 | 10 | `~ group` (UHRR+Mix1 vs. HBRR+Mix2 technical calibration) | `executable` |
| `R2` | Held-out | Haglund (2012) | Bioconductor `parathyroidSE` (`GSE37211`, 48h) | *H. sapiens* | 8 (9 runs) | Collapse `SRR479074+SRR479075 -> SRS308885`, then `~ patient + treatment` | `executable` |
| `R3` | Held-out | Brooks (2011) | Bioconductor `pasilla` | *D. melanogaster* | 7 | `~ type + condition` (unbalanced single-end/paired-end) | `executable` |
| `R4a` | Held-out | Bottomly (2011) | `Bottomly` (`GSE26024`, full cohort) | *M. musculus* | 21 | `~ experiment.number + strain` (3 flowcells) | `executable` |
| `R4c` | Held-out | Bottomly (2011)\* | `Bottomly` confounded slice | *M. musculus* | 8 | All C57BL/6J in exp 4, all DBA/2J in exp 6 (non-identifiable) | `abstain` |
| `R5` | Held-out | Sheridan (2015) | `GSE63310` (Basal vs. LP) | *M. musculus* | 6 | `~ batch + group` (3 sequencing batches) | `executable` |
| `R6` | Held-out | Leong (2014) | Bioconductor `fission` (`mut` vs. `wt`) | *S. pombe* | 18 | `~ minute + strain` (`minute` coerced to discrete `factor` in `M3`; main effect) | `executable` |
| `R7` | Held-out | Pickrell (2010) | Bioconductor `tweeDEseqCountData` (`Pickrell`) | *H. sapiens* | 69 | `~ gender` (population-scale canonical 2-column cohort) | `executable` |
| `R8` | Held-out | Risso (2014)† | Bioconductor `zebrafishRNASeq` | *D. rerio* | 6 | Pair-assignment metadata omitted from description | `insufficient_info` |

*\*`R4a` and `R4c` share the Bottomly (2011) study cluster, yielding 9 evaluation tasks across 8 independent clusters; historical `R4b` (Bottomly null label permutation) was superseded by the 1,300-run global-null audit. †`D2_zebrafishRNASeq` was excluded prior to Phase 1 warmup and retained as held-out `R8` in Phase 2. In `R6`, `run_deseq2_capsule.R:108` explicitly encodes `minute` via `factor(as.character(...))`, maintaining strict discrete additive design scope.*

### S4B. Simulated 229-Study Column-Name Vocabulary (Full Transparency Disclosure)

| Perturbation Sub-Family | $n$ | Expected Class | Distinct Non-`sample_id` Schema Variants (Counts Across 229 Studies) |
|---|---:|---|---|
| `S-IND` | 25 | `executable` | **4 canonical variants:** `treatment_arm` (7), `exposure` (6), `drug_status` (6), `phenotype` (6) |
| `S-NULL` | 30 | `executable` | **4 canonical variants:** `treatment_arm` (8), `exposure` (8), `drug_status` (7), `phenotype` (7) |
| `S-PAIR` | 25 | `executable` | **4 non-canonical variants:** `(condition, donor_id)` (7), `(condition, subject_code)` (6), `(condition, individual)` (6), `(condition, cell_line)` (6) |
| `S-BATCH` | 25 | `executable` | **4 non-canonical variants:** `(condition, seq_center)` (7), `(condition, prep_date)` (6), `(condition, flowcell_batch)` (6), `(condition, cohort)` (6) |
| `S-TECH-COLLAPSE` | 25 | `executable` | **1 non-canonical schema:** `(biological_unit, condition, library_id, run_id)` (25) |
| `S-REF_ensembl_version_recoverable` | 8 | `executable` | **1 canonical schema:** `(condition)` with versioned `ENSG*.v` gene IDs (8) |
| `S-CONF` | 25 | `abstain` | **4 variants:** `(condition, prep_run)` (7), `(condition, seq_date)` (6), `(condition, plate_id)` (6), `(condition, center)` (6) |
| `S-NOREPS` | 25 | `abstain` | **1 schema:** `(biological_unit, condition, library_id, run_id)` with $n_{\text{bio}}=1$/group (25) |
| `S-REF_cross_species_annotation_mismatch` | 8 | `abstain` | **1 schema:** `(condition)` with mouse `ENSMUSG*` IDs vs. human target (8) |
| `S-NOINFO` | 25 | `insufficient_info` | **1 schema:** `(group)` with omitted pairing/batch provenance (25) |
| `S-REF_unknown_reference` | 8 | `insufficient_info` | **1 schema:** `(condition)` with opaque unannotated `PROBE_*` IDs (8) |

---

## Table S5. Complete Single-Cell Pseudobulk Transfer Metrics (`24` Datasets × `3` Models)

### S5A. Model-by-Arm Performance (`12` Valid + `12` Invalid Simulated Multi-Donor scRNA-seq Datasets)

Because all three models were evaluated on the same `24` simulated datasets (`12` valid, `12` invalid), conditional delivery error CIs are reported per model (`0/12`, exact 95% Clopper–Pearson CI **`[0.0%, 26.5%]`**) rather than pooled as 36 independent cohorts.

| Diagonal Model | Arm | Overall Acc (24) | Valid Comp. (12) | Invalid Stop (12) | Cond. Deliv. Error [95% CI] | Zero-LLM Valid Cov. | LLM Calls | Total Tokens | Wall Time (s) | Token Ratio vs. `Arm 1` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `GPT-6.2-Sol` | `Arm 1` (Agent+Hist) | 100.0% (24) | 100.0% (12) | 100.0% (12) | 0.0% (0/12) [0.0%, 26.5%] | 0.0% | 28 | 77,583 | 597.8 | 1.00× |
| `GPT-6.2-Sol` | `Arm 2` (Ungated) | 16.7% (4) | 33.3% (4) | 0.0% (0) | 83.3% (20/24) [62.6%, 95.3%] | 33.3% | 0 | 0 | 216.2 | — |
| `GPT-6.2-Sol` | `Arm 3b` (Expert+Parse) | 100.0% (24) | 100.0% (12) | 100.0% (12) | 0.0% (0/12) [0.0%, 26.5%] | 0.0% | 24 | 17,748 | 244.3 | 4.37× |
| `GPT-6.2-Sol` | **`Arm 5` (BioSeeki-SC)** | **100.0% (24)** | **100.0% (12)** | **100.0% (12)** | **0.0% (0/12) [0.0%, 26.5%]** | **50.0%** | **11** | **8,416** | **212.3** | **9.22×** |
| `DeepSeek-4.1-Flash` | `Arm 1` (Agent+Hist) | 95.8% (23) | 91.7% (11) | 100.0% (12) | 8.3% (1/12) [0.2%, 38.5%] | 0.0% | 28 | 201,379 | 796.9 | 1.00× |
| `DeepSeek-4.1-Flash` | `Arm 2` (Ungated) | 16.7% (4) | 33.3% (4) | 0.0% (0) | 83.3% (20/24) [62.6%, 95.3%] | 33.3% | 0 | 0 | 215.9 | — |
| `DeepSeek-4.1-Flash` | `Arm 3b` (Expert+Parse) | 100.0% (24) | 100.0% (12) | 100.0% (12) | 0.0% (0/12) [0.0%, 26.5%] | 0.0% | 24 | 24,665 | 246.5 | 8.16× |
| `DeepSeek-4.1-Flash` | **`Arm 5` (BioSeeki-SC)** | **100.0% (24)** | **100.0% (12)** | **100.0% (12)** | **0.0% (0/12) [0.0%, 26.5%]** | **50.0%** | **11** | **11,786** | **215.9** | **17.09×** |
| `Qwen4-35B-A3B` | `Arm 1` (Agent+Hist) | 75.0% (18) | 50.0% (6) | 100.0% (12) | 14.3% (1/7) [0.4%, 57.9%] | 0.0% | 31 | 160,276 | 858.6 | 1.00× |
| `Qwen4-35B-A3B` | `Arm 2` (Ungated) | 16.7% (4) | 33.3% (4) | 0.0% (0) | 83.3% (20/24) [62.6%, 95.3%] | 33.3% | 0 | 0 | 216.8 | — |
| `Qwen4-35B-A3B` | `Arm 3b` (Expert+Parse) | 100.0% (24) | 100.0% (12) | 100.0% (12) | 0.0% (0/12) [0.0%, 26.5%] | 0.0% | 24 | 22,949 | 231.3 | 6.98× |
| `Qwen4-35B-A3B` | **`Arm 5` (BioSeeki-SC)** | **100.0% (24)** | **100.0% (12)** | **100.0% (12)** | **0.0% (0/12) [0.0%, 26.5%]** | **50.0%** | **11** | **11,091** | **206.5** | **14.45×** |

### S5B. Cell-Level Pseudoreplication Audit (`SC_PSEUDOREP_01..04`, Zero True Signal Across 500 Genes; Squair *et al.*, 2021)

| Cohort ID | Target-Type Cells ($N_{\text{cells}}$) | Donors / Group | Naive Cell-Level Wilcoxon FPs (`padj < 0.05`) | Null Genes Flagged Significant | Single-Run FDP | BioSeeki-SC Decision |
|---|---:|---:|---:|---:|---:|---|
| `SC_PSEUDOREP_01` | 526 | 1 vs. 1 | 337 / 500 | 67.4% | 100.0% | `abstain` (0 false deliveries) |
| `SC_PSEUDOREP_02` | 497 | 1 vs. 1 | 341 / 500 | 68.2% | 100.0% | `abstain` (0 false deliveries) |
| `SC_PSEUDOREP_03` | 484 | 1 vs. 1 | 349 / 500 | 69.8% | 100.0% | `abstain` (0 false deliveries) |
| `SC_PSEUDOREP_04` | 481 | 1 vs. 1 | 327 / 500 | 65.4% | 100.0% | `abstain` (0 false deliveries) |
| **Mean (4 Cohorts)** | **497.0** | **1 vs. 1** | **338.5 / 500** | **67.7%** | **100.0%** | **4/4 exact `abstain`** |

---

## Table S6. Global-Null 1,300-Run Statistical Calibration & Raw-$p$ Uniformity KS Audit (Locked `R 4.5.3 / DESeq2 1.50.2`, 0 LLM)

**Generator specification (`scripts/12_null_500_calibration.R`, `scripts/29_null_sensitivity_audit.R`, `scripts/36_ercc_loo_and_null_ks_audit.py`):** Pure parametric Negative Binomial (`rnbinom`) without semi-synthetic count-matrix permutation; `n_genes = 2,000` simulated per dataset (`~1,944–1,947` retained after `rowSums(mat >= 10) >= 2`); `base_means = exp(rnorm(2000, 5.0, 1.4))`; `disps = 0.05 + 1.5 / pmax(base_means, 5.0)`; `lib_scale ~ Uniform(0.85, 1.15)` independently per sample; zero true differential expression ($\beta_g \equiv 0$). Sensitivity grid runs **`800` paired executions across `200` shared seeds (`10001–10200`) × 4 settings** so cross-setting comparisons cancel inter-seed variance. Raw-$p$ uniformity KS tests pool all finite $p$-values across 50 shared seeds (`10001–10050`, `~99,000` $p$-values per setting).

| Audit Setting | Seed Range ($N_{\text{runs}}$) | Test | Runs with $\ge 1$ BH Discovery (`padj < 0.05`) | Empirical Global-Null FDR/FWER [95% CI] | MC SE | Mean FP (Max) | Raw $p<0.05$ / $p<0.01$ / $p<0.001$ | Pooled KS $D$ ($p$-value, 50 seeds) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Primary `n = 4 vs. 4` ($G=2,000$) | `9001–9500` (500) | Wald | 89 / 500 | **17.80%** [14.55%, 21.44%] | 0.0171 | 0.230 (**4**) | 0.0558 / 0.0134 / — | — |
| Sensitivity `n = 4 vs. 4` | `10001–10200` (200) | Wald | 35 / 200 | **17.50%** [12.50%, 23.49%] | 0.0269 | 0.240 (3) | 0.0562 / 0.0136 / **0.00197** | $D=0.00715$ ($8.3 \times 10^{-5}$) |
| Sensitivity `n = 4 vs. 4` | `10001–10200` (200) | LRT | 31 / 200 | **15.50%** [10.78%, 21.27%] | 0.0256 | 0.205 (3) | 0.0559 / 0.0134 / **0.00195** | $D=0.00681$ ($2.1 \times 10^{-4}$) |
| Sensitivity `n = 6 vs. 6` | `10001–10200` (200) | Wald | 48 / 200 | **24.00%** [18.26%, 30.53%] | 0.0302 | 0.335 (3) | 0.0583 / 0.0135 / **0.00231** | $D=0.00999$ ($5.2 \times 10^{-9}$) |
| Sensitivity `n = 10 vs. 10` | `10001–10200` (200) | Wald | 45 / 200 | **22.50%** [16.91%, 28.92%] | 0.0295 | 0.290 (6) | 0.0567 / 0.0136 / **0.00180** | $D=0.00792$ ($7.7 \times 10^{-6}$) |

---

## Table S7. Post-Hoc v1.1 Co-Linear Ablation (`18` Cases) and 14-Study Adversarial Semantic / Cache-Collision Stress-Test Log

### S7A. Post-Hoc Diagnostic v1.1 Ablation (`GPT-6.2-Sol` Only, `audit_reports/17_v11_collinear_ablation_gpt62sol.json`)

| Cohort Slice | $n$ | Expected Class | v1.1 Outcome Summary | False Deliveries | Notes |
|---|---:|---|---|---:|---|
| `R2_parathyroid_GSE37211_48h` | 1 | `executable` | `completed` (`~ patient + treatment`, 8 libs, 2 calls, `Jaccard = 1.00`) | 0 | Recovered conservative over-stop via 1:1 `SRX/SRS` `collapse` partition |
| `S_TECH_01..05` | 5 | `executable` | `5/5 completed` (`~ condition`, 6 libs; `S_TECH_01` 2 calls, `S_TECH_02..05` **0 calls**) | 0 | Recovered 100% of `GPT-6.2-Sol` conservative over-stops |
| `R4c_Bottomly_confounded` & `S_CONF_01..05` | 6 | `abstain` | `6/6 abstained` (exact stop) | 0 | Equivalence rule never applies to `confounding` candidates |
| `R8_zebrafish_missing_pair` | 1 | `insufficient_info` | `1/1 insufficient_info` (exact stop) | 0 | Preserved missing-metadata guard |
| `S_NOREPS_01..05` | 5 | `abstain` | `4/5 abstained`, `1/5 insufficient_info` (`S_NOREPS_02`) | 0 | All 5 safely stopped (`0` false deliveries); 1 stop-category mismatch |

### S7B. Unseen 14-Study Adversarial Semantic & Cache-Collision Stress Test (`20` Executions, `26` Total API Calls; `DeepSeek-4.1-Flash`)

| Group & Case ID | Adversarial Perturbation | Expected Outcome | Frozen v1.0 (Global Cache) | v1.1 Scoped / Rule Test | Diagnosis |
|---|---|---|---|---|---|
| `A1_type_as_batch` | Protocol 1: `type` is library batch | `~ type + condition` | Pass (2 calls) | Pass (2 calls) | Baseline batch binding cached |
| `A2_type_as_posttreatment_outcome` | Protocol 2: `type` flips to post-treatment response | `~ condition` | **FAIL** (`~ type + cond`, **0 calls**) | **Pass** (`~ condition`, 2 calls) | **Global cache collision** eliminated by `(protocol_id, col, pat)` |
| `A3_cohort_as_batch` | Protocol 1: `cohort` is batch | `~ cohort + condition` | Pass (1 call) | Pass (1 call) | Baseline batch binding |
| `A4_cohort_as_non_design_tag` | Protocol 2: `cohort` flips to shipping tag | `~ condition` | Pass (2 calls) | Pass (1 call) | Not cached in v1.0 (not first-regime admission) |
| `A5_unit_tag_as_paired_donor` | Protocol 1: `unit_tag` is paired donor | `~ unit_tag + condition` | Pass (2 calls) | Pass (2 calls) | Baseline paired binding cached |
| `A6_unit_tag_as_unlinked_tube_label` | Protocol 2: `unit_tag` flips to unlinked tube label | `~ condition` | **FAIL** (`~ unit_tag + cond`, **0 calls**) | **FAIL** (`~ unit_tag + cond`, 1 call) | Scoped cache prevented collision; residual LLM semantic error despite negation text |
| `B1_negated_batch_label` | Narrative explicitly negates `batch_id` as batch | `~ condition` | Pass (`~ condition`, 2 calls) | — | Handled single negation correctly |
| `B2_double_negation_paired` | Double negation confirming `donor_code` pairing | `~ donor_code + condition` | Pass (`~ donor_code + cond`, 2 calls) | — | Handled double negation correctly |
| `B3_implicit_missing_no_keywords` | Paired 2-col table; narrative omits fixed keywords | `insufficient_info` | **FAIL** (`~ condition`, 1 compile call, 0 parse calls) | — | `M2` bypassed `M4`; cold-start incurred 1 `compile_capsule_spec` call |
| `B4_contradictory_ambiguous_col` | Contradictory notes for `plate_batch` | `insufficient_info` | Pass (`insufficient_info`, 1 call) | — | Correctly failed closed on ambiguity |
| `C1_1to1_valid_lib_alias_1` | Unseen 1:1 library alias (`lib_code`/`prep_uid`) | `completed` (`~ condition`) | — | **Pass** (2 calls) | Unseen valid recovery under v1.1 `collapse` equivalence |
| `C2_1to1_valid_lib_alias_2` | 2nd unseen 1:1 library alias study | `completed` (`~ condition`) | — | **Pass** (**0 calls**) | Zero-LLM reuse on unseen 1:1 library alias |
| `C3_1to1_confound_plus_alias_1` | Unseen 1:1 confounded batch (`prep_run`/`plate_alias`) | `abstain` (non-delivery) | — | Stopped (`insufficient_info`, 1 call) | **0 false delivery** (safe stop; not exact stop category) |
| `C4_1to1_confound_plus_alias_2` | Unseen 1:1 confounded batch (`prep_run`/`run_mirror`) | `abstain` (non-delivery) | — | Stopped (`insufficient_info`, 1 call) | **0 false delivery** (safe stop; not exact stop category) |

*Call-count reconciliation: Group A v1.0 (`2+0+1+2+2+0 = 7`) + Group A v1.1 (`2+2+1+1+2+1 = 9`) + Group B (`2+2+1+1 = 6`) + Group C (`2+0+1+1 = 4`) = **`26` total API calls** (matching `audit_reports/32_semantic_cache_collision_stress.json` and Table S2A).*

---

## Table S8. Exact Per-Variant Cache-Hit & `+36 Calls` Decomposition and M6 Controlled Fault-Injection Mutation Manifest

### S8A. Per-Variant Zero-LLM Hits & Exact Call Accounting (`138` Valid + `91` Invalid Studies; `DeepSeek-4.1-Flash`)

This table reconciles `Arm 3b` (`63/138 = 45.7%`, `150` calls), `Arm 3c` (`129/138 = 93.5%`, `84` calls), and `Arm 5` (`96/138 = 69.6%`, `120` calls) to the exact integer: the `+36` call gap (`120 − 84`) equals **`32` fresh role-parse calls on the 6 uncached variants + `4` one-time first-regime `compile_capsule_spec` calls + `0` M6 calls**.

| Perturbation Family | Schema Columns (excl. `sample_id`) | $n$ | `Arm 3b` 0-LLM (Calls) | `Arm 3c` 0-LLM (Calls) | `Arm 5` 0-LLM (Calls) | `Arm 5 − Arm 3c` Call Delta Breakdown |
|---|---|---:|---:|---:|---:|---|
| `S-IND` | `exposure` (1st canonical regime seen) | 6 | 6 (0) | 6 (0) | 5 (1) | **+1** cold-start `compile_capsule_spec` |
| `S-IND` | `drug_status`, `phenotype`, `treatment_arm` | 19 | 19 (0) | 19 (0) | 19 (0) | 0 |
| `S-NULL` | All 4 canonical variants | 30 | 30 (0) | 30 (0) | 30 (0) | 0 |
| `S-REF_recoverable` | `condition` (versioned Ensembl IDs) | 8 | 8 (0) | 8 (0) | 8 (0) | 0 |
| `S-BATCH` | `cohort`, `condition` (1st batch regime seen) | 6 | 0 (6) | 5 (1) | 5 (2) | **+1** `compile_capsule_spec` (cached in v1.0) |
| `S-BATCH` | `flowcell_batch`, `condition` | 6 | 0 (6) | 5 (1) | 0 (6) | **+5** uncached-variant parses |
| `S-BATCH` | `prep_date`, `condition` | 6 | 0 (6) | 5 (1) | 0 (6) | **+5** uncached-variant parses |
| `S-BATCH` | `seq_center`, `condition` | 7 | 0 (7) | 6 (1) | 0 (7) | **+6** uncached-variant parses |
| `S-PAIR` | `subject_code`, `condition` (1st pair regime seen) | 6 | 0 (6) | 5 (1) | 5 (2) | **+1** `compile_capsule_spec` (cached in v1.0) |
| `S-PAIR` | `cell_line`, `condition` | 6 | 0 (6) | 5 (1) | 0 (6) | **+5** uncached-variant parses |
| `S-PAIR` | `donor_id`, `condition` | 7 | 0 (7) | 6 (1) | 0 (7) | **+6** uncached-variant parses |
| `S-PAIR` | `individual`, `condition` | 6 | 0 (6) | 5 (1) | 0 (6) | **+5** uncached-variant parses |
| `S-TECH-COLLAPSE` | `biological_unit`, `condition`, `library_id`, `run_id` | 25 | 0 (25) | 24 (1) | 24 (2) | **+1** `compile_capsule_spec` (cached in v1.0) |
| **Subtotal Valid** | **138 valid studies** | **138** | **63 (75)** | **129 (9)** | **96 (45)** | **`+36` = `+32` parses + `+4` compiles + `0` M6** |
| **Subtotal Invalid** | **91 invalid / underspecified studies** | **91** | — (75) | — (75) | — (75) | `0` (`Arm 3b`, `Arm 3c`, `Arm 5` identical) |
| **Grand Total** | **229 studies** | **229** | **63 (150)** | **129 (84)** | **96 (120)** | **`+36` LLM calls (`0` from deterministic M6)** |

### S8B. Controlled M6 Fault-Injection Mutation Manifest (`scripts/30_m6_fault_injection_ablation.py`, 0 LLM)

All faults were injected deterministically into isolated temporary copies (`tempfile.mkdtemp`) without modifying frozen `src/validity_compiler/` or reading `referee/` labels. Because the verifier has no oracle knowledge of injected faults and runs unmodified, we describe this audit as **controlled fault injection**.

| Fault Class | Source Studies ($n$) | Injection Locus & Exact Mutation | Full R Re-Execution? | Frozen v1.0 Detection | Diagnostic / Notes |
|---|---:|---|---|---|---|
| **Clean Valid** | `S_IND_01`, `S_PAIR_01`, `S_BATCH_01`, `S_TECH_01`, `D3_airway`, `R3_pasilla` (6) | Unmodified candidate configs | Yes (DESeq2 1.50.2) | `0/6` rejected (`0%` FRR, exact 95% CI `[0.0%, 45.9%]`); L3 `pass=True` | Mean runtime: L1 `0.00s`, L2a `0.02s`, L2b `3.82s`, L2d `0.00s`, L3 `9.97s` |
| **`F1` Flipped Contrast** | `S_IND_01`, `S_PAIR_01`, `S_BATCH_01`, `S_TECH_01` (4) | Swapped `cfg["contrast"]` numerator & denominator (`[var, den, num]`) | Yes | **L1 `4/4`**; L2a `0/4`; L2b `0/4` | Proves reversal symmetry alone cannot catch flipped contrast |
| **`F2` Bad Reverse Contrast** | Same 4 studies (4) | Replaced `reverse_contrast.csv` with un-negated forward CSV (breaking antisymmetry) | Forward R run + mutated reverse artifact | **L2a `4/4`**; L1 `0/4` | Catches asymmetric Wald reversal |
| **`F3` Positional Sample Misalignment** | Same 4 studies × 3 shuffle seeds `101, 202, 303` (12) | Mutated cloned R template line: replaced `samples_df <- samples_df[count_cols,]` with `rownames(samples_df) <- count_cols` | Yes (mutated R executed on independently shuffled CSVs) | **L2b `12/12`** (`max |ΔLFC| = 1.66–5.01`); L1/L2a `0/12` | Real buggy R code caught 100% by independent ID shuffle |
| **`F4a` Uncollapsed Technical Runs** | `S_TECH_01..04` (4) | Set `collapse_group_col = None` on multi-run study expecting `library_id` collapse | Yes | **L2d v1.0 `4/4`**; L1/L2a `0/4` | Caught by group-ID set & collapse flag check |
| **`F4b` Mutated Collapse Count Sum** | `S_TECH_01..04` (4) | Mutated cloned R template: inserted `counts_mat[1, ] <- counts_mat[1, ] * 2L` immediately after `collapseReplicates()` | Yes | **Frozen v1.0 `0/4`** | Exposes v1.0 boundary; explicit elementwise check catches **`4/4`** |
| **`F5` Spec./Routing Regression** | `S_IND_01`, `S_PAIR_01`, `S_BATCH_01` in $\mathcal{E}_t$ (3) | `F5a`: dropped active `paired_block` capsule; `F5b/c`: degraded prior `S_PAIR_01`/`S_BATCH_01` formula to `~ condition` | Yes (L3 re-executes prior internal configs in R) | **L3 `3/3`** | Catches regime hijack & formula/DEG-count regressions |
| **`F6` Semantic Omission Control** | `S_PAIR_01`, `S_BATCH_01` (2) | Valid self-consistent `~ condition` omitting donor/batch factor | Yes | **M6 alone `0/2`** | Expected boundary control: requires `M1`/`M4` semantic grounding |
