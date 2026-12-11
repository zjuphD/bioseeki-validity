Dear Editors of *Future Generation Computer Systems*,

We are pleased to submit our original research manuscript entitled **"BioSeeki: Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows"** for consideration in *Future Generation Computer Systems* under the traditional subscription (0 APC) publication route.

Modern scientific workflow engines (`Nextflow`, `Snakemake`, `nf-core`) guarantee deterministic execution once study metadata and configuration files are correctly authored, while emerging large language model (LLM) coding agents and trace compilers bridge the gap from unstructured experimental descriptions to executable scripts. Yet in scientific data analysis—where runtime ground-truth answers are unavailable—reusable workflow scripts can exit cleanly with status `0` while returning silently invalid differential expression estimates when incoming cohorts introduce omitted donor pairing, uncollapsed technical sequencing runs, unadjusted batches, single-donor single-cell pseudoreplication, or batch–condition confounding.

In this manuscript, we introduce **BioSeeki**, a training-free validity-aware workflow compilation architecture that decouples zero-LLM algebraic design probing from source-quoted LLM role assignment, persistent evidence-bound role caching, explicit three-state fail-closed stopping (`execute`, `abstain`, `insufficient_info`), and a three-layer oracle-free verification gate over a version-locked R/DESeq2 kernel. Backed by a deduplicated canonical ledger of 4,303 benchmark executions (5,662 audited executions including controlled fault injection, adversarial cache-collision stress tests, and 1,300 global-null simulations), we demonstrate:
1. **Component-level safety and cost attribution:** Across 229 prospectively code-frozen bulk RNA-seq studies, frozen BioSeeki v1.0 achieved `0/229` false deliveries (`95% CI [0.0%, 1.6%]`) vs. `174/229` for ungated reuse (`p = 8.35 × 10^-53`), while controlled comparisons against uncached (`Arm 3b`) and full-cache (`Arm 3c`) expert pipelines establish that deterministic probing plus the locked kernel set the safety floor whereas evidence-bound role caching drives clean-stream inference amortization.
2. **Controlled fault injection and operational boundaries:** Oracle-free metamorphic fault injection (`27/31 = 87.1%` detected under frozen v1.0; `31/31` with an explicit elementwise conservation check) and 14-study cross-protocol cache-collision stress tests pinpoint both metamorphic gate efficacy and concrete semantic, cache-scoping, and statistical boundaries.
3. **Cross-model amortization, external physical calibration, and cross-modality transfer:** Across nine LLMs on matched cold-start `sim55` and nine public multi-species cohorts (`R1–R8`), BioSeeki compressed coding tokens `4.10×–20.51×` (median `6.34×`) with `0/59` false deliveries on public cohorts, verified external ERCC92 calibration under strict leave-one-out (`15-vs-1`) control normalization (`16/16` held-out controls non-significant), and transferred cleanly to 24 simulated multi-donor single-cell pseudobulk cohorts (`0/12` errors per model; `9.2×–17.1×` fewer tokens).

This manuscript has not been published previously and is not under consideration elsewhere. All code, SHA-256 freeze manifests, canonical run ledgers, and audit reports are publicly available under an MIT license at https://github.com/zjuphD/bioseeki-validity (and packaged identically in `BioSeeki_PeerReview_Artifact_v3.tar.gz`). The author declares no competing interests and received no specific external funding for this work.

Thank you for your time and consideration.

Sincerely,

**Chen Li**  
College of Animal Sciences, Zhejiang University, Hangzhou, China  
Email: lichenphd@zju.edu.cn
