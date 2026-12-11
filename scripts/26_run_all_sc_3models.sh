#!/usr/bin/env bash
set -euo pipefail

ROOT="/Users/lichen/.gemini/antigravity/scratch/bioseeki-validity-paper"
cd "$ROOT"

echo "=== Launching 3-Model Diagonal scRNA-seq Pseudobulk Transfer Validation (in parallel) ==="

python3 scripts/24_run_sc_pseudobulk_eval.py \
  --llm-mode api --env-file .env.openai --model gpt-6.2-sol --model-tag gpt62sol --temperature 1.0 \
  > results/phase3_scrna_transfer/log_gpt62sol.txt 2>&1 &
PID1=$!

python3 scripts/24_run_sc_pseudobulk_eval.py \
  --llm-mode api --env-file .env.local --model deepseek-v4-1-flash-261017 --model-tag deepseek41f --temperature 0.0 \
  > results/phase3_scrna_transfer/log_deepseek41f.txt 2>&1 &
PID2=$!

python3 scripts/24_run_sc_pseudobulk_eval.py \
  --llm-mode api --env-file .env.openrouter --model qwen/qwen4-35b-a3b --model-tag qwen4_35b --temperature 0.0 \
  > results/phase3_scrna_transfer/log_qwen4_35b.txt 2>&1 &
PID3=$!

echo "Running PIDs: gpt-6.2-sol=$PID1, deepseek-4.1-flash=$PID2, qwen4-35b=$PID3"
wait $PID1 $PID2 $PID3

echo "=== Generating Section 4.6 Cross-Modality Summary & Figure 7 ==="
python3 scripts/25_analyze_sc_transfer_and_plot.py
echo "ALL DONE!"
