#!/usr/bin/env bash
# Full run after the inference benchmark: prompt optimization (02) -> one-time test evaluation (05)
# -> unlabeled prediction (06). Stops at the first failure.
#
# Usage (detached):
#   setsid nohup bash script/run_after_optimization.sh > logs/after_optimization.log 2>&1 < /dev/null &
set -euo pipefail
cd "$(dirname "$0")/.."

PY=/data01/iharuto/miniconda3/envs/gemma-vllm/bin/python
MODEL=${MODEL:-/data01/iharuto/huggingface/hub/models--google--gemma-4-31B-it/snapshots/842da3794eaa0b77d5f08bae87a17459d91ff475}
GENERATIONS=${GENERATIONS:-15}
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=0 PYTHONUNBUFFERED=1

echo "[$(date '+%F %T')] step 02: prompt optimization ($GENERATIONS generations)"
"$PY" script/02_optimize_prompts.py --model "$MODEL" --generations "$GENERATIONS" --random-seed 42
"$PY" script/plot_metrics.py || true

echo "[$(date '+%F %T')] step 05: test evaluation (once)"
"$PY" script/05_evaluate_test.py --model "$MODEL"
"$PY" script/plot_metrics.py || true

echo "[$(date '+%F %T')] step 06: unlabeled prediction"
"$PY" script/06_predict_unlabeled.py --model "$MODEL"

echo "[$(date '+%F %T')] all done"
