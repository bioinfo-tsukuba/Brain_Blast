#!/bin/bash
# s3_1_1 main run: 3 seeds of the fixed Kanade setting (report: data/processed/s3_kanade/report/phase2_batch_choice.md),
# in parallel on one GPU (default 1 = RTX 6000 Ada), each followed by its s3_1_2 sanity check.
# Prerequisites (cell-io-venv): s3_1_1_run_kanade.py audit, sex, hvg, build --per-sample 500 --name cap500 --seed-class mg
# Measured (2026-10-19): ~72 s/epoch with 3 runs sharing the GPU, early stop at 42-72 epochs, RAM 36 GB/run,
# result.h5ad 25 GB/seed (float16 layers), sanity check 16-30 min and up to 94 GB RAM per run.
set -euo pipefail
REPO=/data01/iharuto/cell-io-BrainBlast
OUT=${S3_KANADE_DIR:-$REPO/data/processed/s3_kanade}
mkdir -p $OUT/logs
export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES=${1:-1} OMP_NUM_THREADS=16
PY="$REPO/tools/kanade-env/bin/python -W ignore"
for SEED in 0 1 2; do
  R=cap500_hvg5k_sexd1_unsup10_kl1_bd4_pw30_bw30_seed${SEED}_batchGSE
  ( $PY $REPO/script/s3_1_1_run_kanade.py train --input cap500 --batch GSE --run $R --unsup-dim 10 --kl 1 \
      --batch-dim 4 --batch-w 30 --sup-dim 4,4,2,1,2 --seed $SEED --float16 > $OUT/logs/s3_1_1_train_$R.log 2>&1 \
    && $PY $REPO/script/s3_1_2_sanity_check.py $R > $OUT/logs/s3_1_2_eval_$R.log 2>&1 ) &
done
wait
