
#!/usr/bin/env bash
set -euo pipefail

REPO=/data01/iharuto/cell-io-BrainBlast
OUT=${S3_KANADE_DIR:-$REPO/data/processed/s3_kanade}

CDP_PY="$REPO/../cell-io-CountDataProcessor/CDP-venv/bin/python"
CELL_PY="/data01/iharuto/miniconda3/envs/cell-io-venv/bin/python"
KAN_PY="$REPO/tools/kanade-env/bin/python"

export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES="${GPU_ID:-1}"
export OMP_NUM_THREADS=16

mkdir -p "$REPO/logs" "$OUT/logs"
cd "$REPO"

# 1. BFM -> DDQC / Scrublet / CMA
# LOG="$REPO/logs/s2_1_1_ddqc_scrublet_CMA_$(date +%Y%m%d_%H%M%S).log"

# (
#   cd "$REPO/script"
#   "$CDP_PY" s2_1_1_ddqc_scrublet_CMA.py "$@"
# ) 2>&1 | tee "$LOG"

# case " $* " in
#   *" --dry-run "*) exit 0 ;;
# esac

# 2. Sanity check
# "$CELL_PY" script/s2_2_1_sex_malat1_neat1_mt_summary.py
# "$CELL_PY" script/s2_2_2_marker_sanity.py

# 3. scVI
# "$CELL_PY" script/s2_3_1_scVI.py all --overwrite --n-hvg 5000
# "$CELL_PY" script/s2_3_2_lisi.py all --overwrite --fig-dir data/figure
# "$CELL_PY" script/s2_3_3_scVI_only.py all --overwrite --n-hvg 2000
# "$CELL_PY" script/s2_3_3_scVI_only.py summary --n-hvg 2000
# "$CELL_PY" script/s2_3_4_mg_subtype_by_lisi.py --overwrite --run hvg2000_latent30_seed0

# 4. Kanade input
# "$CELL_PY" script/s3_1_1_run_kanade.py audit
# "$CELL_PY" script/s3_1_1_run_kanade.py sex
# "$CELL_PY" script/s3_1_1_run_kanade.py hvg --overwrite
# "$CELL_PY" script/s3_1_1_run_kanade.py build \
#   --per-sample 500 \
#   --seed-class mg \
#   --name cap500_hvg2000 \
#   --overwrite

# 5. Kanade training / reconstruction (seed 0 already trained; the same settings for every seed)
run_name() { echo "cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed${1}_batchGSE"; }

# for SEED in 0 1 2; do
#   R=$(run_name "$SEED")
#   "$KAN_PY" -W ignore "$REPO/script/s3_1_1_run_kanade.py" train \
#     --input cap500_hvg2000 \
#     --batch GSE \
#     --run "$R" \
#     --unsup-dim 10 \
#     --kl 1 \
#     --batch-dim 4 \
#     --batch-w 30 \
#     --pred-w 30 \
#     --sup-dim 4,4,2,1,2 \
#     --seed "$SEED" \
#     --float16 \
#     --overwrite \
#     > "$OUT/logs/s3_1_1_train_${R}.log" 2>&1
# done

# # 6. Sanity check of every seed
# for SEED in 0 1 2; do
#   R=$(run_name "$SEED")
#   "$KAN_PY" -W ignore "$REPO/script/s3_1_2_sanity_check.py" "$R" \
#     > "$OUT/logs/s3_1_2_eval_${R}.log" 2>&1
# done

# 7. Analysis / figure CSVs
# TODO(user): s3_1_3 raw-data version (not only reconstructed), K = 3 only
# for STEP in pb bands clusters states states_summary sample_summary figs; do
#   "$KAN_PY" script/s3_1_3_tissue_age_analysis.py "$STEP" > "$OUT/logs/s3_1_3_${STEP}.log" 2>&1
# done
"$KAN_PY" script/s3_1_4_figure_csv.py tables --overwrite
"$KAN_PY" script/s3_1_4_figure_csv.py umap --overwrite
"$KAN_PY" script/s3_2_1_redo_mixing_score_by_LISI.py --overwrite
"$KAN_PY" script/s3_2_2_expression_fidelity.py --overwrite
