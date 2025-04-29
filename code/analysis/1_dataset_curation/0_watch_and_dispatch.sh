#!/usr/bin/env bash
set -euo pipefail

WATCH_DIR="$HOME/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_GSE"
OUT_DIR="$HOME/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_langc"
LOG_DIR="$HOME/Projects/Brain_Blast/data/original_data/1_dataset_curation/log_langc"

MAX_SESSIONS=12
SESS_PREFIX="langc_job"
PROCESS_SCRIPT="$HOME/Projects/Brain_Blast/code/analysis/1_dataset_curation/0_process_tmux.sh"
INTERVAL=60

mkdir -p "$LOG_DIR"
shopt -s nullglob

while true; do
  for f in "$WATCH_DIR"/*.csv; do
    fname=$(basename "$f")

    # すでに出力フォルダに同名ファイルがあればスキップ
    [[ -f "$OUT_DIR/$fname" ]] && continue

    echo "[INFO] Detected new file: $fname"

    # ---- 空き tmux セッションを探して起動 ---------------------
    while true; do
      running=$(tmux ls 2>/dev/null | grep -c "^$SESS_PREFIX" || true)
      if (( running < MAX_SESSIONS )); then
        for i in $(seq 1 "$MAX_SESSIONS"); do
          sess="${SESS_PREFIX}${i}"
          if ! tmux has-session -t "$sess" 2>/dev/null; then
            echo "[INFO] Launching session $sess for $fname"
            tmux new-session -d -s "$sess" \
              bash -c "conda run --no-capture-output -n langc \
              '$PROCESS_SCRIPT' '$fname' \
              > '$LOG_DIR/${fname%.csv}.log' 2>&1"
            break
          fi
        done
        break
      else
        echo "[INFO] All sessions full. Waiting..."
        sleep 10
      fi
    done
  done
  sleep "$INTERVAL"
done
