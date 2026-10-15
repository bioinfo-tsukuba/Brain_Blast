#!/usr/bin/env bash
WATCH_DIR="$HOME/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_GSE"
OUT_DIR="$HOME/Projects/Brain_Blast/data/original_data/1_dataset_curation/temp_langc"
LOG_DIR="$HOME/Projects/Brain_Blast/data/original_data/1_dataset_curation/log_langc"
SESS_PREFIX="langc_job"

echo "===== langc watch status ====="
printf "Queued   : %3d files\n" "$(ls "$WATCH_DIR"/*.csv 2>/dev/null | wc -l)"
printf "Finished : %3d files\n" "$(ls "$OUT_DIR"/*.csv 2>/dev/null | wc -l)"

running=$(tmux ls 2>/dev/null | grep -c "^$SESS_PREFIX")
printf "Running  : %3d tmux sessions\n" "$running"

echo
echo "Last 5 session logs (tail):"
for log in $(ls -t "$LOG_DIR"/*.log 2>/dev/null | head -n 5); do
  echo "----- $(basename "$log")"
  tail -n 3 "$log"
done
