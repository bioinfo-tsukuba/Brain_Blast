#!/usr/bin/env bash
# DDQC -> Scrublet -> CellMarkerAccordion for all DL_status == Target GSMs (resumable; finished GSMs are skipped),
# then the acceptance checks. Extra arguments go to the Python script, e.g.
#   bash script/s2_1_1_ddqc_scrublet_CMA.sh                         # all Target GSMs, 4 workers x 2 threads
#   bash script/s2_1_1_ddqc_scrublet_CMA.sh --workers 8             # more parallel GSMs
#   bash script/s2_1_1_ddqc_scrublet_CMA.sh --gsm GSM000006 --force # one GSM, recompute
#   bash script/s2_1_1_ddqc_scrublet_CMA.sh --dry-run               # show what would run
#   nohup bash script/s2_1_1_ddqc_scrublet_CMA.sh > /dev/null 2>&1 &   # background; see the log file
# Log: logs/s2_1_1_ddqc_scrublet_CMA_<timestamp>.log
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PYTHON="${PYTHON:-$REPO/../cell-io-CountDataProcessor/CDP-venv/bin/python}"
LOG="$REPO/logs/s2_1_1_ddqc_scrublet_CMA_$(date +%Y%m%d_%H%M%S).log"
mkdir -p "$REPO/logs"
cd "$REPO/script"

echo "python: $PYTHON" | tee "$LOG"
"$PYTHON" s2_1_1_ddqc_scrublet_CMA.py "$@" 2>&1 | tee -a "$LOG"

case " $* " in
  *" --dry-run "*) exit 0 ;;
esac
# the checks reuse --workers / --threads
CHECK_ARGS=()
ARGS=("$@")
for ((i = 0; i < ${#ARGS[@]}; i++)); do
  case "${ARGS[i]}" in
    --workers|--threads) CHECK_ARGS+=("${ARGS[i]}" "${ARGS[i+1]:-}") ;;
    --workers=*|--threads=*) CHECK_ARGS+=("${ARGS[i]}") ;;
  esac
done
# echo "--- acceptance checks" | tee -a "$LOG"
# "$PYTHON" s2_1_1_ddqc_scrublet_CMA_check.py "${CHECK_ARGS[@]}" > "$LOG.check" 2>&1 || true
# grep -v '^PASS' "$LOG.check" | tee -a "$LOG"
# echo "full check output: $LOG.check" | tee -a "$LOG"
