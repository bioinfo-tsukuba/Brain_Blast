#!/bin/bash
PIDFILE=~/Projects/Brain_Blast/data/original_data/1_dataset_curation/watcher_langc.pid

if [ -f "$PIDFILE" ] && kill -0 $(cat "$PIDFILE") 2>/dev/null; then
    echo "Watcher already running."
    exit 1
fi

nohup ~/Projects/Brain_Blast/code/analysis/1_dataset_curation/0_watch_and_dispatch.sh > ~/Projects/Brain_Blast/data/original_data/1_dataset_curation/watcher_langc.log 2>&1 &
echo $! > "$PIDFILE"
echo "Watcher started. PID: $(cat $PIDFILE)"
