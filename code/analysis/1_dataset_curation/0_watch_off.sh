#!/bin/bash
PIDFILE=~/Projects/Brain_Blast/data/original_data/1_dataset_curation/watcher_langc.pid

if [ ! -f "$PIDFILE" ]; then
    echo "Watcher not running."
    exit 1
fi

PID=$(cat "$PIDFILE")
kill "$PID" && rm "$PIDFILE"
echo "Watcher stopped."
