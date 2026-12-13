#!/bin/bash
# Run one frame-rendering command as N processes side by side and wait for all of them.
#   pvbatch_parallel.sh N LOGPREFIX command args...
# Process i runs `command args... i N` and logs to LOGPREFIX.i; the script must render only the frames
# with index % N == i (template: case_studies/propeller_mrf_sliding/post/render.py, mode anim).
# Exits non-zero if any process fails. Choose N from memory (each pvbatch holds the full mesh), not cores alone.
set -u
N=$1; LOG=$2; shift 2
pids=()
for ((i = 0; i < N; i++)); do
    "$@" "$i" "$N" > "$LOG.$i" 2>&1 &
    pids+=($!)
done
rc=0
for i in "${!pids[@]}"; do
    wait "${pids[$i]}" || { echo "part $i failed: see $LOG.$i" >&2; rc=1; }
done
cat "$LOG".[0-9]* > "$LOG"
exit $rc
