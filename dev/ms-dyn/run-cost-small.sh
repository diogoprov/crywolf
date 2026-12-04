#!/bin/sh
# Runs dev/ms-dyn/cost_small.R on this Mac after the random_ver grid
# (dev/verified-site-re/package_ms.log) has finished, so the two never share
# the cores. caffeinate keeps the Mac awake while R runs, without wrapping R.
#   sh dev/ms-dyn/run-cost-small.sh
cd "$(git rev-parse --show-toplevel)" || exit 1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
GRID=dev/verified-site-re/package_ms.log
while [ -f "$GRID" ] && ! grep -q "R exited" "$GRID"; do sleep 60; done
LOG=dev/ms-dyn/cost_small.log
echo "$(date): start" > "$LOG"
Rscript dev/ms-dyn/cost_small.R >> "$LOG" 2>&1 &
PID=$!
caffeinate -dims -w "$PID" &
wait "$PID"
echo "$(date): R exited with status $?" >> "$LOG"
grep -v "^Chain" "$LOG" | tail -15
