#!/bin/sh
# Runs dev/verified-site-re/package_ms.R on this Mac, starting at START
# (default 01:00, the next one), with 10 workers and one BLAS thread each.
# caffeinate keeps the Mac awake while waiting and while R runs, without
# wrapping R. Resumes where it stopped (one file per dataset in package_ms/).
#   sh dev/verified-site-re/run-package-ms.sh            # at 01:00
#   START=now sh dev/verified-site-re/run-package-ms.sh  # now
cd "$(git rev-parse --show-toplevel)" || exit 1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 WORKERS=10
START=${START:-01:00}
if [ "$START" != "now" ]; then
  now=$(date +%s)
  at=$(date -j -f "%Y-%m-%d %H:%M" "$(date +%Y-%m-%d) $START" +%s)
  [ "$at" -le "$now" ] && at=$((at + 86400))
  echo "$(date): waiting until $(date -r "$at")"
  caffeinate -ims sleep $((at - now))
fi
LOG=dev/verified-site-re/package_ms.log
echo "$(date): start" > "$LOG"
Rscript dev/verified-site-re/package_ms.R >> "$LOG" 2>&1 &
PID=$!
caffeinate -dims -w "$PID" &
wait "$PID"
echo "$(date): R exited with status $?" >> "$LOG"
tail -5 "$LOG"
