#!/bin/sh
# Runs grid.R with caffeinate keeping the Mac awake while R runs (README.md).
cd "$(dirname "$0")/../.." || exit 1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
WORKERS=${WORKERS:-10} Rscript dev/verified-site-re/grid.R > dev/verified-site-re/grid.log 2>&1 &
pid=$!
caffeinate -dims -w "$pid"
wait "$pid"
tail -3 dev/verified-site-re/grid.log
