#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python src/nested.py
pids=()
for p in A B;do
 (for j in 3 2 1; do python src/run_levels.py L$j$p $p --ne $((240*j+1)) --end 75;done) &
  pids+=($!)
done
for task in "${pids[@]}";do wait "$task";done
