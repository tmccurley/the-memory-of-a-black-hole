#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pids=()
for p in A B; do
 for sign in m p;do
  d=-0.00019060127683445322
  if [[ "$sign" = p ]];then d=-0.00018460127683445322;fi
  (for j in 3 2 1;do python src/run_levels.py L$j$p$sign "$p" --ne $((240*j+1)) --end 75 --seed "$d"; done) &
  pids+=($!)
 done
done
for task in "${pids[@]}";do wait "$task";done
