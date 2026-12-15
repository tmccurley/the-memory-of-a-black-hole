#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
pids=()
for p in A B;do
  cp starts/dense$p.npz data/nc$p.npz
  cp starts/densefine$p.npz data/nf$p.npz
  python src/run.py nc$p "$p" --probe --sample-every 5 --start 110 --end 180 &
  pids+=($!)
  python src/run.py nf$p "$p" --grid fine --ne 481 --probe --sample-every 5 --start 110 --end 180 &
  pids+=($!)
done
for task in "${pids[@]}";do wait "$task";done
