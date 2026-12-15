#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python src/pad.py
g++ -O3 -march=native -std=c++17 -shared -fPIC src/padded.cpp -o src/pad.so
pids=()
for p in A B;do
  python src/expanded.py wc$p "$p" --probe --sample-every 5 --start 110 --end 180 &
  pids+=($!)
  python src/expanded.py wf$p "$p" --grid fine --ne 481 --probe --sample-every 5 --start 110 --end 180 &
  pids+=($!)
done
for task in "${pids[@]}";do wait "$task";done
