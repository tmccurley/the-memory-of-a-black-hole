#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLBACKEND=Agg
mkdir -p logs
for x in "$@"; do
 echo "Running $x"
 python "src/$x.py" > "logs/$x.txt"
done
