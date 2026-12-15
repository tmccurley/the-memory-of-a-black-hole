#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ "$#" = 1 && "$1" = '--evolve' ]];then
    mkdir -p data
    if [[ -n "$(find data -name '*.npz' -print -quit)" ]];then
        echo "Use a fresh working copy and rename its original data directory before --evolve." >&2
        exit 1
    fi
    bash build.sh
    for task in native extended support levels sweep; do bash "$task.sh";done
elif [[ "$#" != 0 ]];then
    echo 'Usage: bash replay.sh [--evolve]' >&2
    exit 1
fi
python src/gates.py
python src/roots.py
python src/project.py
python src/sensitivity.py
python code/shell.py
python src/counts.py
