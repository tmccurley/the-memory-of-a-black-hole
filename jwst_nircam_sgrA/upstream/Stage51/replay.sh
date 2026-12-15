#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p figures results
sha256sum --quiet -c docs/inputs.sha256
sha256sum --quiet -c docs/note.sha256
for script in stats51 finer localize check response_test figures; do
    echo "Running $script"
    python "src/$script.py"
done
if [ "${1-}" = "--pdf" ]; then python src/render.py; fi
echo "Offline analysis completed"
