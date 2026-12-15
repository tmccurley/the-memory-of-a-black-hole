#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sed -e 's/(15.5-r0)/((9. if a.pulse=="A" else 23.94)-r0)/' -e 's/(u0-.12)/(u0-(.065 if a.pulse=="A" else .105))/' -e 's/(1.1-u0)/((2.05 if a.pulse=="A" else 1.10)-u0)/' src/expanded.py > src/support.py
pids=()
for p in A B;do
 python src/support.py sc$p "$p" --probe --sample-every 5 --start 110 --end 180 &
  pids+=($!)
 python src/support.py sf$p "$p" --grid fine --ne 481 --probe --sample-every 5 --start 110 --end 180 &
  pids+=($!)
done
for task in "${pids[@]}";do wait "$task";done
