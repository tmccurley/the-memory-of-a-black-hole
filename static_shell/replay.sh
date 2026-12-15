#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ -e SHA256SUMS ]]; then sha256sum --check --quiet SHA256SUMS; fi
out="$(mktemp -d "$PWD/replay.XXXXXXXX")"
echo "Replay directory $out"
cp -R inputs src execute.sh "$out/"
bash "$out/execute.sh" rays geometry_checks time_test limit exact_power precision radius mixture controls projection_strip figures crosscheck
python src/verify.py results "$out/results"
