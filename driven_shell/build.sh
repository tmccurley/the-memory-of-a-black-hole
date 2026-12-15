#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
mkdir -p data results
sed 's/||std::abs(o\[1\])>1.5//g' src/live.cpp > src/diagnostic.cpp
grep -q 'std::isfinite(o\[1\])||o\[5\]' src/diagnostic.cpp
g++ -O3 -march=native -std=c++17 -shared -fPIC src/diagnostic.cpp -o src/live.so
