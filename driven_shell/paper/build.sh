#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
run_latex() {
    pdflatex -interaction=nonstopmode -file-line-error -halt-on-error main.tex
}
run_latex
bibtex main
run_latex
run_latex
run_latex
if grep -Eq 'undefined (references|citations)|Citation .* undefined|Reference .* undefined|Overfull|destination with the same identifier|multiply defined|Label\(s\) may have changed' main.log; then
    echo "Check main.log for outstanding layout or reference problems." >&2
    exit 1
fi
