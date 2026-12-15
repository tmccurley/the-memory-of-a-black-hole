# The Memory of a Black Hole | Stage 52

Open Stage52_Observational_Report.pdf and DECISION.md first. The scientific comparison uses the three 2024 fixed pointings in Stage 51 and a new dithered visit on April 13, 2023. The archive also contains all four newly retrieved April 7 short-camera ramp stamps. The primary result is a state contrast in differential aperture response. There is no absolute spectral or unique physical calibration.

## Offline reproduction

No other ZIP, download, API key, telescope pipeline or parent installation is required. Keep the directory tree intact and work on a copy. This is a Linux/Bash recipe with CPython 3.12.16. The release includes all numerical results and the PDF for readers without TeX.

```bash
cd Stage52
sha256sum -c SHA256SUMS --quiet
python3.12 -m venv ../env52
source ../env52/bin/activate
python -m pip install -r requirements.txt
bash replay.sh
```

Use `bash replay.sh --pdf` to include the typeset report. Requires pdflatex, kpsewhich and a TeX Live installation with Latin Modern, microtype, fancyhdr, booktabs, graphics, tools, amsmath and hyperref. The text is a reviewed snapshot with manually entered numerical summaries. Recompilation does not rewrite prose if you change the analysis. File-level PDF metadata and binary compression may vary. To check numerical reproduction compare the CSV contents. The SHA256SUMS file is for the distributed tree before regenerating outputs. Allow a few GB of RAM. There is no need to extract another copy of a large FITS cube.

`replay.sh` verifies the frozen source files and internal choice notes before running the following in order.

1. `src/verify.py` checks product links, paired headers, cadence, CRDS identifiers and range metadata against saved listings. Offline verification does not fetch the original network bytes.
2. `src/model.py` runs `detector.py`, `short.py` and `other.py`. It checks Stage 51 anchors, extracts measured rates, forms matched samples and refits transfer slopes in 10,000 block draws. Output includes the light curves, results, all scheduled window statistics and matched cells.
3. `src/tests.py` runs selection, noise, response and fixed-delay sensitivities. `src/benchmark.py` applies fixed literature slope ratios as retrospective checks.
4. `src/check.py` re-fits the polynomial directly from integration rows and computes moment comparisons, fixed-window reconstructions, lost counts and dwell influence.
5. `src/figures.py` writes eight monochrome vector PDFs. `src/render.py` optionally uses the supplied article source for the report.

### Find the April 7 result

```python
import pandas as pd
w = pd.read_csv("results/windows.csv")
a = w[(w.day=="2024-04-07") & (w["sample"]=="main") &
      (w.x=="S") & (w.y=="H") & w.used & w.high_test]
print(len(a), a.ids.sum(), a.K.sum()/(a.E1.sum()*a.E2.sum())**.5)
print(a.K.sum()/(a.beta*a.E1).sum(), 100*(1-a.loss.sum()/a.E2.sum()))
```

Expected 16, 532, 0.9666 approximately, 0.40777 and −103.55%. Compare `results/case41.csv` before interpreting that single window. `results/benchmark.csv` contains the published-response comparison. `results/omit23.csv` reports the April 13 sensitivity to each higher dwell.

### Boundaries

The inputs are measured detector stamps, calibration arrays and earlier observational tables. Online re-acquisition is optional. See PROVENANCE.md and COLUMNS.md. Prior-stage files under docs retain their original paths and meanings. The three notes at package root record the internal order of scientific choices. They were not independently timestamped. The analysis and files are by OpenAI Codex under Thomas McCurley's research direction. The separate review in the handoff covered Stage 51. This package still needs independent human reproduction.

