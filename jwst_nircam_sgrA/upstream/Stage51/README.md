# The Memory of a Black Hole | Stage 51

This release is self-contained for the Stage 51 calculations. **No parent archive, internet connection, telescope pipeline or model weights are required for the offline analysis.** It starts from the archived Stage 45 detector arrays and field terms, Stage 50 measurement table, the September rows of the Stage 48 long table, and new September short cutouts. The supplied PDF reports the conclusions. DECISION.md is a short interpretation.

## Replay

Use bash on a Linux machine, Python 3.12, NumPy, pandas, SciPy, Matplotlib and coreutils. Versions in requirements.txt match the tested Python 3.12.16 environment. Install dependencies in advance, or use locally cached wheels. From the unzipped Stage51 directory run the following in a fresh copy.

```bash
sha256sum --quiet -c SHA256SUMS
python -m venv ../env51
source ../env51/bin/activate
python -m pip install --no-index --find-links /path/to/wheelhouse -r requirements.txt
bash replay.sh
sha256sum --quiet -c docs/tables.sha256
```

Skip the environment and installation steps if dependencies are already installed. For an online install use `python -m pip install -r requirements.txt`. Run `bash replay.sh --pdf` to also compile the report with pdfLaTeX, TeX Live, Latin Modern, microtype and the other packages listed at the head of the TeX source. The PDF has authored text and tables and includes regenerated plots. Changing a scientific setting requires updating the written interpretation. Check the full manifest before replay. Metadata, font versions and minor platform-dependent floating-point differences can change file hashes after replay. The optional table check expects the tested platform. For a different platform compare counts and flags exactly and floating-point values with appropriate tolerance.

The analysis scripts read only local inputs. They overwrite this copy's generated results. The source measurements are unchanged. No simulated points were used. The uncertainty draws are conditional resampling of actual visit slots. The two calibration stress calculations are analytical or deterministic perturbations.

## Files

- `Stage51_Light_Curves.csv` contains one row per camera ID pair, including failures and unscored tails. `Stage51_Window_Results.csv` is a long table by date, sample, slot and channel pair. Start with `results/summary.csv` and `results/paired.csv`. See `docs/COLUMNS51.md` for exact filters and units. `figures/series_*.pdf` has the source and field curves by date.
- `ANALYSIS_NOTE.md`, `SEP_NOTE.md` and `EXTENSION.md` describe the internal order of work. The note on geometry follows the detector survey. These notes are not externally timestamped. Additional post-inspection work included the spatial maps, paired field differences and curved-response test.
- `src/stats51.py` calls `extraction.py` and `sep.py` to create the measurements and windows. It reproduces the Stage 50 slot products, estimates the transfer and performs paired resampling. `finer.py` calculates count attenuation, detector dependence, coverage and the two shorter-scale comparisons. `localize.py` makes individual-pixel comparisons. `check.py` independently reconstructs membership and recomputes projected products with polynomial fits. It also compares source and field correlations on paired draws. `response_test.py` repeats the measurement statistic with a curved response. `figures.py` builds the monochrome plots. `render.py` compiles the TeX report.
- `docs/PROVENANCE51.md` describes parent identities, new retrievals and optional rebuilding of inputs. Documents without 51 in their names keep historical names, units, paths and decisions. Interpret them within the original releases. SHA256SUMS covers this package. `docs/inputs.sha256` covers compact inputs and archive receipts. `docs/tables.sha256` covers all numerical output CSVs.

The observing teams and STScI produced telescope data and upstream processing. Research directed by Thomas McCurley. OpenAI's assistant generated the Stage 51 extraction, mathematics, code, figures, report and checks. This release has not been independently replicated by a student or externally peer-reviewed.
