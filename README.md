# The Memory of a Black Hole

What information about a black hole's environment survives in a radiation measurement? This repository contains three studies directed by Thomas McCurley. Each has its own manuscript, code and reference results.

**Start here** · [Two-page computational review](verification/Portfolio_Review.pdf) · [Reproduction guide](docs/REPRODUCING.md) · [Result and figure index](docs/EVIDENCE.md)

| Study | Main finding | Read and reproduce |
|---|---|---|
| 1. Unresolved infrared light curves | For the specified static geometry, small changes in emission can hide delayed light. The measured timing statistic changes sign across visits. | [Paper](static_shell/manuscript.pdf) · [LaTeX](static_shell/paper/) · [Analysis](static_shell/) |
| 2. Driven photon shell | The tested numerical histories transmit different late signals. Their quantitative separation remains sensitive to discretization. | [Paper](driven_shell/manuscript.pdf) · [LaTeX](driven_shell/paper/) · [Analysis](driven_shell/) |
| 3. Sagittarius A* with JWST/NIRCam | April 7 fluctuations agree in shape across bands, yet the measured slope is 0.408 of the transferred low-count slope. Detector response remains a possible contributor. | [Paper](jwst_nircam_sgrA/manuscript.pdf) · [LaTeX](jwst_nircam_sgrA/paper/) · [Analysis](jwst_nircam_sgrA/) |

The first and third studies share the same 2024 measurements. The driven calculation uses no telescope data. The infrared observations do not establish the existence of the simulated shell or a gravitational memory effect.

## Reproduce the main checks

From the repository root in a Python 3.12 environment, run

```sh
python reproduce.py verify
python -m pip install -r requirements.txt
python reproduce.py quick
```

The first command checks the file hashes with the Python standard library. The last recalculates key results across the papers and compares ten tables. Each calculation gets a new folder under `runs/` with a log and a machine-readable record. Original measurements and reference results stay unchanged.

| Command | Scope |
|---|---|
| `python reproduce.py jwst` | Rebuild the order and control analyses from reduced photometry and saved cell measurements. |
| `python reproduce.py driven` | Recompute the numerical tables and diagnostics from saved evolutions. |
| `python reproduce.py static` | Repeat ray tracing, timing, statistical power calculations and injected-flare comparisons. |
| `python reproduce.py replay` | Run the combined checks and sample the local mass balance on saved states. |
| `python reproduce.py papers` | Build the three manuscripts with the included AASTeX 7.0.1 sources. |

Use Linux or WSL for the last three modes. The [guide](docs/REPRODUCING.md) lists the compiler and TeX requirements, the separate commands for fresh dynamical evolutions, and the upstream archives needed for detector reduction.

## Data and research history

The [original JWST observations](https://doi.org/10.17909/0z7e-gf46) are credited to F. Yusef-Zadeh and collaborators. See [data provenance](jwst_nircam_sgrA/inputs/PROVENANCE.md), [column definitions](jwst_nircam_sgrA/inputs/COLUMNS.md) and the [Stage 47 calibration decision](jwst_nircam_sgrA/inputs/Stage47_DECISION.md). The MAST identifier refers to the observations.

The [earlier synthesis](archive/) is a historical record. The [technical note](analysis_notes/Forecasting.md) preserves the negative forecasting result and the separate Spitzer comparison. The [verification record](verification/) explains which calculations were repeated and which inputs were inherited.

**Author review copy.** Research used AI assistance in mathematical and computational work, interpretation and drafting. The manuscripts document the contributions. [Human checks](release/review.csv) remain open. The repository contains third-party products and historical copies. Complete the [release review](release/) before public distribution. No project DOI or blanket license is claimed.
