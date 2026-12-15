# Stage 51 provenance and optional input rebuild

## Parent records

The supplied Stage51_Complete_Handoff_Library.zip has SHA-256 `bd819088d5481ba54ca857d2eb983293a2d304faea752ac836b9f977affe9f9f`. Its Stage51_Handoff directory contains the Stage 51 prompt, Stage 50 report, decision and review, and the source releases. All nine handoff manifest items, 773 Stage 45 entries, 126 Stage 50 entries and 12 review entries were checked. The four source manifests in docs/ use paths relative to the originals. These histories concern the same observations.

- The NASA/ESA/CSA James Webb Space Telescope observed this field for programs 2235 and 3559. Original science credit goes to F. Yusef-Zadeh and collaborators. See [ApJL 980, L35 (2025)](https://doi.org/10.3847/2041-8213/ada88b), [Table 1 and sections II and III](https://arxiv.org/html/2501.04096v1), [archived data](https://doi.org/10.17909/0z7e-gf46), [MAST](https://mast.stsci.edu/) and [STScI public products](https://stpubdata.s3.amazonaws.com/). STScI is operated by AURA for NASA. The custom reductions use public JWST pipeline products. They do not reproduce the observers' original photometric pipeline.
- Visit 02235006001 on March 21, 2024 has 1,250 integrations. Visits 03559001001 and 03559002001 on April 5 and 7 each have 1,825. The paired short and long product stems and times are in the integration table. For the new long extraction, use the same segment stem as sw_product with suffix nrcblong, from the Stage 45 measurement archive. The paired instrument products have their own detector times.
- `data/0*.npz` contains Stage 45 arrays in the order SgrA, C1. The axes for ramp and group are object, integration, read or group, y, x. Reads 1 to 4 and all ten groups of flags remain. Other keys store the native xy, X, Y, flat, flatdq, flaterr, gain, readnoise, pixel and area arrays. The matching CSVs preserve the Stage 45 time, registration, field and conversion values without numeric rewriting. The three sets concatenate segments in order, checking static arrays. See provenance45.md for prior ramp and reference sourcing and the treatment of saturation. The Stage 45 upstream terms are inputs. This package does not recompute telescope pipeline stages or the wide-field registration.
- Stage50_Light_Curves.csv and Stage50_Window_Results.csv in data/ are byte copies. Stage 50 supplies the calibrated short aperture, field star and Stage 47-based O and C1 series. Its original CALINTS extraction is described in PROVENANCE.md. The 12-pixel geometry in extraction.py follows the Stage 46 fixed coordinate list retained in the project. It is used for overlap description only. The outer C1 locations in the inherited Stage 48 curves were (282,312), (283,312), (285,312), (286,312) in March, (285,312), (286,312), (282,313), (283,313) on April 5, and (283,313), (284,313), (285,313), (287,313) on April 7.
- `data/long23.csv` keeps the header and all 1,122 September rows from Stage50/data/Stage48_Light_Curves.csv as raw lines. See Stage48_Provenance.md and columns48.md. Both SgrA and R4 use a custom early read pair. Position 4 is excluded because of unstable motion. No new long-wave September data were fabricated or re-extracted from the pipeline slope.
- Historical descriptions and manifest copies are context, not additional dependencies. To reconstruct these compact parent inputs from the original expanded Stage45 and Stage50 trees, in a separate working copy use `python src/prepare.py /path/to/Stage45 /path/to/Stage50`. This is optional. Compare NPZ keys and arrays numerically because ZIP metadata can differ. Repeating upstream processing before these inputs would require the separate original releases or mission products.

## Newly acquired F210M

The S3 listings in access/ preserve native XML and URL/UTC/digest sidecars. The file numbers correspond to program 2235 observations 1 through 5. The first three April observations have 24 NRCB1 and 24 NRCBLONG RATEINTS files apiece. A scan of the CAL headers located the nominal sky prediction on short detector B1. The paper describes the guiding problems and April 18 mispointing. Presence of a long file alone was insufficient. September observation 5 offered a faster cadence and a usable long series. The five detectors' first CAL headers per science candidate and all B1 CAL headers for September are preserved as card text in data/sep/headers.json. The positions use Astropy's 2-D FITS WCS approximation with origin zero. Target ICRS degrees are (266.4168, −29.007849444444), star (266.41663530, −29.00772637). Local empirical centers are recorded separately.

We retrieved all 17 original 270,432,000-byte short rate cubes of jw02235005001, in sorted exposure order, with suffix nrcb1_rateints.fits. Each file was assembled from five disjoint HTTP ranges. Exact metadata for 85 science ranges and 36 CAL header ranges appear in access/ranges.json. Each start is inclusive, stop exclusive. Each response was checked for status 206, length, Content-Range and listing ETag. SHA-256 digests apply to each interval. Total transferred payload represented by these records is 4,600,454,400 bytes. The inputs for replay are compact lossless extracts. No full-field cube is needed.

Each sNN.npz file holds 33×65×65 SCI, ERR and unsigned DQ slices, all seven INT_TIMES columns, product, position, native origin x0,y0, predicted target and comparison coordinates, and primary and science header cards. The slice runs from 32 pixels below to 32 pixels above the rounded target in both axes. The pipeline rates retain DN/s. No flat, extinction adjustment or absolute conversion is applied to them here. The script reads no exposure-averaged image as a time series.

For optional remote recovery, install Astropy 7.2.0 in addition to requirements.txt. In a copy of the release, use an empty destination and allow more than 5 GB temporary space.

```bash
export RAW51="$PWD/../ranges51"
export DATA23="$PWD/../rebuilt51"
python src/catalog.py
python src/download.py
python src/pack23.py
python - <<'PY'
from pathlib import Path
import os, numpy as np
for a in sorted(Path("data/sep").glob("*.npz")):
    with np.load(a) as x, np.load(Path(os.environ["DATA23"])/a.name) as y:
        assert x.files == y.files
        for k in x.files:
            np.testing.assert_array_equal(x[k],y[k])
PY
```

The catalog command reuses frozen listing bytes when present. The download script checks stored ranges and fetches any missing ones. Reprocessing or server changes may invalidate a later live fetch. Retain the supplied inputs. For JWST processing details consult [quality definitions](https://jwst-pipeline.readthedocs.io/en/stable/jwst/references_general/references_general.html) and [ramp fitting](https://jwst-pipeline.readthedocs.io/en/stable/jwst/ramp_fitting/description.html).

The new short extraction, long detector calculations, statistical comparisons, prose and figures were generated by OpenAI's assistant. The internal verification scripts share data and assumptions. They are neither external peer review nor student replication.
