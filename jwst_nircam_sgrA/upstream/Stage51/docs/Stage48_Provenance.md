# Stage 48 evidence and execution record

## Supplied materials

The upload `Stage48_Handoff(1).zip` has SHA-256 `ab37166d4ebf6715b07472394e9338305c0f267e43b1f9dc152b2fb27ae356ed`. The outer payload manifest (13 entries) and the five archive digests in `INPUTS.json` were checked. The supplied `unpack_inputs.py` extracted the releases separately. `docs/SHA256SUMS` here is the original handoff manifest, relative to that handoff. The root manifest in this release covers the Stage 48 files.

The `data` tree copies unchanged input tables under the original Stage45, Stage46 and Stage47 roots. These cover the 2024 F480M visits 02235006001 (21 March, program 2235), 03559001001 and 03559002001 (5 and 7 April, program 3559). The light curves include earlier measurement flags, corrections and original timestamps. The earlier calibrations and control summary are included for context. March reference astrometry for the September registration is stored in `new23/march_stars.csv` and `march.hdr` from Stage45 `measurements/02235006001_stars.csv` and `archive/headers/jw02235006001_02102_00001-seg001_nrcblong/cal_SCI.hdr`. The review, decision, checks, old gate and column definitions are in `docs`. Files inherited from older packages retain their original wording and paths. See `docs/provenance45.md` for upstream product selection. Prior detector products remain in their original archives.

For substitution of the full original input tree, unpack the supplied handoff outside this folder. Run `python unpack_inputs.py --out /absolute/path/new_inputs` in that handoff directory. Set `INPUT48` to the absolute path of `new_inputs` when running the Stage 48 replay. The script otherwise defaults to `data`. The optional substitution should contain the same bytes, verifiable by comparing the `data` files with their counterparts in the extracted tree. Older ZIPs are unnecessary for the default replay.

## Order and scope

The review and data access notes were read before the analysis. The analysis note, config and their hashes preceded new association results. The historical veto is unchanged. September 22 was selected using the handoff's cached inventory for cadence, duration, coverage and size. The access pilot and product downloads overlapped work on the 2024 data. The original April result was calculated before the September association. The visit note was written after checking timing, detector support, registration and pilot discrepancy scales, before computing the September window statistics. No other observing date was sought. The notes are internal records. They carry no claim of external preregistration.

The custom September approach was chosen because the returned product list has RATEINTS and UNCAL but no corrected group-by-group ramp product. The supplied core exception for paired jumps was never used in the new extraction. Early raw steps and integration DQ do not recreate GROUPDQ. The April 2023 alternatives were not evaluated. Later code changes added export precision, diagnostic contributions of existing corrections, native-table checks and presentation. The classifiers and window definitions were retained. A clean replay using the compact files reproduced every output CSV byte for byte in the execution environment.

## New retrieval

The public object prefix is [STScI JWST holdings on S3](https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=jwst/public/jw02235/jw02235005001). The CAOM lead was 177990400, program 2235, visit 02235005001. `access/candidate_inventory.csv` is a catalogue lead only. A bounded MAST products request timed out. A preliminary guessed S3 key gave HTTP 404. The actual public listing, including continuation, established the object keys. This was the one fallback archive route. Original receipts and response bytes for successful metadata queries remain in `access`. `objects.json` records 119 NRCBLONG FITS objects. The underlying S3 listing includes other products from the same prefix.

The range log `access/ranges.json` contains exact URL, inclusive first byte, exclusive stop, object length, server ETag, HTTP Content-Range, UTC retrieval time and SHA-256 per returned payload. The 105 range receipts sum to 5,090,484,560 bytes including overlapping pilot requests. Full UNCAL ramps and selected ranges from CAL and RATEINTS were read from 17 exposures. The initial header probe is recorded separately. Published byte-range checksums are for those ranges only. An ETag is treated as an object identifier, never a replacement for the SHA-256.

Calibration products came directly from the STScI CRDS reference service for the primary header references. `access/ref.json` records exact URLs, sizes, retrieval times and SHA-256 for saturation 0098, linearity 0049 and SUB640 superbias 0192, totaling 172,762,560 bytes. Pipeline CAL_VER is 3.0.0 and CRDS_CTX is jwst_1584.pmap. The CAL image uses flat 0772. The custom slope is deliberately in instrumental units. It does not duplicate the complete pipeline sequence of reference-pixel, dark, ramp-fit, flat, geometric or absolute photometric calibrations. The F480M observations are credited to the JWST teams, the archive and pipeline products to STScI. UTC receipt times originate from the execution clock and are distinct from astronomical time stamps.

## Raw-to-compact reconstruction (optional, network required)

Use an empty scratch parent with about 7 GB free. Run these commands from the released root with the same Python environment. The packer writes to the alternative directory, leaving the shipped observations unchanged. It reads the recorded S3 listing, checks ETags, sizes and all downloaded hashes, and fetches the referenced CRDS files into a sibling `refs` directory.

```bash
export RAW48="$PWD/../fetch48/raw"
export PACK48="$PWD/../fetch48/compact"
python src/get23.py replay
python src/pack23.py
python - <<'PY'
import os
from pathlib import Path
import numpy as np
for f in sorted(Path(os.environ['PACK48']).glob('e*.hdr')):
    assert f.read_bytes() == (Path("new23") / f.name).read_bytes(), f
for f in sorted(Path(os.environ['PACK48']).glob('*.npz')):
    with np.load(f) as a, np.load(Path("new23") / f.name) as b:
        assert set(a.files)==set(b.files)
        for key in a.files:
            np.testing.assert_array_equal(a[key], b[key])
print("Reconstructed headers and numerical arrays match")
PY
```

The server may replace public products in a later reprocessing. In that case, the frozen ETag, length or byte checks can stop the optional download. Preserve the compact inputs. Do not overwrite the old receipts. To re-query discovery independently use `python src/access.py ../newmeta48 mast_products stpubdata_listing` followed by `DOWNLOAD48=../newmeta48 python src/get23.py list` if a listing was returned. The discovery route is unnecessary for the recorded-object replay.

## What the compact files preserve

Indices below are Python half-open slices, with zero-based subarray pixel centers. All addresses come from these specific products. This code is not a generic FITS downloader.

- `new23/eNN.npz` stores calibration image `cal[396:530,398:568]` from the original native image, RATEINTS SCI, ERR and DQ cutouts and the first three raw reads on `[439:506,443:540]`, additional raw groups 4 and 5 on `[460:493,460:494]` for context, integration number and all INT_TIMES columns. The native DQ values in the cutout are unsigned after FITS scaling. The `cal` key itself already contains the crop. No exposure image supplies time samples.
- `eNN_cal.hdr` and `eNN_wcs.hdr` are CAL primary and SCI headers. `eNN_rate.hdr` and `eNN_raw.hdr` preserve RATEINTS and UNCAL primary headers. `reference.npz` contains aligned CRDS arrays and their DQ cutouts. Full-frame CRDS origins are reconciled with the SUB640 header for each array.
- `results/inventory23.csv` identifies each exposure, actual source position, comparison position, timing and references. `stars23.csv` gives per-star fits. The March variable-source coordinate (329.62, 314.34) and eleven field stars are mapped through the two WCS solutions. Within 9 by 9 cutouts of the native CAL exposures, a circular Gaussian plus tilted plane is fitted with soft-L1 residuals. Accept star fits with width strictly between 0.77 and 1.65 pixels and residual scatter below 22% of peak height. Apply the median translation. The separate sky-coordinate prediction uses ICRS (266.4168, −29.007849444444445) degrees. No brightness ranking sets any position.
- On each pattern position, build a median valid slope image and its finite-difference gradients. For each integration fit the difference image in the annulus against the two gradients and a constant by least squares with two rounds of rejection beyond four times the larger of 10 DN/s or the robust scatter. Require at least 400 fitted pixels and a shift at most 0.1 pixel. Subtract the model over the complete target or R4 footprint. The position-specific median of the sum is its only zero reference. Adjacent scatter is 1.4826 times the median absolute deviation of valid successive flux differences inside an exposure divided by √2. Real variability is included.
- P4's exploratory first-pass displacement was measured with an untrimmed gradient fit restricted to pixels valid across all repeats. It exceeded one pixel. Production diagnostics report robust fits with different masks and are indicative only once displacements are large. The whole P4 class is excluded explicitly by the visit note.

## Reading and attribution

See `docs/SOURCES.md` for Yusef-Zadeh et al. (2025) and archive sources, and [GRAVITY Collaboration (2020)](https://arxiv.org/abs/2004.07185) for the related flux–rms work. [Saturation](https://jwst-pipeline.readthedocs.io/en/latest/jwst/saturation/description.html), [linearity](https://jwst-pipeline.readthedocs.io/en/latest/jwst/linearity/description.html) and [ramp fitting](https://jwst-pipeline.readthedocs.io/en/latest/jwst/ramp_fitting/description.html) describe STScI pipeline concepts. Product headers identify the actual versions. The new screens and differences are a custom exploratory extraction. The report gives the project and AI credits.
