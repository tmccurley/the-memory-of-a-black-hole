# Data and processing record

## Observational credit and interpretation

NASA/ESA/CSA James Webb Space Telescope, NIRCam programs 2235 and 3559. Credit the observing team led by F. Yusef-Zadeh, and STScI, operated by AURA for NASA, for archive products, pipeline and reference files. See [Yusef-Zadeh et al. 2025, ApJL 980 L35](https://doi.org/10.3847/2041-8213/ada88b), [data record](https://doi.org/10.17909/0z7e-gf46), [paper and observing log](https://arxiv.org/html/2501.04096v1), [MAST](https://mast.stsci.edu/), [CRDS](https://jwst-crds.stsci.edu/) and [STScI ramp-fitting documentation](https://jwst-pipeline.readthedocs.io/en/stable/jwst/ramp_fitting/description.html). Use of the public data implies no endorsement. The custom reductions here differ from the team's original reduction.

Eq. 4 and Table 6 of the linked preprint give the faint and bright slopes used in `src/benchmark.py`. In order (all, Day 5, Day 6, Day 7) these pairs are (3.70, 2.02), (3.58, 2.31), (4.41, 2.24) and (4.04, 1.82). Table 1 maps those days to March 21, April 5 and April 7. Their breakpoints are in calibrated flux. The exploratory detector regimes used here are not identical to them. The published fits use some of these same photons. They are not independent measurements of model performance. The publication motivates the range of timing tests and conventional physical alternatives. No article figures or photometry digitized from a plot enter the analysis.

## Parent inputs

The supplied Stage52_Handoff.zip SHA-256 was `6aa45222011af9ae41b562f7a9b7402ba2a5353857a3b240ea3ed480538789e1`. The 9 handoff, 123 Stage 51 and 11 review manifest entries were checked. Original path lists are in docs under names ending in .sha256. Stage51_Light_Curves.csv, Stage51_Window_Results.csv and the three 0*.csv, 0*.npz pairs in data are byte copies of the corresponding Stage 51 tables and data files. The guard table is copied from the review's tables directory. No preliminary synthetic observations were imported. The Stage 51 September rows are preserved in the parent file but excluded from the current comparison.

- The 2024 visits 02235006001, 03559001001 and 03559002001 contain respectively 1,250, 1,825 and 1,825 paired integrations. Stage 45's stamps have actual F480M reads 1–4, flags 1–10, static arrays and field registration. Long product stems are given by the same visit, exposure and segment as sw_product, replacing nrcb1_calints with nrcblong_ramp. The prior corrected S, T, O, A, B, C1 and D series and masks are starting measurements. The package does not reprocess the entire mission or previous stages. Read docs/PROVENANCE51.md, PROVENANCE50.md and provenance45.md for those origins.
- Additional field references from the earlier local releases are included. Lref.npz is Stage45/measurements/02235006001_field.npz. Lref.hdr is the cal_SCI.hdr under archive/headers/jw02235006001_02102_00001-seg001_nrcblong. Sref.npz holds `median=np.nanmedian(np.load("seg1.npz")["SCI"],axis=0)` from Stage50/data/2024-04-07. That seg1 file had SHA-256 `a27c144dcb1d181443917ab1568ad9ff20ba038027c6caf840c0f8f0eaafa260`. The p4.hdr and s4.hdr files are from the same directory. area.npy is the AREA array, identical across all four parent segments. Those earlier short cutouts span y 178–226, x 220–268. Median images enter only field registration. Data zeros and pixel centers are explicit in results/ and the stamps.
- This is an AI-generated follow-on analysis. Prior checking work, programming, data retrieval, fitted numbers, equations and text must not be attributed to the observers. The supplied Stage 51 review was a separate numerical review. It supplies no external peer review or student verification of Stage 52.

## New acquisitions

The three MAST queries and sidecars are `access/{sky,cone,tso}.{raw,json}`. The TSO query constrains F480M and tsovisit true. It found 13 records including 11 segments for this field. This is not an exhaustive census of imaging. Archived S3 XML plus sidecars in access/list1_* and stpubdata_listing.* are earlier discovery snapshots reused for the new transfers. `access/ranges.json` contains each distinct retrieved interval, file, full source URL, inclusive first byte, exclusive stop, total size, ETag, content range, UTC request record and SHA-256. Range payloads were verified using HTTP 206, length, range and object ETag. There are 589 records over 148 filenames covering 26,688,705,600 bytes summed over requested ranges, excluding CRDS. This count includes overlapping headers, excludes repeated identical requests and is not a count of unique bytes. Only the required compact extracts are distributed. UTC metadata come from the execution host. They are separate from mission times and are not evidence of preregistration.

- Visit 02235001001 has 24 paired exposures, ordered by the common exposure stem. Each pairNN.npz contains paired CAL headers, RATEINTS headers, all INT_TIMES columns and native SCI, ERR and DQ cutouts. The long crop is y,x = [429:534,429:534] and the final short crop [154:229,259:334] in Python slice notation. A first short crop was replaced after the astrometric offset was measured. Per-position astrometry uses the first four pairs of CAL exposures, raw long medians and the reference fields. Stored positions, linear maps and matched-field scores are in data/astrometry.json. WCS predictions use ICRS (266.4168, −29.007849444444) degrees with zero-based pixels.
- The matching rawNN.npz and shortNN.npz hold the first three genuine UNCAL groups in these crops plus headers and source IDs. Both custom raw estimators use at most two. These are standard imaging products. No corresponding 2023 RAMP files appeared in the saved observation listing. Native GROUPDQ history cannot be recovered from RATEINTS. The short primary RATEINTS sample includes flag 4 only if a finite positive-error slope exists. A strict test drops it. In the auxiliary raw tests a sub-threshold early read does not establish absence of jumps or clean later groups. The release includes the entire raw group cutouts, including unused third groups, for inspection.
- Visit 03559002001 has four newly retrieved F210M NRCB1 RAMP segments with 460, 455, 455 and 455 integrations. sw001.npz through sw004.npz store all ten float SCI reads, ten native group masks, pixel flags, headers and integration times. The [188:233,219:264] stamp is cut from every frame. Data were read in tiles and the actual FITS tail was read at its original offsets to recover the quality and timing extensions. No array was filled with invented ramp samples.
- The nine CRDS sidecars identify the full-file URLs, SHA-256 and sizes of all newly used reference files. Short 2024 SUB400P uses flat 0662, gain 0090 and read noise 0225. Short 2023 SUB640 uses superbias 0257, saturation 0102 and linearity 0057. Long SUB640 uses 0192, 0098 and 0049 respectively. One-based detector starts are (1649,1649) for the small arrays, (1,1) for SUB640 short and (693,701) for SUB640 long. The headers in the measurements identify those inputs. Static maps are sliced after subtracting their own origins. The S3 and CRDS provenance is distinct from the compact-file digests in docs/inputs.sha256.

## Optional network rebuild

For an independent acquisition use a separate empty directory and an environment with astropy 7.2.0 plus the pinned scientific dependencies. Allow about 30 GB of transfer, several GB of RAM and a few GB of disk in streaming mode. The default replay needs none of this. Use a freshly unpacked release as working directory. The network commands below preserve its inputs. Frozen listings drive the queries. Any differing ETag or hash must be investigated instead of silently substituting a reprocessed product.

```bash
export PACK52="$PWD/../new52" RAW52="$PWD/../ranges52" STREAM52=1
mkdir -p "$PACK52" "$RAW52"
cp data/{Lref.hdr,Lref.npz,Sref.npz,p4.hdr,s4.hdr,area.npy} "$PACK52/"
python src/reference.py
python src/acquire.py rates
python src/acquire.py raw
python src/astrometry.py
python src/recenter.py
python src/swramp.py
python src/extra23.py
```

Use fresh tile folders to ensure every range is verified again. Each network read tests against the saved SHA-256. `src/download.py` used directly is a separate bulk cache option and retains the full sizes. To repeat discovery alone use `mkdir -p ../catalog52` followed by `CAT52=../catalog52 python src/discover.py`. Compare regenerated NPZ arrays by key, shape and values allowing equal NaNs, as container timestamps can differ. The online rebuild starts with the earlier stage products above. An entirely new raw-to-pipeline reduction would require mission software and full archival products beyond this package.

