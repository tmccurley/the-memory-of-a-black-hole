# Provenance and calibration

Research date 11 December 2026. Verified all entries of the handoff manifest, the 40 entries in the Stage 44 release and the supplied review manifest. Accepted the reviewed Stage 44 calculation without replaying its full audit. Input SHA-256 identifiers follow.

| Input | SHA-256 |
|---|---|
| Stage45_Handoff(1).zip | 7f97ab023c5bf55c29d9cf61d71e280f64dc087425760cd8140bcde3bf430148 |
| Stage44_Reproducibility.zip | 111ec5fcc9b58da1bf0499c1e81874345e8361fb3c32f3627e5a9d9bafc658b4 |
| Stage44_Review_Package.zip | a91ad0dab6817a67302b8e59b9fbfe62d7bd3abffa064c808a3c11c7656769bc |

## Data discovery

[Yusef-Zadeh et al. 2025, ApJL 980 L35](https://doi.org/10.3847/2041-8213/ada88b), [accessible text](https://arxiv.org/html/2501.04096v1), sections II and III, Table 1 and Table 2. [Data DOI 10.17909/0z7e-gf46](https://doi.org/10.17909/0z7e-gf46). The observations were made with the NASA/ESA/CSA James Webb Space Telescope. The data were obtained from the Mikulski Archive for Space Telescopes at the Space Telescope Science Institute, operated by AURA for NASA. The data are associated with programs 2235 and 3559. The original investigators and observatory teams deserve credit for observing, calibration and published photometry. This is a separate reduction.

Queried the [MAST interface](https://mast.stsci.edu/api/v0/invoke) using Mast.Caom.Filtered with obs_collection JWST and proposal_id 3559 and 2235, plus Mast.Jwst.Filtered.Nircam with zero-padded programs. Used time-series flags, exposure time, F480M, detector, data rights and segment IDs. Queried Mast.Caom.Products separately for each of 11 CAOM observations. See results/queries.csv for exact requests and response digests. The archived API responses are JSON or XML even when extensionless. Reconstruct the inventory with src/inventory.py. The current product identifiers can change when MAST reprocesses data.

165 MAST product links resolve to 148 distinct URIs. March's long-wave links unexpectedly list an F210M photometry filename. A separate listing of [the STScI public bucket](https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=jwst/public/jw02235/L3/t/o006) identifies the F480M ECSV. The inventory adds this distinct item, preserving both names. The first March F480M ECSV was verified via the public bucket and the MAST download route. All three F480M ECSV tables are preserved under archive/phot. Their single automated aperture and annular background cannot supply the required controls. No author-produced integration table with matching flags, detector timing and controls was verified. No inference is made about the availability of other products elsewhere.

The fixed-pointing IDs and UTC spans in results/segments.csv come from archive metadata. Each segment repeats the integration total and exposure start of its visit. The actual integrations are disjoint, as checked using INTSTART, INTEND and INT_TIMES in the FITS files. No dates were inferred from a guessed filename. March 21 is confirmed by the exposure header and time tables. No 2023 dithers, April 2017 EHT, 2015 SMA or Stage 43 forecast data enter this measurement.

## Bytes used

Public HTTP byte ranges at https://stpubdata.s3.amazonaws.com/ followed by the exact object key. The response ETag and interval are validated against the product listing. The ETag is an object-version check, not a SHA-256. results/byte_ranges.csv and archive/ranges record actual SHA-256 per returned interval. Intervals use an inclusive first byte and exclusive stop. Total distinct bytes by object and holes are in results/acquired.csv. All ramps were covered by the union of the intervals, including some overlaps. CALINTS was sampled only for required planes and headers. Hashes for unrequested full objects are not claimed. The reference-file digests and direct STScI CRDS URLs appear in archive/jwst*.fits.log.json. The header files are text serializations. The archive contains no fabricated fill values in place of missing image bytes. The retrieval script uses temporary sparse files and checks each accessed extension lies within the actual retrieved intervals before extracting it.

The source products carry jwst 3.0.0 and jwst_1584.pmap. Input ramps already have nonlinearity, dark and reference-pixel processing. Saturation and jump detection ran. Persistence, charge migration and flicker-noise cleaning were skipped in the archived products. The source team describes a different pipeline version (1.14). CALINTS provides comparison slopes, uncertainties, pixel flags, geometrical area and the photometric conversion. The extraction uses the 0772 flat, 0089 gain and 0216 CDS read-noise reference maps. The RAPID SUB400P one-based full-detector origin is (1649,1649). No flat is applied twice. The 13 by 13 cutouts on disk include four actual ramp reads and all ten group flags. Group rows are not interpreted as separate integrations.

## Reference material

- [JWST data access](https://jwst-docs.stsci.edu/accessing-jwst-data) and [MAST program query notebook](https://spacetelescope.github.io/notebooks/notebooks/MAST/JWST/download_by_program_id/download_by_program_id.html).
- [Science product definitions](https://jwst-pipeline.readthedocs.io/en/stable/jwst/data_products/science_products.html), [ramp fitting](https://jwst-pipeline.readthedocs.io/en/stable/jwst/ramp_fitting/description.html), [jump detection](https://jwst-pipeline.readthedocs.io/en/stable/jwst/jump/description.html), [quality bits](https://jwst-pipeline.readthedocs.io/en/stable/jwst/references_general/references_general.html) and [TSO photometry](https://jwst-pipeline.readthedocs.io/en/stable/jwst/tso_photometry/description.html). Stable documentation identified version 3.0.0 at review. Product headers are the authority for the processing actually used.
- Witzel et al. (2012), [near-IR rms–flux relation](https://doi.org/10.1088/0067-0049/203/2/18), GRAVITY Collaboration (2020), [flux distribution](https://doi.org/10.1051/0004-6361/202037717), Witzel et al. (2018), [Spitzer photometry underlying Stage 44](https://doi.org/10.3847/1538-4357/aace62).
