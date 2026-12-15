# Observation and processing record

## Historical package

The supplied Stage50_Handoff(1).zip had SHA-256 `d16a8083a7a74fbfa0b490390ee80c458f3fa2538b96e371a81d2c222e53ec7b`. Seven handoff entries passed the manifest in `docs/SHA256SUMS.txt`. All 103 original Stage 49 payload hashes passed `docs/Stage49.sha256`. These two inherited manifests have paths relative to their original archives. The root SHA256SUMS covers the Stage 50 release. The original assessment of the long-wave calibration and the Spitzer flare-side finding remain unchanged.

- `data/Stage48_Light_Curves.csv` is the unchanged Stage 49 input. It includes all long-wave source and control records. For this stage select the three fixed 2024 dates and objects SgrA and C1. Convert mJy to µJy. Long-wave changes come from a fixed early-read four-pixel sum at (327,310), (326,311), (325,312), (325,313), after the inherited field and motion treatment. Apertures and clocks are held fixed throughout. See columns47.md, columns48.md and the older provenance notes. The other channels and September 2023 rows in this parent table do not enter the comparisons.
- `data/2024-04-07` copies Stage 49 data/f210 unchanged. `access/April07` preserves its retrieved listings and hashes. Stage 49 results/f210.csv, camera_membership.csv, camera_summary.csv and block.csv are retained in data/ as historical reference values. No new raw observations were obtained for this visit. Its short aperture fluxes were re-extracted. No separate Stage 49 package is required.
- Upstream documents retain historical paths that refer to their own releases. Repeating the long-wave detector reduction from ramps requires the corresponding previous releases, outside the scope of this replay.

## New JWST retrieval

[STScI public JWST archive](https://stpubdata.s3.amazonaws.com/) provided both listings and measured products. `access/stpubdata_listing*.raw` holds the exact listing bytes. Companion JSONs contain original URLs, retrieval UTC, size and digests. `access/ranges.json` has one record per HTTP range with original file ID, URL, ETag, UTC, full server length, returned Content-Range and computed SHA-256. Offsets first and stop are zero-based half-open. There were 127 ranges totaling 5,919,008,000 bytes including overlapping header requests. Only verified requested intervals are hashed. The ETag identifies a server version and is not treated as a whole-file digest.

| Visit | Program | Exposure prefix | Integration ranges |
|---|---|---|---|
| 02235006001 | 2235 | jw02235006001_02102_00001 | 1–420, 421–835, 836–1250 |
| 03559001001 | 3559 | jw03559001001_02103_00001 | 1–460, 461–915, 916–1370, 1371–1825 |

Append -segNNN_nrcb1_calints.fits or -segNNN_nrcblong_calints.fits using three-digit segments starting with 001. `results/products.csv` gives the full names and processing identities. Visit 03559002001 on April 7 is the inherited reference. For new dates the 7 long products supplied only matching exposure headers and timing, never replacement photometry. The maximum difference across all three UTC time columns is 6.29e−7 s. We checked detector, visit, filter, group timing, exposure, subarray and ID range, including the March segmentation.

The new short ranges contain contiguous native FITS bytes through INT_TIMES. The packed arrays retain y,x slices [178:227,220:269] for every integration. Pixel coordinates are zero-based SUB400P. Both new visits placed Sgr A* within the same square as the earlier observation. Unsigned DQ is restored from the signed raw representation with BZERO 2147483648. SCI and ERR retain original values and masks. AREA is dimensionless relative area. The full timing columns survive in segN.npz and the separate longN.npz from the corresponding NRCBLONG extension. The long extension header is on a FITS block boundary and the full table fits inside the downloaded block. The pN and sN text headers contain the primary and science cards, with the long prefix for the other detector. No interpolation or padding replaces unmeasured data.

The nominal ICRS coordinates are (266.4168, −29.007849444444) degrees from Stage 48. The approximate star coordinates (266.41663530, −29.00772637) were obtained from the April 7 solution. Astropy WCS with origin zero predicts target and star near (243.85,202.44) and (230.10,219.99) on March 21, (243.97,202.26) and (230.67,220.15) on April 5. The long target predictions are (329.43,314.61) and (329.49,314.52). The March and April 5 Gaussian starts for the reference are (230,220) and (231,220), respectively. The source starts at (244,202). The least-squares fit within radius 3.7 bounds center shifts by 1.6 pixels in each coordinate and width to 0.55–2.0 pixels. The image difference uses the floor of one fifth of scheduled windows from each end of the ranked long-wave level distribution, with whole short intervals. April 7 retains integrations 1401–1490 versus 101–300. The image fit identifies a variable centroid only. The two successive field outlier rejections use 4 times max(1, 1.4826 MAD) in MJy/sr. A minimum 400 field pixels and shift magnitude below 0.10 pixel were required. We removed no other dates or intervals.

## Optional raw acquisition in a working copy

Use the pinned public metadata. Leave several GB of disk space, about 9 GB with temporary files. Extra dependencies are for the FITS reconstruction only. This route requires HTTP range access to the original server versions.

```bash
cd Stage50
python -m pip install -r requirements-extra.txt
export RAW50="$PWD/../refetch50/raw"
export PACK50="$PWD/../refetch50/compact"
python src/listing.py
python src/download.py
python src/pack.py
diff -qr data/2024-03-21 "$PACK50/2024-03-21"
diff -qr data/2024-04-05 "$PACK50/2024-04-05"
```

The listing code uses the saved metadata when present. The downloader tests each response for HTTP 206, matching ETag, interval and digest. A changed pipeline version may require separate treatment. The cache replay and both packed directory comparisons passed locally. Across library versions archive encoding can differ, so compare individual keyed arrays including NaNs if necessary. Normal analysis does not download anything.

## Publications and instrument documentation

- [Yusef-Zadeh et al. 2025, ApJL 980 L35](https://doi.org/10.3847/2041-8213/ada88b), [full text](https://arxiv.org/abs/2501.04096). The seven epochs, variable flux relation, loops and short lags are published context.
- [Yusef-Zadeh et al. 2026, ApJL 1000 L41](https://arxiv.org/abs/2512.20786). The April 5 multiwavelength event supplies context. No X-ray or radio measurements were inserted in Stage 50.
- STScI [NIRCam flux calibration](https://jwst-docs.stsci.edu/jwst-near-infrared-camera/nircam-performance/nircam-absolute-flux-calibration-and-zeropoints) and [JWST pipeline quality bits](https://jwst-pipeline.readthedocs.io/en/stable/jwst/references_general/references_general.html). File headers identify the actual processing context.
