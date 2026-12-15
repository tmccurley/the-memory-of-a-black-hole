# JWST photometry | analysis from measured apertures

Run bash replay.sh from a writable copy. This regenerates ordering statistics, checks the photometry and produces the contrast figure. Compare with REPLAY.txt. The source ZIP preserves the other vector figures.

The source team is F. Yusef-Zadeh and collaborators. See [the original publication](https://doi.org/10.3847/2041-8213/ada88b) and [MAST](https://doi.org/10.17909/0z7e-gf46). The 2023 dithered exposures are from the same instrument. They use a separate measurement and selection, described in an appendix. The fixed 2024 exposures also enter Paper 1. The estimates are dependent.

* inputs/Stage52_Light_Curves.csv contains the reduced aperture changes. Preserve visit as text. COLUMNS.md describes masks, error proxies and units. The provenance and historical calibration decision are unchanged upstream documents. Their paths refer to the original reductions.
* ancillary/51 and ancillary/52 contain the upstream statistics, cells and windows. The former supplies the matched outer and inner samples. The latter supplies paired high-count measures and the smooth calibration.
* code/observations.py applies the common selection, voting rule, controls and paired block resampling. The paired_blocks.csv point estimate weights dates equally. The pooled fraction weights dates by coverage.
* code/verify_photometry.py recomputes votes with explicit coefficients, checks correlations from saved cell means and calculates the April 7 slope decomposition from cross-products. Dominant-run starts are zero-based indices 9, 24 and 33. It renders outputs/order.pdf.
* code/transfer.py isolates the formal sign probabilities and timing analysis from the previous follow.py and clocks.py. The classification model treats scale as known and neglects several sources of covariance. Six errors among 54 nominally high-probability windows illustrate the limits of that approximation.

The offline parent replay checked 589 range identities against the listings and reproduced the Stage 52 measurement file byte for byte. This does not repeat the telescope pipeline or establish absolute response. The historical Stage 47 stopping decision stands. No aperture choice or comparison here is an untouched validation test.

The upstream source directories are included for inspection. To rebuild the older reductions in full, extract the following original archives separately and follow their own instructions. Neither is needed for this reduced replay.

| Parent | SHA-256 |
|---|---|
| Stage51_Reproducibility.zip | becb3566cd0256e2f89233c480e0b644990699b87ce2cb2372f50bb4c0cb4a27 |
| Stage52_Reproducibility.zip | b183cd54b70c6f5347c95293ed92237de857a9a4d9d5a6bf4c233ce36407c78f |
