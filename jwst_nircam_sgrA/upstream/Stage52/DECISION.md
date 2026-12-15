# Stage 52 decision

**Retain a state-dependent aperture response as the strongest result. Reserve the physical interpretation for a separately calibrated bright transition.**

On April 7, 2024, 16 high-count windows with 532 simultaneous JWST integration pairs give a residual correlation of 0.967. The 4.8 µm central-pair change per unit 2.1 µm change is 2.193, versus 5.378 transferred from smoother low-count emission. Their ratio is 0.408 [0.349, 0.579]. These are relative aperture measurements. Brackets give 95% conditional, within-date block percentiles.

The April 7 smooth high-to-low ratio alone is 0.440. The high residual slope divided by the high smooth slope is 0.927 [0.788, 1.081]. Much of the effect is already present in the slower changes. Applying the published all-date bright-to-faint ratio of 2.02/3.70 changes the high-state error reduction from −103.6% to +82.7%. This retrospective comparison uses overlapping data. The observing team had already reported a changing slope.

- In window 41 the original B estimate has r = 0.945. Holding its calibration fixed and using the first three short reads instead of the pipeline slope changes the error reduction from −18.7% to +24.2%. This window alone is an unreliable test. Removing it leaves the main high-state ratio at 0.410.
- The high-to-low residual slope ratios for H and its spatially disjoint neighbor U are 0.574 and 0.567. Matched first reads give a measured-to-transferred fraction of 0.509. Shared instrumental errors and brightness selection remain possible. One long episode supplies most of the evidence. An alternative trained on a separate bright episode does not reliably improve reconstruction.
- New April 13, 2023 measurements in eight higher-ranked dwells give r = 0.933 on matched second increments, or 0.882 with the dominant dwell removed. The scale fraction of 0.777 [0.567, 1.128] is compatible with unity. These raw measurements lack group-level jump certification and do not establish the April 7 contrast independently.

Stage 47’s calibration stop at 0.832 against 0.850 and Stage 49’s unsupported general flare-side proposal stand. The observations imply no unique electron population or gravitational memory signal.

**Next measurement.** Reserve a new two-band fixed pointing spanning a bright episode with quiet baselines on both sides. Require clean later difference reads at the peak and an independently checked relative response through the same count range. Test the smooth slope change first on disjoint pixels with matched timing. A repeated, calibrated drop would justify physical spectral modeling.

Research direction by Thomas McCurley. Original observations by F. Yusef-Zadeh and collaborators with NASA/ESA/CSA JWST. STScI supplied archive products. OpenAI Codex performed the new reductions, reasoning, calculations and writing. Independent student replication and external review are outstanding.

