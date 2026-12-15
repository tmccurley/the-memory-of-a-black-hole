# Stage 51 decision

**Retain the shared minute-scale infrared variations as a source-associated, lower-count result. Keep the calibration stop.**

On March 21, April 5 and April 7, 2024, compare the same F210M observations with two spatially separate F480M choices. Outside the eight brightest consecutive 12-minute windows, O (the original four pixels) gives 0.312, 0.292 and 0.320. Pair A gives 0.847, 0.857 and 0.860. Paired differences are +0.535 [0.136, 0.913], +0.565 [0.365, 0.790] and +0.540 [0.396, 0.729]. Intervals come from conditional resampling of four scheduled slots per block within each date. There are 70 surviving windows and three observing dates.

- A has about 11 to 12 times O's effective count response on those rows. A separate pair B also carries shared structure. Source-centered correlations and matched stars support an astrophysical contribution. Shared readout and residual correlated errors remain possible.
- On the fainter outside subset A gives 0.790, 0.857 and 0.860. All surviving April 7 windows in this comparison are faint. A loses 6, 14 and 25 full windows relative to O, without adding a complete slot. No outside A sample in the matched set reaches a first-read proxy of 29,000 DN/s.
- A scale fitted on smooth changes elsewhere in the same visit reduces simultaneous A squared residual error by 71.6%, 69.0% and 65.2%. It cannot be used to predict future emission from these results. B illustrates the difference between shape and amplitude. Its one brighter April 7 outside slot has r = 0.945 but transfer gain of −18.7%.
- September 22, 2023 contributes new F210M photometry against the earlier long series. Six matched dwells give 0.755 [0.204, 0.929]. Two contribute 87% of summed covariance. The S versus R4 cross-control reaches 0.427 on common field rows. This is a limited extension to another episode.
- The finer cadence gives much weaker agreement. No consistent ordering is established at the two nearest alignments.

Stage 47's reserved response result of 0.832 missed 0.850. It stands. New apertures remain exploratory. The Stage 49 rise-versus-decline hypothesis remains unsupported. Neither spectral calibration, a new component nor gravitational memory follows.

**Next measurement.** Use a separately reserved fixed-pointing sequence with unsaturated reads through a bright transition. Compare gain learned on faint portions against the measured residual amplitudes in inner and outer apertures at identical bright IDs. The April 7 discrepancy warrants this test before any interpretation of response changes as color evolution.

Observations and pipeline products come from the JWST programs and STScI. OpenAI's assistant performed the new extraction, analysis, internal checks and writing under Thomas McCurley's research direction. Independent student replication and external review are outstanding.
