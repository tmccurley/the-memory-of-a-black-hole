# Technical note | Infrared history and millimeter forecasting

**Decision.** Stop this forecasting design. The measured forecasts do not establish a predictive benefit over the last available millimeter flux. Low recovery in conditional simulations leaves a moderate delayed response possible. These tests provide no information about coherent radiation forcing or the existence of a photon shell.

## Original comparison

The initial prediction target was mean millimeter flux between 5 and 10 minutes after issue. The study used 62 development targets in July 2019 and 280 held-out targets on five visits in 2014, 2016 and 2017. In the equal-family Gaussian-process mixture, adding infrared history reduced mean squared error by 5.616% relative to recent infrared alone and 0.499% relative to recent infrared plus a fixed delayed-response kernel. Both comparisons won on three dates out of five. Each one-sided sign probability was 0.50. The primary criterion failed.

The subsequent exploratory last-value forecast scored 0.010466 Jy² against 0.017282 Jy² for the joint model. None of the infrared additions tested improved aggregate persistence error. At an injected coefficient of 0.05 Jy per measured infrared mJy, simulated recovery ranged from 0.45% to 3.65%. That is sensitivity under a model. It gives no sky upper limit.

## Whole-visit development comparison

All eight visits were known at this point. We compared persistence with persistence plus the change predicted by a 10 and 30 minute cascade, trained outside each scored visit. The impulse response is proportional to exp(−t/30) − exp(−t/10) for positive t in minutes. Its maximum at 15 ln 3 minutes motivated the second exposure. The input during the forecast was held at the latest measurement or the recent mean. All eligible previous millimeter points could inform persistence.

| Minutes after issue | Future infrared assumption | Persistence MSE (Jy²) | With response (Jy²) | Error reduction | Range omitting one visit |
|---|---|---:|---:|---:|---:|
| 5 to 10 | Last value | 0.023741 | 0.023222 | +2.18% | +0.43 to +7.31% |
| 5 to 10 | Recent mean | 0.023741 | 0.023632 | +0.46% | −1.24 to +7.23% |
| 15 to 20 | Last value | 0.052133 | 0.054813 | −5.14% | −7.04 to +0.17% |
| 15 to 20 | Recent mean | 0.052133 | 0.054402 | −4.35% | −6.98 to +3.06% |

There were 321 targets per horizon with equal visit weighting. Deletion ranges measure sensitivity to composition. They are not confidence intervals. Frequency and visit remain confounded. Development observations at 340 GHz and the mainly 230 GHz external visits cannot identify a frequency-independent response. A single comparison near 343 GHz cannot separate frequency and source state. We treated completed published bins as immediately available. Upstream smoothing and latency are uncertain. Protocols were recorded internally.

## Restricted provenance finding

For the excluded 2015 May 14 SMA sequence, the 594 timestamps agree to 0.058 s with the source-only sequence. All 594 fluxes match to 0.0005 Jy the first 594 populated entries of the interleaved source and calibrator series, including 142 calibrator entries. This finding concerns the specific public versions examined. It implies nothing about the files used internally or the validity of the source teams' conclusions. The excluded series did not enter the primary comparison.

## Other archived result

The separate Spitzer direction comparison gave larger detrended covariance on the decline in 20 of 41 brightness-matched pairs. The date-balanced difference was −0.0230 mJy² with a within-study whole-date bootstrap interval [−0.0699, +0.0119]. Rotating the scoring roles changed its sign. A general rise versus decline effect was not established. The corresponding evidence is in the Stage 49 report in the master record.

## Sources and replay

The observations are credited to [Boyce et al. 2022](https://doi.org/10.3847/1538-4357/ac6104), [Witzel et al. 2021](https://doi.org/10.3847/1538-4357/ac0891) and [Fazio et al. 2018](https://doi.org/10.3847/1538-4357/aad4a2). For the forecasts see the two enclosed historical archives and their own READMEs, especially Stage43/results/scores.csv. Read the revised Stage 42 interpretation alongside the original results. The archives preserve their original protocols and exploratory labels. This note summarizes existing work with AI assistance. No new telescope reductions or forecast fits were made for the note. Keep third-party products private pending rights review.
