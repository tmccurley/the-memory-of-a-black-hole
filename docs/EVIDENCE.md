# Result and figure index

Values below identify a replay target. The papers specify its assumptions. The reproducibility checks are internal and use the same research inputs.

## 1. Static geometry

| Claim | Source and comparison |
|---|---|
| Leading additional returns at 1251.5 and 1252.9 seconds for the specified source | [Image paths](../static_shell/results/images.csv) · [Alternative quadrature](../static_shell/results/independent_paths.csv) |
| The emitted waveform can compensate for a change of geometry | [Inverse bounds](../static_shell/results/inverse.csv) · [Constructed examples](../static_shell/results/constructed_drivers.csv) |
| Of 24 paired injections, both profiles are distinguished in 0 source blocks and 17 comparison-star blocks | [Prescribed profiles](../static_shell/results/flare_profiles.csv) · [Paired decisions](../verification/paired_flares.csv) |
| 13.76% power at 5% size under the specified Gaussian source law | [Radius and source assumptions](../static_shell/results/radius_power.csv) · [Sampling check](../verification/static/gaussian_check.csv) |

Counting both correct decisions on the same background is stricter than counting individual labels. The paired injections are synthetic. The background time series are measured. The [plot script](../static_shell/src/figures.py) generates Figures [1](../static_shell/paper/figures/optics.pdf), [2](../static_shell/paper/figures/light.pdf), [3](../static_shell/paper/figures/pulse.pdf) and [4](../static_shell/paper/figures/sensitivity.pdf).

## 2. Driven numerical histories

| Claim | Source and comparison |
|---|---|
| Fitted transition gaps near 2.7 parts per million through 75M | [Original fits](../driven_shell/results/gaps.csv) · [Recalculation](../verification/transition.csv) |
| Late energy ratios of 2.181 and 2.345 for the fine Eulerian and particle signals | [Original gates](../driven_shell/results/powers.csv) · [Piecewise integration](../verification/probe.csv) |
| The modified coarse pair reduces the added mass residual but fails the A decision under both drift models | [Mass ledger](../verification/continuations.csv) · [Probe comparison](../verification/response.csv) · [Fixed classifiers](../verification/frozen.csv) |

Figures [1](../driven_shell/paper/figures/forcing.pdf) and [2](../driven_shell/paper/figures/readout.pdf) are archived vector originals. The driven replay regenerates [3](../driven_shell/paper/figures/extension.pdf) and [4](../driven_shell/paper/figures/sensitivity.pdf). The quick replay regenerates [5](../driven_shell/paper/figures/restart.pdf) from the saved reference and modified states. See [the sequence of decisions](../verification/PROTOCOL.md) before interpreting the sensitivity test.

## 3. Measured infrared variability

| Claim | Source and comparison |
|---|---|
| Aperture choice changes the residual correlation on matched integrations | [Matched samples](../jwst_nircam_sgrA/ancillary/51/paired.csv) · [Coverage](../jwst_nircam_sgrA/ancillary/51/coverage.csv) |
| 62 of 72 lower-count windows recover the short-camera ordering | [Window membership](../jwst_nircam_sgrA/outputs/membership.csv) · [By date](../jwst_nircam_sgrA/outputs/by_date.csv) · [Conditional resampling](../jwst_nircam_sgrA/outputs/paired_blocks.csv) |
| 532 matched high-count integrations on April 7 yield correlation 0.96656 and slope fraction 0.40777 | [Integration table](../jwst_nircam_sgrA/inputs/Stage52_Light_Curves.csv) · [Recalculation](../verification/observations.csv) |

The order test describes interband agreement. It shares the same observing dates with the photometric analysis. Figures [1](../jwst_nircam_sgrA/paper/figures/pixels.pdf), [2](../jwst_nircam_sgrA/paper/figures/april7.pdf) and [4](../jwst_nircam_sgrA/paper/figures/april13.pdf) are inherited from the earlier reductions. The JWST replay regenerates [Figure 3](../jwst_nircam_sgrA/paper/figures/order.pdf) from the matched ordering data.
