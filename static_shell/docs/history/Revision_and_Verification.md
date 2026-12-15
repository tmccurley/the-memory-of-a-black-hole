# Scientific decision and author verification

**Use the static transfer paper for the next review. Keep the driven photon-shell work as a separate numerical investigation.** The original 12-page file and the earlier synthesis are preserved. No repository was created and nothing was submitted.

## Response to the five concerns

| Concern | Decision and evidence |
| --- | --- |
| Original waveform injections | The prior Section 7.1 did label them artificial. That was an adequate description of a template experiment, but the choice of templates did not test the propagation model. Appendix D now propagates the same incident Gaussian through the two computed sets of geometric paths at native F210M sample times. Only the additional images differ. No simulated Maxwell power is converted into infrared flux. |
| Resolution | Remove the driven PDE calculation, weak-probe angles and gain thresholds from the argument and code. A meaningful Richardson estimate would require matched initial data, an asymptotic refinement regime, common clocks and control of conservation error in the relevant observable. The previous retuned histories do not meet those conditions. The new calculation varies ODE step, tolerance and quadrature resolution and checks the lensing weights by tracing narrow bundles. The reported small differences are numerical checks. The metric and ray estimates are not certified exact. |
| Persistence | Keep the same static equilibrium so the optical prediction has a definite origin. Specify it as a fixed, transparent, test-radiation benchmark. The forced trajectories separated at a fitted rate over a short time. Extrapolating that fit would give a factor multiplying an initial perturbation, not the radius or mass of the equilibrium. It cannot establish a collapse time. Conversely a static existence result cannot establish longevity. No derivative of a late-time dynamical waveform enters this version. |
| Second camera | Remove order votes and time interpolation. Recompute the April 7 scale comparison. The 0.408 ratio reflects both timescale and brightness. The high residual to high smooth ratio is 0.927. Detector response, exposure effects and source changes remain confounded. Two channels can improve noise performance under an assumed source law. They need not identify a common transfer with unconstrained inputs. |
| Chronology and verification | State the purpose of the design analysis in the introduction and retain its actual sequence near the end. No test became prospective by revision. The acknowledgments identify the contributions. This project record makes the outstanding author checks explicit. No statement of human verification has been added. |

## What changed the scientific interpretation

- The original smooth process was normalized at a four-step time separation. At eight steps all three measured energy ratios fell below its simulated central 95% ranges. For March the shortfall is marginal. Neither April value was reached on the low side in 4,000 draws. The rough model missed in the opposite direction. A simulation-specific power number is not a sky constraint.
- At 5% size, deterministic inversion gives 13.762% power for the original smooth law. The earlier Monte Carlo result was 13.91% at an empirical size of 5.04%. The difference is consistent with simulation error. The earlier 20.84% entropy bound remains valid for that one law.
- An observer who sees both independent components separately can reproduce any fixed variance mixture. The optimal full-data power in that more informative experiment is 21.909% at 5% size. This bounds all the specified mixtures, even with different fixed weights by visit. The equal mixture gives 15.58%. The 21.91% number is a different bound on a larger family. It is not a corrected estimate of 13.91%, a bound on all accretion models, or a measurement of the probability of a shell.
- In the paired flare calculation both labels were recovered on 17/24 measured comparison-star backgrounds and 0/24 source backgrounds. A failure to resolve both means one of two labels was still correct. The balanced source score was 50%, and the equal-date star score was 85.2%. This is a different input and statistic from the 5%-size likelihood comparison.

## Checks performed with AI assistance

The attached prior PDF was compared to the compiled prior source. The extracted text matched on all 12 pages. The new analysis ran twice from the supplied products. All 29 numerical CSV files matched to the comparator tolerances and all four vector figure files matched byte-for-byte. The scripts also check the curvature-energy normalization, compare angular integration methods and evaluate the likelihood inversion against two cases with known chi-square laws. The strongest six image weights agreed with narrow-bundle estimates within 2.4 parts in 100 million. Direct recomputation of the three scores using the squared-difference identity agreed within 2e-12. Doubling the underlying simulation grid density changed the nominal and separate-component powers by less than 0.001 percentage points. Original telescope data reduction and dynamical PDE evolution were not rerun. Reusing calibration inputs and mathematical assumptions is a shared source of error.

## Author review record

These items remain for Thomas McCurley or a human collaborator. The boxes are intentionally open. Editorial judgments about a journal or referee are not a scientific result.

- [ ] Independently derive the matter moments and metric matching in Appendix A. Verify the normalization at infinity, the choice of mass scale and the conditions under which the angular Jacobian gives relative fluence.
- [ ] Check the roots, delays and weights for the first extra pair using a separately written calculation. Decide whether the transparent, fixed-source benchmark is scientifically useful for the intended venue.
- [ ] Prove the inverse bound and identify where positivity or a known source baseline could matter. Inspect the constructed driver differences only on retained IDs.
- [ ] Reconstruct the likelihood ratio, including the factors of one half and the sign of both survival functions. Verify the product comparison when the mixture weight varies by visit. Check which parameters are held fixed under the two laws.
- [ ] Reproduce Table 2 from the integration-level observations, inspect the two-scale diagnostic and the April 7 bootstrap, and review the calibrated upstream products and source-team attribution.
- [ ] Run the packaged analysis in a fresh environment. Read all code, plots, manuscript equations and numerical tables. Confirm author details, AI disclosure, relevant references and the venue's current requirements before considering public release.

The strongest contribution to take forward is the propagation comparison and the loss of information across a defined source family. Whether the paper is publishable remains an open assessment.
