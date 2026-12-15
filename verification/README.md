# Verification record

The project has one research director. Scripts written by the same assistant offer separate checks of arithmetic. Their agreement does not constitute independent human verification. Source-specific tests are listed below. The earlier author review remains open.

## Reproduce the review

Run `python reproduce.py quick` from the repository root. For the static code, the reduced photometry and dynamics pipelines, and the snapshot test, use `python reproduce.py replay`. These commands leave the reference files intact. Follow the [reproduction guide](../docs/REPRODUCING.md) for environment setup and separate working copies for the longer solver checks.

### Static geometry and injections

[The six-item evidence record](static/README.md) describes the original review. Use static_shell in place of the previous directory name. The separate implementation derives the equilibrium moments, finds returning roots, tests the common strip clock and checks a signed inversion. Its probability check conditions on saved mode spectra. The main replay recalculates the spectra. The 24 paired flare blocks supply two counterfactual labels on each of two real backgrounds. The white-noise calculation and the measured backgrounds represent different experiments.

The new checks.py fits a quadratic to the two injected profiles on the stored time grid by least squares. It compares their normalized residual templates to the independently detrended source and field-star records after each injection. All 96 labels agree with the archived classifications. The two labels in each block share the same background. The timing windows at the two positions also overlap. There are 24 correct choices out of 48 on the source, 41 of 48 on the star. Equal date weighting gives 0.500 and 0.852. No statistical independence is assumed.

### Numerical dynamics

The supplied 13-page Paper 2 PDF and the original compiled 13-page counterpart had different binary hashes but identical text and raster images on all pages. The supplied file had SHA-256 7418a7d8d034f54dcb0cf345f84d6e697933c09ff8d91aacb8279a1cfedc5d4d. The revised source explicitly includes 4π² in the angle-integrated moment definitions. The old implementation already used this factor. At a fixed radius the integration over the position sphere gives 4π and the tangential momentum plane gives π dL after the canonical change of variables. Compare measurement of the moments in ingoing coordinates with the original orthonormal pressure and density on the same equilibrium. The support in u follows from (Cu+B/(r²u))/2 ≤ E0/4. The script checks five interior radii using 256-node Gauss quadrature between the roots. The largest relative difference in either load is 2.99 × 10⁻¹⁴. This is a normalization check, independent of time evolution.

For each of the six time and grid combinations, checks.py eliminates the constant in the growing-mode fit by centering the exponential. It interpolates through the bracketing amplitudes. To integrate a squared field or product, two-point Gaussian quadrature on the combined time intervals is exact for linearly interpolated fields. This path checks the norm, overlap and ratio for all six late pairs. Tables are transition.csv, probe.csv and normalization.csv.

### Local mass test

Read [the internal sequence of decisions](PROTOCOL.md). The number of particles and enclosed mass are different quantities. The test uses the shell face closest to 4.47 in central units. On the final coarse grid the face is at 4.477830. On the fine grid it is at 4.471740. It is fixed at 4.47 only for the matched refinement family.

In a temporary copy of the archived code, face.py evaluates the instantaneous time derivative of the entire state and compares two ways of obtaining the mass rate. It computes a centered directional derivative of the radial constraint along that right hand side using steps 0.001 and 0.0001 in units of the central mass. It subtracts the independently reconstructed physical flux at that face. The C++ kernel runs at zero steps, where both output strides sample the initial state. Stride 2 marks the diagnostic with donor limiting disabled. It has no effect on the archived time stepping. The source is zero for the sampled times. Column physical is the face flux. dm1 and dm2 are the large- and small-step derivatives. defect is dm2 minus physical. The column limited is the transported energy projection after the requested options. The flag limited_on records whether the limiter is enabled. The intermediate flux terms depend on the chosen face weights. Their sum is an arithmetic identity and is not a unique assignment of error.

For each original coarse history, along.py instruments a copy of the extended solver to save states once per unit of advanced time. It compares all recorded diagnostics and the final state against the original before doing the four single-state tests. Replaying 71 states and two histories produces 568 rate evaluations. The original evolution always uses both operations. The changes to a local derivative when an operation is removed do not propagate into subsequent states. The trapezoidal integral of each rate difference is conditional on the archived path. Only the original combination can be directly compared to its measured accumulated residual. Output files are scA_path.csv, scB_path.csv, balance.csv and rates.csv. The separately measured snapshot.csv includes the final fine evaluations and the central matched grid series.

For the follow-up pair, continuation.py alters just the balanced flag in a temporary copy of the restart driver. After the checkpoint the donor limiter remains active. These runs actually propagate a changed state. Compare with the original coarse histories, never splice either waveform into the original template. The new branch is labeled switch. All classification directions are fixed by the original particle calculation. The pre-restart evolution is inherited for both histories. The advanced-time interval of a defect is distinct from the reception gate in Bondi time. In particular, a diagnostic measured near the end of the run cannot be interpreted as the perturbation encountered by the rays reaching infinity at that same coordinate value.

Commands from the repository root to reproduce the targeted solver checks, with GNU g++ and a writable temporary directory, are

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python verification/face.py
    python verification/along.py A
    python verification/along.py B
    python verification/balance.py
    python verification/continuation.py A
    python verification/continuation.py B
    python verification/compare.py

Allow approximately 1 GB of working space and tens of minutes depending on CPU. No new network data are required. The original three-grid and widened-domain calculations are separate. Their full instructions are in [the dynamics directory](../driven_shell/README.md). Compiler-dependent trajectories should be compared at reported precision.

### JWST

The two copies of the reduced measurement file agree byte for byte. The independent arithmetic path uses the integration identifiers and original exposure containment flags. A basis of three consecutive third differences spans the complement of the quadratic trend. For the matrix M with these differences as rows, the projection is Mᵀ(MMᵀ)⁻¹M. The script reconstructs window states from the original core proxy and refits the scale from eligible lower-count windows at least four slots away. The high-count sample requires S, H, U, V and O. U and V are complete. The reversal comparison instead requires S, H, U, O, T and F. The simultaneous comparison sources T and F impose a different selection. The 72 low-count windows contribute 62 correct choices. See observations.csv for the per-date checks.

The original matched-visit block intervals condition on the observed dates and masks. These arithmetic checks do not replace calibration, recalculate uncertainty for an unobserved population, reacquire the raw products or constitute an independent detector reduction. The original rejected calibration criterion is preserved. The historical input documentation describes the parent archive layout.

## Results of the added conservation experiment

Use [the two-page summary](Portfolio_Review.pdf) and the machine-readable tables [balance](balance.csv), [continuations](continuations.csv), [gate integrals](response.csv) and [fixed particle direction](frozen.csv). The original coarse pair is sc, the original fine pair sf and the new coarse pair switch. The particle comparison uses the saved primary signals. The residual and its change measure mass in central units. The fluences in the last column are integrated in Bondi time.

| Evolution | Signed residual B minus A near v=178 | Signed change from 110 | Late B/A |
|---|---:|---:|---:|
| Original coarse | 0.283951 | 0.285595 | 2.037063 |
| Modified coarse | −0.001493 | 0.000151 | 2.036463 |
| Original fine, last sample 177.994 | 0.304764 | 0.306284 | 2.180727 |

The trapezoidal integral of the original instantaneous rate difference on the coarse grid is 0.285741. Keeping the states fixed and removing either equilibrium subtraction or the donor limiter gives 0.000288 or −0.001989, respectively. Removing both gives 0.000266. The main effect comes from their interaction on this trajectory. The same diagnostic on the original fine endpoint cannot substitute for an evolved fine restart.

The actual modified evolution inherits −0.001644 at 110. Its subsequent signed change is small but the cumulative residual remains negative. By 178 the fractions of A crossing the inner boundary and the other faces after restart are 92.99% and 7.00% of the initial population. The global balance defect stays below 1.5 × 10⁻⁹ in both modified histories. The late signed field changes by 0.00070653 of the original coarse contrast norm with a cosine of 0.99999980. Recomputing the particle direction on the new signals would answer a different question. With the original direction, A still has the wrong sign for the linear and quadratic cases. An infinite required value in frozen.csv denotes an impossible 95% target under this rule, even in the limit of small noise.

The records pathA.log and pathB.log document the original coarse replays. The alt logs document the modified evolutions. compare.py generates restart.pdf. The matching copy in the Paper 2 figure folder is used for typesetting. The original scripts regenerate the previous diagnostics independently of this addition.
