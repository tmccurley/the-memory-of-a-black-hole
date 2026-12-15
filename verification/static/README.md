# Evidence for six author checks

This is an internal computational review. Thomas McCurley must separately establish authorship, verify the science and approve any public release. No box on the original author checklist has been marked on the strength of these calculations. The existing disclosure accurately credits AI contributions, including mathematical work, and identifies the Gemini feedback supplied for revision.

## 1. Equilibrium and image weights

The additional implementation in independent.py imports no project solvers. It performs the steady-state calculation using analytic momentum moments. Set the central mass to one, a = 4/r, h = E0 exp(−ν) and l = max(h − a,0). With local momentum magnitude u, the density and radial pressure integrands after angular integration are respectively u²(u²−a²) and (u²−a²)²/4, multiplied by 10π²r(1−u/h) between a and h. Put y = u−a. A polynomial coefficient cᵢ of yⁱ therefore contributes 10π²r cᵢ lⁱ⁺²/[h(i+1)(i+2)]. This gives the two short coefficient lists in field(). Integration from r = 4 stops on the descending zero of h−a. Matching to the exterior gives E0 = h sqrt(1−2M/r) at the outer edge and k = sqrt(2) E0 at the inner edge. The solution has outer edge 4.95501407 and total mass 1.81701749.

The exterior time integral uses inverse radius and subtracts the same radially outgoing reference for all paths. The inner turning point is regularized by r = rmin + t². At angle π/2 the two roots for swept angle 4π−π/2 have impact parameters 8.89136717 and 9.22194873. Dividing the emission solid angle by the observer solid angle gives b/[bmax² sin(β) sqrt(1−b²/bmax²) |dφ/db|]. The delays are 1251.53175 and 1252.90871 s. Their direct-relative weights are 0.00381780 and 0.00650306. The annular fraction 0.12829 is a cross section in impact parameter. It cannot be substituted for the relative fluence of 0.010321.

## 2. Common time origin and flare margin

The numerical derivative verifies dt/dφ = b before conversion to seconds. Increasing β increases the direct swept angle and decreases the returning angle 4π−β. The signed derivative gives opposite endpoint orderings. Using a common flash and clock at 85 and 95 degrees gives spans 36.73049 s for direct light and 19.80075 s for both returns together. Patch-by-patch subtraction of the direct delay would change the observable.

Independent 12-node quadrature over each read interval with weights i(10−i)/165 recovers both predicted profiles in the first retained March block, using the archived image list. Removing the quadratic by polynomial fitting leaves margins 1.146901 and 1.147069 microJy on 190 retained points. Divide the 100 microJy pulse by the smaller margin and multiply by the one-sided normal quantile 1.644854 to obtain 143.417. This is the peak-to-noise ratio for 95% correct per label on this one block with independent equal errors. The manuscript also gives the median across blocks. These quantities omit intrinsic variability.

## 3. Bounded input

For a positive sum of delayed copies the supremum norm is bounded by the sum of weights. A constant history attains it on the full line. If each norm is below unity, the geometric series in −K converges in operator norm. To match vacuum history x in the shell, take x₁ = x + (I+K₁)⁻¹(K₀−K₁)x. This supplies a sufficient relative correction of 0.01198643 in the modeled example. Unconstrained signed changes can absorb the difference. A baseline can absorb a constant term when a stationary transfer and free offset are assumed. Nonnegative emission with a known zero or independently fixed prehistory would require another proof. The separate forward check reconstructs the filled, finite grids from the saved signed drivers to within 4 × 10⁻¹² microJy, with the same zero prehistory convention. Interpolation across gaps supplies no new observed data.

## 4. Gaussian experiment

For eigenvalue λ of the alternative after whitening by the null, the log of the alternative-to-null likelihood ratio is [−log λ + (1−1/λ)z²]/2 under the null with standard normal z. Replace the coefficient by λ−1 under the alternative. Reject for large values. With separately observed independent components the log ratios add. Combining them into a single record can only discard information under the specified experiment. This comparison is conditional on the component and measurement-noise assumptions in the article.

The additional test draws 10,000 shared normal vectors per component and radius, transforms the squares with both laws and uses the archived cutoffs. All nine power checks are within two Monte Carlo standard errors of their reference values. At nine total gravitational radii the smooth source gives 13.31% versus 13.762%, with a one-standard-error scale of 0.345 percentage points. This tests sign, tail and probability calculations conditional on the saved spectra. The main replay separately rebuilds the covariance calculation. The assumed distributions do not fit all the measured variability. Neither these percentages nor the separate-component result are general limits on astronomical observations.

## 5. Photometry

The supplied Stage52_Reproducibility.zip was rerun offline from the parent compact products and calibration data. The verifier checked range identities against listings for 589 ranges. The resulting light-curve CSV matched the input byte for byte, SHA-256 e07a14d2803270e95f036e08529807b2bf4857c3607349a1a423404da73b62d5. This is a replay of the stored custom reduction and tests. It does not independently acquire all telemetry, repeat the STScI pipeline or validate a crowded-field correction.

The schedule check found 4,900 unique 2024 paired identifiers, 4,834 usable S measurements and 4,722 complete three-sample stencils. For the individual core proxy above 30,000 DN/s, A retained 13 of 147, 3 of 473 and 7 of 642 measurements. H retained all in those sets. Validity and calibrated linearity are separate questions. See schedule.txt and the parent provenance. The original data credit, literature interpretations, calibration choices and contact information still need author review.

## 6. Repeatability and responsibilities

The 84 original payload hashes and all 33 replayed CSV comparisons passed. The replay used a new virtual environment sharing the installed scientific packages on the same host. This checks execution, with no claim of platform independence. The preceding manifest is preserved as archive/earlier/Static_Shell_v3.sha256 in this collection. The file check.txt reports the additional implementation. The evidence does not constitute student replication, external peer review or a signed human check. No claim about journal acceptance or publication fees follows from it.

The original replay archive is Static_Shell_Replay_v3.zip, SHA-256 1b627378289df32b0490dd41e13c359451820835507970d67db325c3f9744512. The separate parent Stage52_Reproducibility.zip has SHA-256 b183cd54b70c6f5347c95293ed92237de857a9a4d9d5a6bf4c233ce36407c78f. The latter is needed only to repeat the upstream photometry check. Its root replay.sh uses the dependencies and compact files listed in its own README.
