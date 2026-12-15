# Additional calculations for Sections 2.3 and 4.3

These calculations were added after the timing test and paired injections. Both use the original face-on radius of nine total gravitational radii. They leave the observed decisions, flare profiles and power calculations unchanged.

## Projected pulse

Each of the 24 blocks in results/flare_profiles.csv contains two propagated versions of the same prescribed flare in differential aperture microJy. Keep only the common rows marked keep. The two comparison backgrounds share these rows. The calculation uses the templates and common masks once per block. It does not read the sky background values to choose a polynomial.

Use degree -1 to indicate an exactly known additive background after subtraction. For degrees 0 through 2 form the Vandermonde matrix Z in the retained times, centered and divided by their full range. This rescaling leaves the column space unchanged. Remove the least-squares fit by the Moore-Penrose inverse. The paired experiment uses equal weights. In N retained samples the residual subspace has dimension N minus rank(Z). In particular the quadratic removes three dimensions. This dimension count refers to contrasts in a linear space. It does not count statistically independent astronomical samples.

Write v_j = P f_j, u_j = v_j / ||v_j|| and q = (u_1 - u_0) / ||u_1 - u_0||. Since q is orthogonal to every fitted column, q dot f_j equals q dot v_j. Also ||u_1 - u_0|| = 2 sin(theta/2). Thus q dot f_1 is ||v_1|| sin(theta/2) and q dot f_0 is negative with absolute value ||v_0|| sin(theta/2). We evaluate the angle from the chord and check both margins directly against q dot f_j. The separate original calculation in controls.py used a QR projection and the arccosine of the dot product.

For fixed peak A, define m_j(A) as the absolute margin. These margins scale linearly with A. In white Gaussian noise with per-sample standard deviation sigma and no other residual background, the probability of correct classification under label j is Phi(m_j(A)/sigma), since q has unit norm. For reference peak A0 = 100 microJy, the required A/sigma for 95 percent correct under both labels separately is

    A0 * Phi_inverse(0.95) / min(m_0(A0), m_1(A0)).

This is a one-sided probability for an imposed choice with known arrival time. The comparison uses the median of the 24 blockwise requirements. For the original formal-error predictions in the article the per-block standard deviation is instead the square root of the sum of q_i squared times sigma_i squared. Neither calculation models all the variability of Sagittarius A*. The directions and observed decisions in Figure 3 remain those from the quadratic fit.

The medians for no fitted trend and for a quadratic, respectively, are 0.592973 and 0.658916 degrees, 1.249331 and 1.146309 microJy for the shell margin, and 131.666 and 143.508 for required peak divided by sigma. Columns in results/projection.csv ending in 0 and 1 refer to vacuum and shell. diff_norm_uJy is the norm of the projected difference before normalization. Orthogonal projection is a contraction in Euclidean distance. The angle after normalization has no such ordering.

## Geometry on a common clock

For a circular orbit with normal at inclination i to the line of sight, choose phase psi so that cos(beta) = sin(i) cos(psi). Then beta ranges from 90 degrees minus i to 90 degrees plus i for inclinations up to 90 degrees. The first contact with the order-three fold occurs at i = beta_c - 90 degrees. This identifies an angle, without assigning a moving source its flux or time dependence.

For the timing illustration use a different family of strips from those centered on the fold. Take static patches on a sphere at fixed radius, centered on beta = 90 degrees with the same half-widths previously used for the energy calculation. All patches emit a delta pulse at one static coordinate time. The measured widths are ranges of arrival times allowed by these paths. They have no weighting by surface brightness and are neither FWHM values nor width estimates for an actual flare.

The solver's T variable subtracts the same radial travel time for all patches at this radius. Convert its differences to seconds with tc = G M_c / c^3 and set time zero to the central patch's direct arrival. The per-patch delay_s column would shift the clock differently for each patch and would give an incorrect spread. The direct path has phi = beta while the two returning branches have phi = 4 pi minus beta. The fixed-endpoint travel-time identity dT/dphi = b gives a positive derivative with respect to beta on the direct branch and a negative derivative on both returns. To see the identity, differentiate the radial action T minus b times phi. Its integrand is B sqrt(1 - b^2 A/r^2) / A on each radial leg. Its derivative with respect to b integrates to minus phi. A moving turning point adds no boundary term because the integrand vanishes there. Hence dT/db = b dphi/db.

The endpoints therefore suffice for each branch. The cross-check integrates b over beta in radians using eight Gauss-Legendre nodes and compares the widths to endpoint differences. A second ray quadrature uses 180 instead of 96 nodes. Widths and the two consistency differences in results/strip_times.csv are in seconds. At a half-width of five degrees the inner return runs from 1242.489 to 1260.565 s and the outer from 1243.542 to 1262.290 s. They overlap. Their union spans 19.801 s and the direct path spans 36.730 s. The 18.24 s comparison is a sampling interval. It is distinct from the temporal weighting of the NIRCam rate estimate. The 1.377 s point-source separation was already shorter than one cadence. These geometric examples place no bound on sub-cadence inference from an assumed shape.
