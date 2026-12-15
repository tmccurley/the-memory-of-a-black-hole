# Driven Einstein–Vlasov shell | computation record

Use a fresh working copy. The parent README lists software. Units refer to the initial central mass. No photometry enters the experiment.

    bash replay.sh

This quick replay starts with the 30 saved evolutions and particle signals. It recalculates the result tables and the two-panel figure. Use the output Bondi time U to align the news. Gate endpoints are included by interpolation on each time grid. The particle result is the comparison standard, with no presumption that its error is zero.

## Regenerating the extensions and three-level sequences

On 64-bit Linux with GNU g++ and Bash, use a separate working copy. Keep reference data for comparison.

    mv data reference_data
    bash replay.sh --evolve

The rebuild compiles C++17 kernels and runs native.sh, extended.sh, support.sh, levels.sh, then sweep.sh. Several processes run at once. Allow tens of minutes or longer depending on the host. No network is required. Native optimization and floating-point libraries may affect late amplification. Compare at reported precision. Bitwise identity is not guaranteed.

## What changed

The included parent Black_Hole_Echoes_Stage_40.zip supplies checkpoints, reference material, drives, C++ solver, original root and flux tables and restart code. Its SHA-256 is 219e43c375e17349677c99675a798bc2097043fc6b764143f1b95593b51fd62e. The v=110 states contain the active and probe fields. Resetting those fields would invalidate the test.

* n uses the original material rectangle. The continuation removes the displacement stop at 1.5 while retaining checks on finite displacement, negative material weight and tube mass.
* w extends the distribution and reference with zeros. Target radial faces are 1.56 and 15.5, momentum faces 0.12 and 1.10.
* s follows inspection of w losses. Outer faces for A and B target 9 and 23.94. Momentum targets are 0.065 to 2.05 for A and 0.105 to 1.10 for B. Faces are rounded to preserve the original lattice. Only padded runs count the inner versus other exits, from v=110. Other exits combine the outer radial face with both momentum faces.
* c and f denote coarse and fine resolution. The common seed changes between the two resolutions to retain the archived preparations.
* L1 through L3 regenerate a matched family from v=0 through 75 without a probe. Initial moments use quadrature over each cell. The comparison face is fixed at 4.47. The extra m and p suffixes change the seed by −3 and +3 parts per million. These extra runs follow inspection of the central trajectories. PLAN.md is an internal record. The grid tag in the generic driver is a legacy default. Use the actual h, du, dt, ne and cell arrays.

## Result guide

| File in results | Quantity |
|---|---|
| powers.csv | Clock integrals, normalized difference, fluence ratio and signed comparison with particles |
| cross.csv | Signed differences compared with another Eulerian run given by ref |
| support.csv | Retained fraction, exits since restart, closure error and excursions |
| residuals.csv | Sampled maxima of local or averaged mass defects, and global balance |
| fits.csv, roots.csv, gaps.csv | Fitted amplitudes, local roots and B minus A in seed parts per million. Slopes use unit fractional seed |
| transfer.csv | Early, middle and late means, fixed particle threshold, v and retained number at two endpoints on U |
| project.csv | Within-pair angles and margins with the direction frozen on particles. Infinite requirement indicates a wrong noiseless decision or a zero margin |
| extension.pdf | New late probe and matched mass-balance figure |

In the data NPZ files, obs is the time-by-diagnostic array. Zero-based columns 0, 1 and 2 are v, displacement and remaining number. Columns 10 and 20 give enclosed mass and accumulated physical flux. Columns 23 and 22 are the radially averaged analogues. Subtract initial mass first. Columns 18 and 19 in padded files track number flux through the inner and other faces since restart. Columns 25 and 31 contain U and signed passive news. Columns 26, 28 and 29 are Bondi mass, incident work and outgoing energy. The diagnostic is Δmass − work + outgoing energy. Use inputs/flux.csv at 114 for the parent values. The separate five-step series ends at 113.982 just before that endpoint.

The recorded particle signals student_inputs.npz and opticalJ3_A_5.npz and opticalJ3_B_5.npz come from the earlier observability archive. Code in code/shell.py regenerates the particle pulse and count tables under outputs. The previous particle integration and tangent calculations are inherited. The master record and Stage 40 parent describe how they were obtained. The original forcing and readout plots remain vector files in the source ZIP. The sensitivity tests do not certify continuum accuracy.

The fixed particle rule for the early, middle and late means uses the full midpoint 0.0495232108113738. The paper rounds it for display. Each row of outputs/exact.csv conditions on the total count, averages over the early count and sums the conditional binomial tail for the late count, with equal credit for a tie. For the trend sensitivity in results/project.csv the particle-based unit direction is held fixed within each design. Multiply the two projections by −1 for A and +1 for B before taking the smaller margin. This differs from re-estimating the optimum direction on each new grid. Figure sensitivity.pdf uses this minimum and the matched fitted zeros.

## Author review edition

The paper now displays the angular normalization already present in the solver. For Appendix A.3 see [the additional verification instructions](../verification/README.md), including commands for the two evolved restart tests. The original quick replay leaves these separate results untouched. Figure 5 is generated by ../verification/compare.py. The three-grid calculations and particle-template comparisons in the rest of the paper use the unchanged archived evolutions.
