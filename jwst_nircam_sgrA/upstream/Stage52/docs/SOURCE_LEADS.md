# Stage 52 source and feasibility leads

These are grounded in Stage 51 documentation, not independently verified future data availability. Verify every candidate against actual MAST/STScI products and FITS headers before using it.

## Existing in the supplied Stage 51 archive

- JWST/NIRCam F210M/F480M simultaneous fixed-pointing dates: March 21, April 5 and April 7, 2024. Stage 51 contains the 2024 detector stamp and calibration arrays, short/long measurement tables, control stars, IDs, timestamps and quality flags.
- April 7, 2024: brighter B-pair outside-run slot 41 has strong shape agreement but poor amplitude transfer; high-count coverage in inner A is almost absent. This is an already inspected episode, not fresh validation.
- September 22, 2023: dithered visits of program 2235, first read-pair long data and new short RATEINTS measurements in the release. Six matched 12-minute dwells, with strong concentration in two dwells. Four positions were used, and the fourth was unstable; do not pool uncalibrated positions as if identical.

## Potential additional archived episodes (verify before choosing)

- April 13 and April 16, 2023: Stage 51's product inspections found SUB640 observations, a different geometry and reported guiding problems. These are not interchangeable with the SUB400P fixed-pointing 2024 visits.
- April 18, 2023: the published observing account notes a wrong guide star and the target outside the long-wave detector field. The presence of a FITS file/header alone does not mean valid paired photometry.
- Other MAST public JWST NIRCam campaigns/visits may be candidates; prefer genuine simultaneity, fixed pointing, interpretable native ramps, usable comparison objects and a transition through multiple count regimes. Investigate the actual public product listing rather than treating any date as a guaranteed available test.

## Literature and historical constraints

- Yusef-Zadeh et al. (2025), ApJL 980 L35, DOI 10.3847/2041-8213/ada88b, already reported correlated dual-band variability, spectral loops and 3-40 s delays in these observations. Do not claim basic two-band correlation as new.
- Stage 47's reserved response ratio 0.832 missed the stated 0.850 criterion. The historical failure remains; subsequent exploratory measurements do not reverse it.
- Stage 51 early F480M measurements use the first three actual nondestructive reads (3.31248 s difference) while the F210M pipeline measurements integrate most of the nominal 16.58 s ramp, with an effective offset near 6.5 s. Do not infer sub-10-second delays without a forward model of this asymmetry.
