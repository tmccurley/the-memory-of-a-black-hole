# Can unresolved infrared light curves distinguish two black hole geometries?

Author review edition based on revision 3. Start with [the article](manuscript.pdf) and [the author review note](Paper1_Author_Review_v3.md). The additions to Sections 2.3 and 4.3 use the same geometry and paired pulse templates. See [the derivations](docs/PROJECTION_AND_STRIP.md) for the clock choice, projection and noise assumptions. The scope of the replay is documented in [VALIDATION.txt](VALIDATION.txt). The previous synthesis and driven calculation are separate records. None of the code here uses a time-dependent Maxwell waveform.

## Quick start

Extract the archive, open a shell in static_shell, and use Python 3.12 and the supplied pins. The development machine ran CPython 3.12.16 on 64-bit Linux with single-threaded BLAS. A typical laptop needs a few GB of free memory for the dense covariance matrices. After package installation there is no network access. GNU sha256sum and Bash are assumed.

    python3.12 -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements.txt
    sha256sum --check --quiet SHA256SUMS
    bash replay.sh

A fresh directory replay.XXXXXXXX is created within the project. The driver prints the actual name. It copies the inputs and scripts there and regenerates all 33 numerical CSV tables, logs and four vector figures. The numerical comparator checks structure, missingness and tolerance (rtol 1e-6 and atol 2e-7). Smaller discrepancies are checked separately for important quantities. Compare regenerated figures in the replay directory under paper/figures. Differences in local fonts may change figure bytes. No observation files or reference outputs are overwritten by replay.sh. Do not run execute.sh alone in the reference directory to preserve those originals. For a fresh TeX build make a working copy of paper outside this tree and run bash build.sh there using TeX Live with pdfLaTeX and BibTeX. The paper directory contains the complete AASTeX 7.0.1 source and journal style. VALIDATION.txt describes the preceding revision. The new hash list covers this edition.

To replay only the new template and timing calculations from the supplied reference profiles, run these commands from Static_Shell with the same Python environment. They make a separate directory.

    work=$(mktemp -d "$PWD/strips.XXXXXXXX")
    cp -R src execute.sh results "$work/"
    bash "$work/execute.sh" projection_strip
    python src/verify.py results "$work/results"

Only projection.csv and strip_times.csv are recalculated in this short check. Use the full replay for all 33 tables.

## Inputs and decisions

The observing team led by F. Yusef-Zadeh obtained the JWST data under programs 2235 and 3559. STScI provided pipeline products. The science paper is https://doi.org/10.3847/2041-8213/ada88b and the data record is https://doi.org/10.17909/0z7e-gf46. The project uses its own earlier custom aperture photometry. This archive begins with the unchanged Stage52_Light_Curves.csv, SHA-256 e07a14d2803270e95f036e08529807b2bf4857c3607349a1a423404da73b62d5. It contains 5356 rows, of which 4900 scheduled 2024 IDs enter the primary observation design and 4834 have a valid short source value. The 456 historical 2023 rows are excluded. Visit, segment and integration_number form the integration key. Read visit as a string. The visit IDs on March 21, April 5 and April 7 are 02235006001, 03559001001 and 03559002001, respectively.

The historical column definitions and upstream retrieval notes are in inputs. References inside those documents to data or scripts outside this release concern older stages only. The new calculations do not depend on any other archive. Retrieving the original mission files and reproducing all prior detector reductions is outside the replay boundary. The shell is solved from the formulae in the paper with no archived PDE output. No new observations were downloaded. All measurements are signed aperture changes. No object described as an injected pulse, constructed input or model realization is telescope data.

The files in docs/history are preserved historical notes. File names, section numbers, counts and checks in those notes refer to earlier versions. In particular Revision_and_Verification.md documents the first focused release. The v2 author review and validation log describe the radius extension. The older PLAN.md, SCORE.md and LIMIT.md are chronological records, including proposed side tests that do not enter this focused version. REVISION.md precedes the revision diagnostics and MIXTURE.md follows the poorly matched scale ratios. The decisions were recorded internally, without external timestamps. All dates have already been examined. The half mixture is a post-inspection illustration, and the optimal-power comparison applies to the specified design.

The radius comparison is recorded in docs/RADIUS.md. Each alternative uses both propagation calculations at its own radius. Normalization and noise stay at the original values. The additional power calculations do not evaluate new observed timing scores.

## Output map

The scripts are under src and CSV files under results. The Python entry points expect the working tree established by replay.sh. Figure 1 uses optics.pdf, Figure 2 light.pdf, Figure 3 pulse.pdf and Figure 4 sensitivity.pdf.

| Script | CSV files or outputs | Meaning |
| --- | --- | --- |
| rays.py | metric, images, rays_check, scales | Static field equations, point-source lens equation, paths and response. In images, radius is in total mass units, b and T in central mass units, delay_s in seconds and rel is the ratio to direct fluence. The column T is regularized time. |
| geometry_checks.py | independent_paths, fold, strips, angular, inverse, constructed_drivers | Numerical quadrature and fold sensitivities, explicit input pairs giving identical records. S_filled uses the subtracted reference at gaps only for the constructive example. The availability flag masks these gaps in the light curve figure. |
| time_test.py | measurements, components, acf, date_checks | Telescope timing scores. The return column uses the predicted extra paths. outer is for common delayed paths. The main series is S. Other keys denote controls, alternate pixels and a historical mask. |
| time_test.py | time_draws, time_power, time_scale, scale_check | Conditional score simulations, Wilson limits and the doubled-separation diagnostic. Factor 0 means vacuum and 1 is the shell. Factors above one are artificial. |
| limit.py | limit, eigenvalues | Covariance construction and the original simulated simple likelihood test. The column power here is Monte Carlo, unlike the inversion results in power_curve. |
| exact_power.py | power_curve | Characteristic-function inversion at fixed size. Rows extend to the first integer campaign count reaching 80 percent per law. Separate observes both component records. |
| precision.py | static_check, grid_check | Joint optical and numerical grid refinements. Subsampling values three and six denote synthetic time steps per real cadence. |
| radius.py | radius_power, radius_modes | Table 4. Power, first-return times in seconds, fluence fractions, paired-law bounds and eigenvalues for each date. Use sub=3 for the table and sub=6 for refinement. Separate concatenates both independent mode sets. Pair, extra, power and size are fractions in the files. |
| mixture.py | half | Independent equal-variance component sum, observed ratios versus predictive spread and its full-record power. |
| controls.py | flare_profiles, flare_blocks, flare_date | Known pulse after vacuum or shell propagation on identical observed source and star backgrounds. No new photon or mask model. |
| controls.py | april_slots, april7 | Independent implementation of a previous paired April 7 slope comparison at fixed historical selection. Percentiles are conditional on these windows. |
| projection_strip.py | projection | Section 4.3. One pair of nominal pulses per masked block for each degree. Degree -1 represents a known background. Ratios in peak_sigma_95 apply to white noise only. |
| projection_strip.py | strip_times | Section 2.3. Common-clock spans in seconds for simultaneous flashes centered on 90 degrees. These strips are distinct from the ones centered at the fold. |
| figures.py | optics, light, sensitivity, pulse | Monochrome vector figures. |
| crosscheck.py | logs/crosscheck.txt | Checks by finite angular bundles, alternate timing statistic sums, analytic scaled chi-square cases, and entropy identities. A reference log is provided as CROSSCHECK.txt. |
| verify.py | terminal output | New against saved tables and further checks of the numerical example. |

The internal names local_M32, flat_M32 and local_OU denote the smooth, stationary and rough cases. The same visit normalization and mask are applied to both geometries. A direct comparison of correlation recovery to the measured star accuracy mixes a fixed-size experiment with a forced-choice experiment. The manuscript distinguishes these cases.

Thomas McCurley directed the project. OpenAI ChatGPT (Codex) generated and ran the analysis code and checks and drafted the manuscript. The reference replay compared all 33 numerical tables and the four rendered figures. Independent human verification remains a separate step. No public repository, external report or permanent data identifier for these calculations has been created.
