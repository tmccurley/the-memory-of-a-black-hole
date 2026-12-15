# Author review for the static shell paper

**Use the focused article for scientific review.** The longer synthesis remains a separate project record. This revision concerns the static geometry and a constrained statistical experiment. Its light curves cannot establish that the Galactic Center contains the proposed shell.

## Revision 3

The two additions use the same source radius and flare templates as the previous article. No measured decisions or significance thresholds have been tuned. Both checks are described in [the calculation note](docs/PROJECTION_AND_STRIP.md).

**Page 3, Section 2.3.** An orbit at nine total gravitational radii first touches the order-three fold at an inclination of 29.69 degrees. A separate example away from the fold uses a simultaneous flash between 85 and 95 degrees. The returning pair spans 19.80 seconds and the direct arrival spans 36.73 seconds. Using the delay relative to each patch's own direct arrival would shift different patches onto different clocks.

**Page 6, Section 4.3.** Projecting out a quadratic leaves n minus three linearly independent contrasts. The median angle grows from 0.593 to 0.659 degrees while the shell margin falls from 1.25 to 1.15 microJy. The median peak-to-noise requirement for 95 percent correct rises from 132 to 144 for a known pulse in white noise. This quantifies the cost of fitting the trend. It gives no sensitivity threshold for observations with intrinsic variability.

The measured timing score and the original paired trials are unchanged. The study remains a conditional comparison of stationary metrics. No new observing visit was added.

## Human checks before external use

The scripts replay the numerical work from a reduced table. Mathematical review and interpretation by the author remain open. Record the reviewer, software version, date and specific evidence for each completed item.

- [ ] Derive the stress moments, vacuum matching, lens equation and angular Jacobian. Verify the first two returning roots and relative weights independently. Check the difference between an annular cross section and observed fluence.
- [ ] Check the sign of the swept-angle derivative, the common time origin across the strip and both arrival endpoints. Independently reproduce the quadratic margin and the white-noise calculation for a retained flare block.
- [ ] Verify the inverse construction for bounded signed inputs. Inspect the role of an unknown baseline.
- [ ] Check the Gaussian probability laws, the direction of the likelihood ratio and the separate-component bound. Repeat the calculation for the three radii and review the scale mismatch before interpreting power.
- [ ] Review the JWST extraction history, pixel flags, field correction and read timing in the parent reductions. Check the data credit, quoted literature, references and contact information against the originals.
- [ ] Run the archived replay in a separate environment. Confirm the author's substantive role, accuracy of the AI disclosure and compatibility with the intended journal. Preserve the actual contributions of ChatGPT (Codex) and the feedback supplied from Gemini. A claim of independent human verification requires that work to have taken place.

For editorial review, consult the [AAS author guidance](https://journals.aas.org/author-llm-guidelines) and [MNRAS author instructions](https://academic.oup.com/mnras/pages/General_Instructions). Review the applicable terms for software and observation products before public distribution. The MAST identifier in the article belongs to the observations. This revision has no public repository or DOI.
