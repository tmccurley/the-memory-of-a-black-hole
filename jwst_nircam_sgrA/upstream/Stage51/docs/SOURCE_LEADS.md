# Stage 51 public observation leads

Grounded starting points, not assertions that every usable calibrated product has been acquired.

- Yusef-Zadeh et al. (2025), Nonstop Variability of Sgr A* using JWST at 2.1 and 4.8 micron wavelengths, doi:10.3847/2041-8213/ada88b, https://arxiv.org/abs/2501.04096. Seven observing epochs spanning 2023-2024. Check paper observing table for dates, filters, cadence and dither technique.
- STScI JWST Cycle 1 program 2235, Imaging the Shadow of a Black Hole through Sgr A* Monitoring, https://www.stsci.edu/jwst/science-execution/approved-programs/general-observers/cycle-1-go
- STScI JWST Cycle 2 program 3559, NIRCam monitoring of the inner accretion flow of Sgr A* synchronous with EHT imaging of the black hole shadow, https://www.stsci.edu/jwst/science-execution/approved-programs/general-observers/cycle-2-go
- JWST program data discovery at https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html and STScI public product listing. Reuse the Stage45, Stage49 and Stage50 provenance scripts when possible.

Published study's 2023 dates (verify specific products before use): April 13 and 16, 2023, both F210M and F480M with dithers; April 18, F210M only; September 22, both bands with dithers. Earlier Stage48 contains a provisional September 2023 F480M reduction, but positional changes and missing ramp-level flag timing restrict interpretation. Fixed-pointing 2024 dates were March 21, April 5, April 7.

Important data distinction: Stage50's CALINTS 49x49 F210M stamps contain SCI, ERR, DQ, AREA and timing. Stage50's F480M 'long' NPZ files contain *timing only*. The included Stage45 archive carries compact long-wave detector stamps for the 2024 dates, with calibration maps and first-read/group flag data. Extract or access those source pixels before claiming a new disjoint 4.8 micron extraction.

Do not assume a calibrated source aperture flux is an extinction-corrected total Sgr A* luminosity. Preserve instrument-specific aperture scale, background and effective sampling.
