# Machine-readable results

All CSVs use UTF-8, comma separators and a header. Read visit IDs as strings to keep leading zeros. Blank values mean unavailable or inapplicable. Window, cell and subarray indices start at zero, integration and segment numbers at one. All flux changes are observed differential aperture µJy. Cross-products use the product of the two native µJy scales. Do not interpret their ratio as a calibrated color.

## Stage50_Light_Curves.csv

The key is visit and integration_number. There are 4,900 matched ID records, including every rejection and visit tail. Use flags explicitly.

| Fields | Meaning |
|---|---|
| day, visit, segment, sw_product, integration_number | Date, visit string, segment, NRCB1 product and visit-wide integration ID. |
| utc_start, utc_end, t0_s, t1_s | Long nominal integration edges as UTC strings and seconds since the first long start. |
| lw_int_*, sw_int_* | Mission INT_TIMES columns. MJD_UTC in days defines containment. The BJD_TDB labels retain the reduced date convention (BJD TDB minus 2400000.5). |
| effective_mjd_utc, lw_mid_s | Approximate long early-read midpoint in MJD UTC and seconds after first long start. |
| sw_start_s, sw_mid_s, sw_end_s, overlap_s, mid_offset_s | Short nominal time coordinates on that same clock, nominal overlap and short nominal midpoint minus effective long midpoint in seconds. |
| long, C1, short, star, inner | Signed long target and C1, short target and field star, smaller short target aperture on primary valid rows. The outer radius is 1.7 pixels and the inner radius 1.25 pixels. |
| *_err, *_valid, *_reason | Conditional per-row error before reference uncertainty, valid measurement indicator and reason where available. C1_flags and flags hold inherited quality bits. Each control has independent availability. |
| pixel_ids, why0–why3, stage45_first_read_dn_s | Original long aperture, early per-pixel flags and earlier core brightness proxy. See columns47.md. |
| dx_pix, dy_pix, field_dn_s, long_corr | Long motion and field terms. The combined centered long correction is additive in µJy. |
| sw_dx, sw_dy, sw_field, fit_n, fit_scale | Short field gradient coefficients in pixels, common offset and robust scatter in MJy/sr, and fitted pixel count. |
| short_*, star_*, inner_* | raw and corr in µJy before median subtraction. Flux is raw minus corr minus the anchor in results/apertures.csv. dq is the bitwise OR in the aperture. pixels gives pipe-separated x,y pairs. A zero flag does not override a missing error or failed field check. |
| short_unc, long_unc | Corrections undone on fixed rows. Different additive references cancel in the projection. |
| cell, window, whole_lw, whole_sw, grid | Two-minute and twelve-minute slots since long start, whole nominal exposures inside the assigned cell on each clock, and complete scheduled twelve-minute grid indicator. |
| level, bright, dominant | F480M-only window selector, above-median label, selected contiguous eight-window run. Ignore labels outside grid. |
| eligible, window_ok, scored | Joint row before window requirement, window has six cells each with at least four eligible rows, and actual scoring membership. |
| selection, side | Single reason by precedence (tail, long then short boundary, long then short veto, deficient window, used). Multiple vetoes remain visible in original flags. Side alternates 0/1 on common rows from each cell start and is −1 elsewhere. |

## Stage50_Window_Results.csv

All 123 scheduled windows, including four losses. Join by day and window. minute and time_start give nominal start relative to visit and in UTC. level, dominant, bright and window_ok have the same definitions as in the observing table. eligible and scored now give counts. all_controls requires complete star and C1 on source rows. The fields below use the projection off a quadratic in six nominal centers.

- For each prefix K is the product of projected vectors summed over six cells divided by 3. E1 and E2 are the corresponding squared lengths divided by 3. The order for source is F210M then F480M. short_C1, star_long and star_C1 identify substitutions. uncorrected uses both uncorrected sums. inner changes only the short aperture.
- alternate averages K and both energies from short0/long1 and short1/long0. repeat_sw and repeat_lw compare the two alternating streams from the indicated camera.
- numerator is 3 times source_K. fraction is its signed contribution to the entire visit numerator. r is the window cosine for illustration only. Pool K and energies before normalizing as in the report. Averaging window cosines gives a different statistic.
- *_formal_energy is the nominal expected residual energy from quadrature errors per cell. Use only where that channel's full window is available. These are diagnostic variances, with no rescaling or subtraction.

## Tables and maps in results

| Files | Contents |
|---|---|
| products, apertures, coverage | Short-product headers and verification, Gaussian and aperture details, timing and row flow. dominant in coverage is the starting window. |
| reference | Comparison with the Stage 49 full and historical outside runs, including the control supports. |
| cells | Grid with count of scored rows and eligible before completeness, cell means, average times, nominal projections with suffix _res. Digits 0 and 1 identify alternating streams. |
| summary | Source and diagnostic pairs by day and subset. common_ requires every source and both controls. n is windows, rows integrations, positive counts positive K. K and energies are window averages. numerator is unscaled. lo/hi and K_lo/K_hi are conditional block percentiles. same_r and same_K are the original source statistic on that pair's support. diff equals same_r minus r. drop4 gives extrema after removing each circular four-slot stretch. invalid columns count nonfinite draws. |
| split, date_means | Bright minus faint paired differences for all and outside subsets. Arithmetic means with equal date weights, with or without the indicated date. Omitting April 7 gives the two new dates. |
| influence, rotations | Single-window deletions, signed share within the selected subset and new pooled result. Rotations keep whole time slots and require shifted and unshifted outside masks when applicable. No time-lag inference. |
| quality | Counts of scheduled rows including cell boundaries, unavailable measurements, robust adjacent scatter, formal errors and conditional energy. For controls consult all_controls for matched-window analyses. |
| transfer_windows, transfer | Later exploratory smoother fit. slow and fast describe pooled slopes on each reported subset. In the prediction test, b_all and b_state use other windows from the same date. Losses and zero are squared energies per residual degree of freedom. all, state and increment are percentage savings against zero and the difference in percentage points. Training excludes the test and three neighboring windows either side. Coefficients stay fixed during resampling. |
| checks | Per-window row reconstruction error, maximum absolute difference in the unscaled projected Gram matrix. |
| YYYY-MM-DD.npz | Median and difference detector images in MJy/sr with the origin x=220, y=178. |

Subset names are full, outside, dominant, bright, faint, out_bright and out_faint. old_outside reproduces April 7 excluding windows 32–39. Outside always refers to exclusion of one run. The remaining time may contain other flares. All unrounded table computations use the supplied code.
