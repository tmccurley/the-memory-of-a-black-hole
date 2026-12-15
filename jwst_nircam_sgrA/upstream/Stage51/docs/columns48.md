# Reading the Stage 48 tables

CSV files are UTF-8. A blank denotes missing or inapplicable information. Preserve `visit` as a string so the leading zero survives. For flags with blanks, use equality to True rather than casting a column of strings to bool. All positions are zero-based subarray coordinates. Visit, segment, integration number and object form the full light-curve key. March is engineering context only.

## Light curves

The 30,522 records consist of 4,900 integrations for each of six 2024 objects plus 561 integrations for each of two September 2023 objects. Select `object == "SgrA"` for the source. The `series` and `role` columns distinguish the data sets. For 2024 use `flux_mJy`, for 2023 use `early_DN_s`. All are signed changes.

| Fields | Interpretation |
|---|---|
| `utc_start`, `utc_end`, `int_*` | Human-readable UTC and original mission time columns. MJD UTC sets containment. Barycentric labels in the inputs use reduced dates (BJD TDB minus 2,400,000.5). Six decimal places in rendered clock strings imply no timing accuracy guarantee. |
| `t0_s`, `t1_s` | Seconds since first nominal integration start of the visit. The September cell clock resets at the first start in each exposure. |
| `effective_mjd_utc`, `effective_bjd_tdb_minus2400000_5` | Approximate midpoint between the centers of reads 1 and 3 in 2024 or 1 and 2 in 2023. No row-specific clock correction. |
| `window`, `cell`, `grid`, `contained` | April and March slots start at 0. September window is the chronological exposure number 1 to 17, equal to its segment identifier in this release. Cells start at 0. Grid indicates complete scheduled slot or first six cells in September. Contained requires the full integration to end by the next cell boundary. |
| `s48_status`, `s48_valid` | Current row interpretation and measurement availability. Provisional denotes usable in this exploratory scope. Neither means validated throughput. |
| `s48_label`, `s48_scored` | Fresh candidate A/B/C letter and final window inclusion on the 2024 source and on each September object. Labels remain visible in deficient windows. For 2024 controls use diagnostic flags below. |
| `common_label`, `common_scored` | Surviving 2024 source letters after intersection and inclusion after the new completeness check. Use exactly these letters for all three channels. |
| `diagnostic_label`, `diagnostic_scored` | 2024 controls inherit the primary target letters on scored target windows. All source rows must have simultaneous valid control flux for a control window to be usable. |
| `stage45_flux_mJy`, `old_wing_mJy` | Native core and 12-pixel wing measurements. For historical native samples use `stage45_split` plus `stage45_scored`, or `wing_label` plus `wing_scored`. Prior assignment fields belong to old releases. |
| `formal_mJy`, `motion_mJy`, `field_mJy` | Four-pixel conditional formal error and applied centered terms. `local_bg_change_mJy` is an earlier annular diagnostic on a different aperture scale. `repeated_jump_pixels`, `isolated_jump_pixels`, `group123_dq_or` and `later_saturated_pixels` refer to the earlier core, not the four-pixel footprint. |
| `validation_status`, `accepted_for_association` | Historical, unchanged. The latter is false for every 2024 row. These do not define Stage 48 support. |
| `product`, `position` | September RATEINTS filename and pattern number. Never use integration number alone across files. |
| `pixel_ids`, `n_clean` | Pipe-separated x,y coordinates in measurement order and count of locally usable pixels before field/row decisions. For 2024 see `columns47.md` for the original mask, `why0` to `why3`, `flags` and other historical fields. |
| `dq23`, `veto23` | Per-pixel pipe lists in `pixel_ids` order. The former is original unsigned RATEINTS DQ. The latter is the new bitwise veto described below. |
| `n_jump` | In 2024 counts the four-pixel early jump reasons. In September counts the pipeline bit 4 anywhere in the ramp on the attempted aperture. |
| `n_sat_any`, `n_test3` | September counts with bit 2 and counts with a positive third raw read below the safety margin. A comparison also needs usable earlier reads. |
| `reference_DN_s`, `adjacent_scale_DN_s` | September median corrected detector sum and robust short-spacing scatter per position and object. Neither is an independent measurement error. Blank for position 4. |
| `field_dn_s`, `n_registration`, `motion_pix` | Applied field term per pixel, number of fitted pixels, displacement magnitude. Methods differ by release. September gradient fit parameters are `gradient_x_coeff`, `gradient_y_coeff`. `field_mad23_dn_s` is the robust residual scale. |

Full historical flag and aperture definitions are in `columns45.md`, `columns46.md` and `columns47.md`. Earlier slot and source-window consequence columns describe the old comparison even where Stage 48 uses a different window.

## September vetoes

Veto bit 1 covers any nonzero calibration reference flag, invalid threshold, pipeline DQ outside bits 2 and 4, or nonfinite SCI or invalid ERR. Bit 2 covers a raw read 1 or 2 at or above 94% of threshold. Bit 4 is an excessive centered disagreement with the pipeline. Bit 8 is excessive centered disagreement with the next step when read 3 is safe. Bit 16 covers other first-pair failures such as a nonpositive raw read or invalid custom rate. Multiple reasons may coexist. Full-ramp bits 2 and 4 remain visible even when the custom early tests allow a flux. No fully saturated read is used. A possible early jump is an unresolved systematic.

A failed position has status `motion_position`, followed in precedence by `pixel_veto`, `field_veto` and `gradient_missing`. An excluded position can contain individually usable pixels. `results/pixels23.csv` holds reference values and template gradients. `pilot_motion.csv` records the preliminary shift estimates and `slots23.csv` the production diagnostics. `maps.npz` holds measured high-minus-low difference images with the origin given in PROVENANCE.

## Windows and derived tables

`Stage48_Window_Results.csv` stores S and Q in the stated native units. Multiply mJy by 1,000 or mJy² by 1,000,000 for the report's µJy or µJy². `sample` selects primary, prior_native, common or dither_native. `channel` identifies four, wing, core or early_pair. `object` separates the September control. `n` counts scored integrations, `min_n` the smallest cell count and `min_letter` the smallest letter count across cells. `cells` and `dof` distinguish the methods. `start_utc` and `end_utc` are nominal window edges on `day`. In September these do not include the rest of that exposure. `rank_S` and `rank_Q` are within date, sample, channel, object and position. `tail` applies to the 2024 series, while `episode` flags the fixed 2024 slot lists.

- `results/cells24.csv` and `cells23.csv` list counts and arithmetic means by letter. `slots.csv` and `slots23.csv` retain unsuccessful windows. `coverage_by_proxy.csv` uses thousands of DN/s with right-closed finite upper edges.
- `diagnostics.csv` records control overlap, only computing diagnostics on fully simultaneous windows. Fields starting Q are squared quantities even when their labels retain the name of the input time series. `net_Q_correction_mJy2` includes the change in covariance from applying the summed field and motion corrections, including cross terms.
- In `statistics.csv`, D, faint and bright use each channel's native mJy². The April mean row averages two separate estimates, with N summed. `paired.csv` gives paired differences of rank correlations. `leave_one_out.csv` holds reranked estimates after omitting one slot, the changed tail size and differences from full values. `episode.csv` partitions a full-sample rank numerator, normalized by its full denominator.
- In `statistics23.csv` the source and R4 each have one row per position. The rank uses only complete windows on that position. `shared_pipeline_r` is a within-position Pearson comparison of the custom curve with uncorrected sums of calibrated pipeline slopes on the same accepted integrations. `peak_distance` is the distance to the highest contrast pixel within five pixels of the registered target. It is conditional on a brightness selection.
