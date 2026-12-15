"""Separate within-dwell analysis of the 2023 September visit."""

from extraction import *
from scipy.optimize import least_squares
import warnings, json


def center(image, x, y, pred):
    dx, dy = x - pred[0], y - pred[1]
    mask = (np.hypot(dx, dy) < 3.8) & np.isfinite(image)
    u, v, f = dx[mask], dy[mask], image[mask]

    def resid(par):
        a, b, w, h, c = par
        return h * np.exp(-((u - a) ** 2 + (v - b) ** 2) / (2 * w * w)) + c - f

    j = np.argmax(f)
    r = least_squares(
        resid,
        [np.clip(u[j], -1.9, 1.9), np.clip(v[j], -1.9, 1.9), 1, np.ptp(f), np.median(f)],
        bounds=([-2, -2, 0.5, 0, -np.inf], [2, 2, 2, np.inf, np.inf]),
        loss="soft_l1",
        f_scale=8,
    )
    return np.array(pred) + r.x[:2]


def september():
    a = read(dat / "long23.csv")
    u = a[a.object == "SgrA"].reset_index(drop=True)
    v = a[a.object == "R4"].reset_index(drop=True)
    for col in ["segment", "integration_number", "product", "position", "int_start_MJD_UTC"]:
        assert u[col].equals(v[col])
    z = u[
        [
            "day",
            "visit",
            "segment",
            "integration_number",
            "utc_start",
            "utc_end",
            "t0_s",
            "t1_s",
            "position",
            "effective_mjd_utc",
            "product",
            "pixel_ids",
            "dq23",
            "veto23",
            "field_dn_s",
            "motion_pix",
            "n_registration",
            "adjacent_scale_DN_s",
        ]
    ].copy()
    z = z.assign(
        unit="aperture_DN_s",
        L23=u.early_DN_s,
        long_valid=u.s48_valid,
        long_reason=u.s48_status,
        R4=v.early_DN_s,
        R4_valid=v.s48_valid,
        R4_reason=v.s48_status,
        R4_pixels=v.pixel_ids,
        R4_dq=v.dq23,
        R4_veto=v.veto23,
        level=np.nan,
        bright=False,
        dominant=False,
    )
    for col in u:
        if col.startswith("int_"):
            z["lw_" + col] = u[col]
    pieces = {}
    for j, f in enumerate(sorted((dat / "sep").glob("s*.npz")), 1):
        h = dict(np.load(f))
        rows = z.segment == j
        assert (z.loc[rows, "product"].str.replace("nrcblong", "nrcb1") == str(h["product"])).all()
        assert (z.loc[rows, "position"] == h["position"]).all()
        np.testing.assert_equal(z.loc[rows, "integration_number"].values, h["integration_number"])
        z.loc[rows, "sw_product"] = str(h["product"])
        for k in h:
            if k.startswith("int_"):
                z.loc[rows, "sw_" + k] = h[k].astype(float)
        pieces.setdefault(int(h["position"]), []).append(h)
    t = z.lw_int_start_MJD_UTC.iloc[0]
    for name in ["start", "mid", "end"]:
        z["sw_" + name + "_s"] = (z["sw_int_" + name + "_MJD_UTC"] - t) * 86400
    z["lw_mid_s"] = (z.effective_mjd_utc - t) * 86400
    z["overlap_s"] = np.minimum(z.sw_end_s, z.t1_s) - np.maximum(z.sw_start_s, z.t0_s)
    assert z.overlap_s.min() > 15
    z["mid_offset_s"] = z.sw_mid_s - z.lw_mid_s
    start = z.groupby("segment").t0_s.transform("min")
    l = ((z.lw_mid_s - start) // 120).astype(int)
    z["grid"] = (l >= 0) & (l < 6)
    z["window"] = z.segment - 1
    z["cell"] = (6 * z.window + l).where(z.grid, -1)
    edge = start + l * 120
    for side, lo, hi in [("lw", z.t0_s, z.t1_s), ("sw", z.sw_start_s, z.sw_end_s)]:
        z["whole_" + side] = (lo >= edge - 1e-6) & (hi <= edge + 120 + 1e-6)
    info = []
    for key in ["short", "star"]:
        z[key + "_reason"] = "P4_excluded"
        z[key + "_valid"] = False
        z[key + "_pixels"] = ""
    for pos, aa in pieces.items():
        if pos == 4:
            continue
        rows = z.position == pos
        for k in ["x0", "y0"]:
            assert len({int(b[k]) for b in aa}) == 1
        y, x = np.mgrid[:65, :65]
        x += aa[0]["x0"]
        y += aa[0]["y0"]
        s, e, dq = [np.concatenate([b[k] for b in aa]) for k in ["SCI", "ERR", "DQ"]]
        valid = (dq == 0) & np.isfinite(s + e) & (e > 0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            clean = np.where(valid, s.astype(float), np.nan)
            mid = np.nanmedian(clean, 0)
            hi, lo = np.nanpercentile(clean, [95, 5], axis=0)
        pred = np.mean([b["pred"] for b in aa], 0)
        centers = [center(image, x, y, p) for image, p in zip([hi - lo, mid], pred)]
        gy, gx = np.gradient(mid)
        H = np.stack([gx, gy, np.ones_like(gx)], axis=2)
        region = np.isfinite(H.sum(2))
        for i, (cx, cy) in enumerate(centers):
            region &= np.hypot(x - cx, y - cy) > [7, 5][i]
        fits = []
        npix = []
        for frame in clean:
            keep = region & np.isfinite(frame)
            f = frame[keep] - mid[keep]
            V = H[keep]
            mask = np.ones(len(f), bool)
            for _ in range(3):
                b = np.linalg.lstsq(V[mask], f[mask], rcond=None)[0]
                n = mask.sum()
                err = f - V @ b
                med = np.median(err)
                mask = np.abs(err - med) <= 4 * max(1, 1.4826 * np.median(abs(err - med)))
            fits.append(b)
            npix.append(n)
        fits = np.array(fits)
        reg = (np.array(npix) >= 400) & (np.linalg.norm(fits[:, :2], axis=1) <= 0.15)
        z.loc[rows, ["sw_dx", "sw_dy", "sw_field"]] = fits
        z.loc[rows, "fit_n"] = npix
        for i, key in enumerate(["short", "star"]):
            cx, cy = centers[i]
            ap = np.hypot(x - cx, y - cy) <= 1.7
            assert np.isfinite(H[ap]).all()
            good = valid[:, ap].all(1) & reg
            raw = s[:, ap].astype(float).sum(1)
            corr = fits @ H[ap].sum(0)
            ref = np.median((raw - corr)[good])
            px = tags(zip(x[ap], y[ap]))
            info.append(
                dict(
                    position=pos,
                    object=key,
                    x=cx,
                    y=cy,
                    x_pred=pred[i, 0],
                    y_pred=pred[i, 1],
                    pixels=px,
                    n=rows.sum(),
                    reg=reg.sum(),
                    accepted=good.sum(),
                    zero=ref,
                    motion_max=np.linalg.norm(fits[:, :2], axis=1).max(),
                )
            )
            for col, val in [
                (key, np.where(good, raw - corr - ref, np.nan)),
                (key + "_unc", np.where(good, raw - ref, np.nan)),
                (key + "_err", np.where(good, np.linalg.norm(e[:, ap], axis=1), np.nan)),
                (key + "_dq", np.bitwise_or.reduce(dq[:, ap], 1)),
                (key + "_pixels", px),
                (key + "_valid", good),
                (key + "_corr", corr),
                (
                    key + "_reason",
                    np.select([~reg, ~good], ["registration", "pixel"], "provisional"),
                ),
            ]:
                z.loc[rows, col] = val
    z["SW"] = z.short
    z["SW_err"] = z.short_err
    save(pd.DataFrame(info), out / "apertures23.csv")
    return z


if __name__ == "__main__":
    september()
