"""New short-camera April 7 measurements, first read, first three reads and ten-read OLS."""

from detector import *
import warnings


def add_short(z):
    flagfile = np.load(data / "flat_0662.npz")
    flat = flagfile["SCI"].astype(float)
    rn = np.load(data / "readnoise_0225.npz")["SCI"].astype(float)
    gain = np.load(data / "gain_0090.npz")["SCI"].astype(float)
    Y, X = np.mgrid[188:233, 219:264]
    area = np.load(data / "area.npy")
    h = 1.65624
    factor = 4.640999794006348 * 2.22197435708416e-14 * 1e12
    z = z.copy()
    blocks = []
    for sg in [1, 2, 3, 4]:
        d = dict(np.load(data / f"sw00{sg}.npz"))
        rows = (z.day == "2024-04-07") & (z.segment == sg)
        p = z[rows]
        np.testing.assert_equal(p.integration_number.values, d["integration_number"])
        for col in ["int_start_MJD_UTC", "int_mid_MJD_UTC", "int_end_MJD_UTC"]:
            np.testing.assert_allclose(p["sw_" + col], d[col], atol=2e-10, rtol=0)
        blocks.append(d)
    if blocks:
        rows = z.day == "2024-04-07"
        p = z[rows]
        assert all(np.array_equal(b["PIXELDQ"], d["PIXELDQ"]) for b in blocks)
        d = {k: np.concatenate([b[k] for b in blocks]) for k in ["cube", "GROUPDQ"]} | {
            "PIXELDQ": d["PIXELDQ"]
        }
        del blocks
        z.loc[rows, "X_mid"] = p.sw_mid_s - 4.5 * h
        z.loc[rows, "Q_mid"] = p.sw_mid_s - 3 * h
        z.loc[rows, "R_mid"] = p.sw_mid_s + 0.5 * h
        valid = (d["PIXELDQ"] == 0) & (flagfile["DQ"] == 0) & (flat > 0)
        r = d["cube"].astype(float)
        for m, k in [(1, "X"), (3, "Q"), (10, "R")]:
            w = np.arange(m) - (m - 1) / 2
            w = w / np.dot(w, w) if m > 1 else np.ones(1)
            assert m == 1 or np.isclose((w @ np.arange(m)), 1)
            with np.errstate(all="ignore"):
                v = np.einsum("ijkl,j->ikl", r[:, :m], w) / h / flat
            dq = np.bitwise_or.reduce(d["GROUPDQ"][:, :m], axis=1)
            good = valid & (dq == 0) & np.isfinite(v)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                med = np.nanmedian(np.where(good, v, np.nan), 0)
            gy, gx = np.gradient(med)
            model = gx * p.sw_dx.values[:, None, None] + gy * p.sw_dy.values[:, None, None]
            ref = (
                (np.hypot(X - 244, Y - 202) > 7)
                & (np.hypot(X - 231, Y - 220) > 5)
                & np.isfinite(gx + gy + med)
            )
            offset = np.nanmedian(np.where(good[:, ref], (v - med - model)[:, ref], np.nan), 1)
            for name, col in (
                [(k, "short"), ("Z", "star")]
                if k == "Q"
                else ([(k, "short"), ("Y", "star")] if k == "X" else [(k, "short")])
            ):
                px = p[col + "_pixels"].iloc[0]
                x, y = np.array([list(map(int, u.split(","))) for u in px.split("|")]).T
                j = x - 219
                i = y - 188
                c = area[y - 178, x - 220].astype(float) * factor
                ok = (
                    good[:, i, j].all(1)
                    & (p.fit_n >= 400).values
                    & (np.hypot(p.sw_dx, p.sw_dy) < 0.1).values
                )
                cor = (model[:, i, j] + offset[:, None]) @ c
                val = v[:, i, j] @ c - cor
                assert np.isfinite(val[ok]).all() and ok.any()
                zero = np.median(val[ok])
                # linear slope coefficients imply positive weights on increments
                a = np.cumsum(-w)[:-1] if m > 1 else np.ones(1)
                assert np.isclose(a.sum(), 1)
                var = (
                    np.maximum(v[:, i, j] * flat[i, j], 0) * h / gain[i, j] * np.sum(a * a)
                    + rn[i, j] ** 2 / (2 if m > 1 else 1) * np.sum(w * w)
                ) * (c / flat[i, j] / h) ** 2
                for f, colv in {
                    name: np.where(ok, val - zero, np.nan),
                    name + "_dq": np.bitwise_or.reduce(dq[:, i, j], 1),
                    name + "_valid": ok,
                    name + "_ref": zero,
                    name + "_corr": cor,
                    name + "_err": np.where(ok, np.sqrt(var.sum(1)), np.nan),
                }.items():
                    z.loc[rows, f] = colv
    return z
