"""Stage 52 book-keeping, previous anchor checks and first-read extraction."""

import numpy as np
import pandas as pd
from pathlib import Path

root = Path(__file__).resolve().parents[1]
data = root / "data"
out = root / "results"


def read(p):
    return pd.read_csv(p, dtype={"visit": str}, low_memory=False, float_precision="round_trip")


def save(x, p):
    x.to_csv(p, index=False, float_format="%.16g")


def ids(x, y):
    return "|".join("%d,%d" % (j, k) for j, k in zip(x, y))


def previous():
    a = read(data / "Stage51_Light_Curves.csv")
    a = a[a.day.str.startswith("2024")].copy()
    old = read(data / "Stage51_Window_Results.csv")
    guards = read(data / "guard_and_robustness.csv")
    rows = []
    for d, z in a.groupby("day"):
        for samp, ys in [("OA", "OA"), ("OB", "OB")]:
            keep = z["use_" + samp].eq(True)
            g = z[keep].groupby("cell")
            assert g.size().min() >= 4
            i = np.unique(z.loc[keep, "window"])
            dom = z[z.grid & z.dominant].window.unique()

            def get(x):
                u = g[x].mean().values.reshape(-1, 6)
                r = u - np.stack(
                    [np.polyval(np.polyfit(np.arange(6), v, 2), np.arange(6)) for v in u]
                )
                return r, u - r - u.mean(1)[:, None]

            s, m = get("SW")
            for y in ys:
                l, n = get(y)
                b = np.array(
                    [
                        np.sum(m[k] * n[k]) / np.sum(m[k] ** 2)
                        for j in i
                        for k in [(abs(i - j) >= 4) & ~np.isin(i, dom)]
                    ]
                )
                w = old[
                    (old.day == d)
                    & (old["sample"] == samp)
                    & (old.x == "SW")
                    & (old.y == y)
                    & old.ok
                ]
                np.testing.assert_equal(w.window.to_numpy(), i)
                np.testing.assert_allclose(w.slope, b, atol=1e-9)
                np.testing.assert_allclose(w.K, (s * l).sum(1) / 3, atol=1e-8)
                guard = np.array([all(abs(j - r) > 4 for r in np.intersect1d(dom, i)) for j in i])
                for label, k in [
                    ("review4", guard),
                    ("outside", ~np.isin(i, dom)),
                    ("guard4", (i < min(dom) - 4) | (i > max(dom) + 4)),
                    ("case41", (i == 41) & (d == "2024-04-07")),
                    ("exclude41", ~np.isin(i, dom) & (i != 41)),
                ]:
                    if not k.any():
                        continue
                    h = s[k]
                    v = l[k]
                    r = (h * v).sum() / np.linalg.norm(h) / np.linalg.norm(v)
                    gain = 100 * (1 - ((v - h * b[k, None]) ** 2).sum() / (v * v).sum())
                    if samp == "OA" and label in ("outside", "review4"):
                        q = guards[
                            (guards.day == d) & (guards.guard == (4 if label == "review4" else 0))
                        ].iloc[0]
                        assert abs(r - q["r_" + y]) < 1e-10
                    rows.append(
                        dict(
                            day=d,
                            sample=samp,
                            y=y,
                            subset=label,
                            n=k.sum(),
                            ids=w.ids.values[k].sum(),
                            r=r,
                            gain=gain,
                            b_med=np.median(b[k]),
                            fast=(h * v).sum() / (h * h).sum(),
                            K=(h * v).sum() / 3 / k.sum(),
                            E1=(h * h).sum() / 3 / k.sum(),
                            E2=(v * v).sum() / 3 / k.sum(),
                            err=((v - b[k, None] * h) ** 2).sum() / 3 / k.sum(),
                        )
                    )
    save(pd.DataFrame(rows), out / "anchor.csv")
    return a


def fixed():
    a = previous()
    rows = []
    maps = []
    for v, z in a.groupby("visit"):
        z = z.reset_index(drop=True)
        t = read(data / (v + ".csv"))
        d = dict(np.load(data / (v + ".npz")))
        assert np.array_equal(z.integration_number, t.integration_number)
        np.testing.assert_allclose(t.int_start_MJD_UTC, z.lw_int_start_MJD_UTC, rtol=0, atol=3e-10)
        assert z.reg_ok.eq(True).all()
        n = len(z)
        day = z.day[0]
        z["H_mid"] = z.lw_mid_s - 1.65624
        z["J_mid"] = z.lw_mid_s
        z["count"] = z.stage45_first_read_dn_s / 1000
        med = z[z.grid].groupby("window")["count"].median()
        z["state_count"] = z.window.map(med)
        z["bin"] = pd.cut(
            z.state_count, [0, 27, 30, 35, 1e6], labels=["low", "mid", "high", "peak"]
        ).astype(object)
        z["low_train"] = (z.state_count <= 27) & ~z.dominant
        z["high_test"] = z.state_count > 30
        q = med[med > 30].index.values
        z["episode"] = z.window.map(dict(zip(q, np.cumsum(np.diff(q, prepend=-9) > 2))))
        z["run"] = z.window.map(dict(zip(q, np.cumsum(np.diff(q, prepend=-9) > 1))))
        z["S"] = z.SW
        z["S_err"] = z.short_err
        z["T"] = z.star
        z["T_err"] = z.star_err
        z["Sraw"] = z.short_unc
        z["I"] = z.inner
        for obj in [0, 1]:

            def arr(k):
                return d[k][obj].ravel().astype(float)

            x, y, f, rn, area, g = [arr(k) for k in ["X", "Y", "flat", "readnoise", "area", "gain"]]
            static = (
                (arr("pixel") == 0)
                & (arr("flatdq") == 0)
                & (f > 0)
                & (rn > 0)
                & (g > 0)
                & (area > 0)
            )
            h = 1.65624
            r = d["ramp"][obj].astype(float).reshape(n, 4, -1)
            gd = d["group"][obj].reshape(n, 10, -1)
            ori = r[:, 0] / h
            u, w = np.diff(r[:, :3], axis=1).transpose(1, 0, 2)
            diff = (u + w) / (2 * h)
            with np.errstate(all="ignore"):
                c = (t.photmjsr * t.pixar_sr * 1e12).values[:, None] * area / f
                step = abs(u - w) / np.sqrt(np.maximum(u + w, 0) / g + 3 * rn**2)
            center = d["xy"][obj]
            ring = np.hypot(x - center[0], y - center[1]) >= 5
            for isJ in [False, True] if not obj else [False]:
                zz = diff if isJ else ori
                paired = (gd[:, 1] == 4) & (gd[:, 2] == 4)
                flag = gd[:, 0].astype(int) + 256 * (~static) + 512 * (~np.isfinite(zz + c))
                if isJ:
                    flag += 1024 * ((gd[:, 1:3].max(1) > 0) & ~paired) + 2048 * (step > 7)
                good = flag == 0
                ref = np.flatnonzero(good.sum(0) >= 50)
                base = np.zeros(len(x))
                for j in ref:
                    base[j] = np.median(zz[good[:, j], j])
                gx = np.zeros((2, len(x)))
                for j in ref:
                    nb = ref[np.hypot(x[ref] - x[j], y[ref] - y[j]) <= 2.3]
                    X = np.c_[np.ones(len(nb)), x[nb] - x[j], y[nb] - y[j]]
                    if len(nb) >= 4 and np.linalg.matrix_rank(X) == 3:
                        gx[:, j] = np.linalg.lstsq(X, base[nb], rcond=None)[0][1:]
                motion = z[["dx_pix", "dy_pix"]].values @ gx
                sky = ring & np.isin(np.arange(len(x)), ref)
                bg = np.nanmedian(np.where(good[:, sky], (zz + motion - base)[:, sky], np.nan), 1)
                assert np.isfinite(bg).all()
                flag += 4096 * (good[:, sky].sum(1)[:, None] < 25)
                good = flag == 0
                y0 = 316 if day.endswith("03-21") else 317
                sets = (
                    {"J": 314}
                    if isJ
                    else ({"H": 314, "U": 313, "V": 312} if not obj else {"F": y0})
                )
                for k, yy in sets.items():
                    ix = np.flatnonzero(
                        (np.isin(x, [329, 330]) & (y == yy))
                        if not obj
                        else ((x == 285) & np.isin(y, [yy, yy + 1]))
                    )
                    assert len(ix) == 2 and set(ix) <= set(ref)
                    valid = good[:, ix].all(1)
                    px = ids(x[ix], y[ix])
                    if k == "U":
                        assert (z.A_pixels == px).all()
                    if k == "V":
                        assert (z.B_pixels == px).all()
                    if k == "F":
                        assert (z.D_pixels == px).all()
                    raw = (zz[:, ix] * c[:, ix]).sum(1)
                    corr = ((motion[:, ix] - bg[:, None]) * c[:, ix]).sum(1)
                    ref0 = np.median((raw + corr)[valid])
                    var = (
                        (np.maximum(zz[:, ix], 0) * h * (1 + isJ) / g[ix] + rn[ix] ** 2)
                        * c[:, ix] ** 2
                        / ((1 + isJ) * h) ** 2
                    )
                    fields = {
                        k: np.where(valid, raw + corr - ref0, np.nan),
                        k + "raw": np.where(valid, raw - ref0, np.nan),
                        k + "_valid": valid,
                        k + "_err": np.where(valid, np.sqrt(var.sum(1)), np.nan),
                        k + "_corr": corr,
                        k + "_bg": bg,
                        k + "_nref": good[:, sky].sum(1),
                        k + "_ref": ref0,
                        k + "_mask": flag[:, ix].max(1),
                        k + "_pixels": px,
                        k + "_p0": flag[:, ix[0]],
                        k + "_p1": flag[:, ix[1]],
                        k + "_paired": paired[:, ix].sum(1),
                        k + "_sat123": ((gd[:, :3, ix] & 2) > 0).any((1, 2)),
                        k + "_step": step[:, ix].max(1),
                    }
                    z = pd.concat([z, pd.DataFrame(fields, index=z.index)], axis=1)
                    for j in ix:
                        maps.append(
                            dict(
                                day=day,
                                y=y[j],
                                x=x[j],
                                name=k,
                                rate=base[j],
                                gx=gx[0, j],
                                gy=gx[1, j],
                                gain=g[j],
                                flat=f[j],
                                area=area[j],
                                readnoise=rn[j],
                                valid=good[:, j].sum(),
                                zero=ref0,
                            )
                        )
        rows.append(z)
    save(pd.DataFrame(maps), out / "pixels.csv")
    return pd.concat(rows, ignore_index=True)
