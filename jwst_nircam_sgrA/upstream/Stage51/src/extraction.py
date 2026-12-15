"""2024 three-read differences from two additional footprints."""

from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[1]
dat = root / "data"
out = root / "results"
old = [(327, 310), (326, 311), (325, 312), (325, 313)]
wing = [
    (327, 310),
    (328, 310),
    (329, 310),
    (326, 311),
    (327, 311),
    (328, 311),
    (326, 312),
    (327, 312),
    (325, 313),
    (326, 313),
    (325, 314),
    (326, 314),
]


def read(p):
    return pd.read_csv(p, dtype={"visit": str}, float_precision="round_trip", low_memory=False)


def save(z, path):
    z.to_csv(path, index=False, float_format="%.16g")


def tags(xy):
    return "|".join("%d,%d" % tuple(v) for v in xy)


def extract():
    data = read(dat / "Stage50_Light_Curves.csv")
    rows = []
    maps = []
    response = []
    for v, z in data.groupby("visit"):
        z = z.copy().reset_index(drop=True)
        assert set(z.pixel_ids) == {tags(old)}
        t = read(dat / (v + ".csv"))
        for col in [
            "integration_number",
            "dx_pix",
            "dy_pix",
            "field_dn_s",
            "int_start_MJD_UTC",
            "int_end_MJD_UTC",
        ]:
            np.testing.assert_allclose(
                t[col], z[("lw_" if col.startswith("int_") else "") + col], atol=2e-10, rtol=0
            )
        reg = (
            (np.hypot(t.dx_pix, t.dy_pix) <= 0.15)
            & (t.n_registration >= 1000)
            & np.isfinite(t.field_dn_s)
        )
        z["reg_ok"] = reg
        a = dict(np.load(dat / (v + ".npz")))
        day = z.day[0]
        n = len(z)
        for i in [0, 1]:

            def arr(k):
                return a[k][i].ravel().astype(float)

            x, y, flat, gain, rn, area = [
                arr(k) for k in ("X", "Y", "flat", "gain", "readnoise", "area")
            ]
            q = list(zip(x, y))
            g = a["group"][i].reshape(n, 10, -1)
            gd = np.bitwise_or.reduce(g[:, :3], axis=1)
            u, w = np.diff(a["ramp"][i, :, :3].astype(float).reshape(n, 3, -1), axis=1).transpose(
                1, 0, 2
            )
            static = (arr("pixel") == 0) & (arr("flatdq") == 0)
            for j in (flat, gain, rn, area):
                static &= np.isfinite(j) & (j > 0)
            with np.errstate(all="ignore"):
                fac = (t.photmjsr * t.pixar_sr * 1e12).values[:, None] * (area / flat)
                V = np.maximum(u + w, 0) / gain
                sig = np.sqrt(V + rn**2) / 3.31248 * fac
                step = np.abs(u - w) / np.sqrt(V + 3 * rn**2)
                rate = (u + w) / 3.31248
            why = (
                (~static).astype(int) * 256
                + gd.astype(int)
                + 512 * (step > 7)
                + 1024 * (~(np.isfinite(rate + sig + step) & (sig > 0)))
            )
            good = why == 0
            ids = np.where(good.sum(0) >= 50)[0]
            m = np.full(len(x), np.nan)
            for j in ids:
                m[j] = np.median(rate[good[:, j], j])
            slopes = np.zeros((2, len(x)))
            for j in ids:
                nb = ids[np.hypot(x[ids] - x[j], y[ids] - y[j]) <= 2.3]
                H = np.c_[np.ones(len(nb)), x[nb] - x[j], y[nb] - y[j]]
                if len(nb) >= 4 and np.linalg.matrix_rank(H) == 3:
                    slopes[:, j] = np.linalg.lstsq(H, m[nb], rcond=None)[0][1:]
            motion = t[["dx_pix", "dy_pix"]].values @ slopes
            field = t.field_dn_s.values[:, None]
            p = 316 if day == "2024-03-21" else 317
            sets = (
                {"A": [(329, 313), (330, 313)], "B": [(329, 312), (330, 312)]}
                if not i
                else {"D": [(285, p), (285, p + 1)]}
            )
            if not i:
                assert len(set(old + sets["A"] + sets["B"])) == 8
                assert not (set(wing) & set(sets["A"] + sets["B"]))
            proxy = z.stage45_first_read_dn_s.values
            for j, (xx, yy) in enumerate(q):
                ok = good[:, j] & np.isfinite(proxy)
                b = np.polyfit(proxy[ok], rate[ok, j], 1)[0] if ok.sum() > 50 else np.nan
                maps.append(
                    dict(
                        day=day,
                        object=["SgrA", "C1"][i],
                        x=xx,
                        y=yy,
                        xc=a["xy"][i, 0],
                        yc=a["xy"][i, 1],
                        footprint=next(
                            (k for k, xy in sets.items() if q[j] in xy), "O" if q[j] in old else ""
                        ),
                        wing12=q[j] in wing,
                        static_ok=static[j],
                        early_good=good[:, j].mean(),
                        clear_dq=(gd[:, j] == 0).mean(),
                        sat=((gd[:, j] & 2) > 0).sum(),
                        jump=((gd[:, j] & 4) > 0).sum(),
                        rate=m[j],
                        gx=slopes[0, j],
                        gy=slopes[1, j],
                        response=b,
                    )
                )
            for key, xy in sets.items():
                J = [q.index(pt) for pt in xy]
                ok = good[:, J].all(1) & reg.values
                assert all(j in ids for j in J)
                S = lambda v: (v[:, J] * fac[:, J]).sum(1)
                raw = S(rate)
                mv = S(motion)
                bg = (field * fac[:, J]).sum(1)
                corr = mv - bg
                ref = np.median((raw + corr)[ok])
                d = {
                    key: np.where(ok, raw + corr - ref, np.nan),
                    "valid": ok,
                    "err": np.where(ok, np.linalg.norm(sig[:, J], axis=1), np.nan),
                    "why0": why[:, J[0]],
                    "why1": why[:, J[1]],
                    "pixels": tags(xy),
                    "late_sat": ((g[:, 3:, J] & 2) > 0).any(axis=1).sum(1),
                    "step": step[:, J].max(1),
                    "ref": ref,
                    "motion": mv,
                    "field": bg,
                    "corr": corr,
                    "unc": np.where(ok, raw - ref, np.nan),
                }
                z = pd.concat(
                    [
                        z,
                        pd.DataFrame({(key + "_" + k if k != key else k): a for k, a in d.items()}),
                    ],
                    axis=1,
                )
                pos = np.hypot(
                    np.array(xy)[:, 0] - a["xy"][i, 0], np.array(xy)[:, 1] - a["xy"][i, 1]
                )
                for lo, hi in [
                    (0, 70000),
                    (0, 27000),
                    (27000, 30000),
                    (30000, 35000),
                    (35000, 70000),
                ]:
                    f = (proxy > lo) & (proxy <= hi)
                    r = dict(
                        day=day,
                        channel=key,
                        lo=lo,
                        hi=hi,
                        rmean=pos.mean(),
                        n=f.sum(),
                        accepted=(f & ok).sum(),
                        jump=(f & ((gd[:, J] & 4) > 0).any(1)).sum(),
                        sat=(f & ((gd[:, J] & 2) > 0).any(1)).sum(),
                        late=(f & (z[key + "_late_sat"] > 0) & ok).sum(),
                        step=(f & (step[:, J] > 7).any(1)).sum(),
                    )
                    keep = f & ok & z.long_valid.values
                    r["common"] = keep.sum()
                    for channel in ["long", key]:
                        label = "O" if channel == "long" else "new"
                        r[label + "_error"] = z.loc[keep, channel + "_err"].median()
                        if keep.sum() >= 20:
                            r[label + "_slope"] = np.polyfit(
                                proxy[keep] / 1000, z.loc[keep, channel], 1
                            )[0]
                    response.append(r)
        rows.append(z)
    save(pd.DataFrame(maps), out / "maps.csv")
    save(pd.DataFrame(response), out / "response.csv")
    return pd.concat(rows, ignore_index=True)


if __name__ == "__main__":
    extract()
