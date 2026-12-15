"""Post-inspection localization. Extra pixels never change any aperture."""

from stats51 import *


def mapit():
    data = read(root / "Stage51_Light_Curves.csv")
    maps = read(out / "maps.csv")
    result = []
    test = []
    for day, b in data[data.day.str.startswith("2024")].groupby("day"):
        z = b.reset_index(drop=True)
        v = z.visit.iloc[0]
        m = maps[(maps.day == day) & (maps.object == "SgrA")]
        a = dict(np.load(dat / (v + ".npz")))
        t = read(dat / (v + ".csv"))
        n = len(t)
        height = int(z[z.grid].window.max()) + 1
        p = a["ramp"][0, :, :3].astype(float).reshape(n, 3, -1)
        g = a["group"][0, :, :3].reshape(n, 3, -1)
        u, w = np.diff(p, axis=1).transpose(1, 0, 2)
        q = lambda k: a[k][0].astype(float).ravel()
        with np.errstate(all="ignore"):
            step = np.abs(u - w) / np.sqrt(
                np.maximum(u + w, 0) / q("gain") + 3 * q("readnoise") ** 2
            )
            valid = m.static_ok.values & (step <= 7) & (g.max(axis=1) == 0)
            fac = (t.photmjsr * t.pixar_sr * 1e12).values[:, None] * q("area") / q("flat")
            values = (
                (u + w) / 3.31248
                + t[["dx_pix", "dy_pix"]].values @ m[["gx", "gy"]].values.T
                - t.field_dn_s.values[:, None]
            ) * fac
        for k in ["A", "B"]:
            J = m.footprint == k
            ok = z[k + "_valid"].eq(True).values
            np.testing.assert_allclose(
                values[:, J].sum(1)[ok] - z.loc[ok, k + "_ref"], z.loc[ok, k], atol=1e-8
            )
        for yy in (312, 313, 314):
            J = (m.y == yy) & m.x.isin([329, 330])
            ok = g[:, :, J].max((1, 2)) == 0
            candidate = z.eligible.eq(True) & ok
            nw = (
                np.bincount(z.loc[candidate, "cell"], minlength=height * 6)
                .reshape(height, 6)
                .min(1)
                >= 4
            ).sum()
            slope = np.polyfit(
                z.loc[ok, "stage45_first_read_dn_s"], (u + w)[ok][:, J].sum(1) / 3.31248, 1
            )[0]
            test.append(
                dict(
                    day=day, y=yy, x="329|330", dq_clear=ok.sum(), slope=slope, candidate_windows=nw
                )
            )
        for j, pt in enumerate(m.itertuples()):
            base = z.use_OAfield.eq(True).values & ~z.dominant.values & valid[:, j]
            cells = z.loc[base, "cell"].values

            def sums(weights=None):
                return np.bincount(cells, weights=weights, minlength=height * 6).reshape(height, 6)

            count = sums()
            ok = count.min(1) >= 4
            if not ok.any():
                continue

            def proj(x):
                return sums(x[base])[ok] / count[ok] @ P

            target = proj(values[:, j])
            a0 = dict(
                day=day,
                x=pt.x,
                y=pt.y,
                radius=np.hypot(pt.x - pt.xc, pt.y - pt.yc),
                windows=ok.sum(),
                ids=count[ok].sum(),
            )
            for col in ["SW", "star"]:
                source = proj(z[col].values)
                cross = (target * source).sum()
                a0[col + "_slope"] = cross / (source**2).sum()
                a0[col + "_r"] = cross / np.sqrt((target**2).sum() * (source**2).sum())
            result.append(a0)
    save(pd.DataFrame(result), out / "localization.csv")
    save(pd.DataFrame(test), out / "candidates.csv")


if __name__ == "__main__":
    mapit()
