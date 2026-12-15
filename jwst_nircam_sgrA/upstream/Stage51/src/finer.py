"""Post-inspection scale and short-interval tests. No tuning."""

from stats51 import *


def check():
    lc = read(root / "Stage51_Light_Curves.csv")
    w = read(root / "Stage51_Window_Results.csv")
    sw = read(out / "summary.csv")
    atten = []
    sums = []
    slots = []
    cov = []
    noise = []
    for day, z in lc[lc.day.str.startswith("2024")].groupby("day"):
        a = z[z.use_OA.eq(True) & ~z.dominant]
        b = sw[(sw.day == day) & (sw.subset == "outside")]

        def fetch(x, y, s="OA"):
            return b[(b["sample"] == s) & (b.x == x) & (b.y == y)].iloc[0]

        o = fetch("SW", "O")
        h = fetch("SW", "A")
        slopes = np.polyfit(a.stage45_first_read_dn_s / 1000, a[["O", "A"]], 1)[0]
        f = slopes[0] / slopes[1]
        for scale in [0.8, 1, 1.2]:
            for power in [0.5, 1, 2]:
                k = f * scale
                added = power * max(o.formal2 - k * k * h.formal2, 0)
                pred = k * h.K / np.sqrt(h.E1 * (k * k * h.E2 + added))
                atten.append(
                    dict(
                        day=day,
                        O_slope=slopes[0],
                        A_slope=slopes[1],
                        ratio=f,
                        scale=scale,
                        power=power,
                        added=added,
                        r_model=pred,
                        r_measured=o.r,
                    )
                )
        for x, y in [("O", "A"), ("A", "B"), ("O", "B")]:
            xx = fetch("SW", x, "OAB")
            yy = fetch("SW", y, "OAB")
            xy = fetch(x, y, "OAB")
            rr = fetch(x + "_corr", y + "_corr", "OAB")
            pc = (xy.r - xx.r * yy.r) / np.sqrt((1 - xx.r**2) * (1 - yy.r**2))
            noise.append(
                dict(
                    day=day,
                    x=x,
                    y=y,
                    n=xx.n,
                    r=xy.r,
                    partial_r=pc,
                    corr_r=rr.r,
                    K=xy.K,
                    corr_K=rr.K,
                )
            )
        d = w[(w.day == day) & (w.x == "SW")]
        orig = d[(d["sample"] == "O")].set_index("window")
        for sample, k in [
            ("O", "O"),
            ("A", "A"),
            ("B", "B"),
            ("OA", "A"),
            ("OB", "B"),
            ("OAB", "A"),
            ("OAfield", "A"),
            ("OBfield", "B"),
        ]:
            h = d[(d["sample"] == sample) & (d.y == k)].set_index("window")
            for name, m in [
                ("full", np.ones(len(h), bool)),
                ("outside", ~h.dominant),
                ("bright", h.bright),
                ("faint", ~h.bright),
            ]:
                p = h.ok & m
                t = orig.ok & m
                aslist = lambda mask: "|".join(map(str, h.index[mask]))
                cov.append(
                    dict(
                        day=day,
                        sample=sample,
                        subset=name,
                        n=int(p.sum()),
                        ids=h.loc[p, "ids"].sum(),
                        lost=(t & ~p).sum(),
                        new=(p & ~t).sum(),
                        lost_slots=aslist(t & ~p),
                        new_slots=aslist(p & ~t),
                        kept_slots=aslist(p),
                    )
                )
        n = len(orig)
        rng = np.random.default_rng(int(day.replace("-", "")) + 51)
        draw = ((rng.integers(n, size=(R, (n + 3) // 4, 1)) + np.arange(4)) % n).reshape(R, -1)[
            :, :n
        ]
        weights = (
            np.bincount((draw + n * np.arange(R)[:, None]).ravel(), minlength=R * n)
            .reshape(R, n)
            .astype(float)
        )
        use = z[z.use_OAfield.eq(True) & ~z.dominant]
        for x, y in [
            ("SW", "A"),
            ("SW", "O"),
            ("star", "A"),
            ("SW", "D"),
            ("star", "D"),
            ("short_unc", "A_unc"),
        ]:
            ans = []
            for i, p in use.groupby("window"):
                f = p[x].values
                g = p[y].values
                assert np.isfinite(f + g).all()

                def local(key, clock):
                    vv = []
                    for _, c in p.groupby("cell"):
                        t = c[clock].values
                        H = np.c_[np.ones(len(t)), t - t.mean()]
                        vv.extend(
                            c[key].values - H @ np.linalg.lstsq(H, c[key].values, rcond=None)[0]
                        )
                    return np.array(vv)

                a = local(x, "sw_mid_s")
                b = local(y, "lw_mid_s")
                valid = (
                    (np.diff(p.integration_number) == 1)
                    & (np.diff(p.lw_mid_s) < 19)
                    & (np.diff(p.sw_mid_s) < 19)
                )
                idx = np.where(valid[1:] & valid[:-1])[0]
                u = np.diff(f)[idx]
                v = np.diff(g)[idx]
                q = np.diff(g)[idx + 1]
                for label, left, right, df in [
                    ("cell_line", a, b, len(a) - 12),
                    ("same", u, v, len(u)),
                    ("next", u, q, len(u)),
                ]:
                    ans.append(
                        dict(
                            day=day,
                            x=x,
                            y=y,
                            window=i,
                            bright=p.bright.iloc[0],
                            mode=label,
                            df=df,
                            xy=left @ right,
                            xx=left @ left,
                            yy=right @ right,
                        )
                    )
            slots.extend(ans)
            rs = pd.DataFrame(ans)
            for subset, ms in [("outside", rs.df > 0), ("out_faint", (rs.df > 0) & ~rs.bright)]:
                fixed = {}
                boot = {}
                for label, h in rs[ms].groupby("mode"):
                    a, b, c = h[["xy", "xx", "yy"]].sum()
                    W = weights[:, h.window.values]
                    t1, t2, t3 = (W @ h[["xy", "xx", "yy"]].values).T
                    with np.errstate(all="ignore"):
                        boot[label] = t1 / np.sqrt(t2 * t3)
                    row = dict(
                        day=day,
                        x=x,
                        y=y,
                        subset=subset,
                        mode=label,
                        n=len(h),
                        terms=h.df.sum(),
                        r=a / np.sqrt(b * c),
                        K=a / h.df.sum(),
                        E1=b / h.df.sum(),
                        E2=c / h.df.sum(),
                    )
                    fixed[label] = row["r"]
                    interval(row, "r", boot[label])
                    sums.append(row)
                diff = dict(
                    day=day,
                    x=x,
                    y=y,
                    subset=subset,
                    mode="next_minus_same",
                    r=fixed["next"] - fixed["same"],
                )
                interval(diff, "r", boot["next"] - boot["same"])
                sums.append(diff)
    for p, items in zip(
        ["attenuation", "finer", "finer_slots", "coverage", "dependence"],
        [atten, sums, slots, cov, noise],
    ):
        save(pd.DataFrame(items), out / (p + ".csv"))


if __name__ == "__main__":
    check()
