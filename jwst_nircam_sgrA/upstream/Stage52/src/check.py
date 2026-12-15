"""Direct cell re-fit checks, moment restrictions, influence and medians."""

from model import *


def extras():
    z = read(root / "Stage52_Light_Curves.csv")
    w = read(out / "windows.csv")
    q = read(out / "windows23.csv")
    assert not z.duplicated(["visit", "segment", "integration_number"]).any()
    assert len(z) == 5356
    old = z[z.day.str.startswith("2024")]
    assert (old.take_main == old.take_radial).all()
    assert (old[old.day == "2024-04-07"].take_main == old[old.day == "2024-04-07"].take_same).all()
    logs = []
    stats = []
    cases = []
    influ = []
    for v in [
        w[w["sample"].isin(["main", "radial", "same", "early", "field", "radii"])],
        q[q["sample"].isin(["dither", "strict", "dfield", "rawpair"])].assign(day="2023-04-13"),
    ]:
        for (day, l), h in v[v.used].groupby(["day", "sample"]):
            d = z[(z.day == day) & z["take_" + l].eq(True)]
            largest = 0
            for num, e in h.groupby("window"):
                cells = d[d.window == num].groupby("cell")
                assert len(cells) == 6 and cells.size().sum() == e.ids.iloc[0]

                def fit(k):
                    s = cells[k].mean().values
                    x = np.arange(6)
                    return s - np.polyval(np.polyfit(x, s, 2), x)

                for rec in e.itertuples():
                    a, b = fit(rec.x), fit(rec.y)
                    val = np.array([a @ b, a @ a, b @ b]) / 3
                    expected = np.array([rec.K, rec.E1, rec.E2])
                    largest = max(largest, np.max(abs(val - expected) / (1 + abs(expected))))
                    np.testing.assert_allclose(val, expected, atol=2e-8, rtol=2e-9)
            logs.append(
                dict(
                    day=day, sample=l, records=len(h), paired=len(d), max_scaled_difference=largest
                )
            )
    save(pd.DataFrame(logs), out / "checks.csv")
    for (day, y), d in w[w["sample"] == "main"].groupby(["day", "y"]):
        weights0 = np.vstack([np.ones(len(d)), weights(len(d), day)])

        def take(mask):
            b = d[d.used & mask]
            k, e, f, m, g, h = (
                weights0[:, b.window]
                @ b[["K", "E1", "E2", "smoothK", "smoothE1", "smoothE2"]].values
            ).T
            return k / e, f / k, m / g, h / m

        with np.errstate(all="ignore"):
            lo, up, sm, sp = take(d.low_train)
            hi, upper, sh, su = take(d.high_test)
            for title, arr in [
                ("low_fast", lo),
                ("low_inverse", up),
                ("high_fast", hi),
                ("high_inverse", upper),
                ("low_smooth", sm),
                ("high_smooth", sh),
                ("fast_moment_gap", lo - upper),
                ("smooth_moment_gap", sm - su),
                ("same_high_fast_smooth", hi / sh),
                ("same_low_fast_smooth", lo / sm),
            ]:
                row = dict(day=day, y=y, quantity=title, value=arr[0])
                ci(row, "cond", arr[1:])
                stats.append(row)
    save(pd.DataFrame(stats), out / "moments.csv")
    b = read(out / "anchor.csv").query("y=='B' and subset=='case41'").b_med.iloc[0]
    for row in w.query(
        "day=='2024-04-07' and window==41 and sample=='early' and y=='B'"
    ).itertuples():
        cases.append(
            dict(
                x=row.x,
                y=row.y,
                n=row.ids,
                r=row.r,
                K=row.K,
                E1=row.E1,
                E2=row.E2,
                fast=row.fast,
                ref_b=b,
                fixed_gain=100 * b * (2 * row.K - b * row.E1) / row.E2,
                refit_b=row.beta,
                refit_gain=row.gain,
            )
        )
    save(pd.DataFrame(cases), out / "case41.csv")
    for (sample, x, y), d in q[q.used & q.higher23].groupby(["sample", "x", "y"]):
        for i in d.segment:
            a = d[d.segment != i]
            k, e, f = a[["K", "E1", "E2"]].sum()
            b = a.beta @ a.E1
            influ.append(
                dict(
                    sample=sample,
                    x=x,
                    y=y,
                    omit=i,
                    n=len(a),
                    r=k / np.sqrt(e * f),
                    fast=k / e,
                    ratio=k / b if b > 0 else np.nan,
                    gain=100 * (1 - a.loss.sum() / f),
                )
            )
    save(pd.DataFrame(influ), out / "omit23.csv")
    # Count flags by pixel pair, independent of subsequent completeness.
    support = []
    for day, u in old.groupby("day"):
        for title, d in [("all", u), (">30", u[u["count"] > 30]), (">35", u[u["count"] > 35])]:
            for k, l in [("A", "U"), ("B", "V"), ("J", "H")]:
                m = d[k].notna()
                support.append(
                    dict(
                        day=day,
                        bin=title,
                        measure=k,
                        n=len(d),
                        accepted=m.sum(),
                        lost_pair=((~m) & (d[l + "_paired"] > 0)).sum(),
                        lost_sat=((~m) & (d[l + "_sat123"] == True)).sum(),
                        with_pair=(d[l + "_paired"] > 0).sum(),
                        paired_and_used=(m & (d[l + "_paired"] > 0)).sum(),
                        first_read=d[l].count(),
                        used_main=d.take_main.eq(True).sum(),
                        first_peak=d[l].max(),
                    )
                )
    save(pd.DataFrame(support), out / "losses.csv")


if __name__ == "__main__":
    extras()
