"""Check rays by a second integration, and examine the angle at which two images merge."""

from rays import *
from scipy.integrate import quad as adapt
from scipy.interpolate import CubicSpline


def check():
    q = pd.read_csv(O / "images.csv").query("radius==9 and angle==90")
    assert (q.weight > 0).all()
    # Independent quadrature, radius expressed as inverse distance to infinity.
    # Use cubic interpolation of dense ODE values, turning root from a bracket.
    rgrid = np.linspace(4, R, 6001)
    af, bf = [CubicSpline(rgrid, val) for val in met(rgrid)]

    def travel(row):
        b = row.b
        rs = 9 * M
        phi = adapt(
            lambda u: b / np.sqrt(1 - (1 - 2 * M * u) * (b * u) ** 2), 0, 1 / rs, epsabs=2e-11
        )[0]
        dt = adapt(
            lambda u: (
                (1 / np.sqrt(1 - (1 - 2 * M * u) * (b * u) ** 2) - 1) / u**2 / (1 - 2 * M * u)
            ),
            0,
            1 / rs,
            epsabs=1.0e-9,
        )[0]
        if row.branch == "direct":
            return phi, dt
        mu, c, right = (1, k, 4) if row.branch == "return" else (M, 1, rs)
        r0 = brentq(lambda r: r / np.sqrt(1 - 2 * mu / r) / c - b, 3 * mu, right, xtol=1e-14)

        def f(x, j):
            r = r0 + x * x
            h = np.sqrt((r * r + r0 * r + r0 * r0 - c * c * b * b) / r**3)
            return 2 / h * (b * c / r**2 if j == 0 else 1 / (c * (1 - 2 * mu / r)))

        def g(r, j):
            A, B = (float(af(r)), float(bf(r))) if r < R else (1 - 2 * M / r, 1)
            return B * (b / r**2 if j == 0 else 1 / A) / np.sqrt(1 - A * (b / r) ** 2)

        out = []
        for j in range(2):
            v = adapt(f, 0, np.sqrt(right - r0), args=(j,), epsabs=1e-10, epsrel=1e-11)[0]
            if right == 4:
                v += adapt(g, 4, rs, points=[R, 3 * M], args=(j,), epsabs=1e-10, epsrel=1e-11)[0]
            out.append(2 * v)
        return phi + out[0], dt + out[1]

    res = []
    for row in q[q.rel > 1.0e-5].itertuples():
        a, t = travel(row)
        res.append(
            dict(
                order=row.order,
                side=row.side,
                error_phi=a - row.phi,
                error_T_s=tc * (t - row.T),
                weight=row.rel,
            )
        )
    check = pd.DataFrame(res)
    print(check)
    assert check.error_T_s.abs().max() < 1.0e-4 and check.error_phi.abs().max() < 1.0e-6
    check.to_csv(O / "independent_paths.csv", index=False)


def folding():
    grid = []
    summary = []
    crit = 720.0 - np.degrees(images(limit=1).minimum.iloc[0])
    print("critical", crit)
    for deg in [60, 75, 90, 100, 110, 115, 118, 119, 119.5, 119.68, 120, 121, 125, 130]:
        x = images(deg=deg, limit=5)
        z = x[(x.branch == "return") & (x.order == 3)]
        grid.append(
            dict(
                angle=deg,
                beta_fold=crit,
                pair=z.rel.sum(),
                first=z.delay_s.min(),
                last=z.delay_s.max(),
                through5=x[x.branch == "return"].rel.sum(),
            )
        )
    pd.DataFrame(grid).to_csv(O / "angular.csv", index=False)
    print(pd.DataFrame(grid).round(6))
    # Total per solid angle averaged on finite azimuthal strips, at fixed radius.
    # Cancellation of the caustic singularity by integrating over b in observer transfer.
    # Source strip uniform per unit solid angle; no assertion of simultaneity of its patches.
    for center in [90, crit, 120]:
        for half in [1, 5, 10]:
            lo, hi = center - half, center + half
            r = 9 * M
            a, b = [images(deg=u, limit=3) for u in [lo, hi]]

            def cosalpha(x):
                return (1 if x.branch == "direct" else -1) * np.sqrt(
                    1 - (x.b / r) ** 2 * (1 - 2 * M / r)
                )

            direct = cosalpha(a.iloc[0]) - cosalpha(b.iloc[0])
            ret = 0
            for side in ["inner", "outer"]:

                def edge(d):
                    j = d[(d.side == side) & (d.order == 3)]
                    if len(j):
                        return cosalpha(j.iloc[0])
                    return -np.sqrt(1 - (d.bmin.iloc[0] / r) ** 2 * (1 - 2 * M / r))

                ret += abs(edge(a) - edge(b))
            summary.append(dict(center=center, half=half, relative_energy=ret / direct))
    print(pd.DataFrame(summary))
    pd.DataFrame(summary).to_csv(O / "strips.csv", index=False)
    # Prediction across radius for the triplet onset, at phi=4pi-beta
    rows = []
    for r in np.arange(6, 12.001, 0.25):
        v = images(Rs=r, limit=4)
        s = v[(v.branch == "return") & (v.order == 3)]
        rows.append(
            dict(
                radius=r,
                minphi=v.minimum.iloc[0],
                critical_angle=720 - np.degrees(v.minimum.iloc[0]),
                inclination_at_first_crossing=630 - np.degrees(v.minimum.iloc[0]),
                delay1=s.delay_s.min(),
                delay2=s.delay_s.max(),
                pair=s.rel.sum(),
            )
        )
    pd.DataFrame(rows).to_csv(O / "fold.csv", index=False)


def inverse():
    from time_test import get, weights, clock, image_table, D

    x = get()
    tab = image_table()
    stuff = []
    rows = []
    for day, y in x.groupby("day"):
        h, _ = clock(y, "sw_mid_s")
        # One explicit completion. Zero here means the subtracted reference, not no light.
        a = np.nan_to_num(y.S.to_numpy(), nan=0.0)
        good = np.isfinite(y.S.to_numpy())
        curved = np.isfinite(D(y.S.to_numpy()))
        u = []
        for L in [0, 1]:
            pre = np.zeros(len(y))
            for r in tab[tab.order > 0].itertuples():
                j = r.delay_s / h
                l = int(j)
                rwt = r.rel * (L if r.branch == "return" else 1)
                pre[l] += rwt * (1 + l - j)
                pre[l + 1] += rwt * (j - l)

            def apply(p):
                return np.convolve(p, pre)[: len(p)]

            v = a.copy()
            for _ in range(16):
                v = a - apply(v)
            assert np.max(abs(v + apply(v) - a)) < 1e-9
            u.append(v)
        rms = lambda q: np.mean(q * q) ** 0.5
        stuff.append(
            dict(
                day=day,
                observed=good.sum(),
                diff_rms=rms((u[1] - u[0])[good]),
                ratio=rms((u[1] - u[0])[good]) / rms(a[good]),
                curvature_ratio=rms((D(u[0]) - D(u[1]))[curved]) / rms(D(a)[curved]),
                norm_cap=tab.query("order>0").rel.sum(),
                norm_diff=tab.query('branch=="return"').rel.sum(),
            )
        )
        rows.append(
            pd.DataFrame(
                dict(
                    day=day,
                    t_s=y.sw_mid_s,
                    available=good,
                    S_filled=a,
                    driver_vacuum=u[0],
                    driver_shell=u[1],
                )
            )
        )
    pd.concat(rows).to_csv(O / "constructed_drivers.csv", index=False)
    pd.DataFrame(stuff).to_csv(O / "inverse.csv", index=False)
    print(pd.DataFrame(stuff).to_string(index=False))


if __name__ == "__main__":
    I = P / "inputs"
    check()
    folding()
    inverse()
