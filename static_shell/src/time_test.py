"""Fixed geometry, real time series and conditional injection power. No fitted delays."""

from pathlib import Path
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.fft import rfft, irfft, rfftfreq, next_fast_len

P = Path(__file__).resolve().parents[1]
I = P / "inputs"
O = P / "results"


def get():
    a = pd.read_csv(I / "Stage52_Light_Curves.csv", low_memory=False, dtype={"visit": str})
    x = a[a.day.str.startswith("2024")].copy()
    assert len(x) == 4900 and not x.duplicated(["visit", "segment", "integration_number"]).any()
    return x


def clock(x, nm):
    t = x[nm].to_numpy()
    dt = (t[-1] - t[0]) / (len(t) - 1)
    err = max(abs(t - t[0] - dt * np.arange(len(t))))
    assert err < 0.05
    return dt, err


def D(z):
    return z[..., 8:] + z[..., :-8] - 2 * z[..., 4:-4]


def image_table():
    v = pd.read_csv(O / "images.csv")
    return v[(v.radius == 9) & (v.angle == 90)]


def weights(dt, what="return"):
    tab = image_table()
    t = tab[(tab.branch == what) & (tab.order <= 5)]
    a = {}
    for s, r in zip(t.delay_s / dt, t.rel / t.rel.sum()):
        l = int(s)
        a[l] = a.get(l, 0) + r * (1 - s + l)
        a[l + 1] = a.get(l + 1, 0) + r * (s - l)
    return a


def component(x, l, keep):
    a = np.flatnonzero(keep[l:] & keep[:-l])
    u = x[..., a]
    v = x[..., a + l]
    return 2 * np.sum(u * v, -1) / (np.sum(u * u, -1) + np.sum(v * v, -1)), len(a)


def score(x, w, keep):
    return sum(r * component(x, l, keep)[0] for l, r in w.items())


def measure(z):
    tally = []
    parts = []
    profiles = []
    for day, x in z.groupby("day"):
        for nm in ["S", "S_quiet", "H", "U", "T", "F"]:
            key = nm[0]
            t = "sw_mid_s" if key in "ST" else "H_mid"
            dt, err = clock(x, t)
            y = x[key].to_numpy().copy()
            if nm == "S_quiet":
                y[x.dominant.eq(True).to_numpy()] = np.nan
            v = D(y)
            keep = np.isfinite(v)
            rec = dict(
                day=day,
                key=nm,
                dt=dt,
                max_error_s=err,
                n=np.isfinite(y).sum(),
                nD=keep.sum(),
                D_rms=np.nanmean(v * v) ** 0.5,
            )
            for b in ["return", "outer"]:
                w = weights(dt, b)
                rec[b] = score(v, w, keep)
                for lag, r in w.items():
                    val, n = component(v, lag, keep)
                    parts.append(
                        dict(
                            day=day,
                            key=nm,
                            family=b,
                            lag=lag,
                            seconds=lag * dt,
                            weight=r,
                            pairs=n,
                            value=val,
                        )
                    )
            tally.append(rec)
            for lag in range(1, 121):
                val, n = component(v, lag, keep)
                profiles.append(dict(day=day, key=nm, lag=lag, seconds=dt * lag, value=val, n=n))
    t = pd.DataFrame(tally)
    for filename, data in [("measurements", t), ("components", parts), ("acf", profiles)]:
        pd.DataFrame(data).to_csv(O / (filename + ".csv"), index=False)
    print(t[["day", "key", "n", "nD", "return", "outer"]].to_string(index=False))
    res = []
    for key, g in t.groupby("key"):
        for date in ["none"] + list(g.day):
            rows = g[g.day != date]
            res.append(dict(key=key, drop=date, ret=rows["return"].mean(), outer=rows.outer.mean()))
    pd.DataFrame(res).to_csv(O / "date_checks.csv", index=False)
    print(pd.DataFrame(res).query("drop=='none'"))
    return t[t.key == "S"]["return"].mean()


def setup(x, scenario, sub=3):
    n = len(x)
    dt, _ = clock(x, "sw_mid_s")
    h = dt / sub
    # Nominal equal-weight ten-read slope response to nine increments
    size = next_fast_len(int(np.ceil((n * dt + 15000) / h)), real=True)
    i0 = round(10000 / h)
    index = i0 + np.arange(n) * sub
    t = (np.arange(size) - i0) * h
    f = rfftfreq(size, h)
    a = np.arange(1.0, 10.0)
    wa = a * (10 - a) / 165
    W = np.sinc(f * 1.65624) * (np.cos(2 * np.pi * np.outer(f, (a - 5) * 1.65624)) @ wa)
    # continuous spectral filter at the oversampled Fourier frequencies
    k = 1 if "OU" in scenario else 2
    v0 = W / (1 + 2j * np.pi * f * 600) ** k
    g0 = 0.0
    g1 = 0.0
    for r in image_table().itertuples():
        pulse = r.rel * np.exp(-2j * np.pi * f * r.delay_s)
        if r.branch == "return":
            g1 += pulse
        else:
            g0 += pulse
    sv = x.S.to_numpy()
    err = x.S_err.to_numpy()
    valid = np.isfinite(D(sv))
    assert np.isfinite(err[np.isfinite(sv)]).all()
    err = np.nan_to_num(err, nan=0.0)
    noise = err[8:] ** 2 + err[:-8] ** 2 + 4 * err[4:-4] ** 2
    sig2 = D(sv) ** 2 - noise
    s2 = np.nanmean(sig2)
    assert s2 > 0
    smooth = lambda a: gaussian_filter1d(a, 300 / dt)
    power = smooth(np.nan_to_num(sig2)) / smooth(valid.astype(float))
    env = np.interp(t, np.arange(4, n - 4) * dt, np.maximum(power / s2, 0.05), left=1, right=1)
    if "flat" in scenario:
        env[:] = 1.0
    # Expected energy with locally scaled Gaussian innovations via convolution of variances.
    gD = 2 * np.cos(2 * np.pi * f * 4 * dt) - 2
    ps = irfft(v0 * g0 * gD, n=size)
    factor = np.sqrt(s2 / irfft(rfft(ps * ps) * rfft(env), n=size)[index[4:-4]][valid].mean())
    return (
        size,
        index,
        valid,
        np.sqrt(env),
        err,
        v0 * g0 * factor,
        v0 * g1 * factor,
        weights(dt),
        s2,
        noise[valid].mean(),
    )


def simulate(z, obs):
    stats = []
    totals = []
    scaling = []
    cross = []
    factors = [0, 1, 3, 10, 20]
    N = 4000
    rng = np.random.default_rng(145219)
    for sn in ["local_M32", "flat_M32", "local_OU"]:
        distr = np.zeros((N, len(factors)))
        for day, x in z.groupby("day"):
            m, idx, v, scale, err, base, extra, w, s2, n2 = setup(x, sn)
            ww = np.zeros_like(distr)
            checks = []

            def power_ratio(y, finite):
                # D at twice the matched separation. Valid endpoints at each scale.
                e = y[..., 16:] + y[..., :-16] - 2 * y[..., 8:-8]
                g = finite[16:] & finite[:-16] & finite[8:-8]
                return np.mean(e[..., g] ** 2, axis=-1) / np.mean(D(y)[..., v] ** 2, axis=-1)

            ref = x.S.to_numpy()
            good = np.isfinite(ref)
            actual = power_ratio(ref, good)
            ratios = []
            for i in range(0, N, 50):
                zf = rfft(scale * rng.standard_normal((50, m)))
                raw = irfft(zf * base, n=m)[:, idx] + err * rng.standard_normal((50, len(idx)))
                ratios.extend(power_ratio(raw, good))
                c = D(raw)
                a = D(irfft(zf * extra, n=m)[:, idx])
                checks.append(np.mean(c[:, v] ** 2))
                for j, q in enumerate(factors):
                    ww[i : i + 50, j] = score(c + q * a, w, v)
            low, med, hi = np.quantile(ratios, [0.025, 0.5, 0.975])
            cross.append(
                dict(
                    day=day,
                    scenario=sn,
                    observed=actual,
                    lower=low,
                    median=med,
                    upper=hi,
                    count_lt=np.sum(np.asarray(ratios) < actual),
                    draws=len(ratios),
                )
            )
            distr += ww / 3
            scaling.append(
                dict(
                    scenario=sn,
                    day=day,
                    signal_var=s2,
                    noise_var=n2,
                    model_var=np.mean(checks),
                    target_var=s2 + n2,
                )
            )
        th = np.quantile(distr[: N // 2, 0], 0.95)
        for j, q in enumerate(factors):
            b = distr[N // 2 :, j]
            p = np.mean(b > th)
            se = np.sqrt(p * (1 - p) / len(b))
            # Wilson limits, conditional on threshold
            u = 1.96**2 / len(b)
            cen = (p + u / 2) / (1 + u)
            rad = 1.96 * np.sqrt(p * (1 - p) / len(b) + u / 4 / len(b)) / (1 + u)
            stats.append(
                dict(
                    scenario=sn,
                    factor=q,
                    threshold=th,
                    observed=obs,
                    mean=b.mean(),
                    sd=b.std(ddof=1),
                    p025=np.quantile(b, 0.025),
                    p975=np.quantile(b, 0.975),
                    upper_tail=(1 + np.sum(b >= obs)) / (len(b) + 1),
                    reject=p,
                    mcse=se,
                    wlow=cen - rad,
                    whigh=cen + rad,
                    delta=np.mean(b - distr[N // 2 :, 0]),
                )
            )
        totals.append(
            pd.DataFrame(distr, columns=["factor_" + str(w) for w in factors]).assign(
                scenario=sn, draw=np.arange(N)
            )
        )
        print(sn, flush=True)
    pd.DataFrame(cross).to_csv(O / "scale_check.csv", index=False)
    pd.DataFrame(stats).to_csv(O / "time_power.csv", index=False)
    pd.DataFrame(scaling).to_csv(O / "time_scale.csv", index=False)
    pd.concat(totals).to_csv(O / "time_draws.csv", index=False)
    print(pd.DataFrame(stats).round(4).to_string(index=False))


if __name__ == "__main__":
    z = get()
    obs = measure(z)
    simulate(z, obs)
