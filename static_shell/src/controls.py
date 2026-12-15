"""Test the two propagation operators on measured backgrounds and re-estimate one flux transfer."""

import numpy as np
import pandas as pd
from scipy.special import ndtr
from time_test import O, get, image_table


def pulse(t, table):
    # Gaussian FWHM 141.29 s. Integrate the actual delayed copies over nominal ten-read intervals.
    indices = np.arange(1, 10)
    dt = 1.65624
    x = t[:, None] + dt * (indices[None, :] - 5) - 240
    out = np.zeros((2, len(t)))
    for p in table.itertuples():
        z = (x - p.delay_s) / 60
        v = np.sqrt(2 * np.pi) * 60 / dt * (ndtr(z + dt / 120) - ndtr(z - dt / 120))
        intensity = p.rel * (v @ (indices * (10 - indices) / 165))
        if p.branch != "return":
            out[0] += intensity
        out[1] += intensity
    return out


def overlays():
    tab = image_table()
    out = []
    profiles = []
    for day, x in get().groupby("day"):
        for i in range(len(x) // 192):
            z = x.iloc[i * 192 : (i + 1) * 192]
            t = z.sw_mid_s.to_numpy()
            t = t - t[0]
            ok = z[["S", "T", "S_err", "T_err"]].notna().all(axis=1).to_numpy()
            f = pulse(t, tab)
            profiles.append(
                pd.DataFrame(
                    dict(
                        day=day,
                        block=i,
                        local_s=t,
                        keep=ok,
                        t0=z.sw_mid_s.to_numpy(),
                        vacuum=100 * f[0],
                        shell=100 * f[1],
                        difference=100 * (f[1] - f[0]),
                    )
                )
            )
            F = f[:, ok]
            design = np.vander(t[ok] / t.max() - 0.5, 3)
            Q = np.linalg.qr(design)[0]
            v = F - F @ Q @ Q.T
            u = v / np.linalg.norm(v, axis=1)[:, None]
            q = u[1] - u[0]
            q /= np.linalg.norm(q)
            assert np.linalg.norm(q @ design) < 1e-10
            a, b = F @ q
            assert a < 0 < b
            for key in ["S", "T"]:
                base = z[key].to_numpy()[ok]
                e = z[key + "_err"].to_numpy()[ok]
                d = base @ q
                sd = np.linalg.norm(e * q)
                y = base + 100 * F
                r = y @ q
                np.testing.assert_allclose(r, d + 100 * np.array([a, b]), atol=1e-9)
                out.append(
                    dict(
                        day=day,
                        block=i,
                        key=key,
                        n=ok.sum(),
                        base=d,
                        sd=sd,
                        margin0=-100 * a,
                        margin1=100 * b,
                        angle=np.degrees(np.arccos(u[0] @ u[1])),
                        predict=0.5 * (ndtr(-100 * a / sd) + ndtr(100 * b / sd)),
                        peak=np.max(100 * (F[1] - F[0])),
                        vacuum_correct=int(r[0] < 0),
                        shell_correct=int(r[1] > 0),
                        correct=0.5 * ((r[0] < 0).astype(float) + (r[1] > 0).astype(float)),
                    )
                )
    z = pd.DataFrame(out)
    z.to_csv(O / "flare_blocks.csv", index=False)
    pd.concat(profiles).to_csv(O / "flare_profiles.csv", index=False)
    a = z.groupby(["key", "day"]).agg(
        blocks=("n", "size"),
        n=("n", "sum"),
        peak=("peak", "median"),
        median_angle=("angle", "median"),
        pred=("predict", "mean"),
        vac=("vacuum_correct", "sum"),
        shell=("shell_correct", "sum"),
        score=("correct", "mean"),
        med_background=("base", lambda x: np.median(np.abs(x))),
        median_margin=("margin1", "median"),
    )
    a.to_csv(O / "flare_date.csv")
    print(a)
    print(a.groupby("key").mean())


def april():
    # Reconstruct matched slots on the calendar, separately from the original implementation.
    x = get().query('day=="2024-04-07"').copy()
    slots = x[x.grid.eq(True)].groupby("window").first()
    n = len(slots)
    assert (slots.index == np.arange(n)).all()
    e = x[x.grid.eq(True) & x.whole_lw.eq(True) & x.whole_sw.eq(True)].dropna(
        subset=["S", "H", "O"]
    )
    q = np.linalg.qr(np.vander(np.arange(6) - 2.5, 3))[0]
    U = np.zeros((n, 5))
    counts = np.zeros(n, int)
    for ix, a in e.groupby("window"):
        j = int(ix)
        cells = a.groupby("cell")
        if cells.ngroups != 6 or cells.size().min() < 4:
            continue
        raw = cells[["S", "H"]].mean().to_numpy()
        smooth = q @ (q.T @ raw)
        r, l = (raw - smooth).T
        u, v = (smooth - smooth.mean(axis=0)).T
        U[j] = [r @ r, r @ l, l @ l, u @ u, u @ v]
        counts[j] = len(a)
    assert np.array_equal(
        e.window.isin(np.flatnonzero(counts)).to_numpy(), e.take_main.eq(True).to_numpy()
    )
    low = np.flatnonzero(slots.low_train.eq(True) & (counts > 0))
    high = np.flatnonzero(slots.high_test.eq(True) & (counts > 0))
    assert (len(low), len(high), counts[high].sum()) == (25, 16, 532)
    rng = np.random.default_rng(5200 + 20240407)
    start = rng.integers(n, size=(10000, (n + 3) // 4, 1))
    draw = ((start + np.arange(4)) % n).reshape(10000, -1)[:, :n]
    W = np.vstack([np.ones(n), np.stack([(draw == i).sum(1) for i in range(n)], axis=1)])
    with np.errstate(divide="ignore", invalid="ignore"):
        eh, kh, fh, gs, ks = (W[:, high] @ U[high]).T
        gl, kl = (W[:, low] @ U[low, 3:]).T
        supplied = np.zeros(len(W))
        betas = np.full(n, np.nan)
        for j in high:
            tr = low[np.abs(low - j) >= 4]
            wt = W[:, tr]
            g, k = (wt @ U[tr, 3:]).T
            b = np.clip(k / g, 0, None)
            b[(wt > 0).sum(axis=1) < 2] = np.nan
            supplied += np.where(W[:, j] > 0, W[:, j] * U[j, 0] * b, 0)
            betas[j] = b[0]
        d = dict(
            r=kh / np.sqrt(eh * fh),
            fast=kh / eh,
            low_smooth=kl / gl,
            high_smooth=ks / gs,
            transferred=supplied / eh,
            ratio=kh / supplied,
            same_state=(kh / eh) / (ks / gs),
            state=(ks / gs) / (kl / gl),
        )
    rows = []
    for k, v in d.items():
        sample = v[1:]
        ok = np.isfinite(sample)
        l, h = np.quantile(sample[ok], [0.025, 0.975])
        rows.append(dict(key=k, estimate=v[0], low=l, high=h, invalid=(~ok).sum()))
    res = pd.DataFrame(rows)
    res.to_csv(O / "april7.csv", index=False)
    print(res)
    det = pd.DataFrame(U, columns=["res_SS", "res_SH", "res_HH", "smooth_SS", "smooth_SH"])
    det["window"] = range(n)
    det["n"] = counts
    det["beta"] = betas
    det["state"] = np.select(
        [np.isin(range(n), low), np.isin(range(n), high)], ["low", "high"], default="other"
    )
    det.to_csv(O / "april_slots.csv", index=False)


if __name__ == "__main__":
    overlays()
    april()
