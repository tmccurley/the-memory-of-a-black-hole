"""Matched cell estimator, response transport and conditional block refits."""

from detector import *

t = np.arange(6) - 2.5
X = np.c_[t**0, t, t**2]
P = np.eye(6) - X @ np.linalg.pinv(X)
N = 10000


def dot(u, v):
    return (u * v).sum(1) / 3


def weights(n, day):
    rng = np.random.default_rng(5200 + int(day.replace("-", "")))
    ix = ((rng.integers(n, size=(N, (n + 3) // 4, 1)) + np.arange(4)) % n).reshape(N, -1)[:, :n]
    return (
        np.bincount((np.arange(N)[:, None] * n + ix).ravel(), minlength=N * n)
        .reshape(N, n)
        .astype(float)
    )


def ci(r, k, v):
    ok = np.isfinite(v)
    r[k + "_invalid"] = len(v) - ok.sum()
    if ok.any():
        r[k + "_lo"], r[k + "_hi"] = np.percentile(v[ok], [2.5, 97.5])


def design(z, label, cols):
    n = int(z[z.grid].window.max() + 1)
    mask = z.grid & z.whole_lw & z.whole_sw & z[cols].notna().all(axis=1)
    if label == "ends":
        mask &= z.segment.isin([1, 4])
    ct = np.bincount(z.loc[mask, "cell"], minlength=n * 6).reshape(n, 6)
    ok = ct.min(1) >= 4
    use = mask & z.window.isin(np.flatnonzero(ok))
    z["take_" + label] = use
    meta = [
        "day",
        "window",
        "dominant",
        "state_count",
        "bin",
        "episode",
        "run",
        "low_train",
        "high_test",
    ]
    h = z[z.grid].groupby("window")[meta[2:]].first().reset_index()
    h["sample"] = label
    h["day"] = z.day.iloc[0]
    h["used"] = ok
    h["min_cell"] = ct.min(1)
    h["ids"] = np.where(ok, ct.sum(1), 0)
    a = z[use]
    c = pd.DataFrame(
        dict(
            day=h.day.iloc[0],
            sample=label,
            cell=np.arange(6 * n),
            window=np.arange(6 * n) // 6,
            eligible=ct.ravel(),
            ids=(ct * ok[:, None]).ravel(),
        )
    )
    g = a.groupby("cell")
    for k in cols:
        val = g[k].mean().reindex(c.index).to_numpy().reshape(n, 6)
        c[k] = val.ravel()
        c[k + "_r"] = (val @ P).ravel()
        if k + "_err" in z:
            v = (a[k + "_err"] ** 2).groupby(a.cell).sum().reindex(c.index) / c.ids**2
            h[k + "_N"] = v.values.reshape(n, 6) @ np.diag(P) / 3
    return h, c


def pair(h, c, x, y):
    a, b = [c[k].values.reshape(-1, 6) for k in [x, y]]
    u, v = a @ P, b @ P
    m = a - a.mean(1)[:, None] - u
    l = b - b.mean(1)[:, None] - v
    w = h[
        [
            "day",
            "window",
            "sample",
            "used",
            "ids",
            "min_cell",
            "bin",
            "state_count",
            "dominant",
            "episode",
            "run",
            "low_train",
            "high_test",
        ]
    ].copy()
    w = w.assign(
        x=x,
        y=y,
        K=dot(u, v),
        E1=dot(u, u),
        E2=dot(v, v),
        smoothK=dot(m, l),
        smoothE1=dot(m, m),
        smoothE2=dot(l, l),
        N1=h.get(x + "_N", np.nan),
        N2=h.get(y + "_N", np.nan),
    )
    w["r"] = w.K / np.sqrt(w.E1 * w.E2)
    w["fast"] = w.K / w.E1
    w["slow"] = w.smoothK / w.smoothE1
    return w


def fitted(w, W, alt=False):
    # Matrix entry [j,i] indicates whether j can train i. Resampling changes each j's weight.
    p = w.window.values
    ep = w.episode.fillna(0).values
    train = (np.abs(p[:, None] - p[None, :]) >= 4) & w.used.values[:, None]
    if alt:
        train &= w.high_test.values[:, None] & (ep[:, None] != ep[None, :])
    else:
        train &= w.low_train.values[:, None]
    a, b = w[["smoothK", "smoothE1"]].fillna(0).values.T
    with np.errstate(all="ignore"):
        counts = (W > 0).astype(float) @ train
        beta = np.maximum(0, ((W * a) @ train) / ((W * b) @ train))
        beta[counts < 2] = np.nan
    return beta, counts


def loss(w, z):
    K, E, F = w[["K", "E1", "E2"]].fillna(0).values.T
    return F - 2 * K * z + E * z**2


def summarise(w, W, do_boot):
    n = len(w)
    w = w.copy()
    b, nt = fitted(w, np.ones((1, n)))
    b = b[0]
    b2, t2 = fitted(w, np.ones((1, n)), True)
    b2 = b2[0]
    w["beta"] = b
    w["n_train"] = nt[0]
    w["beta_other_high"] = b2
    w["n_other_high"] = t2[0]
    w["loss"] = np.where(w.used, loss(w, b), np.nan)
    w["loss_other_high"] = np.where(w.used & w.high_test, loss(w, b2), np.nan)
    w["gain"] = 100 * (1 - w.loss / w.E2)
    w["ratio"] = w.fast / w.beta.where(w.beta > 0)
    w["gain_other_high"] = 100 * (1 - w.loss_other_high / w.E2)
    if do_boot:
        boot, _ = fitted(w, W)
        bb, _ = fitted(w, W, True)
    masks = dict(
        all=w.used,
        low=w.low_train,
        mid=w.bin == "mid",
        high=w.high_test,
        high30_35=w.bin == "high",
        peak=w.bin == "peak",
        outside=~w.dominant,
        case41=(w.window == 41) & (w.day == "2024-04-07"),
        high_no41=w.high_test & ~((w.window == 41) & (w.day == "2024-04-07")),
    )
    for j in w.episode.dropna().unique():
        masks["episode%d" % j] = w.episode == j
        masks["omit%d" % j] = w.high_test & (w.episode != j)
    masks["high_comparable"] = w.high_test & w.beta_other_high.notna()
    rows = []
    for name, mask in masks.items():
        use = (mask & w.used).values
        z = w[use]
        L = len(z)
        row = dict(
            day=w.day.iloc[0],
            sample=w["sample"].iloc[0],
            x=w.x[0],
            y=w.y[0],
            subset=name,
            n=L,
            ids=z.ids.sum(),
            episodes=z.episode.nunique(),
            runs=z.run.nunique(),
            positive=(z.K > 0).sum(),
        )
        rows.append(row)
        if not L:
            continue
        K, E, F, M, G = z[["K", "E1", "E2", "smoothK", "smoothE1"]].sum()
        row.update(
            K=K / L,
            E1=E / L,
            E2=F / L,
            r=K / np.sqrt(E * F),
            slow=M / G,
            fast=K / E,
            N1=z.N1.mean(),
            N2=z.N2.mean(),
            largest_K_fraction=z.K.abs().max() / z.K.abs().sum(),
        )
        if z.beta.notna().all():
            row.update(
                b_med=z.beta.median(),
                effective_b=(z.beta * z.E1).sum() / E,
                ratio=K / (z.beta * z.E1).sum() if (z.beta * z.E1).sum() > 0 else np.nan,
                loss=z.loss.mean(),
                gain=100 * (1 - z.loss.sum() / F),
            )
        if z.loss_other_high.notna().all():
            row.update(
                other_high_gain=100 * (1 - z.loss_other_high.sum() / F),
                other_high_b=z.beta_other_high.median(),
            )
        if not do_boot or name not in [
            "low",
            "high",
            "high_comparable",
            "mid",
            "peak",
            "case41",
            "high_no41",
        ]:
            continue
        with np.errstate(all="ignore"):
            B = W[:, use]
            if name == "case41":
                B = np.ones_like(B)
            k, e, f, m, g = (B @ z[["K", "E1", "E2", "smoothK", "smoothE1"]].values).T
            if name != "case41" and L > 1:
                ci(row, "r", k / np.sqrt(e * f))
                ci(row, "fast", k / e)
                ci(row, "slow", m / g)
                if name == "high":
                    train = w[w.low_train & w.used]
                    kl, el, ml, gl = (
                        W[:, train.window] @ train[["K", "E1", "smoothK", "smoothE1"]].values
                    ).T
                    ci(row, "high_minus_low_smooth", m / g - ml / gl)
            for slope, tag in [(boot, "train"), (bb, "other")]:
                if tag == "other" and "other_high_gain" not in row:
                    continue
                coeff = np.where(B > 0, slope[:, use], 0)
                fit = (B * coeff) @ z.E1.values
                err = f - 2 * (B * coeff) @ z.K.values + (B * coeff**2) @ z.E1.values
                pct = 100 * (1 - err / f)
                ci(row, tag + "_gain", pct)
                if tag == "train":
                    ci(row, "ratio", k / fit)
                    base = pct
                    ci(row, "effective_b", fit / e)
                else:
                    ci(row, "gain_change", pct - base)
    return w, rows


def run(z):
    windows = []
    cells = []
    summary = []
    allz = []
    bins = []
    for day, u in z.groupby("day"):
        z = u.copy().reset_index(drop=True)
        W = weights(z.loc[z.grid, "window"].max() + 1, day)
        sets = {
            "radial": ["S", "H", "O", "U", "V"],
            "main": ["S", "H", "O"],
            "wide": ["S", "H"],
            "radii": ["S", "H", "U", "V", "O", "J"],
            "OB": ["S", "O", "B", "H", "V", "U"],
            "core": ["S", "O", "A", "B", "H", "U", "V"],
            "field": ["S", "T", "H", "F", "D", "O", "C1"],
            "system": ["S", "H", "Sraw", "Hraw", "I", "O"],
        }
        if day == "2024-04-07":
            sets.update(
                same=["S", "H", "O", "X", "Y", "Q", "R", "F"],
                ends=["S", "H", "O", "B", "Q", "R", "Z", "J"],
                early=["S", "H", "O", "B", "Q", "R", "Z", "J"],
                ramp=["S", "H", "J", "Q", "R", "Z"],
            )
        z = z.copy()
        for label, cols in sets.items():
            h, c = design(z, label, cols)
            cells.append(c)
            pairs = [("S", k) for k in cols if k not in ["S", "Sraw", "Hraw", "I", "Z"]]
            if label == "field":
                pairs += [("T", "H"), ("T", "F"), ("T", "O")]
            if label == "system":
                pairs += [("Sraw", "Hraw"), ("I", "H")]
            if label == "radial":
                pairs += [("H", k) for k in ["U", "V", "O"]]
            if label == "radii":
                pairs += [("H", k) for k in ["J", "U", "V", "O"]]
            if label in ["early", "ends", "ramp"]:
                pairs += [("Q", "J"), ("Q", "H"), ("R", "H"), ("Z", "J")]
            if label == "same":
                pairs += [("X", "H"), ("X", "O"), ("X", "F"), ("Y", "H"), ("Q", "H"), ("R", "H")]
            if label in ["early", "ends"]:
                pairs += [("Q", "B"), ("R", "B")]
            for x, y in pairs:
                do = (
                    label
                    in [
                        "main",
                        "radial",
                        "wide",
                        "radii",
                        "field",
                        "OB",
                        "early",
                        "ramp",
                        "same",
                        "ends",
                    ]
                    and x in ["S", "Q", "X"]
                ) or (label == "system" and x != "S")
                w, r = summarise(pair(h, c, x, y), W, do)
                windows.append(w)
                summary += r
        for nm, b in [
            (
                "proxy",
                pd.cut(z["count"], [0, 27, 30, 35, 1e6], labels=["low", "mid", "high", "peak"]),
            ),
            ("slot", z.bin),
        ]:
            for k, a in z.groupby(b, observed=True):
                row = dict(day=day, definition=nm, band=k, n=len(a), slots=a.window.nunique())
                for channel in ["S", "H", "A", "B", "O", "J", "U", "V", "F", "T"]:
                    row[channel] = a[channel].count()
                for channel in ["H", "U", "V"]:
                    row[channel + "_paired"] = (a[channel + "_paired"] > 0).sum()
                    row[channel + "_sat123"] = a[channel + "_sat123"].sum()
                for sample in sets:
                    row["use_" + sample] = a["take_" + sample].sum()
                bins.append(row)
        allz.append(z)
    save(pd.DataFrame(bins), out / "support.csv")
    save(pd.concat(windows, ignore_index=True), out / "windows.csv")
    save(pd.concat(cells, ignore_index=True), out / "cells.csv")
    return pd.concat(allz, ignore_index=True), pd.DataFrame(summary)


if __name__ == "__main__":
    from short import add_short
    from other import add_dither

    a, b = run(add_short(fixed()))
    a, b = add_dither(a, b)
    save(a, root / "Stage52_Light_Curves.csv")
    save(b, root / "Stage52_Results.csv")
