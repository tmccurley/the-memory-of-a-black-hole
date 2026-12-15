"""Matched residual energy, smooth transfer and paired conditional inference."""

from extraction import *

T = np.arange(6) - 2.5
X = np.c_[np.ones(6), T, T * T]
P = np.eye(6) - X @ np.linalg.pinv(X)
assert np.allclose(P @ X, 0)
R = 20000


def dot(a, b):
    return np.sum(a * b, axis=1) / 3


def calc(z, sample, fields, pairs, base):
    d = z.day.iloc[0]
    sep = d.startswith("2023")
    n = int(z.loc[z.grid, "window"].max() + 1)
    ct = lambda mask: np.bincount(z.loc[mask, "cell"].astype(int), minlength=6 * n).reshape(n, 6)
    counts = ct(base)
    used = counts.min(1) >= (2 if sep else 4)
    scored = base & z.window.isin(np.where(used)[0])
    z["use_" + sample] = scored
    z["candidate_" + sample] = base
    sub = z[scored]
    w = (
        z[z.grid]
        .groupby("window")[["level", "dominant", "bright", "position", "segment"]]
        .first()
        .reset_index()
    )
    if not sep:
        w["segment"] = np.nan
    assert np.array_equal(w.window, np.arange(n))
    w["day"] = d
    w["sample"] = sample
    w["ok"] = used
    w["eligible"] = counts.sum(1)
    w["min_cell"] = counts.min(1)
    w["ids"] = ct(scored).sum(1)
    w["unit"] = z.unit.iloc[0]
    c = pd.DataFrame(
        dict(
            day=d,
            sample=sample,
            window=np.arange(n * 6) // 6,
            cell=np.arange(n * 6),
            n=ct(scored).ravel(),
            available=counts.ravel(),
        )
    )
    F = {}
    M = {}
    N = {}
    for col in fields:
        g = sub.groupby("cell")[col]
        y = g.mean().where(g.size() == g.count()).reindex(c.index).to_numpy().reshape(n, 6)
        F[col] = y @ P
        M[col] = y - y.mean(1)[:, None] - F[col]
        c[col] = y.ravel()
        c[col + "_res"] = F[col].ravel()
        N[col] = np.full(n, np.nan)
        if col + "_err" in sub:
            q = sub[col + "_err"] ** 2
            v = q.groupby(sub.cell).sum().reindex(c.index) / c.n**2
            N[col] = v.values.reshape(n, 6) @ np.diag(P) / 3
    windows = []
    for x, y in pairs:
        a, b = F[x], F[y]
        h, j = M[x], M[y]
        o = w.copy()
        o["x"] = x
        o["y"] = y
        o["K"] = dot(a, b)
        o["E1"] = dot(a, a)
        o["E2"] = dot(b, b)
        o["formal1"] = N[x]
        o["formal2"] = N[y]
        o["pair_ok"] = np.isfinite(o.K)
        o["r"] = o.K / np.sqrt(o.E1 * o.E2)
        o["fraction"] = o.K / o.K.sum()
        o["smooth_K"] = dot(h, j)
        o["smooth_E1"] = dot(h, h)
        slope = np.full(n, np.nan)
        nt = np.zeros(n, int)
        if not sep:
            for i in np.flatnonzero(o.pair_ok):
                fit = o.pair_ok & ~o.dominant & (abs(o.window - i) >= 4)
                nt[i] = fit.sum()
                if nt[i] >= 2:
                    slope[i] = o.loc[fit, "smooth_K"].sum() / o.loc[fit, "smooth_E1"].sum()
        o["ntrain"] = nt
        o["slope"] = slope
        error = b - slope[:, None] * a
        o["loss"] = dot(error, error)
        windows.append(o)
    return pd.concat(windows), c


def build(z):
    z = z.copy()
    sep = z.day.iloc[0].startswith("2023")
    base = z.grid & z.whole_lw & z.whole_sw & z.short_valid
    if not sep:
        lev = z[z.grid & z.whole_lw & z.long_valid].groupby("cell").long.mean()
        lev = lev.groupby(lev.index // 6).mean()
        start = lev.rolling(8).mean().idxmax() - 7
        assert (z.dominant == z.window.between(start, start + 7)).all()
        assert (z.bright == (z.level > lev.median())).all()
        np.testing.assert_allclose(z.level, z.window.map(lev), atol=1e-10)
        z["position"] = 0
        z["unit"] = "aperture_uJy"
        z["O"] = z.long
        z["O_err"] = z.long_err
        z["O_unc"] = z.long_unc
        z["O_corr"] = z.long_corr
        z["SW"] = z.short
        z["SW_err"] = z.short_err
        z["SW_corr"] = -z.short_corr
        a = z.A_valid
        b = z.B_valid
        o = z.long_valid
        ctl = z.star_valid & z.C1_valid & z.D_valid
        samples = {
            "O": (o, ["O"]),
            "A": (a, ["A"]),
            "B": (b, ["B"]),
            "OA": (o & a, ["O", "A"]),
            "OB": (o & b, ["O", "B"]),
            "OAB": (o & a & b, ["O", "A", "B"]),
            "OAfield": (o & a & ctl, ["O", "A"]),
            "OBfield": (o & b & ctl, ["O", "B"]),
        }
    else:
        valid = z.short_valid & z.long_valid
        samples = {
            "Sep": (valid, ["L23"]),
            "SepField": (valid & z.star_valid & z.R4_valid, ["L23"]),
        }
    windows = []
    cells = []
    for s, (m, ls) in samples.items():
        pairs = [("SW", k) for k in ls]
        if sep:
            pairs += [("star", "L23"), ("SW", "R4"), ("star", "R4"), ("short_unc", "L23")]
        elif len(s) > 1:
            pairs += [("star", k) for k in ls] + [
                (k, h) for k in ["SW", "star"] for h in ["C1", "D"]
            ]
            pairs += [(k, "D") for k in ls] + [("short_unc", k + "_unc") for k in ls]
            pairs += [("SW_corr", k + "_corr") for k in ls]
            for i, x in enumerate(ls):
                for y in ls[i + 1 :]:
                    pairs.extend([(x, y), (x + "_corr", y + "_corr")])
        fields = sorted({k for pair in pairs for k in pair})
        w, c = calc(z, s, fields, pairs, base & m)
        windows.append(w)
        cells.append(c)
    if not sep:
        assert (z.use_O == z.scored).all()
        chk = read(dat / "Stage50_Window_Results.csv")
        chk = chk[chk.day == z.day.iloc[0]]
        for k in ["K", "E1", "E2"]:
            np.testing.assert_allclose(windows[0][k], chk["source_" + k], atol=1e-9)
    return z, pd.concat(windows, ignore_index=True), pd.concat(cells, ignore_index=True)


def interval(row, name, v):
    valid = np.isfinite(v)
    row[name + "_lo"], row[name + "_hi"] = (
        np.percentile(v[valid], [2.5, 97.5]) if valid.any() else [np.nan] * 2
    )
    row[name + "_invalid"] = int((~valid).sum())


def summarize(w):
    rows = []
    diff = []
    for day, d in w.groupby("day"):
        sep = day.startswith("2023")
        n = int(d.window.max()) + 1
        rng = np.random.default_rng(int(day.replace("-", "")) + 51)
        draw = ((rng.integers(n, size=(R, (n + 3) // 4, 1)) + np.arange(4)) % n).reshape(R, -1)[
            :, :n
        ]
        W = (
            np.bincount((draw + n * np.arange(R)[:, None]).ravel(), minlength=R * n)
            .reshape(R, n)
            .astype(float)
        )
        for s, g in d.groupby("sample"):
            h = g.drop_duplicates("window").sort_values("window")
            masks = {"full": np.ones(n, bool)}
            if sep:
                for k in range(1, 5):
                    masks["P%d" % k] = (h.position == k).values
            else:
                outmask = ~h.dominant.values
                bright = h.bright.values.astype(bool)
                masks.update(
                    outside=outmask,
                    dominant=~outmask,
                    faint=~bright,
                    out_faint=outmask & ~bright,
                    out_bright=outmask & bright,
                )
            for name, mask in masks.items():
                ref = {}
                for (x, y), p in g.groupby(["x", "y"], sort=False):
                    p = p.sort_values("window").reset_index(drop=True)
                    use = mask & p.pair_ok.values
                    a = p[use]
                    L = len(a)
                    row = dict(
                        day=day,
                        sample=s,
                        subset=name,
                        x=x,
                        y=y,
                        n=L,
                        ids=a.ids.sum(),
                        positive=(a.K > 0).sum(),
                        unit=p.unit.iloc[0] + "^2",
                    )
                    rows.append(row)
                    if not L:
                        continue
                    K, E, F = a[["K", "E1", "E2"]].sum().values
                    r = K / np.sqrt(E * F)
                    rm = a.loc[a.K.abs().idxmax()]
                    left = a.drop(index=rm.name)
                    row.update(
                        K=K / L,
                        E1=E / L,
                        E2=F / L,
                        r=r,
                        formal1=a.formal1.mean(),
                        formal2=a.formal2.mean(),
                        fast=K / E,
                        slow=a.smooth_K.sum() / a.smooth_E1.sum(),
                        max_slot=rm.window,
                        r_drop=left.K.sum() / np.sqrt(left.E1.sum() * left.E2.sum())
                        if L > 1
                        else np.nan,
                    )
                    A = W[:, use]
                    kv, ev, fv, N = (A @ np.c_[a.K, a.E1, a.E2, np.ones(L)]).T
                    with np.errstate(all="ignore"):
                        rv = kv / np.sqrt(ev * fv)
                        gainv = np.full(R, np.nan)
                        if L >= 3:
                            interval(row, "r", rv)
                            interval(row, "K", kv / N)
                        if a.loss.notna().all():
                            gainv = 100 * (1 - A @ a.loss.values / fv)
                            row.update(
                                slope_med=a.slope.median(),
                                loss=a.loss.mean(),
                                delta_loss=a.loss.mean() - F / L,
                                gain=100 * (1 - a.loss.sum() / F),
                            )
                            if L >= 3:
                                interval(row, "gain", gainv)
                        if x == "SW" and y in ("O", "A", "B", "L23"):
                            ref[y] = (r, rv, row.get("gain", np.nan), gainv, use)
                for k, (r, rv, gain, gv, use) in ref.items():
                    for key in ref:
                        if (k, key) not in [("A", "O"), ("B", "O"), ("A", "B")]:
                            continue
                        rr, rrv, g0, g0v, u = ref[key]
                        assert (u == use).all()
                        rec = dict(
                            day=day,
                            sample=s,
                            subset=name,
                            contrast=k + "-" + key,
                            n=use.sum(),
                            dr=r - rr,
                            dgain=gain - g0,
                        )
                        if use.sum() >= 3:
                            interval(rec, "dr", rv - rrv)
                            interval(rec, "dgain", gv - g0v)
                        diff.append(rec)
    save(pd.DataFrame(rows), out / "summary.csv")
    save(pd.DataFrame(diff), out / "paired.csv")


def run():
    from sep import september

    series = []
    windows = []
    cells = []
    for day, z in list(extract().groupby("day")) + [("2023-09-22", september())]:
        q, w, c = build(z)
        series.append(q)
        windows.append(w)
        cells.append(c)
    W = pd.concat(windows, ignore_index=True)
    save(pd.concat(series, ignore_index=True), root / "Stage51_Light_Curves.csv")
    save(W, root / "Stage51_Window_Results.csv")
    save(pd.concat(cells, ignore_index=True), out / "cells.csv")
    summarize(W)


if __name__ == "__main__":
    run()
