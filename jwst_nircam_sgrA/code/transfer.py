"""Photometric reliability and timing, isolated from the earlier mixed analysis."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.special import ndtr
P=Path(__file__).resolve().parents[1]
I=P/'inputs'
O=P/'outputs'
O.mkdir(exist_ok=True)
def get():
    a = pd.read_csv(I / "Stage52_Light_Curves.csv", low_memory=False, dtype={"visit": str})
    x = a[a.day.str.startswith("2024")].copy()
    assert len(x) == 4900 and not x.duplicated(["visit", "segment", "integration_number"]).any()
    return x



def project(a, Z):
    Q = np.linalg.qr(Z, mode="reduced")[0]
    return a - (a @ Q) @ Q.T


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)



def order():
    z = get()
    V = []
    q = np.array([-4, 5, 5, -5, -5, 4]) / np.sqrt(132)
    Z = np.vander(np.arange(6) - 2.5, 3)
    for (day, i), x in z[z.grid.eq(True) & z.low_train.eq(True)].groupby(["day", "window"]):
        a = x[x.whole_sw.eq(True) & x.whole_lw.eq(True)].dropna(subset=list("SHUOTF"))
        c = a.groupby("cell")
        if c.ngroups != 6 or min(c.size()) < 4:
            continue
        rec = dict(day=day, window=i, ids=len(a))
        for key in "SHUOTF":
            v = c[key].mean().to_numpy()
            var = (a[key + "_err"] ** 2).groupby(a.cell).sum() / c.size() ** 2
            assert a[key + "_err"].notna().all()
            rec[key] = q @ v
            rec[key + "_sigma"] = np.sqrt((q * q) @ var)
            smooth = v - project(v, Z) - v.mean()
            if key == "S":
                short = smooth
            rec[key + "_K"] = short @ smooth
        V.append(rec)
    d = pd.DataFrame(V)
    assert d.ids.sum() == 2394 and len(d) == 72
    rows = []
    for r in d.itertuples():
        sel = d[(d.day == r.day) & ((d.window - r.window).abs() >= 4)]
        for key in "HU":
            beta = max(0, sel[key + "_K"].sum() / sel.S_K.sum())
            z = beta * abs(r.S) / np.hypot(beta * r.S_sigma, getattr(r, key + "_sigma"))
            p = ndtr(z)
            win = 0.5 + 0.5 * np.sign(r.S * getattr(r, key))
            rows.append(
                dict(
                    day=r.day,
                    window=r.window,
                    key=key,
                    ids=r.ids,
                    ntrain=len(sel),
                    slope=beta,
                    margin=z,
                    p=p,
                    win=win,
                    bin="below75" if p < 0.75 else ("75to95" if p < 0.95 else "atleast95"),
                    S=r.S,
                    Y=getattr(r, key),
                    errS=r.S_sigma,
                    errY=getattr(r, key + "_sigma"),
                    SF=int(r.S * r.F > 0),
                    TY=int(getattr(r, key) * r.T > 0),
                )
            )
    b = pd.DataFrame(rows)
    b.to_csv(O / "order_recheck.csv", index=False)
    assert b.query("key=='H'").win.sum() == 62
    g = b.groupby(["key", "bin"]).agg(
        n=("win", "size"),
        wins=("win", "sum"),
        pred=("p", "mean"),
        actual=("win", "mean"),
        ref_control=("SF", "mean"),
        partner_control=("TY", "mean"),
    )
    g.to_csv(O / "order_bins.csv")
    print(g.to_string())
    w = b.groupby(["key", "day"]).agg(
        n=("win", "size"),
        ids=("ids", "sum"),
        wins=("win", "sum"),
        pred=("p", "mean"),
        actual=("win", "mean"),
        ref_control=("SF", "mean"),
        partner_control=("TY", "mean"),
    )
    w.to_csv(O / "order_date.csv")
    print(w.to_string())
    print(w.groupby("key").mean().to_string())



def shifts():
    z = get()
    results = []
    q = np.array([-4.0, 5.0, 5.0, -5.0, -5.0, 4.0]) / np.sqrt(132)
    Z = np.vander(np.arange(6) - 2.5, 3)
    rng = np.random.default_rng(659811)
    blocks = {}
    for day, x in z.groupby("day"):
        x = x.copy()
        n = x.loc[x.grid.eq(True), "window"].nunique()
        rnd = ((rng.integers(0, n, (20000, (n + 3) // 4, 1)) + np.arange(4)) % n).reshape(
            20000, -1
        )[:, :n]
        blocks[day] = np.bincount(
            (rnd + n * np.arange(20000)[:, None]).ravel(), minlength=20000 * n
        ).reshape(20000, n)
        t = x.H_mid.to_numpy()
        h = np.median(np.diff(t))
        ap7 = day.endswith("04-07")
        for k in ["H", "U", "F"]:
            for mark, time in [("std", "sw_mid_s")] + ([("first", "X_mid")] if ap7 else []):
                for off in [-1, 0, 1]:
                    x[k + mark + str(off)] = np.interp(
                        x[time] + h * off, t, x[k], left=np.nan, right=np.nan
                    )
        for i, g in x[x.grid.eq(True) & x.low_train.eq(True)].groupby("window"):
            c = ["SH", "SU", "TH", "SF"] + (["XH", "XU"] if ap7 else [])
            sel = list("SHUOTF") + [
                k + mark + str(off)
                for k in "HUF"
                for mark in (["std", "first"] if ap7 else ["std"])
                for off in [-1, 0, 1]
            ]
            a = g[g.whole_sw.eq(True) & g.whole_lw.eq(True)].dropna(subset=sel)
            grp = a.groupby("cell")
            if grp.ngroups != 6 or min(grp.size()) < 4:
                continue
            for pair in c:
                xx, yy = pair
                mark = "first" if xx == "X" else "std"
                v = grp[xx].mean().values
                u = unit(project(v, Z))
                rec = dict(day=day, window=i, pair=pair, n=len(a))
                for off, k in [(-1, "early"), (0, "aligned"), (1, "late"), (None, "id")]:
                    b = grp[yy + mark + str(off) if off is not None else yy].mean().values
                    rec[k] = u @ unit(project(b, Z))
                    rec["v_" + k] = int((b @ q) * (v @ q) > 0)
                results.append(rec)
    df = pd.DataFrame(results)
    df.to_csv(O / "lags.csv", index=False)
    names = ["early", "aligned", "late", "id"]
    names += ["v_" + s for s in names]
    df["gain"] = df.late - df.aligned
    df["asym"] = df.late - df.early
    df["vote_gain"] = df.v_late - df.v_aligned
    names += ["gain", "asym", "vote_gain"]
    stats = []
    for k, g in df.groupby("pair"):
        r = []
        means = []
        for day, a in g.groupby("day"):
            W = blocks[day][:, a.window.to_numpy()]
            n = W.sum(1)
            mean = a[names].mean().to_numpy()
            bs = (W @ a[names].to_numpy()) / np.where(n > 0, n, np.nan)[:, None]
            means.append(mean)
            r.append(bs)

            def add(day, mean, bs, samp):
                ci = np.nanquantile(bs, [0.025, 0.975], axis=0)
                stats.append(
                    dict(
                        pair=k,
                        day=day,
                        n=len(samp),
                        ids=samp.n.sum(),
                        invalid=np.isnan(bs[:, 0]).sum(),
                        **dict(zip(names, mean)),
                        **{
                            key + "_" + suffix: ci[l, j]
                            for j, key in enumerate(names)
                            for l, suffix in enumerate(["lo", "hi"])
                        },
                    )
                )

            add(day, mean, bs, a)
        add("equal", np.mean(means, axis=0), np.mean(r, axis=0), g)
    v = pd.DataFrame(stats)
    v.to_csv(O / "lags_summary.csv", index=False)
    print(
        v[
            [
                "pair",
                "day",
                "n",
                "ids",
                "early",
                "aligned",
                "late",
                "gain",
                "gain_lo",
                "gain_hi",
                "asym",
                "asym_lo",
                "asym_hi",
                "v_id",
                "v_aligned",
                "v_late",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )



if __name__=='__main__':
    order()
    shifts()
