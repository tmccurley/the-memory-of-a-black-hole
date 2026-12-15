"""Response, selection and time filter sensitivity. No timing optimization."""

from model import *


def timing(z, stamp):
    # Continuous piecewise linear driver, used only for this conditional calculation.
    live = z.S.notna()
    t = z.loc[live, "sw_mid_s"].values
    f = z.loc[live, "S"].values

    def convolve(mid, dt, weights):
        # 8 midpoint panels per consecutive read interval
        sub = (np.arange(8) + 0.5) / 8
        loc = (np.arange(len(weights))[:, None] + sub[None, :] - len(weights) / 2) * dt
        time = mid.values[:, None, None] + loc
        values = np.interp(time, t, f, left=np.nan, right=np.nan)
        left = np.clip(np.searchsorted(t, time), 1, len(t) - 1)
        values[(t[left] - t[left - 1]) > 75] = np.nan
        return values.mean(2) @ weights

    h = 1.65624
    a = np.arange(1, 10) * (10 - np.arange(1, 10))
    z = z.copy()
    z["simS"] = convolve(z.sw_mid_s + 0.5 * h, h, a / a.sum())
    z["boxS"] = convolve(z.sw_mid_s + 0.5 * h, h, np.ones(9) / 9)
    for tau in [0, 20, 40]:
        z[f"simH{tau}"] = convolve(z.H_mid - tau, h, np.ones(1))
        z[f"simB{tau}"] = convolve(z.lw_mid_s + 0.5 * h - tau, h, np.ones(2) / 2)
    h0 = "B" if stamp == "OB" else "H"
    fields = ["S", h0, "O", "simS", "boxS"] + [f"sim{h0}{d}" for d in [0, 20, 40]]
    w, c = design(z, "clock", fields)
    zc = []
    for x, y in [("S", h0)] + [
        (key, f"sim{h0}{d}") for key in ["simS", "boxS"] for d in [0, 20, 40]
    ]:
        v = pair(w, c, x, y)
        _, q = summarise(v, None, False)
        for a in q:
            if a["subset"] in ["low", "high", "case41", "peak"]:
                a.update(target=h0, origin="measured" if x == "S" else "unit_driver")
                zc.append(a)
    return zc


def check():
    z = read(root / "Stage52_Light_Curves.csv")
    w = read(out / "windows.csv")
    t = []
    r = []
    cal = []
    control = []
    q = []
    unc = []
    for day, d in z[z.day.str.startswith("2024")].groupby("day"):
        d = d.reset_index(drop=True)
        for k in ["grid", "whole_lw", "whole_sw", "dominant", "low_train", "high_test"]:
            d[k] = d[k].eq(True)
        for stamp in ["main", "OB"]:
            t.extend(timing(d, stamp))
        base = w[(w.day == day) & (w["sample"] == "main") & (w.y == "H")].reset_index(drop=True)
        W = weights(len(base), day)
        for sy in ["H", "O"]:
            org = w[(w.day == day) & (w["sample"] == "main") & (w.y == sy)].reset_index(drop=True)
            for how in ["original", "minus1", "plus1", "short_rank", "drop_max", "drop41"]:
                p = org.copy()
                if how in ["minus1", "plus1"]:
                    offset = 1 if how == "plus1" else -1
                    p.low_train = (p.state_count <= 27 + offset) & ~p.dominant
                    p.high_test = p.state_count > 30 + offset
                if how == "short_rank":
                    lev = d[d.grid].groupby("window").S.median()
                    p.high_test = p.window.isin(lev.nlargest(int(org.high_test.sum())).index)
                    p.low_train = (
                        p.window.isin(lev[~p.dominant].nsmallest(int(org.low_train.sum())).index)
                        & ~p.high_test
                    )
                if how == "drop_max":
                    p.loc[p.loc[p.high_test, "K"].abs().idxmax(), "high_test"] = False
                if how == "drop41" and day == "2024-04-07":
                    p.loc[p.window == 41, "high_test"] = False
                # Sensitivity re-estimates only the low training model.
                beta, _ = fitted(p, np.ones((1, len(p))))
                use = p.used & p.high_test
                a = p[use]
                u = beta[0][use]
                f = a.E2.sum()
                e = a.E1.sum()
                k = a.K.sum()
                r.append(
                    dict(
                        day=day,
                        y=sy,
                        test=how,
                        n=len(a),
                        low=(p.low_train & p.used).sum(),
                        r=k / np.sqrt(e * f),
                        ratio=k / (u @ a.E1),
                        gain=100 * (2 * (u @ a.K) - (u * u) @ a.E1) / f,
                        slow=a.smoothK.sum() / a.smoothE1.sum(),
                        fast=k / e,
                    )
                )
            # Formal contamination sensitivity if short-axis noise were independent and known.
            for name, idx in [("low", org.low_train), ("high", org.high_test)]:
                j = org[org.used & idx]
                unc.append(
                    dict(
                        day=day,
                        y=sy,
                        subset=name,
                        n=len(j),
                        formal_fraction=j.N1.sum() / j.E1.sum(),
                        fast=j.K.sum() / j.E1.sum(),
                        adjusted=j.K.sum() / (j.E1.sum() - j.N1.sum()),
                        long_fraction=j.N2.sum() / j.E2.sum(),
                    )
                )
        for sample, ys in [
            ("main", ["H", "O"]),
            ("radial", ["H", "U", "V", "O"]),
            ("radii", ["H", "J", "U", "V", "O"]),
            ("field", ["H", "F", "O"]),
        ]:
            ref = None
            for k in ys:
                p = w[
                    (w.day == day) & (w["sample"] == sample) & (w.x == "S") & (w.y == k)
                ].reset_index(drop=True)
                both = []
                for mask in [p.low_train, p.high_test]:
                    h = p[p.used & mask]
                    A = np.r_[np.ones((1, len(p))), W][:, h.index]
                    K, E, M, G = (A @ h[["K", "E1", "smoothK", "smoothE1"]].values).T
                    with np.errstate(all="ignore"):
                        both.append((K / E, M / G))
                if ref is None:
                    ref = both
                for idx, label in enumerate(["fast", "smooth"]):
                    with np.errstate(all="ignore"):
                        v = both[1][idx] / both[0][idx]
                        rr = v / (ref[1][idx] / ref[0][idx])
                        row = dict(
                            day=day,
                            sample=sample,
                            scale=label,
                            y=k,
                            low=both[0][idx][0],
                            high=both[1][idx][0],
                            high_low=v[0],
                            relative_to_H=rr[0],
                        )
                        ci(row, "high_low", v[1:])
                        ci(row, "relative", rr[1:])
                        cal.append(row)
        for label in ["main", "field", "radii", "OB", "core", "wide", "same", "early", "ramp"]:
            if "take_" + label not in d:
                continue
            if d["take_" + label].isna().all():
                continue
            for k, m in [
                ("low", d.low_train.eq(True)),
                ("high", d.high_test.eq(True)),
                ("case41", (day == "2024-04-07") & (d.window == 41)),
            ]:
                a = d[m & d["take_" + label].eq(True)]
                q.append(
                    dict(
                        day=day,
                        sample=label,
                        state=k,
                        n=len(a),
                        slots=a.window.nunique(),
                        peak_count=a["count"].max(),
                        first=a.integration_number.min(),
                        last=a.integration_number.max(),
                    )
                )
        # Distinguish sensitivity to training choices from independent replication.
        for lab in ["main", "field"]:
            m = w[
                (w.day == day)
                & (w["sample"] == lab)
                & (w.x == "S")
                & (w.y == "H")
                & w.used
                & w.high_test
            ]
            for f in [0.8, 1, 1.2]:
                # The assumed true high-state measurement is multiplied by f, leaving training fixed.
                delta = f**2 * m.E2 - 2 * f * m.beta * m.K + m.beta**2 * m.E1
                control.append(
                    dict(
                        day=day,
                        sample=lab,
                        scale_high=f,
                        ratio=f * m.K.sum() / (m.beta @ m.E1),
                        gain=100 * (1 - delta.sum() / (f * f * m.E2.sum())),
                    )
                )
    for name, rows in [
        ("timing", t),
        ("selection", r),
        ("relative", cal),
        ("quality", q),
        ("gain_stress", control),
        ("noise", unc),
    ]:
        save(pd.DataFrame(rows), out / (name + ".csv"))


if __name__ == "__main__":
    check()
