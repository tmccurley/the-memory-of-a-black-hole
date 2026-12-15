"""Measured simultaneous light curves. The counterfactual reverses six cell labels."""

import numpy as np
import pandas as pd
from pathlib import Path

P = Path(__file__).resolve().parents[1]
I = P / "inputs"
O = P / "outputs"
O.mkdir(exist_ok=True)
C = list("SHUOTF")
pairs = ["SH", "SU", "SO", "SF", "TH"]
X = np.vander(np.arange(6) - 2.5, 3, increasing=True)
J = np.eye(6)[::-1]
D = np.eye(6) - X @ np.linalg.pinv(X)
G = np.array(
    [[1, 0, 0, 0, 0, 0], [0, 0.5, 0.5, 0, 0, 0], [0, 0, 0, 0.5, 0.5, 0], [0, 0, 0, 0, 0, 1]]
)
q = np.array([-4.0, 5.0, 5.0, -5.0, -5.0, 4.0]) / np.sqrt(132)


def coeff(t, t2):
    M = G @ np.column_stack([np.ones(6), t, t2])
    v = np.linalg.svd(M, full_matrices=True)[0][:, -1] @ G
    v *= np.sign(v @ q) / np.linalg.norm(v)
    assert np.max(abs(v @ np.column_stack([np.ones(6), t, t2]))) < 1e-9 and v @ q > 0
    return v


assert np.linalg.matrix_rank(G @ X) == 3 and np.linalg.matrix_rank(X.reshape(3, 2, 3).mean(1)) == 3
assert np.linalg.matrix_rank(np.vstack([X[0], X[1:5].mean(axis=0), X[5]])) == 3
np.testing.assert_allclose(q @ X, 0, atol=1.0e-15)
np.testing.assert_allclose(coeff(X[:, 1], X[:, 2]), q, atol=1.0e-14)
np.testing.assert_allclose(q @ J, -q)
np.testing.assert_allclose(D @ J, J @ D, atol=1.0e-14)


def save(data, name):
    pd.DataFrame(data).to_csv(O / (name + ".csv"), index=False, float_format="%.15g")


def vote(x):
    return 0.5 + 0.5 * np.sign(x)


def measure():
    z = pd.read_csv(
        I / "Stage52_Light_Curves.csv",
        dtype={"visit": str},
        low_memory=False,
        float_precision="round_trip",
    )
    z = z[z.day.str.startswith("2024")].copy()
    assert len(z) == 4900 and not z.duplicated(["visit", "segment", "integration_number"]).any()
    z["eligible"] = (
        z.grid.eq(True) & z.whole_sw.eq(True) & z.whole_lw.eq(True) & z[C].notna().all(axis=1)
    )
    records = []
    cells = []
    coverage = []
    for (day, k), a in z[z.grid.eq(True)].groupby(["day", "window"]):
        g = a[a.eligible].copy()
        g["j"] = g.cell - 6 * k
        counts = np.bincount(g.j, minlength=6)
        assert len(counts) == 6
        state = "low" if a.low_train.iloc[0] else ("high" if a.high_test.iloc[0] else "other")
        assert (
            (state == "low") == ((a.state_count.iloc[0] <= 27) and (not a.dominant.iloc[0]))
        ) and ((state == "high") == (a.state_count.iloc[0] > 30))
        rec = dict(
            day=day,
            window=k,
            state=state,
            dominant=bool(a.dominant.iloc[0]),
            proxy_kDN_s=a.state_count.iloc[0],
            available=len(g),
            min_count=counts.min(),
            used=bool(counts.min() >= 4),
        )
        coverage.append(rec.copy())
        if not rec["used"]:
            continue
        grouped = g.groupby("j")
        series = grouped[C].mean()
        # Midpoints expressed relative to nominal window center, in 120-s units.
        for nm, col in [("sw", "sw_mid_s"), ("lw", "H_mid")]:
            t = (g[col] - 720 * k - 360) / 120
            series[nm + "_t"] = t.groupby(g.j).mean()
            series[nm + "_t2"] = (t * t).groupby(g.j).mean()
            series[nm + "_q"] = coeff(series[nm + "_t"], series[nm + "_t2"])
        series["ids"] = counts
        series["day"] = day
        series["window"] = k
        cells.extend(series.reset_index().to_dict("records"))
        for ch in C:
            x = series[ch].values
            rec[ch + "_q"] = x @ q
            wq = series[("sw" if ch in "ST" else "lw") + "_q"].values
            rec[ch + "_tq"] = x @ wq
            assert np.isclose(
                np.max(np.abs(np.abs(np.fft.rfft(x)) - np.abs(np.fft.rfft(x[::-1])))),
                0,
                atol=1.0e-9,
            )
            np.testing.assert_allclose(
                np.abs(np.fft.rfft(D @ x)), np.abs(np.fft.rfft(J @ D @ x)), atol=1.0e-10
            )
        for ab in pairs:
            x, y = ab
            rec[ab] = vote(rec[x + "_q"] * rec[y + "_q"])
            rec[ab + "_time"] = vote(rec[x + "_tq"] * rec[y + "_tq"])
            u = D @ series[x].values
            v = D @ series[y].values
            rec[ab + "_six"] = vote(v @ ((np.eye(6) - J) @ u))
        records.append(rec)
    cov = pd.DataFrame(coverage)
    s = pd.DataFrame(records)
    subset = z.merge(cov[["day", "window", "used"]], on=["day", "window"], how="left")
    subset["scored"] = subset.eligible & subset.used.eq(True)
    assert subset.scored.sum() == s.available.sum()
    save(
        subset[
            [
                "day",
                "visit",
                "segment",
                "integration_number",
                "window",
                "cell",
                "eligible",
                "scored",
            ]
        ],
        "membership",
    )
    save(cov, "scheduled_windows")
    save(cells, "matched_cells")
    save(s, "order_scores")
    return s, cov


def analyze(s, cov):
    rng = np.random.default_rng(522602)
    nrep = 20000
    cols = pairs + [k + "_time" for k in pairs] + [k + "_six" for k in pairs]
    allpoints = {}
    allrep = {}
    summary = []
    intervals = []
    deletions = []
    balance = []
    for day, c in cov.groupby("day"):
        n = len(c)
        assert list(c.window) == list(range(n))
        a = s[s.day == day]
        draw = ((rng.integers(n, size=(nrep, (n + 3) // 4, 1)) + np.arange(4)) % n).reshape(
            nrep, -1
        )[:, :n]
        W = np.bincount((draw + n * np.arange(nrep)[:, None]).ravel(), minlength=nrep * n).reshape(
            nrep, n
        )
        for state in ["low", "high", "all"]:
            z = a if state == "all" else a[a.state == state]
            u = z[cols].to_numpy()
            v = W[:, z.window.values]
            den = v.sum(axis=1)
            r = (v @ u) / np.where(den, den, np.nan)[:, None]
            allpoints[day, state] = u.mean(axis=0)
            allrep[day, state] = r
            for j, col in enumerate(cols):
                good = r[:, j][np.isfinite(r[:, j])]
                summary.append(
                    dict(
                        day=day,
                        state=state,
                        test=col,
                        n=len(z),
                        ids=z.available.sum(),
                        correct=u[:, j].sum(),
                        accuracy=u[:, j].mean(),
                        low=np.quantile(good, 0.025),
                        high=np.quantile(good, 0.975),
                        invalid=nrep - len(good),
                    )
                )
            x = np.sign(z.S_q.to_numpy())
            y = np.sign(z.H_q.to_numpy())
            m = vote(x[:, None] * y[None, :])
            off = ~np.eye(len(x), dtype=bool)
            balance.append(
                dict(
                    day=day,
                    state=state,
                    n=len(z),
                    S_positive=(x > 0).mean(),
                    H_positive=(y > 0).mean(),
                    matched=np.diag(m).mean(),
                    off_diagonal=m[off].mean(),
                    sign_independent=m.mean(),
                )
            )
    days = sorted(s.day.unique())
    for state in ["low", "high", "all"]:
        z = np.array([allpoints[d, state] for d in days])
        x = z.mean(0)
        y = np.mean([allrep[d, state] for d in days], axis=0)
        for drop in range(3):
            deletions.append(
                dict(
                    state=state,
                    excluded=days[drop],
                    **dict(zip(cols, np.delete(z, drop, axis=0).mean(0))),
                )
            )
        for test, v, t in (
            [(k, x[j], y[:, j]) for j, k in enumerate(cols)]
            + [("SH-half", x[0] - 0.5, y[:, 0] - 0.5)]
            + [
                ("SH-" + k, x[0] - x[cols.index(k)], y[:, 0] - y[:, cols.index(k)])
                for k in ["SF", "TH", "SU", "SO", "SH_six", "SH_time"]
            ]
        ):
            good = t[np.isfinite(t)]
            lo, hi = np.quantile(good, [0.025, 0.975])
            intervals.append(
                dict(
                    state=state,
                    test=test,
                    equal_date=v,
                    low=lo,
                    high=hi,
                    undefined=nrep - len(good),
                    lower_family=np.quantile(good, 0.05 / 3)
                    if state == "low" and test in ["SH-half", "SH-SF", "SH-TH"]
                    else np.nan,
                )
            )
    save(summary, "by_date")
    save(intervals, "paired_blocks")
    save(deletions, "leave_one_date")
    save(balance, "sign_balance")
    print(pd.DataFrame(summary).query("test=='SH'").to_string(index=False))
    print(pd.DataFrame(intervals).query("state=='low'").round(4).to_string(index=False))
    print(pd.DataFrame(balance).query("state=='low'").round(4).to_string(index=False))


if __name__ == "__main__":
    analyze(*measure())
