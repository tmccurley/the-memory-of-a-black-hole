"""Illustration only. Independent equal contributions in expected noise-free D4 variance."""

import numpy as np
import pandas as pd
from time_test import get, setup, O
from limit import cov, info
from scipy.linalg import eigvalsh, cholesky
from exact_power import cumulative_table


def moments(x, s):
    m, idx, v, scale, err, base, extra, w, s2, n2 = setup(x, s)
    sel = x.S.notna().to_numpy()
    return tuple(cov(z, scale, idx[sel], err[sel], m) for z in (base, base + extra))


def stencil(good, j):
    pos = np.cumsum(good) - 1
    valid = good[: -2 * j] & good[j:-j] & good[2 * j :]
    return pos[: -2 * j][valid], pos[j:-j][valid], pos[2 * j :][valid]


def ratio(samp, good):
    def p(j):
        a, b, c = stencil(good, j)
        return np.mean((samp[:, a] + samp[:, c] - 2 * samp[:, b]) ** 2, axis=1)

    return p(8) / p(4)


def main():
    rng = np.random.default_rng(401992)
    rows = []
    ls = []
    for day, x in get().groupby("day"):
        v, w = moments(x, "local_M32")
        u, b = moments(x, "local_OU")
        c0 = (v + u) / 2
        c1 = (w + b) / 2
        lam = eigvalsh(c1, c0)
        ls.append(lam)
        L = cholesky(c0, lower=True)
        good = x.S.notna().to_numpy()
        draws = np.concatenate(
            [ratio(rng.normal(size=(200, len(lam))) @ L.T, good) for _ in range(20)]
        )
        q = np.quantile(draws, [0.025, 0.5, 0.975])
        actual = ratio(x.S.to_numpy()[None, good], good)[0]
        rows.append(
            dict(
                day=day,
                observed=actual,
                median=q[1],
                lower=q[0],
                upper=q[2],
                count_lt=(draws < actual).sum(),
                draws=len(draws),
                **info(lam),
            )
        )
        print(rows[-1], flush=True)
    l = np.concatenate(ls)
    p = cumulative_table(l)(1)[2]
    assert abs(p - cumulative_table(l, 3200, 80)(1)[2]) < 1.0e-8
    rows.append(dict(day="all", power=p, **info(l)))
    assert (
        p
        < pd.read_csv(O / "power_curve.csv")
        .query("scenario=='separate' and copies==1")
        .power.iloc[0]
    )
    pd.DataFrame(rows).to_csv(O / "half.csv", index=False)


if __name__ == "__main__":
    main()
