"""Information in the entire simulated S record before compression.
Fitted nuisance quantities treated as known constants under both laws.
"""

from time_test import get, setup, O
from scipy.linalg import eigvalsh
from scipy.fft import irfft
from scipy.optimize import brentq
from scipy.special import xlogy
import pandas as pd
import numpy as np


def cov(z, scale, idx, err, m):
    # Row i of the scaled circular convolution on the padded grid
    h = irfft(z, n=m)
    A = np.empty((len(idx), m))
    for j in range(0, len(idx), 128):
        A[j : j + 128] = h[(idx[j : j + 128, None] - np.arange(m)) % m] * scale
    C = A @ A.T
    C[np.diag_indices_from(C)] += err**2
    return C


def eig(x, s, sub=3):
    m, idx, v, scale, err, base, extra, w, s2, n2 = setup(x, s, sub=sub)
    mask = np.isfinite(x.S.to_numpy())
    idx = idx[mask]
    err = err[mask]
    c = cov(base, scale, idx, err, m)
    d = cov(base + extra, scale, idx, err, m)
    u = np.cumsum(mask) - 1
    a, b, f = u[:-8][v], u[4:-4][v], u[8:][v]
    var = c[a, a] + 4 * c[b, b] + c[f, f] + 2 * c[a, f] - 4 * (c[a, b] + c[b, f])
    np.testing.assert_allclose(var.mean(), s2 + n2, rtol=2e-9)
    lam = eigvalsh(d, c, check_finite=False)
    assert (lam > 0).all()
    return lam


def info(lam):
    q = lam - 1
    kl = 0.5 * np.sum(q - np.log1p(q))
    h2 = -np.expm1(np.sum(0.25 * np.log(lam) - 0.5 * np.log1p(q / 2)))

    def div(p):
        return xlogy(p, p / 0.05) + xlogy(1 - p, (1 - p) / 0.95) - kl

    upper = brentq(div, 0.05, 1) if div(1) > 0 else 1
    return dict(n=len(lam), min_ratio=lam.min(), max_ratio=lam.max(), KL=kl, H2=h2, power_cap=upper)


def oracle(lam, rng, n=40000):
    # Null and alternative use common random normals. The two halves are independent.
    out = np.zeros((2 * n, 2))
    t = np.stack([1 - 1 / lam, lam - 1], axis=1)
    for i in range(0, 2 * n, 250):
        out[i : i + 250] = 0.5 * (rng.normal(size=(250, len(lam))) ** 2 @ t - np.log(lam).sum())
    th = np.quantile(out[:n, 0], 0.95)
    z = out[n:]
    return dict(
        nsim=n,
        cut=th,
        fp=(z[:, 0] > th).mean(),
        power=(z[:, 1] > th).mean(),
        llr1=z[:, 1].mean(),
        llr1_se=z[:, 1].std() / np.sqrt(n),
    )


if __name__ == "__main__":
    rng = np.random.default_rng(21049551)
    rows = []
    evals = []
    for scenario in ["local_M32", "flat_M32", "local_OU"]:
        allvals = []
        for day, x in get().groupby("day"):
            l = eig(x, scenario)
            allvals.append(l)
            evals.append(pd.DataFrame(dict(scenario=scenario, day=day, eigenvalue=l)))
            rows.append(dict(scenario=scenario, day=day, **info(l)))
        l = np.concatenate(allvals)
        rows.append(dict(scenario=scenario, day="all", **info(l), **oracle(l, rng)))
        print(rows[-1], flush=True)
    pd.concat(evals).to_csv(O / "eigenvalues.csv", index=False)
    pd.DataFrame(rows).to_csv(O / "limit.csv", index=False)
