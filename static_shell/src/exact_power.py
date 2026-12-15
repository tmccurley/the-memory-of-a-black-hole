"""Fixed-size likelihood power from the characteristic function of the log likelihood.
The models refer to the simulated laws conditional on a given source variance profile.
"""

from time_test import O
import numpy as np
import pandas as pd
from scipy.integrate import simpson
from scipy.optimize import brentq


def cumulative_table(lam, n=1400, T=70.0):
    t = np.linspace(0, T, n + 1)
    shift = -np.log(lam).sum() / 2
    tab = []
    for coef in (1 - 1 / lam, lam - 1):
        # L=c+1/2 sum a_i Z_i^2. Avoid the branch cut by summing individual logs.
        def log_phi(u):
            y = u[:, None] * coef
            return 1j * shift * u - 0.25 * np.log1p(y * y).sum(1) + 0.5j * np.arctan(y).sum(1)

        s = np.concatenate([log_phi(chunk) for chunk in np.array_split(t, 20)])
        # Beyond T, -d log|phi| / d log t is increasing.
        v = (coef * T) ** 2
        slope = 0.5 * np.sum(v / (1 + v))
        tail = max(np.finfo(float).tiny, np.exp(s[-1].real) / (np.pi * slope))
        mean = shift + 0.5 * coef.sum()
        tab.append((s, mean, tail))

    def experiment(copies):
        def survival(x, j):
            g, mu, _ = tab[j]
            val = np.exp(copies * g - 1j * x * t).imag
            val[1:] /= t[1:]
            val[0] = copies * mu - x
            return 0.5 + simpson(val, x=t) / np.pi

        mean = copies * tab[0][1]
        sd = np.sqrt(copies * 0.5 * np.sum((1 - 1 / lam) ** 2))
        cut = brentq(lambda x: survival(x, 0) - 0.05, mean - 2 * sd, mean + 6 * sd, xtol=1e-12)
        return cut, survival(cut, 0), survival(cut, 1), max(z[-1] for z in tab)

    return experiment


def run():
    a = pd.read_csv(O / "eigenvalues.csv")
    b = pd.read_csv(O / "limit.csv").query("day=='all'")
    rows = []
    # Independent product of two local laws. Their generalized spectra concatenate.
    both = a[a.scenario.isin(["local_M32", "local_OU"])].copy()
    both["scenario"] = "separate"
    a = pd.concat([a, both])
    for key, z in a.groupby("scenario", sort=False):
        lam = z.eigenvalue.to_numpy()
        mc = b[b.scenario == key].power.to_numpy()
        calc = cumulative_table(lam)
        fine = cumulative_table(lam, n=3200, T=80)
        for j in range(1, 61):
            cut, size, p, bound = calc(j)
            cut2, _, p2, _ = fine(j)
            assert abs(p - p2) < 1.0e-8 and abs(cut - cut2) < 1.0e-7 and bound < 1.0e-12
            rows.append(
                dict(
                    scenario=key,
                    copies=j,
                    cut=cut,
                    size=size,
                    power=p,
                    tail_limit=bound,
                    power_grid_difference=p - p2,
                    cut_grid_difference=cut - cut2,
                    sim_power=mc[0] if j == 1 and len(mc) else np.nan,
                )
            )
            if j == 1 or p >= 0.8:
                print(rows[-1])
            if p >= 0.8:
                break
    pd.DataFrame(rows).to_csv(O / "power_curve.csv", index=False)


if __name__ == "__main__":
    run()
