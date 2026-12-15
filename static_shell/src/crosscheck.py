"""Alternative calculations for high-impact quantities. These are in-project tests."""

from pathlib import Path
import numpy as np
import pandas as pd
import rays
from scipy.stats import chi2
from scipy.optimize import brentq
from exact_power import cumulative_table


def run():
    O = Path(__file__).resolve().parents[1] / "results"
    tab = lambda name: pd.read_csv(O / (name + ".csv"))
    images = tab("images").query("angle==90 and radius==9")
    # Estimate image solid angles by tracing the edges of a narrow angular strip.
    # This bypasses the point Jacobian and its numerical differentiation.
    diff = []
    for sign in [-1, 1]:
        u = rays.images(deg=90 + sign * 0.001, limit=3)
        b = u.b.to_numpy()
        m = rays.M
        cosalpha = np.sqrt(1 - (b / (9 * m)) ** 2 * (1 - 2 / 9))
        cosalpha[1:] *= -1
        diff.append(cosalpha)
    w = np.abs(diff[1] - diff[0])
    w /= w[0]
    err = np.abs(w / images.query("order<=3").rel.to_numpy() - 1)
    assert max(err) < 1.0e-5
    print("Leading six finite-bundle weight check, maximum fractional difference", max(err))
    # Recompute delays from T and the declared mass scale.
    delays = (
        (images["T"] - images["T"].iloc[0]) * 4297000 * 4.92549094764e-6 / tab("scales").adm.item()
    )
    np.testing.assert_allclose(images.delay_s, delays, atol=2.0e-9)
    raw = pd.read_csv(O.parent / "inputs" / "Stage52_Light_Curves.csv", low_memory=False)
    test = images.query("branch=='return' and order<=5")
    for day, x in raw[raw.day.str.startswith("2024")].groupby("day"):
        y = x.S.to_numpy()
        h = (x.sw_mid_s.iloc[-1] - x.sw_mid_s.iloc[0]) / (len(y) - 1)
        dat = {
            i: y[i - 4] - 2 * y[i] + y[i + 4]
            for i in range(4, len(y) - 4)
            if np.isfinite(y[i - 4 : i + 5 : 4]).all()
        }

        def check(l):
            seq = np.array([(v, dat[i + l]) for i, v in dat.items() if i + l in dat])
            return 1 - np.sum((seq[:, 0] - seq[:, 1]) ** 2) / np.sum(seq**2)

        values = []
        for r in test.itertuples():
            k = int(r.delay_s / h)
            x0 = check(k)
            x1 = check(k + 1)
            values.append(x0 + (r.delay_s / h - k) * (x1 - x0))
        score = np.average(values, weights=test.rel)
        expected = tab("measurements").query("day==@day and key=='S'")["return"].item()
        assert abs(score - expected) < 2.0e-12
        print(day, "direct sum-of-squares score", score)
    # Generalized likelihood inversion check on an exactly solvable nontrivial case.
    for factor in [0.82, 1.2]:
        nu = 100
        cut, size, p, _ = cumulative_table(np.full(nu, factor))(1)
        target = (
            chi2.sf(chi2.isf(0.05, nu) / factor, nu)
            if factor > 1
            else chi2.cdf(chi2.ppf(0.05, nu) / factor, nu)
        )
        assert abs(target - p) < 2.0e-9
        print("Equal-eigenvalue check", factor, "absolute power error", abs(target - p))
    # Equal-weight mixtures at several fixed points have the correct noise scaling.
    L = tab("grid_check").query("samples_per_step==3").set_index("scenario")
    assert abs(L.loc["separate", "KL"] - L.loc[["local_M32", "local_OU"], "KL"].sum()) < 1e-10
    # Bernoulli KL with scipy.stats convention, computed from a two-outcome distribution.
    from scipy.stats import entropy

    for k, r in L.iterrows():
        assert abs(entropy([r.power_cap, 1 - r.power_cap], [0.05, 0.95]) - r.KL) < 1.0e-9
    print("Product entropy and all four binary bounds verified.")


if __name__ == "__main__":
    run()
