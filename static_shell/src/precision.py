"""Convergence checks separate from the main run. Avoid changing any archived output."""

from time_test import get, O
from limit import eig, info
import rays as r
import pandas as pd
import numpy as np
from exact_power import cumulative_table


def optics():
    orig = r.images()
    ref = orig.query("order==3 and branch=='return'")
    records = []
    for step, tol, n in [(0.012, 1e-10, 64), (0.003, 3e-13, 96), (0.001, 5e-14, 180)]:
        r.R, r.M, r.E, r.sol = r.static(step, tol)
        r.k = r.E * np.sqrt(2)
        r.bi = 3 * np.sqrt(3) / r.k
        r.bo = 3 * np.sqrt(3) * r.M
        r.tc = r.mass * r.GMs / r.M
        v = r.images(n=n)
        z = v.query("order==3 and branch=='return'")
        assert len(z) == 2
        records.append(
            dict(
                maxstep=step,
                rtol=tol,
                nodes=n,
                R=r.R,
                M=r.M,
                k=r.k,
                bi=r.bi,
                bo=r.bo,
                earlier=z.delay_s.min(),
                later=z.delay_s.max(),
                fluence=z.rel.sum(),
                total=v.query('branch=="return"').rel.sum(),
                max_pair_diff_s=np.max(np.abs(z.delay_s.values - ref.delay_s.values)),
                max_pair_diff_rel=np.max(np.abs(z.rel.values - ref.rel.values)),
            )
        )
    d = pd.DataFrame(records)
    print(d)
    d.to_csv(O / "static_check.csv", index=False)


def refine():
    results = []
    both = {3: [], 6: []}
    for s in ["local_M32", "flat_M32", "local_OU"]:
        a = pd.read_csv(O / "eigenvalues.csv")
        l = a[a.scenario == s].eigenvalue.to_numpy()
        for sub in [3, 6]:
            if sub == 6:
                l = np.concatenate([eig(x, s, sub=6) for _, x in get().groupby("day")])
            if s != "flat_M32":
                both[sub].append(l)
            p = cumulative_table(l)(1)[2]
            results.append(dict(scenario=s, samples_per_step=sub, power=p, **info(l)))
            print(results[-1], flush=True)
    for sub, parts in both.items():
        l = np.concatenate(parts)
        results.append(
            dict(
                scenario="separate",
                samples_per_step=sub,
                power=cumulative_table(l)(1)[2],
                **info(l),
            )
        )
    pd.DataFrame(results).to_csv(O / "grid_check.csv", index=False)


if __name__ == "__main__":
    optics()
    refine()
