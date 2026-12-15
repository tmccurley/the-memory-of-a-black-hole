"""Fixed, retrospective passive-probe experiment. The count model is synthetic."""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binom
import itertools

P = Path(__file__).resolve().parents[1]
I = P / "inputs"
O = P / "outputs"
O.mkdir(exist_ok=True)


def out(rows, name):
    pd.DataFrame(rows).to_csv(O / (name + ".csv"), index=False, float_format="%.15g")


def getpair(prep):
    if prep == "primary":
        z = np.load(I / "student_inputs.npz")
        return [(z[c + c + "_U"], z[c + c + "_news"]) for c in "AB"]
    return [(z["U"], z["news"]) for z in (np.load(I / ("opticalJ3_" + c + "_5.npz")) for c in "AB")]


def integrate(pair, edges):
    # Common knot partition including every zero of either field. Thus signed and
    # absolute product quadratures for two linear interpolants are both exact.
    edges = np.asarray(edges)
    l, r = edges[0], edges[-1]
    knots = [edges]
    for t, x in pair:
        assert t[0] <= l < r <= t[-1] and np.all(np.diff(t) > 0)
        j = np.where(x[:-1] * x[1:] < 0)[0]
        knots.extend([t, t[j] - x[j] * np.diff(t)[j] / np.diff(x)[j]])
    u = np.unique(np.concatenate(knots))
    u = u[(u >= l) & (u <= r)]
    a, b = [np.interp(u, t, x) for t, x in pair]

    def prod(x, y):
        return (
            np.diff(u)
            / 6
            * (2 * x[1:] * y[1:] + 2 * x[:-1] * y[:-1] + x[1:] * y[:-1] + x[:-1] * y[1:])
        )

    def bins(z):
        return np.add.reduceat(z, np.searchsorted(u, edges[:-1]))

    A, B, C = map(bins, (prod(a, a), prod(b, b), prod(a, b)))
    m = np.sqrt(A.sum() * B.sum())
    D = np.sqrt((A + B - 2 * C).sum() / A.sum())
    return np.array([A, B]), D, 1 - C.sum() / m, 1 - prod(abs(a), abs(b)).sum() / m


def exact(p, q, n):
    j = np.arange(n + 1)
    x = binom.pmf(j, n, p)
    y = binom.pmf(j, n, q)
    return 0.5 * np.minimum(x, y).sum()


def main():
    z = np.load(I / "student_inputs.npz")
    np.testing.assert_allclose(z["A_source"] ** 2, z["B_source"] ** 2, atol=1e-12, rtol=0)
    lengths = np.array([60.0, 60.0, 13.0])
    uniform = lengths / lengths.sum()
    templates = {}
    gates = []
    info = []
    sim = []
    two = []
    aliases = []
    rng = np.random.default_rng(522601)
    for prep in ["primary", "J3"]:
        pair = getpair(prep)
        for shift in [0, -1, 1]:
            E, D, L, H = integrate(pair, np.array([45.0, 105.0, 165.0, 178.0]) + shift)
            p = E / E.sum(1)[:, None]
            rates = E / lengths
            ratio = (rates[:, 2] - rates[:, 0]) / (rates[:, 1] - rates[:, 0])
            assert np.all(rates[:, 1] > rates[:, 0])
            if prep == "primary" and shift == 0:
                np.testing.assert_allclose(
                    E.sum(1), [0.6042284431909628, 0.6096149114213423], atol=3e-12, rtol=0
                )
                np.testing.assert_allclose(
                    E[:, 2], [0.004075491626593875, 0.009557961802545006], atol=3e-12, rtol=0
                )
                cut = np.mean(ratio)
            for j, tag in enumerate("AB"):
                gates.append(
                    dict(
                        preparation=prep,
                        shift_M=shift,
                        history=tag,
                        early=E[j, 0],
                        middle=E[j, 1],
                        late=E[j, 2],
                        total=E[j].sum(),
                        late_fraction=p[j, -1],
                        contrast_ratio=ratio[j],
                        frozen_cut=cut,
                        correct_side=(ratio[j] - cut) * (2 * j - 1) > 0,
                    )
                )
            templates[prep, shift] = p
            if shift != 0:
                continue
            l0, l1 = p[:, -1]
            mix = (l1 - l0) / (uniform[-1] - l0)
            np.testing.assert_allclose((1 - mix) * l0 + mix * uniform[-1], l1, atol=1e-15)
            aliases.append(
                dict(
                    preparation=prep,
                    uniform_late=uniform[-1],
                    fraction_flat_in_A=mix,
                    background_to_signal=mix / (1 - mix),
                    A_late=l0,
                    B_late=l1,
                )
            )
            f2 = np.column_stack([1 - p[:, 2], p[:, 2]])
            b2 = 1 - np.sqrt(f2.prod(axis=0)).sum()
            b3 = 1 - np.sqrt(p.prod(axis=0)).sum()
            assert L >= H >= b3 >= b2 >= 0
            info.append(
                dict(
                    preparation=prep,
                    D_signed=D,
                    normalized_signed_gap=L,
                    H2_resolved=H,
                    H2_three=b3,
                    H2_two=b2,
                    H2_one=0,
                    resolved_over_signed=H / L,
                    two_over_resolved=b2 / H,
                    three_over_resolved=b3 / H,
                )
            )
            for n in [1000, 10000]:
                two.append(dict(preparation=prep, N=n, equal_prior_error=exact(l0, l1, n)))
    # Positive score chooses B. Constant count rate cancels exactly.
    a = np.array([cut - 1, -cut, 1]) / lengths
    assert abs(uniform @ a) < 1e-15
    reps = 100000
    for (prep, shift), mu in templates.items():
        for n, frac, j in itertools.product([1000, 10000], [0, 0.1], [0, 1]):
            p = (1 - frac) * mu[j] + frac * uniform
            counts = rng.multinomial(n, p, size=reps)
            score = (counts @ a) * (2 * j - 1)
            ok = np.where(score > 1e-12, 1.0, np.where(score < -1e-12, 0.0, 0.5))
            sim.append(
                dict(
                    preparation=prep,
                    shift_M=shift,
                    N_total=n,
                    flat_fraction=frac,
                    history="AB"[j],
                    trials=reps,
                    accuracy=ok.mean(),
                    MCSE=ok.std(ddof=1) / np.sqrt(reps),
                    expected_signed_score=n * p @ a * (2 * j - 1),
                )
            )
    out(gates, "shell_gates")
    out(aliases, "two_gate_alias")
    out(info, "overlaps")
    out(two, "known_background")
    out(sim, "count_experiment")
    print(
        pd.DataFrame(gates)[
            ["preparation", "shift_M", "history", "contrast_ratio", "frozen_cut", "correct_side"]
        ].to_string(index=False)
    )
    print(pd.DataFrame(info).to_string(index=False))
    print(pd.DataFrame(aliases).to_string(index=False))
    print(
        pd.DataFrame(sim)
        .query("shift_M==0")
        .pivot(
            index=["preparation", "N_total", "flat_fraction"], columns="history", values="accuracy"
        )
    )


if __name__ == "__main__":
    main()
