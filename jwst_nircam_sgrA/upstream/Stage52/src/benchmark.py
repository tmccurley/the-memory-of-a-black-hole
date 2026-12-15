"""Descriptive Table 6 comparison. Source fits use overlapping observations."""

from model import *


def compare():
    w = read(out / "windows.csv")
    rows = []
    for day, minus, plus in [
        ("2024-03-21", 3.58, 2.31),
        ("2024-04-05", 4.41, 2.24),
        ("2024-04-07", 4.04, 1.82),
    ]:
        a = w[(w.day == day) & (w["sample"] == "main") & (w.y == "H")].reset_index(drop=True)
        W = np.vstack([np.ones(len(a)), weights(len(a), day)])
        b, _ = fitted(a, W)
        for sub, v in [
            ("high", a.high_test),
            ("high30_35", a.bin == "high"),
            ("peak", a.bin == "peak"),
            ("case41", (a.window == 41) & (day == "2024-04-07")),
        ]:
            j = a[v & a.used]
            n = len(j)
            if n == 0:
                continue
            M = W[:, j.window]
            if sub == "case41":
                M = np.ones_like(M)
            with np.errstate(all="ignore"):
                B = np.where(M > 0, b[:, j.window], 0)
                F = M @ j.E2.values
                A = (M * B) @ j.K.values
                C = (M * B**2) @ j.E1.values

                def gain(f):
                    return 100 * (2 * f * A - f * f * C) / F

                for label, fac in [
                    ("stable", 1.0),
                    ("all_dates", 2.02 / 3.70),
                    ("own_date", plus / minus),
                ]:
                    g = gain(fac)
                    row = dict(
                        day=day,
                        subset=sub,
                        n=n,
                        source=label,
                        factor=fac,
                        ratio=(j.K.sum() / (j.beta @ j.E1)) / fac,
                        gain=g[0],
                        change=g[0] - gain(1)[0],
                    )
                    ci(row, "gain", g[1:])
                    ci(row, "change", (g - gain(1))[1:])
                    rows.append(row)
                    if label == "stable":
                        np.testing.assert_allclose(
                            g[0], 100 * (1 - j.loss.sum() / j.E2.sum()), atol=1e-8
                        )
    save(pd.DataFrame(rows), out / "benchmark.csv")


if __name__ == "__main__":
    compare()
