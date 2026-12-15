"""Post-inspection nonlinear calibration stress, perturb measurements and refit."""

from stats51 import *


def run():
    z = read(root / "Stage51_Light_Curves.csv")
    rows = []
    for d, u in z[z.use_OA.eq(True) & ~z.dominant].groupby("day"):
        slots = np.sort(u.window.unique())
        low, high = u.A.min(), u.A.max()
        mid = (high + low) / 2
        rad = (high - low) / 2
        for e in [-0.20, 0, 0.20]:
            q = u.assign(alt=u.A + e * (u.A - mid) ** 2 / (2 * rad))
            s, l = [
                q.groupby("cell")[k].mean().values.reshape(len(slots), 6) for k in ["SW", "alt"]
            ]
            a, b = s @ P, l @ P
            m = s - s.mean(1)[:, None] - a
            n = l - l.mean(1)[:, None] - b
            beta = []
            for i in slots:
                pick = abs(slots - i) >= 4
                beta.append((m[pick] * n[pick]).sum() / (m[pick] ** 2).sum())
            err = b - a * np.array(beta)[:, None]
            for name, keep in [
                ("outside", np.ones(len(slots), bool)),
                ("out_faint", ~q.groupby("window").bright.first().values),
            ]:
                rows.append(
                    dict(
                        day=d,
                        subset=name,
                        eps=e,
                        low=low,
                        high=high,
                        r=(a[keep] * b[keep]).sum()
                        / np.linalg.norm(a[keep])
                        / np.linalg.norm(b[keep]),
                        gain=100 * (1 - (err[keep] ** 2).sum() / (b[keep] ** 2).sum()),
                    )
                )
    df = pd.DataFrame(rows)
    save(df, out / "response_test.csv")


if __name__ == "__main__":
    run()
