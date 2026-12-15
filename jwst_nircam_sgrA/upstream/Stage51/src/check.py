"""Cross-checks on actual ID lists and a paired comparison to the field."""

from stats51 import *


def run():
    s = read(out / "summary.csv")
    z = read(root / "Stage51_Light_Curves.csv")
    q = read(root / "Stage51_Window_Results.csv")
    assert len(z) == 5461 and not z.duplicated(["visit", "segment", "integration_number"]).any()
    diffs = []
    stats = []
    for day, lc in z.groupby("day"):
        sep = day.startswith("2023")
        if sep:
            assert len(lc) == 561 and not lc[lc.position == 4].use_Sep.eq(True).any()
        else:
            for k in ["A", "B", "D"]:
                np.testing.assert_array_equal(
                    lc[k].notna(),
                    (lc[k + "_why0"] == 0) & (lc[k + "_why1"] == 0) & lc.reg_ok.eq(True),
                )
        for sample in (
            ["Sep", "SepField"] if sep else ["O", "A", "B", "OA", "OB", "OAB", "OAfield", "OBfield"]
        ):
            cols = {
                "Sep": ["L23"],
                "SepField": ["L23", "R4"],
                "OAfield": ["O", "A", "C1", "D"],
                "OBfield": ["O", "B", "C1", "D"],
            }.get(sample, list(sample))
            field = sample.endswith(("field", "Field"))
            candidates = (
                lc.grid
                & lc.whole_lw
                & lc.whole_sw
                & lc[cols + (["SW", "star"] if field else ["SW"])].notna().all(axis=1)
            )
            np.testing.assert_equal(candidates.values, lc["candidate_" + sample].eq(True).values)
            h = lc.loc[candidates]
            valid = []
            for i, p in h.groupby("window"):
                if len(p.cell.unique()) == 6 and p.groupby("cell").size().min() >= (
                    2 if sep else 4
                ):
                    valid.append(i)
            keep = candidates & lc.window.isin(valid)
            np.testing.assert_equal(keep.values, lc["use_" + sample].eq(True).values)
            w = q[(q.day == day) & (q["sample"] == sample)]
            sub = lc[keep]
            t = np.arange(6)
            for x in ["SW", "star"] if field else ["SW"]:
                for y in cols:
                    b = w[(w.x == x) & (w.y == y) & w.pair_ok]
                    assert sorted(valid) == b.window.tolist()
                    for r in b.itertuples():
                        u = sub[sub.window == r.window].groupby("cell")[[x, y]].mean().values
                        a = u - np.stack([np.polyval(np.polyfit(t, o, 2), t) for o in u.T], axis=1)
                        np.testing.assert_allclose(
                            a.T @ a / 3, [[r.E1, r.K], [r.K, r.E2]], rtol=1.0e-9, atol=1.0e-8
                        )
            stats.append(
                dict(
                    day=day,
                    sample=sample,
                    scored=int(keep.sum()),
                    windows=len(valid),
                    id_check=True,
                    polyfit_check=True,
                )
            )
            if not field:
                continue
            n = w.window.max() + 1
            rng = np.random.default_rng(int(day.replace("-", "")) + 51)
            draw = ((rng.integers(n, size=(R, (n + 3) // 4, 1)) + np.arange(4)) % n).reshape(R, -1)[
                :, :n
            ]
            weights = (
                np.bincount((draw + n * np.arange(R)[:, None]).ravel(), minlength=R * n)
                .reshape(R, n)
                .astype(float)
            )
            name = cols[0] if sep else cols[1]
            ctrl = cols[-1]
            for label in ["full"] if sep else ["outside", "out_faint"]:

                def get(x, y):
                    rows = w[(w.x == x) & (w.y == y) & w.pair_ok & ~w.dominant]
                    if label == "out_faint":
                        rows = rows[~rows.bright]
                    a = rows[["K", "E1", "E2"]].values

                    def cor(b):
                        with np.errstate(all="ignore"):
                            return b[..., 0] / np.sqrt(b[..., 1] * b[..., 2])

                    return cor(a.sum(0)), cor(weights[:, rows.window.values] @ a)

                m, u = get("SW", name)
                for x, y in [("SW", ctrl), ("star", name), ("star", ctrl)]:
                    g, v = get(x, y)
                    a = dict(
                        day=day,
                        sample=sample,
                        subset=label,
                        source=name,
                        ref_x=x,
                        ref_y=y,
                        r_source=m,
                        r_ref=g,
                        difference=m - g,
                    )
                    interval(a, "delta", u - v)
                    diffs.append(a)
    save(pd.DataFrame(stats), out / "checks.csv")
    save(pd.DataFrame(diffs), out / "field_contrasts.csv")


if __name__ == "__main__":
    run()
