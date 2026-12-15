"""Dithered visit. Keep each position's detector origin and zero point separate."""

from detector import *
import json, warnings


def align(v, good, x, y, src, star):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ref = np.nanmedian(np.where(good, v, np.nan), 0)
    gy, gx = np.gradient(ref)
    # Neighboring holes affect gradients only. Fit a local plane from the finite static scene.
    for j, i in zip(
        *np.where(
            np.isfinite(ref)
            & ~np.isfinite(gx + gy)
            & ((np.hypot(x - src[0], y - src[1]) < 3) | (np.hypot(x - star[0], y - star[1]) < 3))
        )
    ):
        nb = (np.hypot(x - x[j, i], y - y[j, i]) <= 2.3) & np.isfinite(ref)
        A = np.c_[np.ones(nb.sum()), x[nb] - x[j, i], y[nb] - y[j, i]]
        if np.linalg.matrix_rank(A) == 3:
            gx[j, i], gy[j, i] = np.linalg.lstsq(A, ref[nb], rcond=None)[0][1:]
    field = (np.hypot(x - src[0], y - src[1]) > 7) & (np.hypot(x - star[0], y - star[1]) > 5)
    field &= np.isfinite(gx + gy + ref)
    H = np.stack([gx, gy, np.ones_like(gx)], axis=2)
    fits = []
    nn = []
    sc = []
    for frame, m in zip(v, good):
        keep = m & field
        h = H[keep]
        u = (frame - ref)[keep]
        ok = np.ones(len(u), bool)
        for _ in range(3):
            b = np.linalg.lstsq(h[ok], u[ok], rcond=None)[0]
            n = ok.sum()
            r = u - h @ b
            mad = 1.4826 * np.median(abs(r - np.median(r)))
            ok = abs(r - np.median(r)) < 4 * max(mad, 1)
        fits.append(b)
        nn.append(n)
        sc.append(mad)
    return H, np.array(fits), np.array(nn), np.array(sc)


def dither():
    mats = json.loads((data / "astrometry.json").read_text())
    sat = np.load(data / "saturation_0098.npz")
    bias = np.load(data / "superbias_0192.npz")
    lin = np.load(data / "linearity_0049.npz")
    lst = []
    ap = []
    for p in range(4):
        seg = np.arange(p + 1, 25, 4)
        pairs = [dict(np.load(data / f"pair{i:02d}.npz")) for i in seg]
        raws = [dict(np.load(data / f"raw{i:02d}.npz")) for i in seg]
        sraws = [dict(np.load(data / f"short{i:02d}.npz")) for i in seg]
        for a, r, sr in zip(pairs, raws, sraws):
            assert str(a["Sproduct"]).replace("rateints", "uncal") == str(sr["product"])
            assert a["Sposition"] == a["Lposition"] == p + 1
            assert str(a["Lproduct"]).replace("rateints", "uncal") == str(r["product"])
            assert np.array_equal(a["Sintegration_number"], a["Lintegration_number"])
        cat = lambda k: np.concatenate([a[k] for a in pairs])
        z = pd.DataFrame(
            dict(
                day="2023-04-13",
                visit="02235001001",
                segment=np.repeat(seg, 19),
                integration_number=cat("Sintegration_number").astype(int),
                position=p + 1,
                unit="aperture_DN_s",
                sw_product=np.repeat([str(a["Sproduct"]) for a in pairs], 19),
                product=np.repeat([str(r["product"]) for r in raws], 19),
            )
        )
        z["window"] = z.segment - 1
        z["grid"] = z.integration_number <= 18
        z["cell"] = np.where(z.grid, z.window * 6 + (z.integration_number - 1) // 3, -1)
        for band in "SL":
            for k in [k for k in pairs[0] if k.startswith(band + "int_")]:
                z[("sw_" if band == "S" else "lw_") + k[1:]] = cat(k).astype(float)
        for band, name, ctrl in [
            ("S", "S", "T"),
            ("L", "L1", "C23"),
            ("L", "L2", "Cpair"),
            ("S", "P1", "W1"),
            ("S", "P2", "W2"),
        ]:
            dt = 4.18584
            dd = cat(band + "DQ")
            y, x = np.mgrid[: dd.shape[1], : dd.shape[2]]
            x += pairs[0][band + "x0"]
            y += pairs[0][band + "y0"]
            g = mats[2 * p + (band == "L")]
            pos = g["xy"]
            star = g["star"] if band == "S" else pos + np.array(g["matrix"]) @ [-44.7, 2.2]
            if name == "S":
                v = cat("SSCI").astype(float)
                err = cat("SERR").astype(float)
                eligible = ((dd & np.uint32(0xFFFFFFFB)) == 0) & np.isfinite(v + err) & (err > 0)
                static = eligible.sum(0) >= (len(z) // 2)
                good = eligible & static
            else:
                if band == "S":
                    lsat = np.load(data / "saturation_0102.npz")
                    lbias = np.load(data / "superbias_0257.npz")
                    llin = np.load(data / "linearity_0057.npz")
                else:
                    lsat, lbias, llin = sat, bias, lin
                raw = np.concatenate(
                    [a["cube"][:, :2] for a in (raws if band == "L" else sraws)]
                ).astype(float)
                static = (
                    (llin["DQ"] == 0)
                    & (lsat["DQ"] == 0)
                    & (lbias["DQ"] == 0)
                    & np.isfinite(lsat["SCI"] + lbias["SCI"])
                )
                usable = (dd & np.uint32(0xFFFFFFF9)) == 0
                static &= usable.sum(0) > len(z) // 2
                count = raw - lbias["SCI"]
                v0 = np.zeros_like(count)
                for coeff in llin["COEFFS"][::-1]:
                    v0 = v0 * count + coeff
                nr = 1 if name in ["L1", "P1"] else 2
                v = (v0[:, 0] if nr == 1 else v0[:, 1] - v0[:, 0]) / dt
                safe = ((raw[:, :nr] < 0.94 * lsat["SCI"]) & (raw[:, :nr] > 0)).all(1)
                good = static & usable & safe & np.isfinite(v)
            H, b, n, mad = align(v, good, x, y, pos, star)
            shift = np.linalg.norm(b[:, :2], axis=1)
            reg = (shift <= 0.20) & (n > 400)
            z[name + "_shift"] = shift
            z[name + "_field"] = b[:, 2]
            z[name + "_field_mad"] = mad
            z[name + "_nref"] = n
            for loc, channel in [(pos, name), (star, ctrl)]:
                mask = (np.hypot(x - loc[0], y - loc[1]) <= 1.7) & static
                assert mask.sum() >= 5 and np.isfinite(H[mask]).all(), (
                    p,
                    name,
                    channel,
                    mask.sum(),
                )
                ok = reg & good[:, mask].all(1)
                flux = v[:, mask].sum(1)
                cor = b @ H[mask].sum(0)
                zero = np.median((flux - cor)[ok]) if ok.any() else np.nan
                z[channel] = np.where(ok, flux - cor - zero, np.nan)
                z[channel + "_valid"] = ok
                z[channel + "_corr"] = cor
                z[channel + "_dq"] = np.bitwise_or.reduce(dd[:, mask], 1)
                z[channel + "_pixels"] = ids(x[mask], y[mask])
                if name == "S":
                    z[channel + "_err"] = np.where(ok, np.linalg.norm(err[:, mask], axis=1), np.nan)
                else:
                    z[channel + "_maxfrac"] = np.max(
                        raw[:, :nr, mask] / lsat["SCI"][mask], axis=(1, 2)
                    )
                ap.append(
                    dict(
                        position=p + 1,
                        name=channel,
                        x=loc[0],
                        y=loc[1],
                        zero=zero,
                        valid=ok.sum(),
                        nreg=reg.sum(),
                        pixels=ids(x[mask], y[mask]),
                        motion95=np.percentile(shift, 95),
                    )
                )
        lst.append(z)
    z = (
        pd.concat(lst, ignore_index=True)
        .sort_values(["segment", "integration_number"])
        .reset_index(drop=True)
    )
    t = z.lw_int_start_MJD_UTC.iloc[0]
    for ch, key in [("sw", "sw"), ("lw", "lw")]:
        for mode in ["start", "mid", "end"]:
            z[key + "_" + mode + "_s"] = (z[ch + "_int_" + mode + "_MJD_UTC"] - t) * 86400
    z["overlap_s"] = np.minimum(z.lw_end_s, z.sw_end_s) - np.maximum(z.lw_start_s, z.sw_start_s)
    assert z.overlap_s.min() > 40
    z["t0_s"] = z.lw_start_s
    z["t1_s"] = z.lw_end_s
    z["L1_mid"] = z.t0_s + 0.5 * dt
    z["L2_mid"] = z.t0_s + 1.5 * dt
    z["P1_mid"] = z.sw_start_s + 0.5 * dt
    z["P2_mid"] = z.sw_start_s + 1.5 * dt
    z["utc_start"] = pd.to_datetime(z.lw_int_start_MJD_UTC, unit="D", origin="1858-11-17").astype(
        str
    )
    z["utc_end"] = pd.to_datetime(z.lw_int_end_MJD_UTC, unit="D", origin="1858-11-17").astype(str)
    rank = (
        z.groupby(["position", "window"])
        .S.median()
        .groupby(level=0)
        .rank(method="first", ascending=False)
    )
    z["dwell_rank"] = z.window.map(rank.reset_index(level=0, drop=True))
    z["higher23"] = z.dwell_rank <= 2
    save(pd.DataFrame(ap), out / "aperture23.csv")
    return z


def add_dither(a, b):
    from model import P, dot, ci, N

    z = dither()
    wlist = []
    rlist = []
    cells = []
    rng = np.random.default_rng(520413)
    draw = rng.integers(6, size=(N, 6))
    W = (
        np.bincount((draw + 6 * np.arange(N)[:, None]).ravel(), minlength=N * 6)
        .reshape(N, 6)
        .repeat(4, axis=1)
        .astype(float)
    )
    for sample, cols in [
        ("dither", ["S", "L1", "L2"]),
        ("dfield", ["S", "T", "L1", "L2", "C23"]),
        ("strict", ["S", "L1", "L2"]),
        ("rawpair", ["S", "T", "P1", "P2", "W1", "W2", "L1", "L2", "C23"]),
    ]:
        mask = z.grid & z[cols].notna().all(axis=1)
        if sample == "strict":
            mask &= z.S_dq.eq(0)
        ct = np.bincount(z.loc[mask, "cell"], minlength=144).reshape(24, 6)
        keep = ct.min(1) >= 2
        z["take_" + sample] = mask & z.window.isin(np.flatnonzero(keep))
        g = z[z["take_" + sample]].groupby("cell")
        c = pd.DataFrame(
            dict(
                sample=sample,
                cell=np.arange(144),
                window=np.arange(144) // 6,
                n=(ct * keep[:, None]).ravel(),
            )
        )
        for k in cols:
            c[k] = g[k].mean().reindex(c.index)
            c[k + "_r"] = (c[k].values.reshape(-1, 6) @ P).ravel()
        cells.append(c)
        for x, y in (
            [("S", "L1"), ("S", "L2"), ("L1", "L2")]
            + ([("T", "L1"), ("S", "C23"), ("T", "C23")] if sample == "dfield" else [])
            + (
                [("P1", "L1"), ("P2", "L2"), ("P1", "C23"), ("W1", "L1"), ("W2", "L2"), ("P1", "S")]
                if sample == "rawpair"
                else []
            )
        ):
            w = (
                z.groupby("window")[["position", "segment", "higher23", "dwell_rank"]]
                .first()
                .reset_index()
            )
            u, v = [c[k].values.reshape(-1, 6) for k in [x, y]]
            s, l = u @ P, v @ P
            m = u - u.mean(1)[:, None] - s
            g0 = v - v.mean(1)[:, None] - l
            w = w.assign(
                sample=sample,
                x=x,
                y=y,
                K=dot(s, l),
                E1=dot(s, s),
                E2=dot(l, l),
                smoothK=dot(m, g0),
                smoothE1=dot(m, m),
                ids=ct.sum(1) * keep,
                used=keep,
            )
            w["fast"] = w.K / w.E1
            w["slow"] = w.smoothK / w.smoothE1
            w["r"] = w.K / np.sqrt(w.E1 * w.E2)
            # Fit separately within each dither position. Omit test from any train set.
            j = w.position.values
            allow = (
                (j[:, None] == j[None, :])
                & ~np.eye(24, dtype=bool)
                & ((~w.higher23) & w.used).values[:, None]
            )

            def learn(weights):
                with np.errstate(all="ignore"):
                    f = np.maximum(
                        0,
                        ((weights * w.smoothK.fillna(0).values) @ allow)
                        / ((weights * w.smoothE1.fillna(0).values) @ allow),
                    )
                    f[((weights > 0).astype(float) @ allow) < 2] = np.nan
                    return f

            beta = learn(np.ones((1, 24)))[0]
            bs = learn(W)
            w["beta"] = beta
            w["loss"] = w.E2 - 2 * beta * w.K + beta**2 * w.E1
            wlist.append(w)
            for part, idx in [("all", keep), ("lower", ~w.higher23), ("higher", w.higher23)] + [
                (f"P{p}_higher", w.higher23 & (w.position == p)) for p in range(1, 5)
            ]:
                ix = np.array(idx) & keep
                q = w[ix]
                if not len(q):
                    continue
                K, E, F, M, G = q[["K", "E1", "E2", "smoothK", "smoothE1"]].sum()
                row = dict(
                    day="2023-04-13",
                    sample=sample,
                    x=x,
                    y=y,
                    subset=part,
                    n=len(q),
                    ids=q.ids.sum(),
                    positive=(q.K > 0).sum(),
                    K=q.K.mean(),
                    E1=q.E1.mean(),
                    E2=q.E2.mean(),
                    r=K / np.sqrt(E * F),
                    slow=M / G,
                    fast=K / E,
                    largest_K_fraction=q.K.abs().max() / q.K.abs().sum(),
                )
                if q.beta.notna().all():
                    lhs = q.beta @ q.E1
                    row.update(
                        gain=100 * (1 - q.loss.sum() / F),
                        effective_b=lhs / E,
                        ratio=K / lhs if lhs > 0 else np.nan,
                        loss=q.loss.mean(),
                    )
                if len(q) >= 3:
                    B = W[:, ix]
                    k, e, f = (B @ q[["K", "E1", "E2"]].values).T
                    with np.errstate(all="ignore"):
                        ci(row, "r", k / np.sqrt(e * f))
                        if q.beta.notna().all():
                            c0 = np.where(B > 0, bs[:, ix], 0)
                            ci(row, "ratio", k / ((B * c0) @ q.E1.values))
                            ci(
                                row,
                                "train_gain",
                                100 * (2 * (B * c0) @ q.K.values - (B * c0**2) @ q.E1.values) / f,
                            )
                rlist.append(row)
    save(pd.concat(wlist, ignore_index=True), out / "windows23.csv")
    save(pd.concat(cells, ignore_index=True), out / "cells23.csv")
    return pd.concat([a, z], ignore_index=True), pd.concat(
        [b, pd.DataFrame(rlist)], ignore_index=True
    )
