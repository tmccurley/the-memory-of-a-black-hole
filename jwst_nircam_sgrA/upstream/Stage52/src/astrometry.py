"""Optional solution of the large pointing offset using the field, masking the target."""

from acquire import *
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.signal import fftconvolve
from scipy.optimize import least_squares


def reg(d, im, header):
    if d == "L":
        ref = np.load(dest / "Lref.npz")["median_dn_s"]
        pos = np.array([329.62, 314.34])
        zero = [228, 228]
        rad = 11
        old = "Lref.hdr"
    else:
        ref = np.load(dest / "Sref.npz")["median"]
        pos = np.array([244.45, 202.12])
        zero = [220, 178]
        rad = 16
        old = "s4.hdr"
    V = WCS(fits.Header.fromtextfile(dest / old), naxis=2)
    W = WCS(header, naxis=2)
    y, x = np.mgrid[-rad : rad + 1, -rad : rad + 1]
    pred = W.all_world2pix(V.all_pix2world(pos + np.array([[0.0, 0.0], [1, 0], [0, 1]]), 0), 0)
    matrix = (pred[1:] - pred[0]).T

    def hp(p):
        a = np.arcsinh(np.nan_to_num(p, nan=np.nanmedian(p)) / np.nanmedian(p))
        return a - gaussian_filter(a, 3)

    M = hp(ref)
    Y = hp(im)
    xy = (
        pos[:, None]
        - np.array(zero)[:, None]
        + np.linalg.inv(matrix) @ np.stack([x.ravel(), y.ravel()])
    )
    t = map_coordinates(M, xy[::-1], order=1).reshape(x.shape)
    keep = np.hypot(x, y) > 5
    t[~keep] = 0
    t[keep] -= t[keep].mean()
    cc = lambda a, b: fftconvolve(a, b[::-1, ::-1], mode="same")
    den = np.maximum(cc(Y * Y, keep) - cc(Y, keep) ** 2 / keep.sum(), 1e-8)
    score = cc(Y, t) / np.sqrt((t * t).sum() * den)
    score[:rad] = score[-rad:] = 0
    score[:, :rad] = score[:, -rad:] = 0
    j, i = np.unravel_index(score.argmax(), score.shape)

    def delta(v):
        Z = map_coordinates(Y, [y[keep] + v[1], x[keep] + v[0]], order=1)
        Z -= Z.mean()
        return Z / np.linalg.norm(Z) - t[keep] / np.linalg.norm(t)

    q = least_squares(delta, [i, j], bounds=([i - 1, j - 1], [i + 1, j + 1])).x
    return dict(
        xy=q.tolist(),
        peak=score[j, i],
        nominal=pred[0].tolist(),
        matrix=matrix.tolist(),
        star=(q + matrix @ (np.array([231, 220]) - pos)).tolist(),
    )


if __name__ == "__main__":
    rec = []
    for i, k in enumerate(keys[:8]):
        k = k.replace("rateints", "cal")
        d = "S" if "nrcb1" in k else "L"
        with fits.open(io.BytesIO(data(k, 0, loadlist()[k]["size"]))) as f:
            im = f[1].data
            if d == "L":
                im = (
                    np.median(np.load(dest / ("raw%02d.npz" % (i // 2 + 1)))["cube"][:, 0], 0)
                    - np.load(dest / "superbias_0192.npz")["SCI"]
                )
            r = reg(d, im, f[1].header)
            if d == "L":
                r["xy"] = (np.array(r["xy"]) + 429).tolist()
                r.pop("star")
            rec.append(dict(product=k, position=i // 2 + 1, det=d, **r))
            print(
                d,
                i // 2 + 1,
                np.round(r["xy"], 2),
                round(r["peak"], 3),
                np.round(r.get("star", 0), 2),
                flush=True,
            )
    (dest / "astrometry.json").write_text(json.dumps(rec, indent=1))
