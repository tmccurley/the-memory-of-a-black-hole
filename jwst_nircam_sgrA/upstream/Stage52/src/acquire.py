"""Optional telescope download and lossless packaging from the STScI public bucket."""

from download import *
import warnings, io
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

warnings.simplefilter("ignore")
dest = Path(os.environ.get("PACK52", ROOT / "data"))
dest.mkdir(exist_ok=True, parents=True)
orig = (
    json.loads((ROOT / "access/ranges.json").read_text())
    if (ROOT / "access/ranges.json").exists()
    else []
)
expected = {(h["file"], h["first"], h["stop"]): h["sha256"] for h in orig}
raw.mkdir(exist_ok=True, parents=True)


def data(k, a, b):
    path = fetch((k, a, b))
    x = path.read_bytes()
    if expected:
        assert sha(x) == expected[(k, a, b)]
    if os.environ.get("STREAM52") == "1":
        path.unlink()
    return x


def as_text(h):
    return h.header.tostring(sep="\n", padding=False)


keys = [
    k
    for k in sorted(loadlist())
    if k.startswith("jw02235001001")
    and k.endswith(("nrcb1_rateints.fits", "nrcblong_rateints.fits"))
]


def pair23(i):
    info = {}
    for d, k in zip(["S", "L"], keys[i * 2 : i * 2 + 2]):
        with fits.open(io.BytesIO(data(k.replace("rateints", "cal"), 0, 86400))) as f:
            h = f[0].header
            assert h["FILTER"] == ("F210M" if d == "S" else "F480M") and h["NGROUPS"] == 10
            assert h["SUBARRAY"] == "SUB640" and h["NINTS"] == 19
            pred = WCS(f[1].header, naxis=2).all_world2pix(
                [[266.4168, -29.007849444444], [266.41663530, -29.00772637]], 0
            )
            x, y = np.rint(pred[0]).astype(int)
            # Use same detector box for all visits at each position, even if WCS rounding moves.
            if d == "L":
                x, y = 481, 481
            else:
                x, y = 252, 261
            r = 52
            info.update(
                {
                    d + "product": k,
                    d + "x0": x - r,
                    d + "y0": y - r,
                    d + "pred": pred,
                    d + "cal": as_text(f[0]),
                    d + "wcs": as_text(f[1]),
                    d + "position": h["PATT_NUM"],
                }
            )
        with fits.open(
            io.BytesIO(data(k, 0, 47000000) + data(k, 47000000, 94000000)), memmap=False
        ) as f:
            assert f[0].header["FILTER"] == h["FILTER"] and f["SCI"].header["BUNIT"] == "DN/s"
            info[d + "hdr"] = as_text(f[0])
            info[d + "scihdr"] = as_text(f["SCI"])
            for col in f["INT_TIMES"].columns.names:
                info[d + col] = f["INT_TIMES"].data[col].copy()
            for key in ["SCI", "DQ", "ERR"]:
                info[d + key] = f[key].data[:, y - r : y + r + 1, x - r : x + r + 1].copy()
    np.savez_compressed(dest / ("pair%02d.npz" % (i + 1)), **info)


def uncal23(i):
    k = keys[2 * i + 1].replace("_rateints", "_uncal")
    # Native raw detector data. Only the real first three reads are retained.
    x = b"".join(
        data(k, j, min(j + 52000000, loadlist()[k]["size"]))
        for j in range(0, loadlist()[k]["size"], 52000000)
    )
    with fits.open(io.BytesIO(x), memmap=False) as f:
        assert f[0].header["FILTER"] == "F480M" and f["SCI"].shape == (19, 10, 640, 640)
        np.savez_compressed(
            dest / ("raw%02d.npz" % (i + 1)),
            product=k,
            hdr=as_text(f[0]),
            scihdr=as_text(f["SCI"]),
            cube=f["SCI"].data[:, :3, 429:534, 429:534],
        )


def run(fn, n=6):
    with ThreadPoolExecutor(n) as pool:
        for k in pool.map(fn, range(24)):
            pass


if __name__ == "__main__":
    if sys.argv[1] == "rates":
        run(pair23, 2)
    if sys.argv[1] == "raw":
        run(uncal23, 6)
