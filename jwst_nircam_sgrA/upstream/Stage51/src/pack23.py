"""Optional preparation from STScI ranges. DATA23 points to destination directory."""

from download import *
from astropy.io import fits
from astropy.wcs import WCS
import warnings, tempfile, numpy as np, shutil

dest = Path(os.environ.get("DATA23", ROOT / "data" / "sep"))
dest.mkdir(exist_ok=True, parents=True)


def dump(h):
    return h.tostring(sep="\n", padding=False)


wcs = {}
for k in sorted(raw.glob("jw*_cal.fits.0-86400")):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(k) as h:
            p = h[0].header
            xy = WCS(h[1].header, naxis=2).all_world2pix(
                [[266.4168, -29.007849444444], [266.41663530, -29.00772637]], 0
            )
            wcs[k.name.split(".")[0]] = {
                "date": p["DATE-OBS"],
                "filter": p["FILTER"],
                "sub": p["SUBARRAY"],
                "ints": p["NINTS"],
                "groups": p["NGROUPS"],
                "readpatt": p["READPATT"],
                "frame": p["TFRAME"],
                "xy": xy.tolist(),
                "position": p["PATT_NUM"],
                "cal": dump(p),
                "wcs": dump(h[1].header),
            }
(dest / "headers.json").write_text(json.dumps(wcs, indent=1))
keys = [
    k
    for k in sorted(loadlist())
    if k.startswith("jw02235005001") and k.endswith("_nrcb1_rateints.fits")
]
for i, key in enumerate(keys):
    size = loadlist()[key]["size"]
    meta = wcs[key.split("_rateints")[0] + "_cal"]
    x, y = np.rint(meta["xy"][0]).astype(int)
    a = {
        "product": key,
        "x0": x - 32,
        "y0": y - 32,
        "position": meta["position"],
        "pred": np.array(meta["xy"]),
    }
    with tempfile.NamedTemporaryFile() as f:
        for lo in range(0, size, 58000000):
            b = raw / (key + ".%d-%d" % (lo, min(lo + 58000000, size)))
            with b.open("rb") as fin:
                shutil.copyfileobj(fin, f)
        assert f.tell() == size
        f.flush()
        with fits.open(f.name, memmap=False) as h:
            assert h[0].header["FILTER"] == "F210M" and h["SCI"].header["BUNIT"] == "DN/s"
            for name in ["SCI", "ERR", "DQ"]:
                a[name] = h[name].data[:, y - 32 : y + 33, x - 32 : x + 33].copy()
            assert a["DQ"].dtype.kind == "u"
            for col in h["INT_TIMES"].columns.names:
                a[col] = h["INT_TIMES"].data[col].copy()
            a["hdr"] = dump(h[0].header)
            a["scihdr"] = dump(h[1].header)
    np.savez_compressed(dest / ("s%02d.npz" % (i + 1)), **a)
    print(i + 1, key, flush=True)
