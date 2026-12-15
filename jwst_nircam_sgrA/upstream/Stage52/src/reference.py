"""Optional reference array cutouts from product-identified CRDS files."""

from acquire import *


def one(name):
    url = "https://jwst-crds.stsci.edu/unchecked_get/references/jwst/jwst_nircam_" + name + ".fits"
    for i in range(3):
        try:
            with urlopen(url, timeout=150) as h:
                b = h.read()
            with fits.open(io.BytesIO(b)) as f:
                head = f[0].header
                print(name, head["DETECTOR"], [z.name for z in f], flush=True)
                islong = head["DETECTOR"] == "NRCBLONG"
                x, y, m = (693 + 429, 701 + 429, 105) if islong else (1649 + 219, 1649 + 188, 45)
                if name in ["superbias_0257", "saturation_0102", "linearity_0057"]:
                    x, y, m = 260, 155, 75
                x -= head["SUBSTRT1"]
                y -= head["SUBSTRT2"]
                assert x >= 0 and y >= 0
                sel = {}
                for e in f:
                    if e.name in ["DQ", "SCI", "COEFFS"]:
                        sel[e.name] = e.data[..., y : y + m, x : x + m].copy()
                assert sel
                np.savez_compressed(dest / (name + ".npz"), hdr=as_text(f[0]), **sel)
                meta = store / (name + ".json")
                if meta.exists():
                    assert json.loads(meta.read_text())["sha256"] == sha(b)
                else:
                    meta.write_text(
                        json.dumps(
                            dict(
                                url=url,
                                size=len(b),
                                sha256=sha(b),
                                utc=datetime.now(timezone.utc).isoformat(),
                            )
                        )
                    )
                return
        except Exception as e:
            print(str(e), flush=True)
    raise RuntimeError(name)


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        list(
            pool.map(
                one,
                [
                    "flat_0662",
                    "gain_0090",
                    "readnoise_0225",
                    "saturation_0098",
                    "linearity_0049",
                    "superbias_0192",
                ],
            )
        )
