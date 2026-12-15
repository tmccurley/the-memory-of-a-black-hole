"""Post-inspection acquisition of corresponding April 13 short raw reads."""

from reference import *


def short23(i):
    k = keys[2 * i].replace("_rateints", "_uncal")
    x = b"".join(
        data(k, j, min(j + 52000000, loadlist()[k]["size"]))
        for j in range(0, loadlist()[k]["size"], 52000000)
    )
    with fits.open(io.BytesIO(x), memmap=False) as f:
        assert f[0].header["FILTER"] == "F210M" and f["SCI"].shape == (19, 10, 640, 640)
        np.savez_compressed(
            dest / ("short%02d.npz" % (i + 1)),
            product=k,
            hdr=as_text(f[0]),
            scihdr=as_text(f["SCI"]),
            cube=f["SCI"].data[:, :3, 154:229, 259:334],
        )


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(one, ["superbias_0257", "saturation_0102", "linearity_0057"]))
    run(short23, 5)
