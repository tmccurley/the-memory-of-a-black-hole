"""Re-extract short rates at registered coordinates in place of the initial header trial."""

from acquire import *


def run(i):
    k = keys[2 * i]
    p = dest / ("pair%02d.npz" % (i + 1))
    a = dict(np.load(p))
    if a["Sx0"] == 259:
        return
    with fits.open(
        io.BytesIO(data(k, 0, 47000000) + data(k, 47000000, 94000000)), memmap=False
    ) as f:
        assert f[0].header["FILTER"] == "F210M"
        np.testing.assert_equal(a["Sint_start_MJD_UTC"], f["INT_TIMES"].data["int_start_MJD_UTC"])
        for key in ["SCI", "DQ", "ERR"]:
            a["S" + key] = f[key].data[:, 154:229, 259:334].copy()
        a["Sx0"] = 259
        a["Sy0"] = 154
    np.savez_compressed(p, **a)


if __name__ == "__main__":
    with ThreadPoolExecutor(6) as pool:
        list(pool.map(run, range(24)))
