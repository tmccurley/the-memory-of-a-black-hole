"""Offline receipt and correspondence checks. FITS header cards stored as text."""

from detector import *
from download import loadlist, sha, store
import json


def val(h, key):
    a = next(v[10:].strip() for v in str(h).splitlines() if v[:8].strip() == key)
    if a.startswith("'"):
        return a.split("'")[1].strip()
    return float(a.split("/")[0])


def main():
    for f in store.glob("*.raw"):
        assert sha(f.read_bytes()) == json.loads(f.with_suffix(".json").read_text())["sha256"]
    rec = json.loads((store / "ranges.json").read_text())
    db = loadlist()
    keys = set()
    for r in rec:
        item = db[r["file"]]
        assert r["etag"] == item["etag"] and r["total"] == item["size"]
        assert r["url"].endswith(item["key"]) and r["content_range"] == "bytes %d-%d/%d" % (
            r["first"],
            r["stop"] - 1,
            r["total"],
        )
        keys.add(r["file"])
    logs = []
    for i in range(1, 25):
        pair = np.load(data / f"pair{i:02}.npz")
        for d, k, fil, det, lin, bias, sat in [
            ("S", "short", "F210M", "NRCB1", "0057", "0257", "0102"),
            ("L", "raw", "F480M", "NRCBLONG", "0049", "0192", "0098"),
        ]:
            y = np.load(data / f"{k}{i:02}.npz")
            h = pair[d + "hdr"]
            assert str(pair[d + "product"]) in keys and str(y["product"]) in keys
            for hdr in [h, y["hdr"]]:
                for field, expect in [
                    ("TFRAME", 4.18584),
                    ("NINTS", 19),
                    ("NGROUPS", 10),
                    ("SUBARRAY", "SUB640"),
                    ("READPATT", "RAPID"),
                    ("FILTER", fil),
                    ("DETECTOR", det),
                    ("EXPSTART", val(h, "EXPSTART")),
                    ("EXPEND", val(h, "EXPEND")),
                ]:
                    assert val(hdr, field) == expect
            for f, g in [("R_LINEAR", lin), ("R_SUPERB", bias), ("R_SATURA", sat)]:
                assert val(h, f).endswith(g + ".fits")
            assert np.array_equal(pair[d + "integration_number"], np.arange(1, 20))
            logs.append(
                dict(
                    date="2023-04-13",
                    part=i,
                    det=det,
                    rate=str(pair[d + "product"]),
                    read_file=str(y["product"]),
                    integration_count=19,
                    tframe=val(h, "TFRAME"),
                    start=val(h, "EXPSTART"),
                )
            )
    for i in range(1, 5):
        p = np.load(data / f"sw00{i}.npz")
        h = p["hdr"]
        assert str(p["product"]) in keys
        assert val(h, "R_GAIN").endswith("0090.fits") and val(h, "R_READNO").endswith("0225.fits")
        assert val(h, "SUBARRAY") == "SUB400P" and val(h, "FILTER") == "F210M"
        logs.append(
            dict(
                date="2024-04-07",
                part=i,
                det="NRCB1",
                rate=str(p["product"]).replace("_ramp", "_calints"),
                read_file=str(p["product"]),
                integration_count=len(p["integration_number"]),
                tframe=val(h, "TFRAME"),
                start=val(h, "EXPSTART"),
            )
        )
    save(pd.DataFrame(logs), out / "product_links.csv")
    print("Products cross-linked. Range identities checked against listings.", len(rec), "ranges.")


if __name__ == "__main__":
    main()
