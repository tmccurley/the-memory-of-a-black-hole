"""Snapshot/check the 2023 programme 2235 visit listings."""

from pathlib import Path
import urllib.request as http, urllib.parse as url
import xml.etree.ElementTree as ET
import hashlib, json, time, datetime as dt
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parents[1]


def listing(i):
    token = ""
    j = 0
    objs = []
    while True:
        q = (
            "https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=jwst/public/jw02235/jw0223500%d001"
            % i
        )
        if token:
            q += "&continuation-token=" + url.quote(token, safe="")
        p = root / f"access/list{i}_{j}.raw"
        meta = p.with_suffix(".json")
        if not p.exists():
            for attempt in range(3):
                try:
                    with http.urlopen(q, timeout=60) as h:
                        b = h.read()
                    x = ET.fromstring(b)
                    p.write_bytes(b)
                    meta.write_text(
                        json.dumps(
                            dict(
                                utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                                url=q,
                                sha256=hashlib.sha256(b).hexdigest(),
                            )
                        )
                    )
                    break
                except Exception as e:
                    print(i, j, e, flush=True)
                    time.sleep(2)
        if not p.exists():
            return
        assert hashlib.sha256(p.read_bytes()).hexdigest() == json.loads(meta.read_text())["sha256"]
        x = ET.fromstring(p.read_bytes())
        objs.extend([u.findtext("{*}Key") for u in x.findall("{*}Contents")])
        token = x.findtext("{*}NextContinuationToken")
        j += 1
        if not token:
            break
    from collections import Counter

    print(
        i,
        len(objs),
        Counter(
            "_".join(k.split("_")[-2:])
            for k in objs
            if k.endswith(("_rateints.fits", "_calints.fits", "_cal.fits"))
        ),
        flush=True,
    )


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(listing, [5, 1, 2, 3, 4]))
