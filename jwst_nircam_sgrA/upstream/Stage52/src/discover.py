"""Optional MAST field query, read the recorded response if present."""

import json, hashlib, time, os
from pathlib import Path
import urllib.request as h, urllib.parse as u
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parents[1]
d = Path(os.environ.get("CAT52", root / "access"))


def fetch(tag, service, params):
    p = d / (tag + ".raw")
    if not p.exists():
        req = dict(service=service, params=params, format="json", pagesize=10000, page=1)
        url = "https://mast.stsci.edu/api/v0/invoke?request=" + u.quote(
            json.dumps(req, separators=(",", ":")), safe=""
        )
        try:
            with h.urlopen(url, timeout=70) as c:
                b = c.read()
            p.write_bytes(b)
            p.with_suffix(".json").write_text(
                json.dumps(
                    dict(
                        url=url,
                        sha256=hashlib.sha256(b).hexdigest(),
                        utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    )
                )
            )
        except Exception as e:
            print(e)
            return
    x = json.loads(p.read_text())
    print(tag, x.get("status"), x.get("msg"), len(x.get("data", [])), flush=True)


if __name__ == "__main__":
    p = dict(
        columns="*",
        filters=[
            dict(paramName="obs_collection", values=["JWST"]),
            dict(paramName="instrument_name", values=["NIRCAM/IMAGE"]),
        ],
        position="266.4168, -29.00785, 0.003",
    )
    with ThreadPoolExecutor(3) as pool:
        tasks = [
            pool.submit(fetch, "sky", "Mast.Caom.Filtered.Position", p),
            pool.submit(
                fetch, "cone", "Mast.Caom.Cone", dict(ra=266.4168, dec=-29.00785, radius=0.002)
            ),
            pool.submit(
                fetch,
                "tso",
                "Mast.Jwst.Filtered.Nircam",
                dict(
                    columns="*",
                    filters=[
                        dict(paramName="tsovisit", values=["t"]),
                        dict(paramName="filter", values=["F480M"]),
                    ],
                ),
            ),
        ]
        for t in tasks:
            t.result()
