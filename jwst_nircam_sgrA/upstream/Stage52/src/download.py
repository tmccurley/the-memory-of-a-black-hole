"""Bounded STScI fetch and offline receipt comparison."""

import xml.etree.ElementTree as ET
from pathlib import Path
import hashlib, json, sys, time, os
from urllib.request import urlopen, Request
from urllib.parse import quote
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]
store = Path(os.environ.get("DOWNLOAD52", ROOT / "access"))
raw = Path(os.environ.get("RAW52", ROOT.parent / "tmp52" / "raw"))
bucket = "https://stpubdata.s3.amazonaws.com/"


def sha(b):
    return hashlib.sha256(b).hexdigest()


from functools import lru_cache


@lru_cache(None)
def loadlist():
    records = {}
    for f in sorted(store.glob("*list*.raw")):
        content = ET.fromstring(f.read_bytes())
        for item in content.findall("{*}Contents"):
            key = item.findtext("{*}Key")
            if (
                key.endswith(("_rateints.fits", "_cal.fits", "_uncal.fits", "_ramp.fits"))
                and "_nrcb" in key
            ):
                records[key.split("/")[-1]] = dict(
                    key=key,
                    size=int(item.findtext("{*}Size")),
                    etag=item.findtext("{*}ETag").strip('"'),
                )
    return records


def fetch(task):
    key, lo, hi = task
    info = loadlist()[key]
    n = info["size"]
    assert 0 <= lo < hi <= n
    f = raw / (key + ".%d-%d" % (lo, hi))
    tag = raw / (f.name + ".json")
    if f.exists() and tag.exists() and sha(f.read_bytes()) == json.loads(tag.read_text())["sha256"]:
        return f
    url = bucket + info["key"]
    rang = "bytes=%d-%d" % (lo, hi - 1)
    error = ""
    for trial in range(3):
        try:
            with urlopen(
                Request(url, headers={"Range": rang, "Accept-Encoding": "identity"}), timeout=110
            ) as h:
                cr = h.headers.get("Content-Range")
                et = h.headers.get("ETag", "").strip('"')
                if (
                    h.status != 206
                    or cr != "bytes %d-%d/%d" % (lo, hi - 1, n)
                    or et != info["etag"]
                ):
                    raise ValueError((h.status, cr, et, rang))
                b = h.read(hi - lo + 1)
                assert len(b) == hi - lo
                f.write_bytes(b)
                tag.write_text(
                    json.dumps(
                        dict(
                            file=key,
                            url=url,
                            first=lo,
                            stop=hi,
                            total=n,
                            etag=et,
                            content_range=cr,
                            sha256=sha(b),
                            utc=datetime.now(timezone.utc).isoformat(),
                        )
                    )
                    + "\n"
                )
                print("OK", f.name, flush=True)
                return f
        except Exception as e:
            error = str(e)
            print("attempt", trial + 1, task, error, flush=True)
            time.sleep(1 + trial)
    raise RuntimeError((task, error))


def multi(tasks, n=5):
    raw.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(n) as workers:
        out = [workers.submit(fetch, t) for t in tasks]
        errors = []
        for p in as_completed(out):
            if p.exception():
                errors.append(p.exception())
    if errors:
        raise RuntimeError(errors)


if __name__ == "__main__":
    tasks = json.loads((ROOT / "access/ranges.json").read_text())
    multi([(t["file"], t["first"], t["stop"]) for t in tasks])
    for t in tasks:
        assert (
            sha((raw / (t["file"] + ".%d-%d" % (t["first"], t["stop"]))).read_bytes())
            == t["sha256"]
        )
