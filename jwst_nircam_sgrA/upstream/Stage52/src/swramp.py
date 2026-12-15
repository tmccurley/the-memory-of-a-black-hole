"""Obtain actual NRCB1 reads and DQ for all four segments of April 7."""

from acquire import *
import tempfile


def segment(k):
    head = data(k, 0, 115200)
    with fits.open(io.BytesIO(head)) as f:
        h = f[0].header
        offset = f[1].fileinfo()["datLoc"]
        n = h["INTEND"] - h["INTSTART"] + 1
        assert (
            h["FILTER"] == "F210M"
            and h["S_LINEAR"] == "COMPLETE"
            and h["TFRAME"] == 1.65624
            and h["NGROUPS"] == 10
        )
        assert f[1].shape == (n, 10, 400, 400)
        info = dict(product=k, hdr=as_text(f[0]), scihdr=as_text(f[1]), x0=219, y0=188)
    part = k.split("-seg")[1][:3]
    d = Path(os.environ.get("RAW52", raw)) / ("chip" + part)
    d.mkdir(exist_ok=True, parents=True)
    # Finite tiles of SCI followed by the DQ and timing extensions.
    end = loadlist()[k]["size"]
    dq0 = offset + n * 6400000

    def tile(task):
        i, a, b = task
        p = d / ("%05d.npy" % i)
        if p.exists():
            return
        chunk = data(k, a, b)
        if i < n:
            cut = (
                np.frombuffer(chunk, dtype=">f4")
                .reshape(-1, 10, 400, 400)[:, :, 188:233, 219:264]
                .copy()
            )
        else:
            cut = np.frombuffer(chunk, dtype="u1")
        np.save(p, cut)

    req = [(i, offset + i * 6400000, offset + min(n, i + 8) * 6400000) for i in range(0, n, 8)]
    tail = [(n + i, j, min(j + 50000000, end)) for i, j in enumerate(range(dq0, end, 50000000))]
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(tile, req + tail))
    info["cube"] = np.concatenate([np.load(d / ("%05d.npy" % i)) for i, _, _ in req])
    with tempfile.NamedTemporaryFile() as tmp:
        tmp.write(head)
        tmp.seek(dq0)
        for i, _, _ in tail:
            tmp.write(np.load(d / ("%05d.npy" % i)).tobytes())
        tmp.flush()
        with fits.open(tmp.name, memmap=True, do_not_scale_image_data=True) as f:
            for ext in ["GROUPDQ", "PIXELDQ", "INT_TIMES"]:
                e = f[ext]
                assert e.fileinfo()["hdrLoc"] >= dq0
                info[ext + "_hdr"] = as_text(e)
                if ext == "INT_TIMES":
                    for t in e.columns.names:
                        info[t] = e.data[t].copy()
                else:
                    v = e.data[..., 188:233, 219:264].copy()
                    if e.header.get("BZERO") == 2**31:
                        v = v.astype("u4") ^ np.uint32(2**31)
                    info[ext] = v
    np.savez_compressed(dest / ("sw" + part + ".npz"), **info)


if __name__ == "__main__":
    for k in sorted([k for k in loadlist() if k.endswith("nrcb1_ramp.fits")], reverse=True):
        segment(k)
