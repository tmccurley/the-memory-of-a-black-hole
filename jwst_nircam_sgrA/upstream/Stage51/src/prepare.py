"""Optional import of compact parent inputs from expanded releases."""

from pathlib import Path
import sys, shutil
import numpy as np

root = Path(__file__).resolve().parents[1]
s45, s50 = map(Path, sys.argv[1:])
d = root / "data"
for f in ["Stage50_Light_Curves.csv", "Stage50_Window_Results.csv"]:
    shutil.copyfile(s50 / f, d / f)
with (s50 / "data/Stage48_Light_Curves.csv").open("rb") as f, (d / "long23.csv").open("wb") as out:
    out.write(next(f))
    for line in f:
        if line.startswith(b"2023-09-22,"):
            out.write(line)
m = s45 / "measurements"
for v in ["02235006001", "03559001001", "03559002001"]:
    a = {k: z[:2] for k, z in np.load(m / (v + "_maps.npz")).items()}
    parts = sorted(m.glob("jw" + v + "*seg*_nrcblong.npz"))
    assert parts
    with (d / (v + ".csv")).open("wb") as f:
        for j, p in enumerate(parts):
            lines = p.with_suffix(".csv").read_bytes().splitlines(keepends=True)
            f.writelines(lines[int(j > 0) :])
            b = np.load(p)
            for k in ["pixel", "area"]:
                if j:
                    np.testing.assert_equal(a[k], b[k][:2])
                else:
                    a[k] = b[k][:2]
            for k in ["ramp", "group"]:
                a.setdefault(k, []).append(b[k][:2])
    for k in ["ramp", "group"]:
        a[k] = np.concatenate(a[k], axis=1)
    np.savez_compressed(d / (v + ".npz"), **a)
