"""Verify the research tree and replay a study in isolation. Use Python 3.12."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
STATIC = "static_shell"
DRIVEN = "driven_shell"
JWST = "jwst_nircam_sgrA"
V = "verification"


def digest(p):
    with p.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def integrity():
    names = []
    for row in (ROOT / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines():
        expected, name = row.split("  ", 1)
        file = ROOT / name
        if (not file.resolve().is_relative_to(ROOT) or not file.is_file()
                or file.is_symlink() or digest(file) != expected):
            raise SystemExit(f"Missing or changed reference file: {name}")
        names.append(name)
    if len(names) < 409 or len(set(names)) != len(names):
        raise SystemExit("Incomplete or duplicated manifest entries.")
    print(f"Verified {len(names)} file hashes.", flush=True)
    return names


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("task", nargs="?", default="quick",
                     choices=["verify", "quick", "static", "driven", "jwst", "replay", "papers"])
    mode = cli.parse_args().task
    if not __debug__ or os.getenv("PYTHONOPTIMIZE"):
        raise SystemExit("Use an unoptimized Python so the numerical assertions run.")
    names = integrity()
    if mode == "verify":
        return
    if mode in ("static", "replay", "papers") and not shutil.which("bash"):
        raise SystemExit("Use Linux or WSL with Bash for this mode.")
    if mode == "papers" and not all(map(shutil.which, ("pdflatex", "bibtex"))):
        raise SystemExit("Install TeX Live with pdfLaTeX and BibTeX for this mode.")
    if mode == "replay" and not shutil.which("g++"):
        raise SystemExit("The flux snapshots in replay mode require GNU g++.")
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    (ROOT / "runs").mkdir(exist_ok=True)
    dest = Path(tempfile.mkdtemp(prefix=f"{mode}-{stamp}-", dir=ROOT / "runs"))
    print("Output:", dest, flush=True)
    meta = {"task": mode, "python": sys.version, "platform": platform.platform(),
            "manifest_sha256": digest(ROOT / "MANIFEST.sha256"), "start_utc": stamp,
            "status": "incomplete", "comparisons": {}}
    def save():
        (dest / "run.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8")
    save()
    if mode != "papers":
        try:
            meta["packages"] = {p: importlib.metadata.version(p)
                                for p in ["numpy", "scipy", "pandas", "matplotlib"]}
        except importlib.metadata.PackageNotFoundError:
            raise SystemExit("Install dependencies with python -m pip install -r requirements.txt")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1",
               PATH=str(Path(sys.executable).parent)+os.pathsep+os.environ.get("PATH",""))
    with tempfile.TemporaryDirectory(prefix="mbh-") as temp, (dest / "replay.log").open("w",encoding="utf-8") as log:
        work = Path(temp)
        for name in names:
            to = work / name
            to.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / name, to)
        def run(*args, cwd=work):
            print("Running", *args, flush=True)
            print(*args, file=log, flush=True)
            exe = sys.executable if args[0] == "python" else args[0]
            result = subprocess.run([exe, *args[1:]], cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT)
            if result.returncode:
                raise SystemExit(f"Calculation failed. See {dest / 'replay.log'}")
        def collect(folder, files):
            import pandas as pd
            count = 0
            for name in files:
                path = Path(folder) / name
                new = work / path
                if not new.is_file():
                    raise SystemExit(f"No regenerated output: {path}")
                (dest/path).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(new,dest/path)
                if path.suffix == ".csv":
                    pd.testing.assert_frame_equal(pd.read_csv(ROOT/path), pd.read_csv(new),
                        check_dtype=False,rtol=1.e-6,atol=2.e-7,obj=str(path))
                    count += 1
            meta["comparisons"][str(folder)] = meta["comparisons"].get(str(folder),0) + count
            save()
            print(f"{folder}: {count} CSV comparisons passed.", flush=True)
        if mode in ("quick","replay"):
            files = ("transition.csv normalization.csv probe.csv observations.csv paired_flares.csv "
                     "balance.csv rates.csv frozen.csv continuations.csv response.csv restart.pdf").split()
            for f in files:
                (work/V/f).unlink()
            for script in ["checks","balance","compare","check_tables"]:
                run("python",f"{V}/{script}.py")
            run("python",f"{V}/static/schedule.py",STATIC)
            collect(V,files)
        for key, folder, outputs, scripts in [
            ("jwst", JWST, ["outputs"], ["code/observations", "code/verify_photometry", "code/transfer"]),
            ("driven", DRIVEN, ["results","outputs"], ["src/gates","src/roots","src/project",
                "src/sensitivity","code/shell","src/counts"])]:
            if mode not in (key,"replay"):
                continue
            # Force fresh generation rather than accepting an old output left by a script.
            for sub in outputs:
                shutil.rmtree(work/folder/sub)
                (work/folder/sub).mkdir()
            for script in scripts:
                run("python",script+".py",cwd=work/folder)
            for sub in outputs:
                collect(Path(folder)/sub, sorted(f.name for f in (ROOT/folder/sub).iterdir()
                                               if f.suffix in [".csv",".pdf"]))
        if mode in ("static","replay"):
            run("bash",STATIC+"/replay.sh")
            [fresh] = [
                p for p in (work/STATIC).glob("replay.*") if p.is_dir()]
            for folder in ["results","logs","paper/figures"]:
                shutil.copytree(fresh/folder, dest/STATIC/folder)
            meta["comparisons"][STATIC+"/results"] = len(list((fresh/"results").glob("*.csv")))
            print("Static comparison passed.",flush=True)
            (work/V/"static/gaussian_check.csv").unlink()
            run("python",V+"/static/independent.py",STATIC)
            collect(V+"/static",["gaussian_check.csv"])
        if mode == "replay":
            run("python",V+"/check_tables.py")
            (work/V/"snapshot.csv").unlink()
            run("python",V+"/face.py")
            collect(V,["snapshot.csv"])
        if mode == "papers":
            for study in (STATIC,DRIVEN,JWST):
                folder=work/study/"paper"
                run("bash","build.sh",cwd=folder)
                shutil.copyfile(folder/"main.pdf",dest/(study+".pdf"))
    meta["status"]="passed"
    meta["files"]={p.relative_to(dest).as_posix():digest(p) for p in sorted(dest.rglob("*"))
                   if p.is_file() and p.name!="run.json"}
    save()
    print("Passed. See", dest/"run.json")


if __name__ == "__main__":
    main()
