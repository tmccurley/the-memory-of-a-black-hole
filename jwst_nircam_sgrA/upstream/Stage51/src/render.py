"""Compile the report with normal TeX Live or a minimal Debian TeX tree without prebuilt formats."""

from pathlib import Path
import os, re, subprocess, tempfile, shutil

ROOT = Path(__file__).resolve().parents[1]


def main(name):
    env = os.environ.copy()
    with tempfile.TemporaryDirectory() as t:
        d = Path(t)
        if not subprocess.run(["kpsewhich", "pdflatex.fmt"], capture_output=True).stdout.strip():
            env["TEXMF"] = "{/usr/share/texlive/texmf-dist,/usr/share/texmf,/etc/texmf}"
            subprocess.run(
                [
                    "pdftex",
                    "-ini",
                    "-interaction=batchmode",
                    "-halt-on-error",
                    "-jobname=pdflatex",
                    "-progname=pdflatex",
                    "*pdflatex.ini",
                ],
                env=env,
                cwd=d,
                check=True,
                stdout=subprocess.DEVNULL,
            )
            env["TEXFORMATS"] = str(d) + ":"
            maps = [
                Path(
                    subprocess.check_output(["kpsewhich", name], env=env, text=True).strip()
                ).read_bytes()
                for name in ["lm.map", "cm.map"]
            ]
            (d / "pdftex.map").write_bytes(b"\n".join(maps))
            env["TEXFONTMAPS"] = str(d) + ":"

        (d / "combined.tex").write_text((ROOT / "src" / (name + ".tex")).read_text())
        cmd = [
            "pdflatex",
            "-interaction=nonstopmode",
            "-halt-on-error",
            "-jobname=" + name,
            f"-output-directory={d}",
            str(d / "combined.tex"),
        ]
        for _ in range(2):
            p = subprocess.run(cmd, env=env, cwd=ROOT, text=True, capture_output=True)
            if p.returncode:
                print(p.stdout[-2400:])
                raise RuntimeError("PDF compilation failed")
        shutil.copyfile(d / (name + ".pdf"), ROOT / (name + ".pdf"))
        print("\n".join(x for x in p.stdout.splitlines() if "Overfull" in x or "pages," in x))


if __name__ == "__main__":
    for name in ["Stage51_Observational_Report"]:
        main(name)
