"""Hash only files staged for the next version. Run from the Git root."""
from pathlib import Path
import hashlib
import subprocess

def git(*args):
    return subprocess.check_output(["git",*args])

if not Path('static_shell/paper/main.tex').is_file() or not Path('.git').exists():
    raise SystemExit("Run in the project root of a Git checkout.")
paths=[Path(p.decode("utf-8")) for p in git("ls-files","-z").split(b"\0") if p]
hashlists=[Path("MANIFEST.sha256"), Path("static_shell/SHA256SUMS")]
unstaged=[Path(p.decode("utf-8")) for p in git("diff","--name-only","-z").split(b"\0") if p]
if set(unstaged)-set(hashlists):
    raise SystemExit("Stage all deliberate changes before rebuilding the manifests.")
for manifest in reversed(hashlists):
    folder=manifest.parent
    files=sorted(p for p in paths if p!=manifest and p.is_relative_to(folder))
    with manifest.open("w",encoding="utf-8",newline="\n") as out:
        for p in files:
            if not p.is_file() or p.is_symlink():
                raise SystemExit("Invalid file: "+str(p))
            with p.open("rb") as fp:
                sha=hashlib.file_digest(fp, "sha256").hexdigest()
            out.write(sha+"  "+p.relative_to(folder).as_posix()+"\n")
    print(len(files),manifest)
