# Reproducing the calculations

Use a clean checkout. Start from the project root, which contains reproduce.py. If you received a Git bundle, clone it using the enclosed instructions. No API token or telescope archive login is needed for the supplied calculations.

## Environment

Reference calculations used CPython 3.12.16 and GNU g++ 14.2 on 64-bit Linux. The [requirements](../requirements.txt) pin the four scientific libraries. The replay records their installed versions. Use a normal interpreter with assertions enabled. Allow several GB of memory for dense covariance matrices and approximately 1 GB of free disk for a combined run. Timings depend on the processor.

### Linux, macOS or WSL

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python reproduce.py verify
python -m pip install -r requirements.txt
python reproduce.py quick
```

### Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe reproduce.py verify
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py quick
```

The integrity check, quick calculation, JWST replay and driven-table replay use Python. Linux is the tested platform. For Unix shell commands on Windows, create a separate environment inside WSL.

## Scope of a run

* **verify** verifies MANIFEST.sha256 without installing any libraries. A failure names the affected file. Compare it with the committed version before editing. Never rebuild the manifest to suppress an unexplained difference.
* **quick** rederives the five-radius normalization, growing-mode fits and probe integrals. It recalculates the restart comparison and integrated rates using saved outputs, the order votes, high-count slopes and injection decisions. The schedule and selected published-number checks are additional assertions.
* **jwst** rebuilds 13 tables. It uses the archived window definitions and reduced data. It does not fit detector ramps. **driven** regenerates 9 result and 6 count or probe tables. The thirty Eulerian series and earlier particle waveforms are inputs.
* **static** requires Bash, GNU sha256sum and the scientific environment. It recalculates 33 tables, generates four figures and performs the separate Gaussian sampling check. The synthetic flare comparisons use observed backgrounds. Results of the simulated comparison are conditional on the assumed inputs.
* **replay** runs all four computational modes above and a C++17 instantaneous flux check with g++. It does not integrate the 30 original evolutions again. The older commands `bash verify.sh` and `bash verify.sh --replay` select quick and replay.
* **papers** requires Bash, pdfLaTeX and BibTeX with the class dependencies installed. A complete TeX Live installation is recommended. The included vector figures are the manuscript versions. Changes in the TeX distribution may change pagination and PDF bytes. The scope is limited to the three main documents.

After a successful run, open `runs/<task>-<UTC time>-<unique suffix>/run.json`. It contains the input manifest hash, platform, task, comparison counts and output hashes. A failed calculation leaves a log and an incomplete record. The code stages a temporary copy of the manifest files and removes it on exit. New tables, figures and logs are copied to the run folder. Results in the checkout remain available for comparison.

Numerical tables are compared in their original row and column order using relative tolerance 1e-6 and absolute tolerance 2e-7. Critical values have additional checks in [checks.py](../verification/checks.py), [check_tables.py](../verification/check_tables.py), [compare.py](../verification/compare.py) and the [static verifier](../static_shell/src/verify.py). A replay checks computational consistency. It cannot bound continuum error, measure calibration uncertainty or supply new observing dates.

## Going beyond the supplied results

For a separate numerical rebuild, first make a disposable checkout. The low-level scripts in the following guides write into their working directories.

```sh
git worktree add --detach ../mbh-numerics HEAD
cd ../mbh-numerics
```

Follow the [coarse restart commands](../verification/README.md) for the two modified histories. For the earlier Eulerian calculations, use the [full instructions](../driven_shell/README.md) on a fresh copy. The Stage 40 parent is in [driven_shell/parents](../driven_shell/parents/). Native optimizer and compiler details can affect the late solution. Previously calculated particle signals remain inputs.

The [photometry guide](../jwst_nircam_sgrA/README.md) lists the two original Stage 51 and 52 archives by SHA-256. They are separate from this checkout. Use them for the full detector-level replay. The supplied upstream source files document earlier reductions and refer to their original archive paths.

## Making a new version

Preserve the reference commit. For intentional edits, stage each reviewed file explicitly, then run `python release/make_manifest.py`. This maintenance command uses tracked paths and refuses unrelated unstaged changes. Review and stage the two hash lists, rerun the checks, and inspect the diff before committing. Git ignores runs and environments. No task sends data or launches a public release.
