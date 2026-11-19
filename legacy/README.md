# legacy/ — frozen code (read-only)

Byte-for-byte copy of the CMOD code generation that produced the trusted reference results.
It exists only to regenerate reference outputs (oracles) for the parity tests of the new
package.

**Never edit, fix, format or lint these files.** They are excluded from ruff, mypy and
pre-commit. If the legacy code needs a different environment or directory layout, the harness
(`scripts/reproduce_legacy.py`) builds it around a *copy* of the code; the files here stay as
they are.

| Folder | Source commit | Date | What it is |
| --- | --- | --- | --- |
| `master_2025/` | `cc8745f:scripts/*.py` + `cc8745f:src/cmod/py_*.py` | code from Sep 2024 – Mar 2025, committed 2025-10-18 | Master code: GALFIT **and** IMFIT, median filter + inout, photutils isophotes at z=0 as initial conditions. Flattened into one folder so its `from py_xxx import ...` imports work. |

The parity target is this generation only: GALFIT, IMFIT, inout and the isophote initial
conditions. Earlier code (bachelor thesis, `2cc5884`; "Version 3.0", `5f3fe8e`/`62c5c5d`) is
superseded by it and stays available in git history. The October-2025 refactor (`main`, tags
`v1.x`) is **not** a reference: it has known regressions.

What was left out:

- `__pycache__/`, `*.pyc`, `.DS_Store` and data cubes.
- `cc8745f:src/cmod/__init__.py` and `utils.py` (both empty, not imported).

Included on purpose: `psf_small_stacked_original_flux_norm.fits` (23 kB, md5
`183f2d8683bc2a72d25953e3dd3c7f88`, taken from `cc8745f:py_scripts_external/`), because the
`small` PSF mode reads it from the working directory.

## How to run

The scripts assume a fixed directory layout, change directory with `os.chdir`, and read
GALFIT/IMFIT from `PATH`. Do not run them in place; use the harness, which copies the code next
to the input cubes inside `runs/` and records the environment:

```bash
uv run python scripts/reproduce_legacy.py --help
```

Layout expected by the code (built by the harness): run `python py_analysis.py [flags]` from the
code folder; it walks `..` for folders named `<GAL>_original_fits/` and writes
`<GAL>_analysis_V<NN>_<Program>/` next to them. Main flags: `-ap 0|1` (GALFIT/IMFIT), `-am 3`
(median filter + inout), `-ar N` (first N frames).

## Environment

The package versions used in 2025 were never recorded. The environment is reconstructed in
`envs/master_2025.in` (constraints, with the reason for each) and pinned in
`envs/master_2025.txt`:

- **Python 3.10**: the 2024 bytecode caches of this code are `cpython-310`.
- **`scipy<1.14`**: `py_initial_condition.py` imports `scipy.integrate.simps`, removed in
  scipy 1.14, so the 2025 environment must have had an older scipy.
- Everything else: the latest release before **2025-03-01**, the date of the oracle runs.

Check (2026-11-19): with this environment, `py_isophote_fitting.isophote_fitting` on the
oracle's own `m84_..._F150W_z0.00_counts.fits` reproduces the saved `isophote.csv` exactly
(583 rows, zero difference in sma, intens, ellipticity, pa, x0, y0). The same holds with a
mid-2024 environment (photutils 1.12.0, numpy 2.0.0), so the result does not depend on the
photutils version in that range.

Create it (git-ignored, at the repo root):

```bash
uv venv --python 3.10 .venv-legacy
uv pip install --python .venv-legacy -r legacy/envs/master_2025.txt
```

To regenerate the pins:

```bash
uv pip compile legacy/envs/master_2025.in --python-version 3.10 --exclude-newer 2025-03-01 -o legacy/envs/master_2025.txt
```
