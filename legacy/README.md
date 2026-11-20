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

Compare the result with an oracle, layer by layer (counts cube → frames → isophotes → PSF →
results; exact by default, `comparison.md`/`.csv` written next to the analysis folder):

```bash
uv run python scripts/compare_oracle.py \
    --run runs/<stamp>_<name>/imfit/M84/M84_analysis_V01_Imfit \
    --oracle data/oracle/master_2025/imfit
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
- **`numpy<2`**: the 2025 counts FITS are `float32`. `py_mag_counts_convert.py` subtracts an
  `np.float64` scalar from a `float32` array; NumPy ≥ 2 (NEP 50) promotes the result to
  `float64`, which changes the counts at the 1e-6 level and the z=0 isophote PA by up to 3.5°.
- Everything else: the latest release before **2025-03-01**, the date of the oracle runs.

## Oracles in use

The oracles are **regression baselines, not ground truth**: none of the past results is the
"correct" one, and they will change once the physics is fixed. They only pin down what the
frozen code does, so that the new package can prove it moves the data the same way before any
fix is applied.

| Program | Oracle (`data/oracle/master_2025/`) | Origin |
| --- | --- | --- |
| IMFIT | `imfit_cc8745f/` | harness run `20261119_133123_legacy_master_full`; same counts, isophotes and results as `imfit/` |
| GALFIT | `galfit_cc8745f/` | harness run `20261119_133123_legacy_master_full` (frozen code, pinned environment, Moffat "large" PSF); its `manifest.json` records versions and input md5s |

`galfit/` (2025-02-23) is kept as history only; it cannot be regenerated (see below).
`imfit/` (2025-03-01) is kept too: its results are identical, but its z > 0 configuration
files use the limits `PA 0,180` and `r_e 0,200` where `cc8745f` writes `1,179` and `1,200`
(another earlier code state; the limits are not reached, so the fits do not change).

The reference PSF of the project is `psf_small_stacked_original_flux_norm.fits`: built by hand
from individual stars in the original MUSE cubes. There are no other source PSFs; any other
PSF has to be derived from this one.

## Full run (2026-11-19, M84, F150W + EucVISab, 109 frames)

- IMFIT: identical to the 2025-03-01 oracle in every column of all 218 frames.
- GALFIT: deterministic (two independent runs give byte-identical CSVs), but different from the
  2025-02-23 oracle: median |ΔR_e|/R_e 5.3 % (F150W) and 0.4 % (EucVISab), up to 9 %, mostly
  at z < 2.

## Reproducibility of the 2025 oracles (checked 2026-11-19, M84 F150W, first 6 frames)

| Layer | IMFIT oracle (2025-03-01) | GALFIT oracle (2025-02-23) |
| --- | --- | --- |
| counts FITS (cube and per frame) | identical bytes | identical bytes |
| z=0 `isophote.csv` | identical bytes | identical bytes |
| PSF (`psf_M84_large_flux_norm.fits`) | identical bytes | not saved in the oracle |
| z=0 fit input (`.txt` / `.script`) | identical | differs in the initial PA only |
| fit results (CSV) | **identical** (all columns, 6 frames) | **differ** (R_e 87.92 vs 80.78 px at z=0) |

The GALFIT oracle was produced by an **earlier state of the code** than the one committed in
`cc8745f`: its initial PA is `2013.795`, which the committed `rad_to_deg_abs` (with `% 360`)
cannot produce, and its output file names differ (`_counts.script` vs `_counts_Galfit.script`).
The initial PA is not what changes the fit: GALFIT 3.0.5 run today on the oracle's own input
file gives the same R_e = 87.92 px as the frozen code. The remaining candidate is the PSF, which
that run did not keep; none of the PSFs left on disk reproduces it (2025-03 large PSF: 87.92 px;
small PSF: 105.2 px; 2024-11 large PSF: 87.32 px). That earlier code state is lost, so the
February GALFIT CSVs cannot be regenerated.

Create it (git-ignored, at the repo root):

```bash
uv venv --python 3.10 .venv-legacy
uv pip install --python .venv-legacy -r legacy/envs/master_2025.txt
```

To regenerate the pins:

```bash
uv pip compile legacy/envs/master_2025.in --python-version 3.10 --exclude-newer 2025-03-01 -o legacy/envs/master_2025.txt
```
