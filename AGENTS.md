# AGENTS.md — CMOD

Instructions for any coding agent (and human) working in this repository.

## Project

**CMOD** measures how the morphological parameters (n, R_e, q, PA, magnitude) of a local galaxy
change when it is moved to higher z, following the CMOD effect (Papaderos, Östlin & Breda 2023,
A&A 673, A30). Input: cubes produced by Polychronis Papaderos
(`<gal>_VBINxxx_SL_zSimJ_<filter>.fits`), 109 frames from z=0 to 5.4 with Δz=0.05, in
mag/arcsec², 0.2″/px, Zp=25, padding = 0 and constant values over Voronoi cells. Sérsic fits with
GALFIT 3.0.5 and imfit 1.9.0.

Project status, code history and known bugs live in the maintainer's notes (outside this repo).

## Critical rules

1. **Physics is untouchable without approval.** Do not change cosmology, photometric
   conversions, PSF normalisation, resampling or dimming without explaining what changes and why
   and getting the maintainer's OK. Stage A **migrated** the physics of the 2025 code (v2.0.0);
   fixes come one piece at a time, each with its test.
2. **`legacy/` is read-only.** It is run to produce oracles; it is never fixed. No formatter or
   hook touches it (excluded from ruff, mypy and pre-commit).
3. **Nothing without a test.** Every migrated function has a test against the legacy output
   (the oracle).
4. **Data stays out of git.** `data/` and `runs/` are ignored. Only tiny fixtures in
   `tests/data/` are committed. Never delete anything in `data/`.
5. **Git:** `main` holds the released code (v2.0.0 on). Work happens on a branch from `main`
   (`feature/<topic>`, `fix/<topic>`), merged through one pull request per milestone with green
   CI; the maintainer merges, with a merge commit. Releases are `vX.Y.Z` tags (the package
   version comes from them); milestone tags must not look like versions (e.g. `v2-stage-a`).
   Tags `v1.x` and the history are never rewritten. No commit without the maintainer's review;
   no push, PR, tag or release without permission.

## Stack and conventions

- Python ≥ 3.12 (developed on 3.13), managed with **uv** (`pyproject.toml` + `uv.lock` in git).
  Never `pip`. Version from git tags via hatch-vcs.
- `src/` layout: package in `src/cmod/`, tests in `tests/`.
- Configuration: **TOML** for the project (`pyproject.toml`); **YAML** for runs (`configs/`),
  validated with pydantic. Few generic files: defaults, one galaxy table and a small YAML per
  run that only overrides what changes.
- Everything in English: code, docstrings, comments, docs, commit messages.
- `pathlib` always; never `os.chdir`. GALFIT/IMFIT run with `cwd=` in their own temporary
  directory per fit, checking `returncode` and with a timeout.
- `logging`, never `print` (ruff `T20`). No global `warnings.filterwarnings("ignore")`.
- Type hints on every function. Validate inputs with `raise ValueError`, not `assert`.
- Pure functions for the physics (arrays in, arrays out); I/O at the edges.
- A failed fit never disappears: it stays in the results table with its status.

## Outputs

One command per stage, each with its own settings (defaults, then the YAML files, then
`--set KEY=VALUE` and the shortcut options): `cmod fit [CONFIG.yaml ...]` (stage A, a new run),
`cmod synthetic RUN [CONFIG.yaml ...]` (stage B) and `cmod recover RUN [CONFIG.yaml ...]`
(stage C) into that run, and `cmod run PIPELINE.yaml` for the stages of a pipeline file
(`configs/pipeline/`: a `run` section shared by every stage, one section per stage) into one
run; the command of one stage takes pipeline files too (`run` and its own section). Each run
`runs/<YYYYmmdd_HHMMSS>_<name>/` has a run log and one folder per stage:

```
cmod.log                 run log (INFO) of every stage: progress and outcome of every task
A_fit/manifest.json      commit, Python/package/GALFIT/IMFIT versions, inputs (size, date,
                         md5), outcome of every cube; rewritten as the run progresses
A_fit/config.yaml        resolved configuration (after applying defaults)
A_fit/logs/<gal>_<filter>_<program>.log   full log of one cube (DEBUG), library warnings
A_fit/checkpoints/<gal>_<filter>_<program>.parquet   each cube's table as soon as it ends;
                         removed once results/ is written, kept if the run is interrupted
A_fit/results/<gal>.parquet  one table per galaxy: every filter, program, stage and z
A_fit/work/<gal>/<filter>/<program>/   PSF and fit directories of failed fits
A_fit/figures/           parameters against z, one panel per filter (cmod plot RUN)
B_synthetic/             stage B: truth/, synthetic/ (FITS cubes), logs/, manifest, config
C_recovery/              stage C: results/, figures/, logs/, work/, manifest, config
```

`--new-run` writes stage B or C into a new run instead (e.g. another refit of the same cubes).
`--resume` finishes an interrupted stage in place with its own configuration (`cmod fit
--resume RUN`, `cmod synthetic RUN --resume`, `cmod recover RUN --resume`, `cmod run --resume
RUN`).

`configs/defaults/{A_fit,B_synthetic,C_recovery}.yaml` are generated (`cmod config --defaults
--stage S`); run files in `configs/A_fit/`, `configs/B_synthetic/`, `configs/C_recovery/` and
`configs/pipeline/` list only what changes.

## Tests

- `tests/unit/`: fast, no binaries, no heavy data. Run in CI.
- `tests/integration/`: run GALFIT/IMFIT on small synthetic inputs (skipped without them).
- `tests/oracle/`: compare against the legacy reference runs stored in `data/oracle/`.
- Markers `galfit`, `imfit`, `oracle`: skipped automatically when the resource is missing.
- Marker `slow`: skipped unless `uv run pytest --run-slow` (do it before closing a migration step).

## Quality routine (before calling anything done)

```bash
uv run ruff format .
uv run ruff check .
uv run mypy
uv run pytest
```

`pre-commit` runs the same checks on every commit; GitHub CI runs pre-commit and pytest.

## Layout

```
src/cmod/          package
tests/unit/        fast tests
tests/integration/ tests that run GALFIT/IMFIT on synthetic inputs
tests/oracle/      parity tests against the legacy code
tests/data/        tiny fixtures (the only FITS files in git)
configs/           defaults, galaxy table, runs/*.yaml
legacy/            frozen old code (read-only), see legacy/README.md
scripts/           utilities (legacy reproduction, oracle comparison)
data/              ignored: raw/<survey>/ (input cubes), oracle/ (references),
                   legacy_runs_v1/ (outputs of the v1 code, tags v1.x)
runs/              ignored: run outputs
docs/              documentation and decisions
```
