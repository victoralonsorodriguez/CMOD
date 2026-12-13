# Outputs

## Run directory

Every run is a new `runs/<YYYYmmdd_HHMMSS>_<name>/` with one log and one folder per stage:

```
cmod.log           run log (INFO) of every stage: headings, progress and outcome of every task
A_fit/             stage A, Sérsic fits of the MUSE cubes (cmod fit)
  config.yaml      resolved configuration (every setting, defaults applied)
  manifest.json    provenance and outcome of every cube, rewritten as the run progresses
  logs/<galaxy>_<filter>_<program>.log
                   full log of one cube (DEBUG): every fit command, fitted model and time,
                   library warnings, traceback of a failed cube
  results/<galaxy>.parquet  (and <galaxy>.csv with csv: true)
                   final tables, one per galaxy
  checkpoints/<galaxy>_<filter>_<program>.parquet
                   each cube's table as soon as it ends; removed once results/ is
                   written, kept if the run is interrupted (--resume)
  work/<galaxy>/<filter>/<program>/
                   PSF and the input/output files of every failed fit (of every fit with
                   keep_workdirs: true), one folder per frame (z0.05/, ...)
  figures/by_pair/, by_system/, ratios/
                   parameters against z, one panel per filter (cmod plot): one figure per
                   pair, per photometric system, and of ratios between filters
B_synthetic/       stage B, synthetic cubes (cmod synthetic)
  config.yaml      resolved stage-B configuration
  manifest.json    the stage-A run it starts from (path, md5 of its results), the target of
                   every filter, every task
  truth/<galaxy>.parquet   what is injected at each z (target grid of the filter), skipped
                           frames with their reason, on_limit: stage-A parameters on a limit
  synthetic/<galaxy>_<filter>_<program>_rNN.fits  (and psf_<filter>.fits)
                   one cube per galaxy, filter, program and realization; the header has
                   the target grid (PIXSCALE, MAGZP)
  logs/            one log per (galaxy, filter, program)
C_recovery/        stage C, refit of the synthetic cubes (cmod recover)
  config.yaml      resolved stage-C configuration
  manifest.json    the stage-B run it starts from, every task, the result files
  results/<galaxy>.parquet  one row per filter, program, z and realization: the truth
                   columns intrinsic_* and true_*, the start start_* (start_mode: the start
                   that won, starts: every attempt with its chi2_nu), the recovered
                   parameters with errors, status, reason, chi2_nu
  checkpoints/     each cube's table as soon as it ends; removed once results/ is
                   written, kept if the stage is interrupted (--resume)
  figures/         recovered parameters against z (cmod plot, as stage A) and
                   comparison/{by_parameter,by_system}/: truth and recovered; intrinsic /
                   injected / recovered curves (scripts/plot_injection.py)
  logs/, work/     one log per synthetic cube; fit directories of failed fits
```

`cmod fit` writes `A_fit/` into a new run; `cmod synthetic RUN` adds `B_synthetic/` and
`cmod recover RUN` adds `C_recovery/` to that run (`cmod run PIPELINE.yaml`: the three in one go).
With `--new-run`, stage B or C goes to a new run directory instead, whose manifest points to
the run it read (e.g. a second refit of the same cubes).

## manifest.json

| Key | Content |
| --- | --- |
| `cmod_version`, `git_commit`, `git_dirty` | code version and commit; `git_dirty: true` if the code had uncommitted changes |
| `command` | command line of the run |
| `started_utc`, `finished_utc` | start and end time (UTC) |
| `status` | `running`, `finished`, `finished_with_failures` or `interrupted` |
| `environment` | Python, platform, package versions, GALFIT/IMFIT version lines |
| `inputs` | every input cube (and PSF file): path, size in bytes, modification time, md5 |
| `cubes` | outcome of each (cube, program): status, frames ok/failed, seconds, error |
| `results` | the files written in `results/` |

## Results tables

One row per galaxy, filter, program, stage, mode, initial conditions and redshift (the key
columns). A galaxy's file holds every filter and program of the run, sorted by the keys; as the
analysis setup is in the rows, tables of different runs (e.g. the four modes) can be
concatenated and compared. Read them with
`cmod.results.read_results(path)`, which also checks the columns and returns the provenance in
`df.attrs["provenance"]`. Each parquet file carries the provenance in its schema metadata
(key `cmod`): code version, commit, creation time and the size and date of its input cubes.

| Column | Unit | Meaning |
| --- | --- | --- |
| `galaxy`, `filter` | | names as in the catalogues |
| `system`, `wavelength` | Å | photometric system and reference wavelength of the filter (SVO) |
| `program`, `stage` | | `galfit`/`imfit`; CMOD stage (`A`) |
| `mode` | | `original`, `medfilt`, `inout` or `medinout` (median filter × inout chain) |
| `initial_conditions` | | `isophotes`, `manual` (hand-set values from the catalogue) or, when the isophotes failed, `fallback_catalog`, `fallback_moments` or `fallback_default` |
| `centre` | | centre window: `anchored` (around the z = 0 centre), `chained` (2025) or `free`; tables written before this column are read as `chained` |
| `z` | | simulated redshift of the frame |
| `status`, `error` | | `ok` or `failed`; the error message of a failed fit |
| `x`, `y` | pixel | centre, in the coordinates of the fitting program (see below) |
| `magnitude` | mag | total magnitude: fitted by GALFIT; for IMFIT derived from I_e, R_e, n and q (Sérsic integral, no error) |
| `i_e` | counts/pixel | surface brightness at R_e: fitted by IMFIT; for GALFIT derived from the magnitude (no error) |
| `r_e` | pixel | effective radius |
| `n` | | Sérsic index |
| `axis_ratio`, `ellipticity` | | b/a and 1 − b/a (both filled for both programs) |
| `pa_deg` | deg | position angle, counter-clockwise from +y, folded into [−90, 90) |
| `<parameter>_err` | | 1σ error reported by the program (NaN if not reported) |
| `r_e_arcsec`, `r_e_arcsec_err` | arcsec | `r_e · pixel_scale` |
| `kpc_per_arcsec` | kpc/arcsec | physical scale used for the row (see below) |
| `r_e_kpc`, `r_e_kpc_err` | kpc | `r_e_arcsec · kpc_per_arcsec` |
| `chi2`, `chi2_nu` | | χ² and reduced χ² of the fit |
| `suspect` | | parameters GALFIT marked as unreliable (`*value*` in its output), comma-separated; their values are kept |
| `flags` | | GALFIT warning flags (`FLAGS` header), space-separated |
| `at_limit` | | parameters that ended on a limit of the fit (centre window, magnitude window, n, R_e, q, PA, I_e), space-separated; empty if none. In M84 the centre often ends on the ±1 px window at z ≳ 1 (the rest-frame UV light is off-centre); widening it to ±4 px changed R_e by < 4 % and n by < 0.07 (2026-12-09). Also in stage C |
| `seconds` | s | wall time of the fit |

A failed fit has NaN in every fitted column. Derived values are not rounded.

Notes on some columns:

- **Centre.** `x` and `y` are those returned by GALFIT/IMFIT, in 1-based FITS pixels (the
  z = 0 start is the brightest pixel in the same coordinates).
- **Position angle.** Both programs measure it from +y, counter-clockwise. It is defined
  modulo 180°, so the table folds it into [−90, 90) for both (the 2025 IMFIT tables stored
  `PA − 180`).
- **kpc scale.** At stage A the frames keep their native resolution, so every frame uses the
  scale of the galaxy's local redshift (`redshift_frame`, `cosmology` in the configuration;
  `cmod.cosmology`). The injected models of stage B use the scale at each frame's own z
  ([injection.md](injection.md)).

## Differences from the 2025 tables

The 2025 code wrote one CSV per filter and program, with other column names. The table here
differs on purpose: one table per galaxy with keys as columns, the same columns for both
programs, the PA folded for both, no rounding, failed fits kept as rows, and the provenance in
each file. `tests/oracle/test_results_oracle.py` maps the 2025 columns to these and checks
that both agree on the 2025 fits.
