# Using CMOD

## Install

Requirements: [uv](https://docs.astral.sh/uv/), and GALFIT (3.0.5) and/or imfit (1.9.0) on
`PATH` for the fits.

```bash
uv sync                      # environment from uv.lock, installs the `cmod` command
uv run cmod --version
```

## Input cubes

One directory per galaxy under the input directory (default `data/raw/muse`), named as in the
galaxy catalogue (`src/cmod/data/galaxies.yaml`, e.g. `M84`, `NGC1309`):

```
data/raw/muse/M84/m84_VBIN018_SL_zSimJ_F150W.fits
data/raw/muse/M84/m84_VBIN018_SL_zSimJ_EucVISab.fits
...
```

A cube is any `*_zSimJ_<FILTER>.fits` whose filter is in the filter catalogue
(`src/cmod/data/filters.yaml`); other files in the folder are ignored. Each cube holds one
frame per simulated redshift, in mag/arcsec², with the redshift step in the header keyword
`CDELT3` (frame k is at z = k · CDELT3). Pixels equal to the first pixel of a frame are padding
(outside the Voronoi footprint).

## Running

```bash
uv run cmod fit configs/A_fit/m84_validation.yaml
uv run cmod fit --galaxies M84 --filters F150W --programs galfit --max-frames 3 --name quick
uv run cmod fit configs/A_fit/m84_validation.yaml --workers 2 --set ellipse.sma=40
uv run cmod fit --galaxies M84 --dry-run       # list what would run, run nothing
```

There is one command per stage: `cmod fit` (stage A), `cmod synthetic` (B) and `cmod recover`
(C); `cmod run` chains them (below). `cmod fit` creates a new directory
`runs/<YYYYmmdd_HHMMSS>_<name>/` with `cmod.log` and the folder `A_fit/` (see
[outputs.md](outputs.md)); runs are never overwritten. The console and `cmod.log` show the
progress of the run (INFO): the start of every cube with its z=0 initial model, a line every
25 frames, failed fits and the outcome of every cube. On a terminal the console shows instead
live progress bars (one per running cube, with its last z, and one for every frame of the run,
with the time left) under the log messages; when the output is redirected to a file it stays
plain text. The frame by frame detail of each cube
(every command, fitted model and time, library warnings) is in
`A_fit/logs/<galaxy>_<filter>_<program>.log` (DEBUG), with the traceback of a cube that fails
(the console shows one line). `-v` shows the debug output and the library
warnings on the console too.

Every selected cube is fitted with every selected program. Cubes run in parallel with
`--workers N` (one process per cube); the frames of a cube are fitted in order.

Four analysis options are independent of each other:

| Option | Default | Alternative |
| --- | --- | --- |
| `median_kernel` | `3`: 3×3 median filter on every frame | `null`: no filter |
| `inout` | `true`: each frame starts from the best fit of the previous one | `false`: every frame starts from the z = 0 initial conditions |
| `initial_conditions` | `isophotes`: computed from the z = 0 isophotes | `catalog`: the hand-set values of the galaxy (`manual_initial` in `galaxies.yaml`) |
| `centre` | `anchored`: the centre may move ±1 px around the z = 0 centre in every frame | `chained`: ±1 px around each frame's start, i.e. the previous fit (2025; the window moves with the chain); `free`: no constraint |

`centre` is recorded in the `centre` column of the results. Use `--centre chained` to reproduce
2025. Why `anchored` is the default: the galaxy does not move between frames, but in the blue
filters at high z (rest-frame UV) the nucleus loses its contrast and the light becomes
lopsided, so a single Sérsic prefers an off-centre position; with `chained` the fit walks there
by one pixel per frame (up to 90 px in IC719 F070W), see `docs/physics_backlog.md`.

The first two give the four modes of the bachelor thesis, recorded in the `mode` column of the
results:

| | `inout: false` | `inout: true` |
| --- | --- | --- |
| `median_kernel: null` | `original` | `inout` |
| `median_kernel: 3` | `medfilt` | `medinout` (default) |

```bash
uv run cmod fit run.yaml --set inout=false --set median_kernel=null   # original
uv run cmod fit run.yaml --set initial_conditions=catalog
uv run cmod fit run.yaml --centre chained --set peak_smoothing=null    # 2025 centre
```

A fit that fails stays in the results with `status = failed` and its error, and the chain goes
on from the last good start. A cube that cannot be processed at all (unreadable file, no
initial conditions) is recorded in the manifest and the other cubes go on.

Exit status: `0` every cube processed, `1` some cube failed, `2` invalid configuration or
missing input, `130` interrupted (Ctrl-C).

A worker process that dies (killed by the system, a crash inside a library) does not stop
the run: `cmod.log` gets an ERROR line with the process and its signal, and a new pool takes
the unfinished cubes. A cube that was running in two such deaths is run once more alone; if
its process dies again it is recorded as failed (`WorkerDied`) and the run goes on. Stages B
and C do the same.

An interrupted stage (Ctrl-C, a crash, the machine going to sleep) is finished in place with
`--resume`, the same way for the three stages:

```bash
uv run cmod fit --resume runs/<run> [--workers N]          # stage A
uv run cmod synthetic runs/<run> --resume [--workers N]    # stage B
uv run cmod recover runs/<run> --resume [--workers N]      # stage C
uv run cmod run --resume runs/<run> [PIPELINE.yaml ...] [--workers N]   # whatever is missing
```

A stage that started keeps its own `config.yaml` (only `--workers` may change) and the tasks it
finished; the others run again from the start (a task interrupted halfway restarts). A task is
finished when its output is there: its table in `checkpoints/` (A and C) or all its cubes in
`synthetic/` (B; the same seeds give the same cubes). Outputs are written under a temporary
name and renamed, so an interrupted write never looks finished. The manifest keeps the earlier
outcomes and lists every resumption with its command and code commit (a warning if the commit
changed). Stage B checks that the stage-A results have not changed since it started (md5), and
stage C that stage B has not. A finished stage is left as it is.

With `cmod run --resume`, finished stages are skipped, interrupted ones resume with their own
settings and stages not started yet run with the settings of the pipeline files (stage A is
never new: an `A_fit` section is an error and `run` applies to B and C).

## A whole pipeline: `cmod run`

`cmod run` takes pipeline files (`configs/pipeline/`): the stages to run (A, B and C by
default), a `run` section with the settings every stage shares (`name`, `runs_dir`,
`galaxies`, `filters`, `programs`, `workers`, `csv`, `keep_workdirs`) and one section per
stage, `A_fit`, `B_synthetic` and `C_recovery`, each with the settings of that stage or the
path of a stage file (relative to the pipeline file). A stage section wins over `run`:

```yaml
# configs/pipeline/all_filters.yaml
stages: [A, B, C]
run: {workers: 10, csv: true}
A_fit:
  psf: {path: data/legacy_runs_v1/psf_small_stacked_original_flux_norm.fits}
B_synthetic: ../B_synthetic/all_filters.yaml
C_recovery: ../C_recovery/all_filters.yaml
```

```bash
uv run cmod run configs/pipeline/all_filters.yaml --galaxies NGC307 --name ngc307_all
uv run cmod run configs/pipeline/all_filters.yaml --stages A B --set B_synthetic.seed=1
uv run cmod run --resume runs/<run>                    # the stages still missing
```

The shortcut options win over the files: those every stage has (`--galaxies`, `--workers`,
`--name`…) set every stage, the others (`--max-frames`, `--centre`, `--raw-dir`) stage A.
`--set` keys start with the section (`run.workers=4`, `A_fit.ellipse.sma=40`). Stages B and C
select `all` by default, i.e. whatever the previous stage made. Every section is checked
before anything runs; a missing section means the defaults of that stage. The stages stay
independent: each writes its own folder and `config.yaml` in the run.

The command of one stage takes pipeline files too, besides stage files: it uses their `run`
section with its own section over it (`stages` and the other sections are ignored). So one
file serves the whole pipeline and each stage on its own:

```bash
uv run cmod synthetic runs/<run> configs/pipeline/m84_default.yaml   # run + B_synthetic
uv run cmod config --stage C configs/pipeline/m84_default.yaml       # what stage C would use
```

There `--set` keys have no section (`--set seed=1`), as with stage files.

## Configuration

Settings are layered, each layer overriding the previous one:

1. the defaults (`cmod.config.RunConfig`; they reproduce the 2025 runs except `centre` and
   `peak_smoothing`, which are `chained` and `null` in 2025);
2. the YAML files given on the command line, in order (stage files, or pipeline files: their
   `run` section, then the section of the stage);
3. `--set KEY=VALUE` options (dotted keys for nested settings, values read as YAML);
4. the shortcut options (`--name`, `--galaxies`, `--filters`, `--programs`, `--max-frames`,
   `--centre`, `--workers`, `--raw-dir`, `--runs-dir`, `--csv`, `--keep-workdirs`).

A run file lists only what changes:

```yaml
# configs/A_fit/m84_validation.yaml
name: m84_validation
galaxies: [M84]
filters: [F150W, EucVISab]
programs: [galfit, imfit]
workers: 4
csv: true
```

```bash
uv run cmod config configs/A_fit/m84_validation.yaml   # resolved configuration of stage A
uv run cmod config --stage B configs/B_synthetic/all_filters.yaml    # of stage B
uv run cmod config --stage pipeline configs/pipeline/all_filters.yaml   # of a pipeline
uv run cmod config --defaults [--stage A|B|C]         # every default of a stage
```

An unknown key, a typo or an invalid value is an error before anything runs. Relative paths
are relative to the current directory. The resolved configuration is saved in every run
(`A_fit/config.yaml`), so `cmod fit runs/<run>/A_fit/config.yaml` repeats a run.

`configs/` has one folder per stage with its run files (`A_fit/`, `B_synthetic/`,
`C_recovery/`), `pipeline/` with pipeline files for `cmod run`, and `defaults/` with
`A_fit.yaml`, `B_synthetic.yaml` and `C_recovery.yaml`, generated copies of the defaults of
each stage, for reference only (`uv run cmod config --defaults --stage A >
configs/defaults/A_fit.yaml`; a test
checks they are up to date). Each stage has its own configuration, with every key it uses
(selection, workers and outputs too).

### Settings

| Key | Default | Meaning |
| --- | --- | --- |
| `name` | `run` | suffix of the run directory |
| `raw_dir`, `runs_dir` | `data/raw/muse`, `runs` | input and output directories |
| `galaxies`, `filters` | `all` | lists of names, or `all` (every galaxy / filter present) |
| `programs` | `[galfit, imfit]` | fitting programs |
| `stage` | `A` | CMOD stage (only A exists: chromatic effect, native resolution) |
| `max_frames` | `null` | fit only the first N frames |
| `workers` | `1` | cubes fitted in parallel |
| `csv` | `false` | also write the results as CSV |
| `keep_workdirs` | `false` | keep every fit directory (by default only failed ones) |
| `pixel_scale`, `zeropoint` | `0.2`, `25.0` | arcsec/pixel and zero point of the input cubes |
| `median_kernel` | `3` | median-filter window (odd), `null` for no filter |
| `inout` | `true` | start each frame from the previous best fit (`false`: from the z = 0 start) |
| `initial_conditions` | `isophotes` | z = 0 start from the isophotes, or `catalog` (hand-set values) |
| `initial_fallback` | `true` | if the isophotes fail: the catalogue values, then the moments of the central source, then a default start (R_e = width/10, n = 2, q = 0.7, PA = 0); `false`: the cube fails (2025) |
| `centre` | `anchored` | centre window (±`centre_offset`) around the z = 0 centre; `chained` (2025) or `free` |
| `crop_factor` | `10` | the z = 0 centre is looked for in the central `1/crop_factor` of the frame |
| `peak_smoothing` | `3.0` | sigma (px) of a Gaussian smoothing before taking the maximum (ties: the most central pixel); `null`: the brightest pixel, as in 2025 |
| `ellipse` | 2025 values | isophote fit (`sma`, `eps`, `initial_pa_deg`, `step`, …) |
| `profile` | 2025 values | Sérsic + exponential profile fit for the initial conditions |
| `psf` | Moffat 2025 | `{fwhm, beta}` (pixels) for a Moffat, or `{path: file.fits}` |
| `galfit` | 2025 values | `constraints`, `timeout` (s per fit), `executable` |
| `imfit` | 2025 values, PA window ±90°, one thread | `gain`, `readnoise`, `sky`, `first_limits`, `inout_limits`, `timeout`, `executable`; the PA ranges over ±`pa_half_width` (90°) around the start, `pa_half_width: null` gives the fixed 2025 window (`[0, 180]` at z = 0, `[1, 179]` after); `max_threads: 1` (IMFIT `--max-threads`: on these images one thread is ~4× faster than every core; `null` is 2025) |
| `redshift_frame` | `cmb` | local redshift used for the kpc scale: `heliocentric` or `cmb` |
| `cosmology` | `{h0: 70, omega_m: 0.3}` | flat ΛCDM for the kpc scale |

Some defaults are under review (PSF, IMFIT noise settings, cosmology, redshift frame); see
[physics_backlog.md](physics_backlog.md). Changing them changes the physics of the results.

## Stages B and C: synthetic injection and recovery

Design and provisional choices in [injection.md](injection.md). On a run with stage A:

```bash
uv run cmod synthetic runs/<run> configs/B_synthetic/all_filters.yaml       # B_synthetic/
uv run cmod synthetic runs/<run> --redshifts 0.5 1.0 2.0 --realizations 5 --workers 4
uv run cmod recover runs/<run> configs/C_recovery/all_filters.yaml         # C_recovery/
uv run cmod recover runs/<run> --new-run --start inout --name inout   # another refit, new run
uv run python scripts/plot_injection.py runs/<run>   # C_recovery/figures
```

Each writes its folder into the run it reads (`--new-run`: into a new run directory, whose
manifest points to the run it read). Stage C reads only the synthetic cubes (their header
has the target grid), the PSFs and the truth tables of stage B, not its configuration. Its
selection is `all` by default (every cube and plane stage B made); `--galaxies`, `--filters`,
`--programs`, `--realizations` (indices) and `--redshifts` (planes) refit a part of them.

The target telescope of each filter (pixel scale, zeropoint, PSF, depth) comes from
`cmod/data/telescopes.yaml`, and which telescope each filter uses (and its own PSF FWHM,
zeropoint or depth, if different) from `cmod/data/filters.yaml` (placeholder values, see
[injection.md](injection.md)).

Settings of stage B (`--set KEY=VALUE` or YAML; defaults in parentheses): `on_limit` (`inject` or
`skip` the frames with a stage-A parameter on a limit), `redshifts` (`all`, a list, or
`{low, high, step}`), `realizations` (1), `seed`, `magnitude_law` (`cosmological` or `none`),
`target.pixel_scale`, `target.zeropoint`, `target.psf_fwhm_arcsec` or `target.psf_path`
(null: per filter from the catalogue; a value applies to every filter), `target.image_size`
(301, odd), `background.kind` (`gaussian` with `background.sigma`, 0.001, or `depth` from the
catalogue's 1σ limit or `background.sb_limit`), `extensions` of the synthetic cubes,
`workers`, `csv`, `keep_workdirs`. Settings of stage C: `start` (`moments`, `isophotes`,
`perturbed_truth`, `inout`), `inout_first`, `multistart` (more starts when the first fit has
chi2_nu above 1.2; the lowest chi-squared wins, see injection.md), `perturbation`, `timeout`,
`imfit_max_threads`
(1), the selection, `workers`, `csv`, `keep_workdirs`.

The synthetic cubes (`B_synthetic/synthetic/*.fits`) open directly in DS9 as cubes (one plane
per z); the other extensions are `[SIGMA]`, `[MODEL]` and the `[REDSHIFTS]` table.

## Reading the results

```python
from pathlib import Path
from cmod.results import read_results

df = read_results(Path("runs/20261120_162228_quick/A_fit/results"))  # every galaxy, one table
m84 = df[(df.filter == "F150W") & (df.program == "galfit")]
df.attrs["provenance"]["M84"]  # version, commit, inputs
```

The columns are described in [outputs.md](outputs.md).

## Figures: `cmod plot`

Stages A and C draw their figures when they end (`A_fit/figures/`, `C_recovery/figures/`), so
`cmod fit`, `cmod recover` and `cmod run` leave them with the results; `plot: false` (also in
the `run` section) or `--no-plot` skips them. A figure that fails is only a warning. `cmod plot`
draws them again, e.g. with other pairs or format, without fitting anything:

```bash
uv run cmod plot runs/<run>                           # every stage with results (A and C)
uv run cmod plot runs/<run> --stage C                 # one stage
uv run cmod plot runs/<run> --programs galfit --filters F150W F444W --format png
uv run cmod plot runs/<run> my_plots.yaml --set "pairs=[[n, magnitude]]" --latex
```

The figure of the 2024 analysis, from `results/` into `figures/` of the stage: one panel per
filter (a row per photometric system, at most `max_columns` a row), two parameters per panel,
each on its own y axis and colour, the redshift at the bottom and the emitted wavelength (nm)
at the top. The ticks go evenly from the minimum to the maximum of every axis, so both are read
at a glance; failed fits are left out. Four kinds of figure (`layouts`, all by default), each
in its own folder of `figures/`, one per galaxy and program:

- `by_pair/<galaxy>_<program>_<left>_<right>.pdf`: one figure per pair of parameters, every
  filter (a row per system);
- `by_system/<galaxy>_<program>_<system>.pdf`: one figure per photometric system, its filters as
  columns and every pair as its own row;
- `ratios/<galaxy>_<program>_<system>.pdf`: one figure per system with, for each parameter of
  `ratios` (n and R_e in kpc), each filter over the reddest filter of the system at the same z
  (left axis, coloured) and over itself at z = 0 (right axis, black), as in 2024;
- `comparison/` (stage C only): one parameter per panel and one y axis, so every curve shares
  the same range: stage A (the galaxy at its local distance, the `intrinsic_*` columns) as a
  dashed grey line, the injected truth of stage B (the `true_*` columns: the stage-A fit at that
  z, with the dimmed magnitude and the size in arcsec at the distance of z) as a black line and
  the recovered values as points. Stage A and the truth differ only where the distance enters
  (magnitude, R_e in arcsec); in kpc and for n, q and PA they are the same curve. Under every
  panel, the residual: recovered over truth for sizes, recovered minus truth otherwise (PA
  wrapped to ±90°), with a line where they agree (`residual` and `period` of each parameter in
  plots.yaml; `residuals: false` leaves it out). `comparison/by_parameter/<galaxy>_<program>_<parameter>.pdf` has
  every filter, `comparison/by_system/<galaxy>_<program>_<system>.pdf` every parameter of
  `comparison` (magnitude, n, R_e in kpc and arcsec, q, PA) for one system. With several
  realizations the points are their median and the bars their 16th to 84th percentiles.

The default pairs (n and magnitude, R_e in kpc and arcsec, x and y, q and PA) and the style of
every parameter (label, colour, marker, `log` axis: R_e in arcsec is logarithmic, from the
local distance at z = 0 to tenths of an arcsec) are in `cmod/data/plots.yaml`; a plot file
changes any of them:

```yaml
pairs: [[n, r_e_kpc], [magnitude, chi2_nu]]
parameters:
  n: {label: "Sérsic index", color: black}
max_columns: 4
layouts: [by_system, ratios]
ratios: [n, r_e_kpc, axis_ratio]
latex: true          # text rendered by the system LaTeX (math in labels as $...$)
```

`--stage C` draws the recovered parameters of `C_recovery/results/` the same way into
`C_recovery/figures/`, with the median of the realizations that converged at every z (the
title says how many), and adds the `comparison/` figures.

## Development

```bash
uv run ruff format . && uv run ruff check . && uv run mypy
uv run pytest                 # fast tests; oracle tests skip if data/ is missing
uv run pytest --run-slow      # also the slow ones (real GALFIT/IMFIT runs)
```
