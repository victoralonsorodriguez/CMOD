# Synthetic injection and recovery (stages B and C) — design

Status: **design (milestone 0), nothing implemented.** Agreed with the maintainer on
2026-12-08. It replaces the image resampling planned as stages B–D (see
[pipeline.md](pipeline.md)); stage A is unchanged.

## Why

Polychronis Papaderos' cubes carry the CMOD effect (which part of the rest-frame spectrum each
filter sees at each z) but no cosmological scaling: no change of apparent size, distance or
surface-brightness dimming. Resampling the MUSE frames to their apparent size at each z, on the
MUSE grid (0.2″/px), left the galaxies with a few pixels: R_e = 4 kpc is 2.5 px at z = 1.

The galaxies are instead observed on the grid of a target telescope. With 0.03″/px (JWST
mosaics) the same R_e is 16.6 px. The stage-A Sérsic fit of each frame is moved to that grid
as a model, convolved with the target PSF and injected into a real background, and then
refitted.

What this measures, and what not:

- The product is, like stage A, **the evolution of the parameters with z**, now as seen by
  the target telescope. Each parameter (R_e, n, q, PA, magnitude) gets three curves:
  intrinsic (stage A, the CMOD effect alone), injected (the truth: the same galaxy moved to
  each z) and recovered (stage C). Injected minus recovered is the **observational bias on a
  single Sérsic component**; the z where the recovered curve departs or stops converging is
  the limit of the telescope. With several realizations per z, their median and scatter give
  the bias and the error bar, and the fraction of failed fits where the galaxy is lost.
- Structure that a single Sérsic profile does not describe (bars, arms, the detailed CMOD
  morphology) is not carried over. The image-based alternative (the MUSE frame itself
  resampled to the target grid, FERENGI-like) is feasible on this grid and fits the same
  interface (`ImageSource`, see below); it is not planned yet.
- No evolution of the stellar populations; the model is extrapolated beyond the MUSE field.

## Stages

```
stage A (cmod fit)             stage B (cmod synthetic)                              stage C (cmod recover)
MUSE cubes ─► fit per frame ─► B.1 truth + model on the target grid ─► B.2 inject ─► synthetic ─► refit per plane
results/<galaxy>.parquet       kpc → target px, magnitude law, target PSF    background   cubes        results/<galaxy>.parquet
```

Stage B turns each stage-A cube into a **synthetic cube**: the same galaxy, one plane per z,
as the target telescope would see it. Stage C works on the synthetic cubes as stage A works
on the MUSE cubes (with its own starts, see below), so B and C only meet through files.

| Stage | What | Package |
| --- | --- | --- |
| A | Sérsic fit of every MUSE frame, native resolution (existing) | `cmod.pipeline` |
| B.1 | truth table and Sérsic model on the target grid, convolved with the target PSF | `cmod.synthetic` |
| B.2 | model added to a background cutout (with its sigma map and mask), N realizations | `cmod.synthetic` |
| C | refit of every synthetic image, comparison with the truth | `cmod.recovery` |

**One program per chain.** A, B and C use the same program: all GALFIT (model mode `P) 1`)
or all IMFIT (`makeimage` + `imfit`). Mixing programs is not part of the pipeline; it may be
added later as a diagnostic of the inverse crime (see the backlog).

## B.1 Truth table (pure functions)

Input: the stage-A results of one galaxy, filter and program, and the target redshifts. For
each target z, the stage-A frame at that z (frames come every Δz = 0.05; a z that is not a
frame is an error). `redshifts` takes:

- `all` (default): every frame of the stage-A run with z > 0 (the z = 0 frame has no
  counterpart on a target telescope);
- a list: `[0.5, 1.0, 2.0]`;
- a range with an optional step: `{min: 0.5, max: 3.0, step: 0.1}` (the step a multiple of
  the cube's Δz).

- `r_e_kpc` from stage A (local scale of the galaxy, the same for every frame).
- `r_e_arcsec(z) = r_e_kpc / kpc_per_arcsec(z)` (`cmod.cosmology`, the run's cosmology).
- `r_e_px = r_e_arcsec(z) / pixel_scale` of the target.
- n, q and PA are copied.
- Total magnitude, with `magnitude_law`:
  - `cosmological` (provisional): `m(z) = m_A(z) + 5 log10[D_L(z) / D_L(z_loc)] − 2.5 log10[(1 + z) / (1 + z_loc)]`;
  - `none`: `m(z) = m_A(z)` (size only).

  `m_A` is the stage-A magnitude in the cube's zeropoint; for the IMFIT chain it is computed
  from I_e, R_e, n and q with the analytic Sérsic total flux
  (`F = 2π q R_e² I_e n e^{b_n} b_n^{−2n} Γ(2n)`). The truth also gives I_e on the target
  grid (`true_i_e`, in counts of the target zeropoint), so both programs can render it.
  Check on M84 F150W: the GALFIT magnitude and the one computed from the IMFIT fit agree
  within 0.06 mag.
- Centre: the central pixel of the target image, `(size + 1) / 2` in FITS pixels (the size is
  odd, so there is one central pixel).

**Frames that are not injected** stay in the table with `status: skipped` and a `reason`:
failed stage-A fit or parameters flagged as suspect by GALFIT. A parameter on a limit of the
stage-A fit (constraints of GALFIT, limits of IMFIT: n, R_e and q or the ellipticity, within
10⁻⁴ of the range) is written in `on_limit`; with `on_limit: inject` (default) the frame is
injected all the same (the Sérsic model is valid, but that value was set by the constraint,
not by the data), with `on_limit: skip` it is skipped with that `reason`. The column goes on
to the stage-C results, so the recoveries of such frames can be told apart.

Control case (milestone 1): R_e = 4 kpc at z = 1 with the default cosmology and 0.03″/px gives
16.6 px.

## B.1 Model and PSF

- **Model.** GALFIT in model mode (`P) 1`) or IMFIT `makeimage`, directly on the target grid
  (default 301 × 301 px, configurable, always odd), convolved with the target PSF. No image is resampled.
  Header with the zeropoint and `EXPTIME = 1`.
- **Target PSF.** Behind one interface:
  - analytic: circular Gaussian of a given FWHM, odd size, normalised to unit sum in float64
    (provisional for the proof of concept: FWHM 0.145″ for F444W);
  - file: a FITS PSF (STPSF or empirical), checked for odd size and renormalised.
- Check (milestone 2, `tests/integration/test_synthetic_model_render.py`): the flux of the
  noiseless model matches the requested magnitude within 2e-3 mag with both programs, and
  GALFIT and `makeimage` render the same image. What is missing comes from the programs'
  pixel sampling of the central cusp (~1e-3 mag at R_e = 4 px) and from the wings beyond the
  image edges: n = 4 with R_e = 16.6 px loses 0.029 mag in 301 × 301 px (the recovered
  magnitude is the extrapolated total, so it is still compared with the full magnitude).
- Target PSF: the Gaussian is integrated over each pixel (not sampled at the pixel centre),
  so its width stays right when it is barely sampled; by default it spans ±4 FWHM.

## B.2 Background

Behind one interface, `Background.cutout(shape, rng) → (image, sigma, mask)`:

- `GaussianNoise(sigma)`: synthetic white noise, constant sigma map, empty mask (milestones 3
  and 4).
- `MosaicCutouts(science, error, mask?)` (milestone 5): random cutouts of a real mosaic (e.g.
  COSMOS-Web), avoiding the edges and the masked area; the units are read from the header and
  an unknown unit is an error. MJy/sr gives `ZP_AB = −2.5 log10(PIXAR_SR · 1e6) + 8.90`
  (28.09 at 0.03″/px).

N realizations per z (`realizations`, default 1): the same model on a different piece of
background (another noise draw, or another cutout of the mosaic). Each plane has its own seed
(`plane_seed`: the run seed, the galaxy, filter, z and k), so any plane can be regenerated on
its own; the seeds go to the cube and the tables. The program is not part of the seed: the
GALFIT and IMFIT chains of a cube get the same background, so they can be compared plane by
plane. The model of each z is rendered once and reused by every realization.

The synthetic image is `model + background`; the model has no Poisson noise of its own
(backlog).

### Synthetic cubes

The output of stage B is one FITS cube per (galaxy, filter, program, realization), always
written (it is the input of stage C):

```
synthetic/<galaxy>_<filter>_<program>_r00.fits
  IMAGE    (primary HDU) model + background, one plane per z     (the cube stage C fits)
  SIGMA    sigma map per plane
  MASK     mask per plane (non-zero = ignored), if the background has one
  MODEL    noiseless model per plane                             (to check the injection)
  REDSHIFTS table: plane index, z, seed of the plane
```

- Planes in counts of the target zeropoint (MJy/sr when the background is a mosaic in
  MJy/sr), not in mag/arcsec² as the MUSE cubes (the background makes pixels negative).
- Only the injected z have a plane (skipped frames have none); `REDSHIFTS` maps planes to z,
  and `CDELT3` is written when the z are evenly spaced. The header records the target
  (instrument, pixel scale, zeropoint, units, PSF, background) and the stage-A run.
- The target PSF goes next to the cubes (`synthetic/psf_<filter>.fits`).
- In float32, 108 planes of 301 × 301 px are ~39 MB per extension; `MODEL` and `MASK` can be
  left out (`synthetic.extensions`).

## C Recovery

- Input: the synthetic cubes; each plane is fitted with the same program as A and B, with its
  sigma map and mask.
- Start (`start` of stage C):
  - `moments` (default): blind, from the image moments of the synthetic image
    (`photutils.morphology.data_properties`: centroid, ellipticity, orientation, half-light
    radius) and its total flux; milliseconds per image, nothing known about the truth;
  - `perturbed_truth`: the truth perturbed with the realization's generator, with
    configurable relative and absolute perturbations; isolates the bias of the fit from the
    search for initial conditions (milestone 3);
  - `isophotes`: blind, as stage A at z = 0 (isophotes and profile decomposition); seconds
    per image; to compare with `moments`;
  - `inout`: a chain across z, as in stage A. The first z starts with `inout_first`
    (`moments`, `isophotes` or `perturbed_truth`); every later z starts from the fit of the
    previous one, rescaled analytically to its z: R_e (px) times
    `kpc_per_arcsec(z_prev) / kpc_per_arcsec(z)`, magnitude plus the difference of the
    magnitude law between both z, and centre, n, q and PA copied.

  With the first three every synthetic image is fitted on its own, as an observer who sees the
  galaxy at one z only. `inout` only helps convergence: the images of a (cube, program,
  realization) run in order and an error propagates to the next z, so it is an option, not
  the default.
- Several starts (`multistart`, on by default; decided 2026-12-09). A fit can end in a local
  minimum set by its start: without noise (`background.sigma = 1e-7`) GALFIT recovered the
  truth of M84 in V at every z, but IMFIT, started from the moments of a source smaller than
  the PSF (R_e 2.1 px measured, 0.71 px true), converged at n + 1 and R_e + 25 %, chi2_nu 1350
  against 1.00 at the truth. So a plane whose first fit has `chi2_nu > accept_chi2_nu` (1.2: the
  sigma map is the injected noise, so a good fit has chi2_nu near 1) or fails is fitted again
  from: the previous plane's fit rescaled (`previous`), then the first start with R_e minus the
  PSF half-light radius in quadrature (at least `min_r_e`, 0.5 px) and n each of `n` (1, 4),
  until one reaches the threshold. The fit with the lowest chi-squared is kept; both programs
  are treated alike. The results keep every attempt (`starts`: label and chi2_nu), the winner
  in `start_mode` (`moments+previous`, `moments+psf_n1`…) and the flag `multistart_degenerate` when another start
  ended with the same chi-squared (within 1 %) but R_e or n apart (10 %, 0.3).
  Acceptance (M84, V, no noise): IMFIT R_e/true from 1.21 [1.03, 1.26] to 1.000 [1.000,
  1.000] and n − true from +0.99 to 0.00 (93 of 109 planes needed more starts, stage C 50 %
  slower); GALFIT unchanged (every first fit good). The only planes off by more than 2 % are
  z ≥ 5.3, R_e below half a pixel, with chi2_nu ≈ 1: the data do not constrain them.
- Constraints of their own, wider than those of stage A (which hold magnitude and centre
  within ±1).
- A failed fit stays in the table with its status, like stage A.

## Telescope catalogue

`cmod/data/telescopes.yaml` (versioned with the code, like `galaxies.yaml`) describes the
target telescopes: pixel scale and zeropoint of the mosaic, FWHM of the (Gaussian) PSF and a
1σ surface-brightness limit in 1 arcsec². Each filter in `cmod/data/filters.yaml` names its
`telescope` and sets its own PSF FWHM, zeropoint or limit where they differ. **The values are
placeholders** (realistic orders of magnitude, to be replaced with those of the real mosaics):

| filters | telescope | pixel | zeropoint (units) | PSF FWHM | 1σ limit |
|---|---|---|---|---|---|
| F070W–F444W | JWST NIRCam (COSMOS-Web-like mosaics) | 0.03″ | 28.09 (MJy/sr) | 0.030–0.145″ (JDox) | 28.5 |
| EucVISab | Euclid VIS (MER) | 0.1″ | 23.9 (µJy) | 0.17″ | 27.3 |
| EucYab, EucJab, EucHab | Euclid NISP (MER, resampled to 0.1″) | 0.1″ | 23.9 (µJy) | 0.46–0.50″ | 26.3 |
| HSTF435W F475W F555W F606W F814W | HST ACS/WFC | 0.05″ | 25.66–26.49 (e⁻/s) | 0.09–0.10″ | 28.0 |
| HSTF300W F450W F569W F791W | HST WFPC2 (WF) | 0.1″ | 19.4–22.2 (DN/s) | 0.16–0.18″ | 24.5–26.5 |
| Uve Vve Rve Ive | SDSS | 0.396″ | 22.5 (nanomaggies) | 1.2–1.5″ | 24.5–25.5 |
| Jve Hve Kve | UKIDSS (SDSS has no near-infrared bands) | 0.4″ | 22.5 | 0.8″ | 22.5–23.5 |

`target` in the configuration overrides the catalogue: a `pixel_scale`, `zeropoint`,
`psf_fwhm_arcsec` or `psf_path` given there applies to every filter (`null`, the default: the
catalogue value of each filter). `image_size` (301) is common. The stage-B manifest records
the target and noise sigma of every filter; the PSFs go to
`B_synthetic/synthetic/psf_<filter>.fits`.

The noise is `background.kind: gaussian` (default): `sigma` counts per pixel in every filter,
as before. With different zeropoints and pixel scales a fixed sigma means a different depth
in each telescope; `background.kind: depth` takes the sigma of each filter from its 1σ limit
(`sigma = pixel_scale · 10^(−0.4 (limit − zeropoint))`, or `background.sb_limit` for every
filter). Which one becomes the default is pending (`docs/physics_backlog.md`, item 17).

## Command line and configuration

```bash
cmod synthetic RUN [CONFIG.yaml ...] [--set KEY=VALUE] [--galaxies ...] [--new-run]  # stage B
cmod recover RUN [CONFIG.yaml ...] [--set KEY=VALUE] [--start ...] [--new-run]       # stage C
cmod run configs/pipeline/ic719_f444w_poc.yaml                                  # A, B and C
```

Each stage is its own command with its own configuration (`configs/defaults/B_synthetic.yaml`
and `C_recovery.yaml`), layered as in stage A (defaults → files → `--set`). `cmod synthetic` reads stage A
of the run (its `config.yaml`, `manifest.json` and `results/`), so one stage-A run serves
every target telescope; `cmod recover` reads the synthetic cubes, PSFs and truth tables of
stage B, so the same cubes can be refitted with another start (`--new-run`). The selection
of stage C is `all` by default: every cube and plane stage B made. Sketch of stage B:

```yaml
name: ic719_f444w_poc
galaxies: [IC719]
filters: [F444W]
programs: [galfit]
redshifts: all                    # or [0.5, 1.0, 2.0], or {min: 0.5, max: 3.0, step: 0.1}
realizations: 1
seed: 20261208
magnitude_law: cosmological       # or none
image_size: 301                   # odd: one central pixel
on_limit: inject                  # or skip: frames with a stage-A parameter on a limit
target: {}                        # overrides of the catalogue entry (pixel_scale, psf, ...)
background: {kind: gaussian, sigma: 0.001}   # or {kind: depth} (sb_limit of the catalogue)
extensions: [image, sigma, mask, model]
workers: 4
```

and of stage C:

```yaml
start: moments                    # or isophotes, perturbed_truth, inout
inout_first: moments              # first z of the inout chain
multistart: {enabled: true, accept_chi2_nu: 1.2, n: [1, 4], previous: true, min_r_e: 0.5}
imfit_max_threads: 1              # IMFIT --max-threads (null: every core, much slower)
perturbation: {r_e: 0.2, n: 0.3, magnitude: 0.3, axis_ratio: 0.1, pa_deg: 10}
realizations: all                 # or a list of indices; also galaxies, filters, redshifts
workers: 4
keep_workdirs: false              # fit directories (residuals, logs) of every fit
```

Defaults: every frame, one realization, Gaussian noise (no real background is available
yet), blind start from the moments. Every value is provisional (see the backlog section
"Before any scientific result").

## Run directory

`B_synthetic/` and `C_recovery/` of the run they read (or of a new run with `--new-run`);
the run log `cmod.log` is at the top, see [outputs.md](outputs.md):

```
B_synthetic/config.yaml, manifest.json   the manifest also records the stage-A run (path,
                             commit, md5 of its results) and the target of every filter
B_synthetic/truth/<galaxy>.parquet     B.1 truth table, skipped frames with their reason
B_synthetic/synthetic/<galaxy>_<filter>_<program>_r00.fits   synthetic cubes (see above)
B_synthetic/logs/<galaxy>_<filter>_<program>.log
C_recovery/config.yaml, manifest.json  the manifest records the stage-B run
C_recovery/results/<galaxy>.parquet    one row per (filter, program, z, realization)
C_recovery/figures/                    curves of scripts/plot_injection.py
C_recovery/logs/<galaxy>_<filter>_<program>_r00.log
C_recovery/work/<galaxy>/<filter>/<program>/r00/z1.00/   fit directories (failed fits; all
                             with keep_workdirs), with the residual image
```

Parallelism (`cmod.runtime.execute`): stage B runs one task per (cube, program), which
renders the model of every z once and writes one synthetic cube per realization; stage C runs
one task per synthetic cube, its planes in order (needed by `start: inout`; the other
starts could go finer if the workers are idle).

## Results table

Keys: `galaxy`, `filter`, `program`, `z`, `realization`.

| Group | Columns |
| --- | --- |
| intrinsic (stage A) | `intrinsic_r_e_kpc`, `intrinsic_r_e_arcsec` (at the local distance, as in the cube), `intrinsic_n`, `intrinsic_axis_ratio`, `intrinsic_pa_deg`, `intrinsic_magnitude` |
| injected (truth) | `true_x`, `true_y`, `true_magnitude`, `true_r_e` (px), `true_r_e_arcsec`, `true_n`, `true_axis_ratio`, `true_pa_deg` |
| start of the refit | `start_*` |
| recovered | `x`, `y`, `magnitude`, `r_e`, `r_e_arcsec`, `r_e_kpc`, `n`, `axis_ratio`, `pa_deg`, with `*_err` |
| fit | `status` (`ok`, `failed`, `skipped`), `reason`, `chi2`, `chi2_nu`, `suspect`, `flags`, `seconds` |
| provenance | `instrument`, `pixel_scale`, `zeropoint`, `kpc_per_arcsec`, `psf`, `background`, `seed` |

## Modules

| Module | Content |
| --- | --- |
| `cmod.runtime` | done: shared by the three stages, moved out of `cmod.run`: run directory, manifest, run and task logs, worker pool and progress events for any task with a `label`, `frames` and `log` (refactor, no change of behaviour) |
| `cmod.fitting.galfit` | sigma image and mask options of `feedme_text` (defaults: the stage-A files, checked by the oracle tests) |
| `cmod.fitting.imfit` | sigma image (`--noise`) and mask, and an I_e range relative to the start (`ImfitLimits.i_e_factor`); same rule |
| `cmod.psf` | target PSFs (analytic and file) |
| `cmod.synthetic.truth` | B.1 truth table (pure): redshift selection, magnitude law, analytic Sérsic flux, skipped frames |
| `cmod.synthetic.model` | model on the target grid (GALFIT `P) 1` or `makeimage`) |
| `cmod.synthetic.background` | `Background` interface, `GaussianNoise` (done), `MosaicCutouts`; `plane_seed` |
| `cmod.synthetic.cube` | synthetic cube in memory, FITS writer and reader (done) |
| `cmod.synthetic.build` | stage B for one (cube, program): models once, one cube per realization (done) |
| `cmod.recovery` | `starts` (`perturbed_truth` done; `moments`, `isophotes`, `inout` with milestone 4), `refit` (one image, sigma, mask, constraints of its own), results rows |
| `cmod.stages` | done: stage directories (`A_fit`, `B_synthetic`, `C_recovery`), outcomes shared by B and C |
| `cmod.synthetic_run`, `cmod.recover_run` | done: `cmod synthetic` (stage B) and `cmod recover` (stage C), each with its configuration |
| `scripts/plot_injection.py` | intrinsic / injected / recovered against z |

## Milestones

Each ends with a review and a pull request from `feature/synthetic` (or a branch per
milestone); tolerances and details are decided as the milestones come.

0. **Design** (this document), roadmap and backlog updated.
1. **Truth table** (`cmod.synthetic.truth`, done). Test: 4 kpc at z = 1 and 0.03″/px ≈
   16.6 px. The `cmod.runtime` refactor moves to milestone 4, where stages B and C need it.
2. **Model and target PSF** (`cmod.psf.target_psf`, `cmod.synthetic.model`, done). Test: the
   flux of the noiseless model matches the requested magnitude.
3. **Closed loop without noise** (`cmod.recovery`, done;
   `tests/integration/test_recovery_closed_loop.py`, `--run-slow`). From the perturbed truth,
   GALFIT and IMFIT recover the injected model exactly, to the precision they print (four
   cases: R_e 5–30 px, n 1–4, q 0.3–0.83); the test tolerances are 1e-3 relative in R_e and
   n, 1e-3 in q and magnitude, 0.1° in PA and 0.01 px in the centre. Exact recovery is the
   inverse crime of a noiseless loop: it validates the conventions (centre, PA, magnitude,
   I_e), not the method. Time per fit on 301 × 301 px: GALFIT ~14 s (convolution box = the
   whole image), IMFIT ~1.5 s.
4. **End to end with Gaussian noise** (done), with the `cmod.runtime` refactor and
   `cmod inject` (now `cmod synthetic` and `cmod recover`): IC719, F444W, first z = 0.5, 1
   and 2 with 2 realizations to check the machinery, then every frame up to z = 2 with the
   defaults (`configs/pipeline/ic719_f444w_poc.yaml`, 82 fits in ~2 min with 4 workers), with
   the figure of the three curves (`scripts/plot_injection.py`). With `sigma = 0.01` every plane is
   recovered, χ²ν ≈ 1, and the recovered curves follow the injected ones within their errors;
   the noise level is still arbitrary (backlog). Stage A needs to reach z = 2 only
   (`max_frames: 41`) and uses the stacked MUSE PSF
   (`psf.path=data/legacy_runs_v1/psf_small_stacked_original_flux_norm.fits`).
5. **Real background** once the mosaic, error map and PSF are provided (nothing is downloaded
   without asking).

**Done** means: one command reproduces milestone 4 and the figure shows whether R_e and n are
recovered, and up to which z.
