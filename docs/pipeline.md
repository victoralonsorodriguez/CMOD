# Pipeline

What `cmod fit` (stage A) does to each cube, which module does it, and the conventions it follows. The
numerics are those of the 2025 Master code (`legacy/master_2025`, commit `cc8745f`), migrated
step by step with a test against its outputs; deliberate differences are listed at the end.

## Stages

CMOD (Papaderos, Östlin & Breda 2023) moves a local galaxy to higher redshift. The input cubes
already hold one frame per simulated redshift with the chromatic effect (the rest-frame band
seen through each filter), with no cosmological scaling. The package is organised by stages:

| Stage | What | Status |
| --- | --- | --- |
| A | Sérsic fit of every frame, chromatic effect only, native resolution | implemented |
| B.1 | Sérsic model from stage A on a target telescope grid (size, magnitude, PSF at each z) | designed |
| B.2 | model injected into a real background of the target | designed |
| C | refit of the synthetic images, comparison with the injected values | designed |

Stages B and C replace the image resampling planned before (dimming, resampling, PSF and
noise applied to the MUSE frames); their design is in [injection.md](injection.md). Every row
of the results carries its stage.

## One cube, step by step (stage A)

`cmod.pipeline.run_cube` chains the layers for one cube and one fitting program.

1. **Counts** (`cmod.photometry`). Surface brightness to counts per pixel,
   `counts = 10^((μ − 2.5 log10(pixel_scale²) − zeropoint) / −2.5)`. Padding (pixels equal to
   the first pixel) becomes the program's value: NaN for GALFIT, 0 for IMFIT.
2. **Frames** (`cmod.frames`). Frame k is at `z = round(k · CDELT3, 2)`. Each frame goes
   through a 3×3 median filter (`median_kernel`, optional), which smooths the constant
   Voronoi cells.
3. **Initial conditions of the z = 0 frame** (`cmod.isophotes`, `cmod.initial_conditions`).
   With `initial_conditions: catalog` they are the hand-set values of the galaxy (R_e, n, q,
   PA; the centre is still the brightest pixel, and IMFIT starts I_e at a fifth of the peak);
   by default they come from the isophotes:
   - centre: the maximum of the frame smoothed with a Gaussian of `peak_smoothing` = 3 px
     (sigma), in the central `1/crop_factor` of the frame; ties go to the pixel closest to
     the image centre (2025: the brightest pixel, `peak_smoothing: null`);
   - elliptical isophotes (photutils) with the centre fixed, trying the initial position
     angles in order until one converges;
   - the profile `ln I(sma)` is split by a broken-line fit; the inner part is fitted with a
     Sérsic profile (→ n, R_e, I_e) and the outer part with an exponential;
   - axis ratio and PA: means over the outer isophotes;
   - if the isophotes fail (`initial_fallback`, on by default): the catalogue values of the
     galaxy, else the moments of the central source, else a default start; the source is in
     the `initial_conditions` column (`fallback_*`).
4. **PSF** (`cmod.psf`). A circular Moffat rendered by GALFIT as large as the frame (one
   pixel larger along even axes, so it has a central pixel), normalised to unit sum; or a PSF
   image from a file. Every fit directory gets a copy as `psf.fits`.
5. **Fits** (`cmod.fitting`). One Sérsic component per frame, in a directory of its own
   (`cwd` of the program, with a timeout):
   - z = 0 starts from the initial conditions;
   - with `inout: true` (default) every later frame starts from the best fit of the previous
     one, with the program's rules (`GalfitBackend.next_model`, `ImfitBackend.next_model`);
     with `inout: false` every frame starts from the same z = 0 initial conditions, with the
     z = 0 limits;
   - GALFIT: total magnitude, R_e, n, q, PA, with the constraints file of 2025;
   - IMFIT: I_e, R_e, n, ellipticity, PA, with parameter limits (wider at z = 0) and the
     2025 gain, read noise and sky;
   - a failed fit is recorded; with inout the chain continues from the last good start.
6. **Results** (`cmod.results`). One row per frame, the kpc scale from `cmod.cosmology`
   (see [outputs.md](outputs.md)).

`cmod.run` runs every (cube, program) of the configuration, in parallel across cubes, and
writes the run directory, with the infrastructure of `cmod.runtime` (run directory,
manifest, run and task logs, worker pool, progress events), shared with stages B and C; `cmod.cubes` finds the cubes, `cmod.config` validates the settings,
`cmod.cli` is the command line; `cmod.progress` draws its progress bars.

## Modules

| Module | Role |
| --- | --- |
| `photometry` | μ ↔ counts ↔ magnitudes, padding (pure functions) |
| `frames` | redshift of each frame, median filter |
| `isophotes` | centre, isophote fit |
| `initial_conditions` | profile decomposition, initial Sérsic guess, PA conversion |
| `psf` | Moffat PSF (via GALFIT) or PSF file |
| `fitting/` | `SersicModel`, `FitResult`, `FitBackend`; GALFIT and IMFIT backends (input files, run, parsing) |
| `pipeline` | one cube, one program (`run_cube`) |
| `cosmology` | kpc/arcsec from a redshift, which z applies to a frame |
| `catalogs` | filters and galaxies shipped in `cmod/data/*.yaml` |
| `results` | results tables, parquet/CSV with provenance |
| `provenance` | code version, commit, environment, input sizes, dates and md5 |
| `config`, `cubes`, `run`, `cli` | configuration, input discovery, runs, command line |

Physics lives in pure functions (arrays in, arrays out); files are read and written at the
edges (`pipeline`, `psf`, `results`, `run`).

## Reference data

- `cmod/data/filters.yaml`: the filters of the cubes, with system, SVO reference wavelength
  (Å) and plot label.
- `cmod/data/galaxies.yaml`: the 15 galaxies of the MUSE sample, with heliocentric redshift,
  morphology and coordinates (bachelor thesis table, NED), velocity in the 3K CMB frame (NED)
  and the initial parameters set by hand in the bachelor thesis. No kpc scales: they are
  computed from the redshift.

## Conventions

- **Pixels.** NumPy arrays are `[row, col]`, 0-based. GALFIT and IMFIT use 1-based FITS
  pixels `(x, y) = (col + 1, row + 1)`. The z = 0 start is the brightest pixel converted to
  FITS pixels (`CentralPeak.fits_xy`); later frames start from the program's own output. The
  centre may move ±1 px (`centre_offset`) around the z = 0 centre in every frame
  (`centre: anchored`): the galaxy is the same in every frame, so the centre should not move.
  2025 measured the window from each frame's start (`centre: chained`), which lets the centre
  drift by one window per frame; `centre: free` removes the constraint.
- **Position angle.** photutils measures from +x; GALFIT and IMFIT from +y, counter-clockwise.
  The initial PA is converted (`pa_fit = pa_photutils − 90`, folded into [−90, 90)); the
  results fold every PA into [−90, 90).
- **Shape.** GALFIT fits the axis ratio q = b/a; IMFIT the ellipticity 1 − q. Each program
  keeps its own parametrisation along the chain; the results give both.
- **Units.** R_e in pixels (and arcsec, kpc in the results), I_e in counts/pixel, magnitudes
  with the cube's zero point, wavelengths in Å.

## Differences from the 2025 code

On purpose, each with its test:

- initial PA converted from the photutils convention (2025 passed it unconverted);
- z = 0 centre written in 1-based FITS pixels (2025 wrote the 0-based index, so the fitted y
  stayed on the ±1 px limit, y = 159.0 for M84 F150W);
- photutils 3 isophotes (2025: photutils 1.x; the isophotes agree to ~1e-6 in median), which
  move the z = 0 fit slightly;
- median filter optional; failed fits kept; settings validated; results unrounded, one table
  per galaxy, with provenance;
- kpc scale computed from the redshift with one cosmology (2025 used a fixed table of NED
  scales).

Open physics questions (PSF, IMFIT noise settings, profile-fit weights, cosmology)
are in [physics_backlog.md](physics_backlog.md); software plans in [roadmap.md](roadmap.md).

## Validation

`tests/oracle/` compares each layer with the 2025 outputs (`data/oracle/master_2025`). The
full stage-A run `configs/A_fit/m84_validation.yaml` (M84, F150W and EucVISab, GALFIT and
IMFIT, 109 frames each, run 2026-11-20) reproduced the 2025 tables:

- every frame fitted, none failed;
- z > 0: identical parameters (the only differences are the 2025 rounding of the IMFIT axis
  ratio to 3 decimals, ≤ 5e-4);
- z = 0: within 3e-3 px in R_e and 5e-3° in PA (photutils 3 isophotes).

That run predates the centre fix. With the 1-based centre (M84 F150W, first 3 frames) the
z = 0 centre leaves the limit (y = 159.67 with both programs, as the 2025 inout chain reached
from z = 0.05 on), χ²ν drops from 0.239 to 0.222 (GALFIT) and from 0.627 to 0.600 (IMFIT), R_e
and n change by < 0.1 % and the
later frames agree with 2025 within 1e-4.
