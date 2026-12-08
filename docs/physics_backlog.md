# Physics backlog (for the physics session; not implemented during the migration)

Confirmed bugs and open questions are tracked in the maintainer's project status notes.

Found during the migration:

- The 2025 IMFIT runs use `--gain 4.76 --readnoise 5.0625 --sky 100`, hard-coded. Check where
  these values come from and whether they make sense for noiseless synthetic cubes.
- **[FIXED 2026-11-19 in `initial_conditions.photutils_to_fit_pa`] Initial PA is converted twice.** `py_analysis.py` takes the mean isophote `pa` column (already
  in degrees in photutils tables) and passes it through `rad_to_deg_abs` (radians → degrees)
  before subtracting 90°. M84 F150W gets an initial PA of 213.8° (2013.8° in the February-2025
  code, before `% 360` was added) instead of ≈ −54°. GALFIT converges anyway, but the
  initial value is meaningless.
  Conventions: photutils measures the PA counter-clockwise from +x (radians internally,
  degrees in its tables); GALFIT ("Up=0, Left=90") and IMFIT measure it counter-clockwise
  from +y, in degrees. So the correct initial value is `pa_photutils_deg - 90`, folded into
  (−90, 90] for GALFIT and [0, 180) for IMFIT. Check on M84 z=0: photutils mean outer PA
  35.95° (F150W) and 37.16° (EucVISab) → −54.05° and −52.84°; the fits converge to −53.7° /
  −54.2° (F150W) and −50.6° (EucVISab), so the `- 90` is right and only the extra
  radians-to-degrees conversion is wrong.
- **The fit at z=0 is very sensitive to the PSF.** Same data and same initial file, M84 F150W
  z=0: R_e = 87.9 px (2025-03 Moffat "large" PSF), 87.3 px (2024-11 large PSF, one pixel
  off-centre), 105.2 px (small stacked PSF), and the February-2025 oracle had 80.8 px with an
  unknown PSF. Zero-padding the small PSF to the image size gives the same result as the small
  PSF (105.2 px), so padding is not the cause. The PSF choice must be explicit, recorded and
  justified.
- **The "large" Moffat PSF does not look like the MUSE PSF it should represent.** The small
  stacked PSF (55×55 px, `psf_small_stacked_original_flux_norm.fits`) has FWHM ≈ 3.4 px and 43 %
  of the flux within r < 3 px. The Moffat built by `create_psf` (FWHM 2.0336, β 1.8781) has
  FWHM ≈ 2.5 px and 72 % within r < 3 px. Check where 2.0336/1.8781 come from (units? fit to
  which PSF?).
- With the same code, the GALFIT and IMFIT paths write slightly different counts FITS for the
  same frame (M84 F150W z=0 total counts 2675725.24 vs 2675697.54). Cause (confirmed
  2026-11-19): the padding is set to `NaN` for GALFIT and `0` for IMFIT *before* the 3×3
  median filter, so the filter mixes the padding into the edge of the galaxy differently.
  M84 F150W z=0: 335 of 89462 galaxy pixels differ, and 350 `NaN` padding pixels become
  finite in the GALFIT frame. Decide whether the filter should run before the padding is
  masked, or ignore the padding.
- The median filter cannot be switched off: `py_analysis.py` applies it when
  `'--inout' not in argv or '--original' not in argv`, which is true unless both flags are
  given. The new package filters by default, as in practice in 2025, and `median_kernel: null`
  switches it off (done; with `inout` it gives the four modes of the bachelor thesis).
- **Weights of the profile fits.** `py_initial_condition.py` passes `sigma = ln(intens_err)`
  to `curve_fit`; the error of `ln I` is `intens_err / intens`. `ln(err)` is even negative
  when `err < 1`. Kept in `cmod.initial_conditions` for parity.
- **IMFIT PA folding.** At z=0 the IMFIT input PA is brought into [0, 180] by adding or
  subtracting **90°** (should be 180° for an orientation). Only affects the initial value.
- **[FIXED 2026-12-08 in `isophotes.CentralPeak.fits_xy`] Centre off by one pixel.** The brightest pixel is found with 0-based NumPy indices and
  written as is to the GALFIT/IMFIT inputs, which use 1-based pixel coordinates. M84 F150W:
  written (176, 158); the centre is only allowed to move ±1 px (GALFIT constraints file,
  IMFIT limits), and at z=0 both fits end exactly on the limit, y = 159.0 (x = 176.78 GALFIT,
  176.69 IMFIT). The fitted centre is therefore pinned by the constraint, not by the data.
  Without inout every frame restarts from that centre, so y stays at 159.0 at every z. Now
  written as (177, 159): both programs reach y = 159.67 at z = 0, inside the limits, with or
  without inout. The ±1 px limit itself is intended (same galaxy in every frame).
- The `-hr` command-line switch of `py_initial_condition.py` (keep every other isophote in the
  bulge fit) was not used in the 2025 runs and is not migrated.
- **GALFIT parameters flagged with `*`** (problems such as hitting a constraint) were set to
  NaN by the 2025 parser, and that NaN was then written as the next frame's initial value,
  which breaks the inout chain. `cmod.fitting.galfit.parse_header` keeps the value and lists
  it in `FitResult.suspect`; decide what the pipeline does with it.
- The 2025 IMFIT parser could not read negative numbers (`[\d\.]+`); fixed in
  `cmod.fitting.imfit.parse_bestfit`. Harmless in 2025 (PA limited to [0, 180]).
- **PSF normalisation in float32.** The Moffat image (sum ≈ 4e9) is normalised with a
  float32 sum; with NumPy 2 the result even depends on the byte order of the array (two
  summation paths). Normalise in float64 after the migration.
- **The z=0 initial conditions are unstable.** For M84 F150W, the 2025 isophotes give an
  initial Sérsic R_e = 36.7 px, n = 1.23; the photutils 3 isophotes (median differences
  ~1e-6) give R_e = 100.0 px (the upper limit of the profile fit) and n = 2.25. GALFIT and
  IMFIT still converge to the same fit (ΔR_e ≈ 1e-3 px), but the bulge/disk decomposition
  is ill-conditioned (see also `sigma = ln(err)`). Revisit with the initial-geometry item.
- **kpc scale with resampling.** `r_e_kpc` uses the constant local kpc/arcsec of each galaxy
  (`cmod/data/galaxies.yaml`, the 2025 table). When the resize/resampling stage (C) is
  implemented, the scale must follow the resolution of each frame (maintainer, 2026-11-20).
- The 2025 plots titled the Johnson U–K filters "SDSS" (`cmod/data/filters.yaml`, system
  `Johnson`); check whether that title is intended.
- **Source of the kpc/arcsec scales (found 2026-11-20).** The 2025 table is NED's
  "Scale (Cosmology Corrected)": redshift in the 3K CMB frame with NED's flat ΛCDM (H0 = 67.8,
  Ωm = 0.308), as NED gave it in 2024 (within 1–2 % today; NGC788 and NGC3393 ~4 %, their NED
  redshift changed). It is not the heliocentric z with Wright's CosmoCalc (H0 = 69.6,
  Ωm = 0.286, used in the October-2025 refactor), which differs by −15 % to +35 % (M84: 0.071
  vs 0.095, Virgo galaxy with a large peculiar velocity). The October-2025 refactor also
  hard-coded 0.12 kpc/arcsec in `arcsec_to_kpc` and mixed redshifts and scales in
  `zlocal_correction`. Decided: compute the scale from the redshift (next entry). Possible
  later: redshift-independent distances (NED "Mean Distance") for the nearest galaxies.
- **Intended kpc scale per frame (maintainer, 2026-11-20).** The galaxy table should give a
  local redshift (from NED), not a scale; the pipeline computes `kpc_per_arcsec(z)` with one
  cosmology. The frame at z = 0 uses the galaxy's local z instead (the scale would collapse to
  0, and nothing is at z = 0); frames at z > 0 use their own z. That was the purpose of the
  2025 `FlatLambdaCDM(H0=70, Om0=0.3)` code plus the "z=0 factor correction" table
  (`py_galfit_kpc_correction.py`); 2025 ended up applying the z=0 value to every frame.
  Default cosmology: H0 = 70, Ωm = 0.3, as in that code; exact values to be decided later.
  Which redshift is "local" (heliocentric or CMB frame) is a configuration choice, to be
  decided with the tutors (M84: 0.070 vs 0.093 kpc/arcsec with the default cosmology).
  Implemented in `cmod.cosmology` (`kpc_per_arcsec`, `scale_redshift`); the catalogue keeps
  `z_helio` and `cz_cmb`, no scales. The frame z applies
  only where the frame is resampled to that z (stage C); at native resolution (stages A, B)
  the pixels still subtend the galaxy's own distance, so the local scale is the right one.

- The mean outer PA is a plain mean; it breaks if the PAs straddle the 0/180 wrap. Use a
  circular mean of `2·PA`.

- **Compute counts in float64.** `photometry.surface_brightness_to_counts` keeps the 2025
  float32 arithmetic only for bit parity; the maintainer is fine with float64. The change
  moves the counts at the 1e-6 level (and the z=0 isophote PA by up to 3.5°, see
  `legacy/README.md`), so it must go in after the parity tests are in place.

- **Automatic initial geometry for the isophotes.** Replace the fixed start (brightest
  pixel, sma = 50 px, eps = 0.5, brute-force PA grid 2..178°) with the image moments
  (`photutils.morphology.data_properties`: centroid, ellipticity, orientation) and an sma
  from the half-light radius; keep the PA grid only as a fallback.
- **Coarser isophote step.** `step = 0.01` gives ~583 isophotes and ~60 s per frame; ~0.1
  should be enough for initial conditions. Check the effect on the fits first.

Before producing the final results:

- Upgrade the dependencies to their latest releases (`uv lock --upgrade`), run the full test
  suite and regenerate the results with the upgraded environment.

Not migrated yet, must come back:

- **Plots.** The 2025 figures (`py_plot_analysis.py`, `py_plot_general.py`,
  `py_plot_images.py`, `py_plot_profiles.py`, `py_plot_configration.py` and the plotting
  parts of `py_isophote_fitting.py` and `py_initial_condition.py`) took a lot of work and have
  to be reproduced as a separate `cmod plot <run>` that reads the results table.

## Stage C (resize to the apparent size at z): agreed so far (maintainer, 2026-11-20)

- Optional, independent of the median filter, the inout chain and the initial conditions;
  without it every frame keeps the original size (stage A).
- Without inout, each frame starts from the z = 0 initial conditions rescaled analytically to
  its z (R_e and centre by the resize factor), not from the unscaled z = 0 values.
- Everything that depends on the resize (PSF of the resized frames, flux conservation of the
  resampling, the resize factor itself, median filter before or after) is designed when
  stage C is implemented. The kpc scale is ready (`cosmology.scale_redshift`).
