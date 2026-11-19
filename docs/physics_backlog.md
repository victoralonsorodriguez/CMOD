# Physics backlog (for the physics session; not implemented during the migration)

Confirmed bugs and open questions are tracked in the maintainer's project status notes.

Found during the migration:

- The 2025 IMFIT runs use `--gain 4.76 --readnoise 5.0625 --sky 100`, hard-coded. Check where
  these values come from and whether they make sense for noiseless synthetic cubes.
- **Initial PA is converted twice.** `py_analysis.py` takes the mean isophote `pa` column (already
  in degrees in photutils tables) and passes it through `rad_to_deg_abs` (radians → degrees)
  before subtracting 90°. M84 F150W gets an initial PA of 213.8° (2013.8° in the February-2025
  code, before `% 360` was added) instead of ≈ −54°. GALFIT converges anyway, but the
  initial value is meaningless.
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
  given. The new package filters by default, as in practice in 2025; `frames.prepare_frame`
  takes `median_kernel=None` to switch it off (to be exposed in the run config).

Approved for after the migration (each one with its own commit and a deliberate oracle update):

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
