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
  same frame (M84 F150W z=0 total counts 2675725.24 vs 2675697.54). Find out which step
  differs before the new package reproduces both.
