# Physics backlog (for the physics session; not implemented during the migration)

Confirmed bugs and open questions are tracked in the maintainer's project status notes.

Found during the migration:

- **[DECIDED 2026-12-09: `imfit.max_threads: 1`] IMFIT on every core was slower.** IMFIT
  uses every core by default; on a 301 × 301 synthetic plane (12 cores) one fit took 4.0 s
  against 0.9 s with `--max-threads 1` (0.5 s with 2), and with 6 workers the machine was
  oversubscribed (13 s per plane in stage C of NGC3393 F277W). Stage A and C now pass
  `--max-threads 1` (`imfit.max_threads`, `imfit_max_threads` of stage C; `null` is 2025). Only
  the speed changes (the 2025 oracles still pass).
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
- **[DECIDED 2026-12-08: `centre: anchored` by default] The ±1 px window followed the inout
  chain.** 2025 measured the window from each frame's start, the previous best fit, so the
  centre could move one pixel per frame. In IC719 (run of 2026-12-08, all filters) the fitted
  centre drifted up to 90 px (GALFIT) and 56 px (IMFIT) in the blue filters (F070W, F090W,
  EucVISab, HST F435W-F814W) and ≤ 2 px from F200W on. The galaxy does not move: the light
  centroid within 20 px of the nucleus stays within 2 px at every z. What changes in the blue
  filters at high z (rest-frame UV) is the light distribution: the nucleus loses its contrast
  (F070W: 17.3 → 23.6 mag/arcsec² at the centre from z = 0 to 3.2, while the outskirts fade
  about 3 mag less) and the light becomes lopsided (59 % of the flux on one side of the minor
  axis at z = 3.2). A single Sérsic with a free centre then sits 85 px from the nucleus
  (F070W z = 3.2: n = 5.5, R_e = 336 px, χ²ν 0.515) against n = 1.8, R_e = 281 px and χ²ν 0.536
  with the centre on the nucleus; the chained window walks there one pixel per frame. The
  stage-A parameters of those frames described the asymmetry, not the galaxy, and the truth
  table inherited them (but injects the model centred). `centre: anchored` keeps the window
  around the z = 0 centre; `chained` and `free` stay available. **Open (Polis):** at those z
  the filters sample rest-frame wavelengths below the MUSE range (< 4750 Å), so this light
  comes from the population-synthesis fits; the large low-S/N Voronoi cells of the outskirts
  brighten most relative to the nucleus (−3.4 mag against −1.1 for single-spaxel cells in
  F070W at z = 3.2). Is the UV asymmetry real or an extrapolation artefact?
- **[DECIDED 2026-12-08: `peak_smoothing: 3` by default] The z = 0 centre could be a knot.**
  The z = 0 centre (the anchor of `centre: anchored`) was the brightest pixel of the central
  region. In IC719 HSTF300W (rest-frame 3000 Å already at z = 0) a knot 37 px from the
  nucleus is brighter pixel by pixel; with the 2025 lookup of the first pixel with that value
  (Voronoi cells and the median filter repeat values) it even ended one pixel outside the
  central region. Same in ESO498G05 HSTF300W (13 px) and HSTF555F814 (92 px), and M84 Uve
  (4.5 px). The maximum after a Gaussian smoothing of sigma 3 px finds the nucleus in all of
  them and agrees within 1 px with the brightest pixel in the other 290 cubes of the 15
  galaxies (sigma 5 px gives the same). Ties go to the pixel closest to the image centre.
  IC719 HSTF300W still fails: with the right centre the isophotes do not converge either (a
  flat, speckled disc without a nucleus). NGC1440 EucHab is corrupt (values of
  0.3 mag/arcsec², i.e. ~3e8 counts per pixel): to be reported to Polis.
- **[DECIDED 2026-12-08: IMFIT PA window ±90° around the start by default] The fixed 2025 PA
  window cut through galaxies near PA = 0.** 2025 limited the IMFIT PA to `[0, 180]` at z = 0
  and `[1, 179]` after, and only nudged a start at the lower edge (`PA <= 1` → 2). In NGC3393
  F070W (run of 2026-12-08, all filters) the z = 0 fit ended on PA = 180, the edge of the
  z = 0 window, and all 108 later frames failed (IMFIT refuses a start outside `[1, 179]`).
  The other filters give PA ≈ −9° to −21° (159°–171°), so the window edge sits next to the
  galaxy's orientation; with only a mirrored upper guard (`PA >= 179` → 178, kept for
  `pa_half_width: null`) the frames ran but the PA stayed on the edge in 106 of 109. The PA is
  periodic: `pa_half_width: 90` lets it range over ±90° around each start, which never cuts
  through an orientation; the table folds it into [−90, 90). Stage C already used a wide
  window (`[-180, 360]`). GALFIT does not have the issue: it wraps the PA across ±90 by
  itself (a galaxy at 92° = −88° started at 80° is found at −88° with the 2025 constraint
  `[-90, 90]`; `tests/integration/test_centre_modes.py`), so its constraint is unchanged.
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
- **kpc scale of the injected models.** Stage A uses the constant local kpc/arcsec of each
  galaxy (the frames keep the galaxy's own distance). Stage B converts `r_e_kpc` to the
  target grid with the scale at each frame's own z (`kpc_per_arcsec(z)`); see
  [injection.md](injection.md).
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
  only where the galaxy is moved to that z (stage B); at native resolution (stage A) the
  pixels still subtend the galaxy's own distance, so the local scale is the right one.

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

## Stages B and C (synthetic injection and recovery): before any scientific result

Decided with the maintainer on 2026-12-08: the image resize of the former stage C is
**abandoned**; the galaxies are moved to higher z as Sérsic models on a target telescope grid
([injection.md](injection.md)). The values below are approved only for the proof of concept;
each is configurable, recorded in the manifest and must be reviewed before any scientific
result. Not to be solved during the implementation.

1. **Polychronis' convention when shifting the spectrum** (amplitude and (1 + z) factor, f_λ
   or f_ν). The magnitude law depends on it; provisional:
   `m(z) = m_A(z) + 5 log10[D_L(z)/D_L(z_loc)] − 2.5 log10[(1 + z)/(1 + z_loc)]`, or `none`.
2. **Photometric system of each cube** (`ab`, `ve` = Vega, and no suffix for JWST/HST: to be
   confirmed).
3. **Local redshift**: heliocentric, CMB frame or a redshift-independent distance.
4. **MUSE PSF of stage A** (representativeness, variation with wavelength). Provisional: the
   stacked MUSE PSF, not the Moffat used for parity.
5. **Target PSF** (STPSF or empirical from the mosaic) and its sampling. Provisional: Gaussian,
   FWHM per filter (`cmod/data/filters.yaml`, else its telescope's; NIRCam: JDox values,
   0.030–0.145″).
6. **Target pixel scale and zeropoint** of every filter (`cmod/data/telescopes.yaml` and
   the `telescope` of each filter in `filters.yaml`,
   2026-12-09): **placeholders** to be replaced with the real mosaics. NIRCam 0.03″ in every
   filter (the native LW scale is 0.063″), Euclid MER 0.1″ (NISP native 0.3″), HST ACS 0.05″,
   WFPC2 0.1″ (zeropoints approximate), SDSS 0.396″ for Johnson U–I and UKIDSS 0.4″ for
   Johnson J–K (SDSS has no near-infrared bands; is UKIDSS the right choice?).
7. **Background**: field, selection of the cutouts, correlated noise of the drizzled mosaics,
   and the Poisson noise of the galaxy itself (not added). Provisional: Gaussian white noise,
   then cutouts of a real mosaic.
8. **Formal criterion of a failed fit and of the limiting z**; afterwards, Fernando's fixed-n
   strategy.
9. **Hypotheses of the method**: one Sérsic component, no substructure, extrapolated beyond the
   MUSE field, no evolution of the stellar populations.
10. **Number of realizations and error bars**; Euclid and HST filters with their own
    backgrounds and PSFs. Default: 1 realization per z, every frame; the proof of concept
    uses 5 at z = 0.5, 1 and 2. Final results need of the order of 20–50 per z (fewer if many
    z are used).
11. **Inverse crime.** In a chain the same program renders and refits the model with the same
    Sérsic definition, so the noiseless loop is optimistic. Possible check: render with one
    program and refit with the other, as a diagnostic outside the pipeline.
12. **Johnson filters (`*ve` cubes)**: observed as SDSS (U V R I) and UKIDSS (J H K) in the
    placeholder catalogue; to be confirmed.
13. **Refit settings**: blind start from the image moments by default (or isophotes, the
    perturbed truth, or an inout chain across z), and constraints wider than those of stage
    A; values to be justified, and the four starts compared. Provisional
    (`cmod.recovery.refit`): centre ±3 px and magnitude ±3 of the start, n 0.2–8, R_e
    0.3–1000 px, q ≥ 0.02 (IMFIT: ellipticity ≤ 0.98, I_e within ×1000 of the start).
14. **Frames not injected**: failed stage-A fit or suspect parameters. A parameter on a limit
    of the stage-A fit (`on_limit` column) is injected by default since 2026-12-09
    (`on_limit: inject`; `skip` before): in NGC3393 GALFIT n = 6 in 488 of 1853 frames and
    IMFIT ellipticity = 0.05 in 618 would otherwise be lost. Decide with more cubes whether
    those recoveries are kept, flagged or dropped, or whether the stage-A limit of n widens.
15. **Size of the synthetic image.** The model is truncated at the image edges (301 px: n = 4
    with R_e = 16.6 px loses 3 % of its light). Check that the image is large enough at
    every z, or size it from R_e and n.
16. **Size of the galaxy seen by MUSE.** Stage A fits the part of the galaxy inside the MUSE
    field: M84 gets R_e ≈ 1.6–2.5 kpc, well below its catalogued size. The injected model is
    that inner part, not the whole galaxy; state it, or compare with the literature R_e.
17. **Noise level of the Gaussian background.** `sigma` is arbitrary until the real mosaic
    (the demo uses 0.01 counts: M84 at z = 4.25 has a peak S/N ≈ 5). Calibrate it with the
    depth of the target field. Default lowered to 0.001 counts/pixel on 2026-12-08: with 0.01
    the IC719 run (all filters) lost the galaxy from magnitude ~27-28 on (a mag-29.7 Sérsic
    with R_e = 15 px and q = 0.3 has S/N ≈ 0.8 within R_e; ≈ 8 with 0.001), so a quarter of the
    GALFIT recoveries collapsed to R_e ≈ 0.3 px. Still arbitrary: a pipeline choice. With the
    telescope catalogue (2026-12-09) the same sigma in counts means a different depth in each
    telescope (other zeropoints and pixel scales); `background.kind: depth` derives sigma from
    the catalogue's 1σ surface-brightness limit (placeholders). Decide which is the default.
