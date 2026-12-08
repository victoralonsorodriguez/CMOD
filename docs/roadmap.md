# Roadmap (software, not physics)

Features agreed or proposed that are not implemented yet. Physics changes go to
`physics_backlog.md` instead.

- **`cmod run --resume RUN_DIR`.** Continue a run that stopped half way: read its
  `config.yaml`, refuse if the code or the inputs changed in a way that matters (compare with
  `manifest.json`), skip the cubes whose table is in `checkpoints/`, run the missing ones into
  the same directory and write `results/` at the end. Replaces the 2025 `-vconti` option.
- **`cmod plot RUN_DIR`.** Reproduce the 2025 figures from `results/` (the plot labels and
  system titles are already in `cmod/data/filters.yaml`).
- **The stacked MUSE PSF as a named option** instead of a path (`--set psf.path=...` today).
- **Initial conditions from a file** (2025 `-ic <path>`), besides isophotes and catalogue.
- **Stages B and C** (synthetic injection and recovery): designed in
  [injection.md](injection.md), built milestone by milestone. Then: `cmod run` with
  `stages: [A, B, C]` to run everything in one go, the telescope catalogue for Euclid and HST,
  real backgrounds, and optionally an `ImageSource` (the MUSE frame resampled to the target
  grid) behind the same interface as the Sérsic model.
- **Residual cubes.** Besides the synthetic cubes of stage B (designed), an optional cube of
  the stage-C residuals per (cube, program, realization), to inspect the refits as a data
  cube in DS9.
- **GALFIT convolution box in stage C.** The refit convolves the whole 301 × 301 image
  (~14 s per fit, ~10× IMFIT); a box of a few R_e + PSF would be much faster. Check that it
  does not change the recovered values (it changes how the PSF is applied).
- **`imfit.max_threads`.** IMFIT is OpenMP-enabled; with several cubes in parallel each IMFIT
  uses every core. Pass `--max-threads` to share them.
