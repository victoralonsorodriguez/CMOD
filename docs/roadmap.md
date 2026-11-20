# Roadmap (software, not physics)

Features agreed or proposed that are not implemented yet. Physics changes go to
`physics_backlog.md` instead.

- **`cmod run --resume RUN_DIR`.** Continue a run that stopped half way: read its
  `config.yaml`, refuse if the code or the inputs changed in a way that matters (compare with
  `manifest.json`), skip the cubes whose table is in `checkpoints/`, run the missing ones into
  the same directory and write `results/` at the end. Replaces the 2025 `-vconti` option.
- **`cmod plot RUN_DIR`.** Reproduce the 2025 figures from `results/` (the plot labels and
  system titles are already in `cmod/data/filters.yaml`).
- **Chain mode without inout** (2025 `-am original`/`medfilt`): every frame starts from the
  z = 0 initial model instead of the previous best fit.
- **Initial conditions from the catalogue** (2025 `-ic`): start from `manual_initial` in
  `galaxies.yaml` instead of the isophotes.
- **The stacked MUSE PSF as a named option** instead of a path (`--set psf.path=...` today).
- **Resampled frames as a FITS cube (with stage C).** When the resize to the apparent size
  at each z exists, write the frames actually fitted as one FITS cube per input cube (frame
  k = redshift k, with the z step and pixel scale per frame in the header), so they can be
  inspected as a data cube (e.g. in DS9). Opt-in, as it is large (`save_frames: true`).
- **`imfit.max_threads`.** IMFIT is OpenMP-enabled; with several cubes in parallel each IMFIT
  uses every core. Pass `--max-threads` to share them.
