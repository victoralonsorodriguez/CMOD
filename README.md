# CMOD — Chromatic Surface Brightness MODulation

Morphological analysis (Sérsic fits with GALFIT / IMFIT) of local galaxies redshifted with
the CMOD effect (Papaderos, Östlin & Breda 2023, A&A 673, A30).

> **Version 2.** Stage A (fits at the native MUSE resolution) is migrated from the 2024–2025
> code frozen in `legacy/` and validated against it. Synthetic injection and recovery (stages B
> and C) are in progress. Version 1.x remains in tags `v1.0.0`–`v1.2.0`.

## Quick start

Requires [uv](https://docs.astral.sh/uv/) and, for fitting, GALFIT and/or imfit on `PATH`.

```bash
uv sync
uv run cmod fit --galaxies M84 --filters F150W --max-frames 3 --name quick   # stage A
uv run cmod fit configs/A_fit/m84_validation.yaml
uv run cmod synthetic runs/<run> --redshifts 0.5 1.0 2.0   # stage B into that run
uv run cmod recover runs/<run>                             # stage C into that run
uv run cmod run configs/pipeline/all_filters.yaml --galaxies M84   # A, B and C
uv run cmod plot runs/<run>                                # figures again (made at the end)
```

Each run writes a new `runs/<date>_<name>/` with `cmod.log` and one folder per stage
(`A_fit/`, `B_synthetic/`, `C_recovery/`) with the results (one parquet table per galaxy),
the resolved configuration, a manifest with the provenance, the log and (stages A and C) the
figures.

## Documentation

- [docs/usage.md](docs/usage.md): install, input cubes, running, configuration.
- [docs/outputs.md](docs/outputs.md): run directory, manifest and results columns.
- [docs/pipeline.md](docs/pipeline.md): what each step does, modules, conventions,
  validation against the 2025 code.
- [docs/injection.md](docs/injection.md): design of stages B and C (synthetic injection and
  recovery).
- [docs/physics_backlog.md](docs/physics_backlog.md): open physics questions and decisions.
- [docs/roadmap.md](docs/roadmap.md): planned software features.
- [legacy/README.md](legacy/README.md): the frozen 2025 code and how its oracles are made.
- [AGENTS.md](AGENTS.md): rules and conventions for contributors (human or not).

## Development

```bash
uv run pre-commit install
uv run pytest                # add --run-slow for the real GALFIT/IMFIT runs
```

## License

MIT, see [LICENSE.md](LICENSE.md).
