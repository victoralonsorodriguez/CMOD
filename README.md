# CMOD — Chromatic Surface Brightness MODulation

Morphological analysis (Sérsic fits with GALFIT / IMFIT) of local galaxies redshifted with
the CMOD effect (Papaderos, Östlin & Breda 2023, A&A 673, A30).

> **Branch `v2`: rebuild in progress.** The package is being rewritten from scratch and
> validated against the 2024–2025 code frozen in `legacy/`. Version 1.x lives in `main`.

## Quick start

Requires [uv](https://docs.astral.sh/uv/) and, for fitting, GALFIT and/or imfit on `PATH`.

```bash
uv sync
uv run cmod run --galaxies M84 --filters F150W --max-frames 3 --name quick
uv run cmod run configs/runs/m84_validation.yaml
```

Each run writes a new `runs/<date>_<name>/` with the results (one parquet table per galaxy),
the resolved configuration, a manifest with the provenance and the log.

## Documentation

- [docs/usage.md](docs/usage.md): install, input cubes, running, configuration.
- [docs/outputs.md](docs/outputs.md): run directory, manifest and results columns.
- [docs/pipeline.md](docs/pipeline.md): what each step does, modules, conventions,
  validation against the 2025 code.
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
