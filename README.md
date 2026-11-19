# CMOD — Chromatic Surface Brightness MODulation

Morphological analysis (Sérsic fits with GALFIT / IMFIT) of local galaxies redshifted with
the CMOD effect (Papaderos, Östlin & Breda 2023, A&A 673, A30).

> **Branch `v2`: rebuild in progress.** The package is being rewritten from scratch and
> validated against the 2024–2025 code frozen in `legacy/`. Version 1.x lives in `main`.

## Install (development)

Requires [uv](https://docs.astral.sh/uv/) and, for fitting, GALFIT and/or imfit on `PATH`.

```bash
uv sync
uv run pre-commit install
uv run pytest
```

## Layout

See [AGENTS.md](AGENTS.md).

## License

MIT, see [LICENSE.md](LICENSE.md).
