"""Unit tests for cmod.pipeline with a synthetic cube and a fake backend (no binaries)."""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from cmod.fitting import FitError, FitResult, SersicModel
from cmod.initial_conditions import InitialGuess
from cmod.isophotes import CentralPeak, EllipseFitSettings
from cmod.pipeline import CubeError, CubeSettings, run_cube

PIXEL_SCALE, ZEROPOINT = 0.2, 25.0
FAST_ELLIPSE = EllipseFitSettings(sma=6.0, initial_pa_deg=(20.0, 60.0), step=0.08, minit=10)


def _galaxy(shape: tuple[int, int] = (61, 71)) -> np.ndarray:
    """Bulge + disk counts image, elongated (eps 0.3, PA 30 deg), centred at (30, 35)."""
    rows, cols = np.indices(shape, dtype=float)
    dx, dy = cols - 35, rows - 30
    pa = np.deg2rad(30)
    a = dx * np.cos(pa) + dy * np.sin(pa)
    b = (-dx * np.sin(pa) + dy * np.cos(pa)) / 0.7
    r = np.hypot(a, b)
    return 2000 * np.exp(-7.67 * ((r / 3) ** 0.25 - 1)) + 300 * np.exp(-r / 8)


def _write_cube(path: Path, n_frames: int = 4, cdelt3: float | None = 0.05) -> Path:
    counts = np.stack([_galaxy() * 0.9**k for k in range(n_frames)])
    mu = -2.5 * np.log10(counts) + 2.5 * np.log10(PIXEL_SCALE**2) + ZEROPOINT
    mu[:, :2, :] = 0.0  # padding band, as in the input cubes
    header = fits.Header()
    if cdelt3 is not None:
        header["CDELT3"] = cdelt3
    fits.writeto(path, mu.astype(np.float32), header=header)
    return path


def _psf_file(tmp_path: Path) -> Path:
    path = tmp_path / "psf_in.fits"
    psf = np.zeros((5, 5), dtype=np.float32)
    psf[2, 2] = 1.0
    fits.writeto(path, psf)
    return path


@dataclass
class FakeBackend:
    """Records what the pipeline asks for; fails on the frames listed in ``fail_at``."""

    fail_at: set[int] = field(default_factory=set)
    name: str = "fake"
    padding_value: float = math.nan
    calls: list[tuple[SersicModel, bool, Path]] = field(default_factory=list)
    frames_seen: list[np.ndarray] = field(default_factory=list)

    def first_model(
        self, guess: InitialGuess, peak: CentralPeak, total_counts: float
    ) -> SersicModel:
        return SersicModel(
            x=peak.col,
            y=peak.row,
            r_e=guess.sersic_re,
            n=guess.sersic_n,
            pa_deg=guess.pa_deg,
            magnitude=total_counts,
        )

    def next_model(self, previous: SersicModel) -> SersicModel:
        return replace(previous, n=previous.n + 1)

    def fit(
        self,
        frame: np.ndarray,
        header: fits.Header,
        start: SersicModel,
        first: bool,
        workdir: Path,
    ) -> FitResult:
        index = len(self.calls)
        self.calls.append((start, first, workdir))
        self.frames_seen.append(frame)
        assert (workdir / "psf.fits").is_file()
        if index in self.fail_at:
            raise FitError("simulated failure")
        return FitResult(model=replace(start, r_e=start.r_e + 1), errors={}, chi2=1.0, chi2_nu=1.0)


def _settings(tmp_path: Path, **kwargs: object) -> CubeSettings:
    return CubeSettings(ellipse=FAST_ELLIPSE, psf=_psf_file(tmp_path), **kwargs)  # type: ignore[arg-type]


def test_run_cube_chains_every_frame(tmp_path: Path) -> None:
    cube = _write_cube(tmp_path / "cube.fits")
    backend = FakeBackend()
    result = run_cube(cube, backend, _settings(tmp_path), tmp_path / "work")

    assert [f.z for f in result.fits] == [0.0, 0.05, 0.1, 0.15]
    assert [f.status for f in result.fits] == ["ok"] * 4
    assert (result.peak.row, result.peak.col) == (30, 35)
    assert [first for _, first, _ in backend.calls] == [True, False, False, False]
    # inout: each start is next_model(previous best fit)
    starts = [start for start, _, _ in backend.calls]
    for previous, current in itertools.pairwise(starts):
        assert current.n == previous.n + 1
        assert current.r_e == previous.r_e + 1
    assert result.stage == "A"
    assert result.backend == "fake"


def test_run_cube_replaces_padding_and_filters(tmp_path: Path) -> None:
    cube = _write_cube(tmp_path / "cube.fits")
    backend = FakeBackend()
    run_cube(cube, backend, _settings(tmp_path, median_kernel=None), tmp_path / "work")
    assert np.isnan(backend.frames_seen[0][:2]).all()  # padding -> NaN for this backend
    assert np.isfinite(backend.frames_seen[0][2:]).all()


def test_failed_fit_is_recorded_and_the_chain_continues(tmp_path: Path) -> None:
    cube = _write_cube(tmp_path / "cube.fits")
    backend = FakeBackend(fail_at={1})
    result = run_cube(cube, backend, _settings(tmp_path), tmp_path / "work")

    assert [f.status for f in result.fits] == ["ok", "failed", "ok", "ok"]
    assert result.fits[1].error == "simulated failure"
    assert result.fits[1].result is None
    # frame 2 starts from the same model as the failed frame 1 (the last good start)
    assert backend.calls[2][0] == backend.calls[1][0]
    # the failed fit directory is kept for inspection, successful ones are removed
    assert (tmp_path / "work" / "z0.05").is_dir()
    assert not (tmp_path / "work" / "z0.10").exists()


def test_max_frames_and_keep_workdirs(tmp_path: Path) -> None:
    cube = _write_cube(tmp_path / "cube.fits")
    result = run_cube(
        cube,
        FakeBackend(),
        _settings(tmp_path, max_frames=2, keep_workdirs=True),
        tmp_path / "work",
    )
    assert len(result.fits) == 2
    assert sorted(p.name for p in (tmp_path / "work").iterdir()) == ["psf.fits", "z0.00", "z0.05"]


def test_run_cube_rejects_bad_inputs(tmp_path: Path) -> None:
    settings = _settings(tmp_path)
    with pytest.raises(CubeError, match="not found"):
        run_cube(tmp_path / "missing.fits", FakeBackend(), settings, tmp_path / "w1")
    with pytest.raises(CubeError, match="CDELT3"):
        run_cube(
            _write_cube(tmp_path / "c.fits", cdelt3=None), FakeBackend(), settings, tmp_path / "w2"
        )
    busy = tmp_path / "w3"
    busy.mkdir()
    (busy / "old.txt").write_text("x")
    with pytest.raises(CubeError, match="not empty"):
        run_cube(_write_cube(tmp_path / "c2.fits"), FakeBackend(), settings, busy)
    with pytest.raises(ValueError, match="max_frames"):
        CubeSettings(max_frames=0)


def test_missing_initial_conditions_raise_cube_error(tmp_path: Path) -> None:
    flat = tmp_path / "flat.fits"
    header = fits.Header()
    header["CDELT3"] = 0.05
    fits.writeto(flat, np.full((2, 41, 41), 20.0, dtype=np.float32), header=header)
    with pytest.raises(CubeError, match="no initial conditions"):
        run_cube(flat, FakeBackend(), _settings(tmp_path), tmp_path / "work")
