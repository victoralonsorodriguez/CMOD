"""Unit tests for cmod.pipeline with a synthetic cube and a fake backend (no binaries)."""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from synthetic import FAST_ELLIPSE, FakeBackend, psf_file, write_cube

from cmod.pipeline import CubeError, CubeSettings, run_cube


def _settings(tmp_path: Path, **kwargs: object) -> CubeSettings:
    return CubeSettings(ellipse=FAST_ELLIPSE, psf=psf_file(tmp_path), **kwargs)  # type: ignore[arg-type]


def test_run_cube_chains_every_frame(tmp_path: Path) -> None:
    cube = write_cube(tmp_path / "cube.fits")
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
    cube = write_cube(tmp_path / "cube.fits")
    backend = FakeBackend()
    run_cube(cube, backend, _settings(tmp_path, median_kernel=None), tmp_path / "work")
    assert np.isnan(backend.frames_seen[0][:2]).all()  # padding -> NaN for this backend
    assert np.isfinite(backend.frames_seen[0][2:]).all()


def test_failed_fit_is_recorded_and_the_chain_continues(tmp_path: Path) -> None:
    cube = write_cube(tmp_path / "cube.fits")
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
    cube = write_cube(tmp_path / "cube.fits")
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
            write_cube(tmp_path / "c.fits", cdelt3=None), FakeBackend(), settings, tmp_path / "w2"
        )
    busy = tmp_path / "w3"
    busy.mkdir()
    (busy / "old.txt").write_text("x")
    with pytest.raises(CubeError, match="not empty"):
        run_cube(write_cube(tmp_path / "c2.fits"), FakeBackend(), settings, busy)
    with pytest.raises(ValueError, match="max_frames"):
        CubeSettings(max_frames=0)


def test_missing_initial_conditions_raise_cube_error(tmp_path: Path) -> None:
    flat = tmp_path / "flat.fits"
    header = fits.Header()
    header["CDELT3"] = 0.05
    fits.writeto(flat, np.full((2, 41, 41), 20.0, dtype=np.float32), header=header)
    with pytest.raises(CubeError, match="no initial conditions"):
        run_cube(flat, FakeBackend(), _settings(tmp_path), tmp_path / "work")
