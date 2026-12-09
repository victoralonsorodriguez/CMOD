"""Unit tests for cmod.pipeline with a synthetic cube and a fake backend (no binaries)."""

from __future__ import annotations

import itertools
import logging
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from synthetic import FAST_ELLIPSE, FakeBackend, psf_file, write_cube

from cmod import pipeline
from cmod.fitting import CentreConstraint
from cmod.initial_conditions import manual_guess
from cmod.isophotes import EllipseFitSettings, IsophoteFitError
from cmod.pipeline import CubeError, CubeSettings, run_cube


def _settings(tmp_path: Path, **kwargs: object) -> CubeSettings:
    options: dict[str, object] = {"ellipse": FAST_ELLIPSE, "psf": psf_file(tmp_path)} | kwargs
    return CubeSettings(**options)  # type: ignore[arg-type]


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


def test_without_inout_every_frame_starts_from_the_z0_model(tmp_path: Path) -> None:
    cube = write_cube(tmp_path / "cube.fits")
    backend = FakeBackend(fail_at={1})
    result = run_cube(cube, backend, _settings(tmp_path, inout=False), tmp_path / "work")

    starts = [start for start, _, _ in backend.calls]
    assert all(start == starts[0] for start in starts)
    assert [first for _, first, _ in backend.calls] == [True] * 4  # z=0 limits for every frame
    assert [f.status for f in result.fits] == ["ok", "failed", "ok", "ok"]
    assert result.settings.mode == "medfilt"


@pytest.mark.parametrize(
    ("median_kernel", "inout", "mode"),
    [(None, False, "original"), (3, False, "medfilt"), (None, True, "inout"),
     (3, True, "medinout")],
)  # fmt: skip
def test_the_four_modes_of_the_thesis(median_kernel: int | None, inout: bool, mode: str) -> None:
    assert CubeSettings(median_kernel=median_kernel, inout=inout).mode == mode


def test_given_initial_conditions_skip_the_isophotes(tmp_path: Path) -> None:
    cube = write_cube(tmp_path / "cube.fits")
    guess = manual_guess(r_e=12.0, n=2.0, axis_ratio=0.7, pa_deg=-60.0)
    settings = _settings(tmp_path, initial_guess=guess, ellipse=EllipseFitSettings(sma=-1.0))
    backend = FakeBackend()
    result = run_cube(cube, backend, settings, tmp_path / "work")  # sma=-1 would fail

    first_start = backend.calls[0][0]
    assert (first_start.r_e, first_start.n, first_start.pa_deg) == (12.0, 2.0, -60.0)
    assert (first_start.x, first_start.y) == (36, 31)  # centre still from the brightest pixel
    assert result.guess is guess
    assert result.settings.initial_conditions == "manual"


def test_run_cube_logs_with_the_label_and_reports_progress(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    monkeypatch.setattr(pipeline, "PROGRESS_EVERY", 2)
    events: list[tuple[int, int]] = []
    cube = write_cube(tmp_path / "cube.fits")
    with caplog.at_level(logging.INFO, logger="cmod.pipeline"):
        run_cube(cube, FakeBackend(), _settings(tmp_path), tmp_path / "work", "M84 F150W fake",
                 lambda done, total, z: events.append((done, total)))  # fmt: skip
    messages = [r.getMessage() for r in caplog.records]
    assert messages[0].startswith(
        "M84 F150W fake:        z=0 start (isophotes) x=  36.00 y=  31.00"
    )
    assert messages[1:] == ["M84 F150W fake: 2/4 frames done, next z=0.10"]
    assert getattr(
        caplog.records[1], "progress", False
    )  # hidden on a terminal, where the bars show it
    assert events == [(0, 4), (1, 4), (2, 4), (3, 4), (4, 4)]


@pytest.mark.parametrize("mode", ["anchored", "chained", "free"])
def test_centre_mode_reaches_every_fit(tmp_path: Path, mode: str) -> None:
    cube = write_cube(tmp_path / "cube.fits")
    backend = FakeBackend()
    result = run_cube(cube, backend, _settings(tmp_path, centre=mode), tmp_path / "work")
    z0_start = backend.calls[0][0]
    anchor = (z0_start.x, z0_start.y) if mode == "anchored" else None
    assert backend.centres == [CentreConstraint(mode, anchor)] * len(result.fits)  # type: ignore[arg-type]


def test_default_centre_is_anchored_and_unknown_modes_fail() -> None:
    assert CubeSettings().centre == "anchored"
    with pytest.raises(ValueError, match="centre mode"):
        CubeSettings(centre="loose")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="anchor"):
        CentreConstraint("anchored")
    assert CentreConstraint("free").bounds(10, 10, (-1, 1)) is None
    assert CentreConstraint().bounds(10, 20, (-1, 1)) == ((9, 11), (19, 21))


def _no_isophotes(*args: object, **kwargs: object) -> None:
    raise IsophoteFitError("no isophotes converged")


def test_fallback_chain_when_the_isophotes_fail(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cube = write_cube(tmp_path / "cube.fits")
    monkeypatch.setattr(pipeline, "fit_isophotes", _no_isophotes)
    catalogue = manual_guess(12.0, 2.5, 0.6, 30.0)

    def run(name: str, **kwargs: object) -> pipeline.CubeResult:
        folder = tmp_path / name
        folder.mkdir()
        return run_cube(cube, FakeBackend(), _settings(folder, **kwargs), folder / "work")

    result = run("catalog", fallback_guess=catalogue)
    assert result.initial_conditions == "fallback_catalog"
    assert result.guess == catalogue
    result = run("moments")
    assert result.initial_conditions == "fallback_moments"
    assert result.guess.sersic_re > 0 and 0 < result.guess.axis_ratio <= 1

    def no_moments(frame: object) -> None:
        raise ValueError("no source")

    monkeypatch.setattr(pipeline, "_moments_guess", no_moments)
    result = run("default")
    assert result.initial_conditions == "fallback_default"
    assert result.guess.sersic_n == pipeline.DEFAULT_START["n"]
    with pytest.raises(CubeError, match="no initial conditions"):
        run("off", fallback=False, fallback_guess=catalogue)
