"""Unit tests for the stage-C starts and the refit of a cube (fake fits, no binaries)."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cmod.fitting.base import FitError, FitResult, SersicModel
from cmod.recovery import cube as recovery_cube
from cmod.recovery.cube import RECOVERY_COLUMNS, recover_cube, recovery_frame
from cmod.recovery.starts import (
    StartError,
    complete,
    concentration_to_n,
    moments_start,
    rescale,
)
from cmod.synthetic.cube import SyntheticCube
from cmod.synthetic.truth import TargetGrid

ZP = 28.09
GRID = TargetGrid(0.03, ZP, 61)


def _gaussian_blob(q: float = 0.6, pa_x_deg: float = 30.0, flux: float = 1000.0) -> np.ndarray:
    y, x = np.mgrid[:61, :61] - 30.0
    t = math.radians(pa_x_deg)
    u, v = x * math.cos(t) + y * math.sin(t), -x * math.sin(t) + y * math.cos(t)
    image = np.exp(-0.5 * ((u / 4.0) ** 2 + (v / (4.0 * q)) ** 2))
    return flux * image / image.sum()


def test_concentration_gives_back_the_sersic_index() -> None:
    from scipy.special import gammaincinv

    for n in (0.5, 1.0, 2.5, 4.0):
        ratio = (gammaincinv(2 * n, 0.8) / gammaincinv(2 * n, 0.2)) ** n
        assert concentration_to_n(5 * math.log10(ratio)) == pytest.approx(n, rel=1e-6)
    assert concentration_to_n(0.1) == 0.3 and concentration_to_n(99.0) == 8.0


def test_moments_start_measures_centre_shape_and_flux() -> None:
    image = _gaussian_blob() + np.random.default_rng(0).normal(0, 0.01, (61, 61))
    start = moments_start(image, np.full((61, 61), 0.01), ZP)
    assert (start.x, start.y) == pytest.approx((31.0, 31.0), abs=0.05)  # FITS centre
    assert start.axis_ratio == pytest.approx(0.6, abs=0.03)
    assert start.pa_deg == pytest.approx(30.0 - 90, abs=2.0)  # from +y, as GALFIT
    assert start.magnitude == pytest.approx(ZP - 2.5 * math.log10(1000.0), abs=0.05)
    assert start.i_e is not None and start.ellipticity is not None
    with pytest.raises(StartError, match="no source"):
        moments_start(np.zeros((61, 61)), np.ones((61, 61)), ZP)


def test_rescale_moves_size_and_magnitude() -> None:
    fit = SersicModel(x=31, y=31, r_e=10.0, n=2.0, pa_deg=20, magnitude=20.0, axis_ratio=0.5)
    moved = rescale(fit, 0.9, 0.3, ZP)
    assert (moved.r_e, moved.magnitude, moved.n, moved.axis_ratio) == pytest.approx(
        (9.0, 20.3, 2.0, 0.5)
    )
    assert moved.i_e is not None


def _cube_and_truth() -> tuple[SyntheticCube, pd.DataFrame]:
    planes = np.stack([_gaussian_blob(), _gaussian_blob(), _gaussian_blob()])
    cube = SyntheticCube(planes, np.full(planes.shape, 0.01), [0.5, 1.0, 2.0], [11, 12, 13])
    truth = pd.DataFrame([
        {"galaxy": "IC719", "filter": "F444W", "program": "galfit", "z": z, "status": "ok",
         "reason": "", "z_scale": z, "kpc_per_arcsec": k, "magnitude_shift": s,
         "true_x": 31.0, "true_y": 31.0, "true_r_e": 6.0, "true_n": 1.0, "true_pa_deg": -60.0,
         "true_magnitude": 20.6, "true_axis_ratio": 0.6, "true_i_e": 1.0,
         "true_ellipticity": 0.4}
        for z, k, s in ((0.5, 6.0, 10.0), (1.0, 8.0, 12.0), (2.0, 8.4, 13.0))
    ])  # fmt: skip
    return cube, truth


@pytest.fixture
def fake_refit(monkeypatch: pytest.MonkeyPatch) -> list[SersicModel]:
    """Replace the program: return the start as the fit, fail at z = 1."""
    starts: list[SersicModel] = []

    def refit(image, sigma, start, grid, psf, program, workdir, mask=None, settings=None):  # type: ignore[no-untyped-def]
        starts.append(start)
        if len(starts) == 2:
            raise FitError("simulated failure")
        return FitResult(model=start, errors={"r_e": 0.1}, chi2=1.0, chi2_nu=1.0)

    monkeypatch.setattr(recovery_cube, "refit", refit)
    return starts


def test_recover_cube_rows_keep_truth_start_and_failures(
    tmp_path: Path, fake_refit: list[SersicModel]
) -> None:
    cube, truth = _cube_and_truth()
    events: list[tuple[int, int]] = []
    rows = recover_cube(cube, truth, GRID, np.ones((1, 1)), "galfit", tmp_path,
                        realization=2, on_plane=lambda d, t, z: events.append((d, t)))  # fmt: skip
    df = recovery_frame(rows)
    assert list(df.columns) == list(RECOVERY_COLUMNS)
    assert list(df["status"]) == ["ok", "failed", "ok"]
    assert df.loc[1, "reason"] == "FitError: simulated failure"
    assert list(df["start_mode"]) == ["moments"] * 3
    assert set(df["realization"]) == {2} and list(df["seed"]) == [11, 12, 13]
    assert (df["stage"] == "C").all()
    assert df.loc[0, "r_e_err"] == 0.1
    assert df.loc[0, "r_e_kpc"] == pytest.approx(df.loc[0, "r_e"] * 0.03 * 6.0)
    assert df.loc[0, "true_r_e"] == 6.0  # the truth travels with the row
    assert events == [(0, 3), (1, 3), (2, 3), (3, 3)]


def test_inout_starts_from_the_previous_fit_rescaled(
    tmp_path: Path, fake_refit: list[SersicModel]
) -> None:
    cube, truth = _cube_and_truth()
    df = recovery_frame(recover_cube(cube, truth, GRID, np.ones((1, 1)), "galfit", tmp_path,
                                     start="inout", inout_first="perturbed_truth"))  # fmt: skip
    # z = 0.5 from the perturbed truth; z = 1 rescaled from it (and fails); after a failure
    # the chain restarts with inout_first
    assert list(df["start_mode"]) == ["perturbed_truth", "inout", "perturbed_truth"]
    first, second, _ = fake_refit
    assert second.r_e == pytest.approx(first.r_e * 6.0 / 8.0)
    first_magnitude = complete(first, ZP).magnitude
    assert first_magnitude is not None
    assert second.magnitude == pytest.approx(first_magnitude + 2.0)
    with pytest.raises(ValueError, match="inout_first"):
        recover_cube(cube, truth, GRID, np.ones((1, 1)), "galfit", tmp_path,
                     start="inout", inout_first="inout")  # fmt: skip
