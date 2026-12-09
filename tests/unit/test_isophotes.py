"""Unit tests for cmod.isophotes on small synthetic galaxies."""

from __future__ import annotations

import numpy as np
import pytest

from cmod import isophotes as iso

PA_DEG = 30.0
EPS = 0.3


def _elliptical_galaxy(
    shape: tuple[int, int] = (81, 91), centre: tuple[int, int] = (40, 45)
) -> np.ndarray:
    """Exponential profile with ellipticity ``EPS`` and position angle ``PA_DEG``.

    The position angle is measured counter-clockwise from the +x axis (photutils convention).
    """
    rows, cols = np.indices(shape, dtype=float)
    dx, dy = cols - centre[1], rows - centre[0]
    pa = np.deg2rad(PA_DEG)
    x_major = dx * np.cos(pa) + dy * np.sin(pa)
    y_minor = -dx * np.sin(pa) + dy * np.cos(pa)
    radius = np.hypot(x_major, y_minor / (1 - EPS))
    return (1000.0 * np.exp(-radius / 6.0)).astype(np.float32)


FAST = iso.EllipseFitSettings(sma=8.0, initial_pa_deg=(20.0,), step=0.1, minit=10)


def test_central_peak_finds_the_galaxy_centre() -> None:
    peak = iso.central_peak(_elliptical_galaxy())
    assert (peak.row, peak.col) == (40, 45)
    assert peak.value == pytest.approx(1000.0)


def test_central_peak_fits_xy_is_one_based() -> None:
    peak = iso.CentralPeak(row=158, col=176, value=1.0)
    assert peak.fits_xy == (177.0, 159.0)


def test_central_peak_ignores_bright_pixels_outside_the_central_region() -> None:
    frame = _elliptical_galaxy()
    frame[2, 3] = 5000.0  # bright source near the corner
    frame[0, 0] = np.nan
    peak = iso.central_peak(frame)
    assert (peak.row, peak.col) == (40, 45)


def test_central_peak_returns_the_first_pixel_with_the_peak_value() -> None:
    # Quirk kept from 2025: the position is looked up in the whole frame.
    frame = _elliptical_galaxy()
    frame[1, 1] = frame[40, 45]
    peak = iso.central_peak(frame)
    assert (peak.row, peak.col) == (1, 1)


def test_smoothed_peak_prefers_the_light_peak_to_a_compact_knot() -> None:
    frame = _elliptical_galaxy()
    frame[40, 52] = 3000.0  # a bright knot 7 px from the nucleus, inside the central region
    assert (iso.central_peak(frame).row, iso.central_peak(frame).col) == (40, 52)  # 2025
    peak = iso.central_peak(frame, smoothing=3.0)
    assert (peak.row, peak.col) == (40, 45)
    assert peak.value == pytest.approx(1000.0)  # value of the unsmoothed frame there


def test_smoothed_peak_ties_go_to_the_most_central_pixel_and_nan_do_not_spread() -> None:
    frame = np.ones((81, 91), dtype=float)  # flat: every pixel ties
    frame[:, :3] = np.nan
    peak = iso.central_peak(frame, smoothing=2.0)
    assert (peak.row, peak.col) == (40, 45)
    plateau = _elliptical_galaxy().astype(float)
    plateau[38:43, 40:51] = 2000.0  # a Voronoi-like plateau around the nucleus
    peak = iso.central_peak(plateau, smoothing=1.0)
    assert peak.row == 40 and abs(peak.col - 45) <= 1


def test_central_peak_rejects_bad_input() -> None:
    with pytest.raises(ValueError, match="2-D"):
        iso.central_peak(np.zeros((2, 3, 3)))
    with pytest.raises(ValueError, match="crop_factor"):
        iso.central_peak(np.zeros((10, 10)), crop_factor=0)
    with pytest.raises(ValueError, match="all NaN"):
        iso.central_peak(np.full((10, 10), np.nan))
    with pytest.raises(ValueError, match="smoothing"):
        iso.central_peak(np.ones((10, 10)), smoothing=0.0)


def test_default_settings_are_the_2025_values() -> None:
    settings = iso.EllipseFitSettings()
    assert (settings.sma, settings.eps, settings.step, settings.minit) == (50.0, 0.5, 0.01, 30)
    assert (settings.sclip, settings.nclip, settings.fflag, settings.fix_center) == (
        3.0,
        10,
        0.5,
        True,
    )
    assert settings.initial_pa_deg[0] == 2.0
    assert settings.initial_pa_deg[-1] == 178.0
    assert len(settings.initial_pa_deg) == 177


def test_fit_isophotes_recovers_ellipticity_and_position_angle() -> None:
    frame = _elliptical_galaxy()
    table = iso.fit_isophotes(frame, iso.central_peak(frame), FAST)

    assert table.colnames == list(iso.ISOPHOTE_COLUMNS)
    assert len(table) > 3
    assert table["sma"][0] > 0  # the central pixel (sma = 0) is dropped
    middle = (table["sma"] > 4) & (table["sma"] < 20)
    assert np.median(table["ellipticity"][middle]) == pytest.approx(EPS, abs=0.02)
    assert np.median(table["pa"][middle]) == pytest.approx(PA_DEG, abs=2.0)  # degrees
    assert np.all(table["x0"] == 45)  # fixed centre
    assert np.all(table["y0"] == 40)


def test_fit_isophotes_treats_nan_as_zero_and_keeps_the_input() -> None:
    frame = _elliptical_galaxy()
    frame[:, :5] = np.nan
    with_nan = iso.fit_isophotes(frame, iso.central_peak(frame), FAST)
    zeros = np.nan_to_num(frame, nan=0.0)
    with_zero = iso.fit_isophotes(zeros, iso.central_peak(zeros), FAST)
    np.testing.assert_array_equal(with_nan["intens"], with_zero["intens"])
    assert np.isnan(frame[:, :5]).all()  # input untouched


def test_fit_isophotes_raises_when_nothing_converges() -> None:
    frame = np.zeros((41, 41), dtype=np.float32)
    centre = iso.CentralPeak(row=20, col=20, value=0.0)
    with pytest.raises(iso.IsophoteFitError, match="1 initial position angles"):
        iso.fit_isophotes(frame, centre, FAST)
