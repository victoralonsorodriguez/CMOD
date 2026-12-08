"""Unit tests for cmod.photometry (synthetic arrays, no data files)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from cmod import photometry as ph

PIXEL_SCALE = 0.2
ZEROPOINT = 25.0


def test_surface_brightness_to_counts_known_values() -> None:
    # mu = zeropoint + 2.5 log10(pixel_scale^2) gives exactly one count per pixel, and every
    # extra magnitude divides the counts by 10**0.4.
    mu_one = ZEROPOINT + 2.5 * math.log10(PIXEL_SCALE**2)
    mu = np.array([mu_one, mu_one + 1.0, mu_one - 5.0])
    counts = ph.surface_brightness_to_counts(mu, PIXEL_SCALE, ZEROPOINT)
    np.testing.assert_allclose(counts, [1.0, 10**-0.4, 100.0], rtol=1e-12)


def test_surface_brightness_to_counts_keeps_float32_and_native_byte_order() -> None:
    mu = np.array([[20.0, 21.5], [0.0, 18.25]], dtype=">f4")  # big-endian, as read from FITS
    counts = ph.surface_brightness_to_counts(mu, PIXEL_SCALE, ZEROPOINT)
    assert counts.dtype == np.dtype(np.float32)
    assert counts.dtype.isnative
    assert counts.shape == mu.shape


def test_surface_brightness_to_counts_reproduces_numpy1_float32_arithmetic() -> None:
    # With NumPy < 2 every step stayed float32 (the scalars were cast to float32 first).
    rng = np.random.default_rng(1)
    mu = rng.uniform(10, 30, size=(50, 60)).astype(np.float32)
    f32 = np.float32
    exponent = (mu - f32(2.5 * np.log10(PIXEL_SCALE**2)) - f32(ZEROPOINT)) / f32(-2.5)
    expected = np.power(f32(10), exponent)
    counts = ph.surface_brightness_to_counts(mu, PIXEL_SCALE, ZEROPOINT)
    np.testing.assert_array_equal(counts, expected)
    # A float64 computation differs at the float32 rounding level, which is why it matters.
    as_float64 = 10 ** ((mu.astype(np.float64) - 2.5 * np.log10(PIXEL_SCALE**2) - 25) / -2.5)
    assert not np.array_equal(counts, as_float64.astype(np.float32))
    np.testing.assert_allclose(counts, as_float64, rtol=1e-5)


def test_surface_brightness_to_counts_does_not_modify_input() -> None:
    mu = np.full((3, 3), 20.0, dtype=np.float32)
    ph.surface_brightness_to_counts(mu, PIXEL_SCALE, ZEROPOINT)
    assert (mu == 20.0).all()


@pytest.mark.parametrize("pixel_scale", [0.0, -0.2, math.nan, math.inf])
def test_surface_brightness_to_counts_rejects_bad_pixel_scale(pixel_scale: float) -> None:
    with pytest.raises(ValueError, match="pixel_scale"):
        ph.surface_brightness_to_counts(np.zeros((2, 2)), pixel_scale, ZEROPOINT)


def test_surface_brightness_to_counts_rejects_integer_input() -> None:
    with pytest.raises(ValueError, match="floating"):
        ph.surface_brightness_to_counts(np.zeros((2, 2), dtype=int), PIXEL_SCALE, ZEROPOINT)


def _padded_cube() -> np.ndarray:
    """Three frames with a one-pixel border of padding (value 0) around 2x3 pixels."""
    cube = np.zeros((3, 4, 5), dtype=np.float32)
    cube[:, 1:3, 1:4] = np.arange(1, 19, dtype=np.float32).reshape(3, 2, 3)
    return cube


def test_padding_mask_marks_the_border_of_every_frame() -> None:
    cube = _padded_cube()
    mask = ph.padding_mask(cube)
    expected = np.ones(cube.shape, dtype=bool)
    expected[:, 1:3, 1:4] = False
    np.testing.assert_array_equal(mask, expected)
    np.testing.assert_array_equal(ph.padding_mask(cube[1]), expected[1])


def test_padding_mask_matches_2025_definition_when_first_row_is_padding() -> None:
    cube = _padded_cube()
    legacy_mask = cube == cube[0, 0]  # what the 2025 code computes
    np.testing.assert_array_equal(ph.padding_mask(cube), legacy_mask)


@pytest.mark.parametrize("shape", [(4,), (2, 2, 2, 2)])
def test_padding_mask_rejects_other_dimensions(shape: tuple[int, ...]) -> None:
    with pytest.raises(ValueError, match="dimensions"):
        ph.padding_mask(np.zeros(shape))


@pytest.mark.parametrize("fill_value", [math.nan, 0.0])
def test_remove_padding_fills_a_copy(fill_value: float) -> None:
    cube = _padded_cube()
    out = ph.remove_padding(cube, fill_value)
    inside = out[:, 1:3, 1:4]
    np.testing.assert_array_equal(inside, cube[:, 1:3, 1:4])
    border = out[ph.padding_mask(cube)]
    assert np.isnan(border).all() if math.isnan(fill_value) else (border == fill_value).all()
    assert out.dtype == cube.dtype
    assert (cube[0, 0] == 0).all()  # input untouched


def test_counts_to_magnitude_values_and_non_positive_totals() -> None:
    assert ph.counts_to_magnitude(1.0, ZEROPOINT) == ZEROPOINT
    assert ph.counts_to_magnitude(100.0, ZEROPOINT) == pytest.approx(20.0)
    for bad in (0.0, -5.0, math.nan):
        assert ph.counts_to_magnitude(bad, ZEROPOINT) == ZEROPOINT


def test_counts_to_magnitude_takes_the_log_in_float32_like_2025() -> None:
    total = np.float32(2675725.2)
    expected = -2.5 * float(np.log10(total)) + 25.0  # float32 log, float64 arithmetic
    assert ph.counts_to_magnitude(total, ZEROPOINT) == expected
    assert isinstance(ph.counts_to_magnitude(total, ZEROPOINT), float)
