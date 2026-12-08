"""Unit tests for cmod.frames."""

from __future__ import annotations

import math

import numpy as np
import pytest

from cmod import frames


def test_frame_redshifts_round_to_two_decimals() -> None:
    zs = frames.frame_redshifts(109, 0.05)
    assert len(zs) == 109
    assert zs[:4] == [0.0, 0.05, 0.1, 0.15]
    assert zs[-1] == 5.4
    # k * 0.05 is not exact in binary (e.g. 3 * 0.05 = 0.15000000000000002); rounding fixes it.
    assert all(f"{z:.2f}" == f"{k * 0.05:.2f}" for k, z in enumerate(zs))


def test_frame_redshifts_empty_cube() -> None:
    assert frames.frame_redshifts(0, 0.05) == []


@pytest.mark.parametrize(("n_frames", "z_step"), [(-1, 0.05), (3, 0.0), (3, -0.05), (3, math.nan)])
def test_frame_redshifts_rejects_bad_input(n_frames: int, z_step: float) -> None:
    with pytest.raises(ValueError):
        frames.frame_redshifts(n_frames, z_step)


def test_median_filter_removes_a_single_hot_pixel() -> None:
    frame = np.ones((5, 5), dtype=np.float32)
    frame[2, 2] = 100.0
    out = frames.median_filter(frame)
    assert out[2, 2] == 1.0
    assert out.dtype == np.float32
    assert frame[2, 2] == 100.0  # input untouched


def test_median_filter_zero_pads_the_image_edges() -> None:
    out = frames.median_filter(np.ones((4, 4)))
    # A corner pixel sees 4 ones and 5 zero-padded neighbours: median 0.
    assert out[0, 0] == 0.0
    assert out[1, 1] == 1.0


def test_median_filter_accepts_big_endian_input() -> None:
    frame = np.arange(25, dtype=">f4").reshape(5, 5)
    out = frames.median_filter(frame)
    assert out.dtype.isnative
    np.testing.assert_array_equal(out, frames.median_filter(frame.astype(np.float32)))


@pytest.mark.parametrize("kernel_size", [0, 2, -3])
def test_median_filter_rejects_even_or_non_positive_kernel(kernel_size: int) -> None:
    with pytest.raises(ValueError, match="kernel_size"):
        frames.median_filter(np.zeros((3, 3)), kernel_size)


def test_median_filter_rejects_cubes() -> None:
    with pytest.raises(ValueError, match="2-D"):
        frames.median_filter(np.zeros((2, 3, 3)))


def test_prepare_frame_filters_by_default_like_2025() -> None:
    frame = np.ones((5, 5), dtype=">f4")
    frame[2, 2] = 100.0
    np.testing.assert_array_equal(frames.prepare_frame(frame), frames.median_filter(frame))


def test_prepare_frame_without_filter_returns_a_native_copy() -> None:
    frame = np.ones((5, 5), dtype=">f4")
    frame[2, 2] = 100.0
    out = frames.prepare_frame(frame, median_kernel=None)
    assert out[2, 2] == 100.0
    assert out.dtype.isnative
    out[0, 0] = -1.0
    assert frame[0, 0] == 1.0  # a copy, not a view


def test_prepare_frame_uses_the_requested_kernel() -> None:
    frame = np.random.default_rng(2).random((9, 9))
    np.testing.assert_array_equal(
        frames.prepare_frame(frame, median_kernel=5), frames.median_filter(frame, 5)
    )
    with pytest.raises(ValueError, match="2-D"):
        frames.prepare_frame(np.zeros((2, 2, 2)), median_kernel=None)
