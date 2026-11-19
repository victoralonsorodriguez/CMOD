"""Parity of cmod.frames with the 2025 per-frame counts written by legacy/master_2025.

End to end from the input cube: mag/arcsec^2 -> counts -> padding -> frame -> median filter.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from legacy_cases import (
    CUBES,
    PADDING_VALUE,
    PIXEL_SCALE,
    PROGRAMS,
    ZEROPOINT,
    oracle_folder,
    raw_cube,
    z_step,
)

from cmod import frames, photometry

pytestmark = [pytest.mark.oracle, pytest.mark.slow]


@pytest.mark.parametrize("cube", CUBES)
@pytest.mark.parametrize("program", PROGRAMS)
def test_every_frame_is_bit_identical(
    oracle_dir: Path, raw_dir: Path, program: str, cube: str
) -> None:
    folder = oracle_folder(oracle_dir, program, cube)
    counts = photometry.surface_brightness_to_counts(
        raw_cube(raw_dir, cube), PIXEL_SCALE, ZEROPOINT
    )
    counts = photometry.remove_padding(counts, fill_value=PADDING_VALUE[program])
    redshifts = frames.frame_redshifts(counts.shape[0], z_step(raw_dir, cube))

    expected_files = sorted(folder.glob(f"{cube}_z*_counts.fits"))
    assert len(expected_files) == len(redshifts)  # the oracles cover the whole cube

    mismatched = []
    for frame, z in zip(counts, redshifts, strict=True):
        expected = np.asarray(fits.getdata(folder / f"{cube}_z{z:.2f}_counts.fits"))
        filtered = frames.prepare_frame(frame)  # default: 3x3 median filter, as in 2025
        if filtered.dtype != expected.dtype.newbyteorder("=") or not np.array_equal(
            filtered, expected, equal_nan=True
        ):
            mismatched.append(z)
    assert mismatched == []
