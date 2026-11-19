"""Parity of cmod.photometry with the 2025 counts written by legacy/master_2025."""

from __future__ import annotations

import re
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
)

from cmod import photometry as ph

pytestmark = pytest.mark.oracle

MAG_LINE = re.compile(r"^\s*3\)\s+(?P<mag>\S+)")


@pytest.mark.parametrize("cube", CUBES)
@pytest.mark.parametrize("program", PROGRAMS)
def test_counts_cube_is_bit_identical(
    oracle_dir: Path, raw_dir: Path, program: str, cube: str
) -> None:
    folder = oracle_folder(oracle_dir, program, cube)
    expected = np.asarray(fits.getdata(folder / f"{cube}_counts.fits"))
    mu = raw_cube(raw_dir, cube)

    counts = ph.surface_brightness_to_counts(mu, PIXEL_SCALE, ZEROPOINT)
    counts = ph.remove_padding(counts, fill_value=PADDING_VALUE[program])

    assert counts.dtype == expected.dtype.newbyteorder("=")
    assert counts.shape == expected.shape
    np.testing.assert_array_equal(counts, expected)  # NaN == NaN here


@pytest.mark.parametrize("cube", CUBES)
def test_initial_magnitude_at_z0_matches_galfit_input(oracle_dir: Path, cube: str) -> None:
    # At z=0 the initial magnitude is the total counts of the (median-filtered) frame; the
    # 2025 code rounds it to 2 decimals when writing the GALFIT input file.
    folder = oracle_folder(oracle_dir, "galfit", cube)
    frame = np.asarray(fits.getdata(folder / f"{cube}_z0.00_counts.fits"))
    script = (folder / f"{cube}_z0.00_counts_Galfit.script").read_text().splitlines()
    written = next(m["mag"] for line in script if (m := MAG_LINE.match(line)))

    magnitude = ph.counts_to_magnitude(np.nansum(frame), ZEROPOINT)

    assert f"{round(magnitude, 2)}" == written
