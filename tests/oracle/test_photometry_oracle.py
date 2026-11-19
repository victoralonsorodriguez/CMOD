"""Parity of cmod.photometry with the 2025 counts written by legacy/master_2025."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from cmod import photometry as ph

pytestmark = pytest.mark.oracle

PIXEL_SCALE = 0.2
ZEROPOINT = 25.0
GALAXY = "M84"
CUBES = ["m84_VBIN018_SL_zSimJ_F150W", "m84_VBIN018_SL_zSimJ_EucVISab"]
# Oracle analysis folder and the padding value the 2025 code used for each program.
PROGRAMS = {
    "galfit": ("master_2025/galfit_cc8745f", np.nan),
    "imfit": ("master_2025/imfit", 0.0),
}
MAG_LINE = re.compile(r"^\s*3\)\s+(?P<mag>\S+)")


def _oracle_folder(oracle_dir: Path, program: str, cube: str) -> Path:
    folder = oracle_dir / PROGRAMS[program][0] / cube
    if not folder.is_dir():
        pytest.skip(f"oracle folder missing: {folder}")
    return folder


def _raw_cube(raw_dir: Path, cube: str) -> np.ndarray:
    path = raw_dir / "muse" / GALAXY / f"{cube}.fits"
    if not path.is_file():
        pytest.skip(f"raw cube missing: {path}")
    return np.asarray(fits.getdata(path))


@pytest.mark.parametrize("cube", CUBES)
@pytest.mark.parametrize("program", sorted(PROGRAMS))
def test_counts_cube_is_bit_identical(
    oracle_dir: Path, raw_dir: Path, program: str, cube: str
) -> None:
    expected = np.asarray(
        fits.getdata(_oracle_folder(oracle_dir, program, cube) / f"{cube}_counts.fits")
    )
    mu = _raw_cube(raw_dir, cube)

    counts = ph.surface_brightness_to_counts(mu, PIXEL_SCALE, ZEROPOINT)
    counts = ph.remove_padding(counts, fill_value=PROGRAMS[program][1])

    assert counts.dtype == expected.dtype.newbyteorder("=")
    assert counts.shape == expected.shape
    np.testing.assert_array_equal(counts, expected)  # NaN == NaN here


@pytest.mark.parametrize("cube", CUBES)
def test_initial_magnitude_at_z0_matches_galfit_input(oracle_dir: Path, cube: str) -> None:
    # At z=0 the initial magnitude is the total counts of the (median-filtered) frame; the
    # 2025 code rounds it to 2 decimals when writing the GALFIT input file.
    folder = _oracle_folder(oracle_dir, "galfit", cube)
    frame = np.asarray(fits.getdata(folder / f"{cube}_z0.00_counts.fits"))
    script = (folder / f"{cube}_z0.00_counts_Galfit.script").read_text().splitlines()
    written = next(m["mag"] for line in script if (m := MAG_LINE.match(line)))

    magnitude = ph.counts_to_magnitude(np.nansum(frame), ZEROPOINT)

    assert f"{round(magnitude, 2)}" == written
