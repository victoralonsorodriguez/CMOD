"""Agreement of cmod.isophotes with the 2025 z=0 isophote tables.

The 2025 tables were made with photutils 2.0.2 and the package uses photutils >= 3.1, so the
comparison uses tolerances instead of equality. They were set from the M84 runs
(2026-11-19): same isophotes and sma, median differences ~1e-6, and a few isophotes with
differences up to 3.3 deg in PA, 0.01 in ellipticity and 0.7 % in intensity.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from legacy_cases import CUBES, PROGRAMS, oracle_folder

from cmod import isophotes

pytestmark = pytest.mark.oracle

LEGACY_NAMES = {
    "gradient_err": "grad_error",
    "gradient_rel_err": "grad_rerror",
    "n_data": "ndata",
    "n_flag": "nflag",
    "n_iter": "niter",
}
"""photutils >= 3 column name -> name in the 2025 tables (photutils 2)."""

# column: (max abs difference over all isophotes, max median abs difference)
TOLERANCE = {
    "intens": (2.0, 1e-3),
    "ellipticity": (0.02, 1e-5),
    "pa": (5.0, 1e-3),  # degrees
}
MAX_RELATIVE_INTENSITY = 1e-2


def _frame_and_expected(oracle_dir: Path, program: str, cube: str) -> tuple[np.ndarray, Table]:
    folder = oracle_folder(oracle_dir, program, cube)
    frame = np.asarray(fits.getdata(folder / f"{cube}_z0.00_counts.fits"))
    expected = Table.read(folder / f"{cube}_z0.00_counts_isophote.csv", format="csv")
    return frame, expected


@pytest.mark.parametrize("cube", CUBES)
@pytest.mark.parametrize("program", PROGRAMS)
def test_centre_matches_2025(oracle_dir: Path, program: str, cube: str) -> None:
    frame, expected = _frame_and_expected(oracle_dir, program, cube)
    peak = isophotes.central_peak(frame)
    assert (peak.col, peak.row) == (expected["x0"][0], expected["y0"][0])


@pytest.mark.slow  # about one minute per fit
@pytest.mark.parametrize("cube", CUBES)
@pytest.mark.parametrize("program", PROGRAMS)
def test_isophotes_agree_with_2025(oracle_dir: Path, program: str, cube: str) -> None:
    frame, expected = _frame_and_expected(oracle_dir, program, cube)

    table = isophotes.fit_isophotes(frame, isophotes.central_peak(frame))

    assert len(table) == len(expected)
    np.testing.assert_allclose(table["sma"], expected["sma"], rtol=1e-12)
    for column, (max_abs, max_median) in TOLERANCE.items():
        diff = np.abs(np.asarray(table[column]) - np.asarray(expected[column]))
        assert np.nanmax(diff) <= max_abs, column
        assert np.nanmedian(diff) <= max_median, column
    relative = np.abs(table["intens"] / expected["intens"] - 1)
    assert np.nanmax(relative) <= MAX_RELATIVE_INTENSITY
    for new, old in LEGACY_NAMES.items():
        assert old in expected.colnames
        assert new in table.colnames
