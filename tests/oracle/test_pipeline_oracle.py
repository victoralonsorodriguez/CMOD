"""End-to-end stage A on M84 F150W (first frames) against the 2025 results.

The z=0 start differs from 2025 on purpose: the PA conversion is fixed and the centre is
written in 1-based FITS pixels (2025 wrote the 0-based index, so the fitted y stayed on the
±1 px limit, y = 159.0). At z=0 the centre must now lie inside the limits and the other
parameters agree with 2025 within 0.5 %; from z=0.05 on, the 2025 inout chain had already left
the limit and the fits agree within 1e-4.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from astropy.table import Table
from legacy_cases import CUBES, GALAXY, PIXEL_SCALE, ZEROPOINT, oracle_folder, raw_cube_path

from cmod.fitting.galfit import GalfitBackend
from cmod.fitting.imfit import ImfitBackend
from cmod.pipeline import CubeSettings, run_cube

pytestmark = [pytest.mark.oracle, pytest.mark.galfit, pytest.mark.imfit, pytest.mark.slow]

N_FRAMES = 3


def _expected(oracle_dir: Path, program: str, cube: str) -> Table:
    folder = oracle_folder(oracle_dir, program, cube).parent
    path = next(folder.glob(f"*_csv/{cube}_{program.capitalize()}.csv"))
    return Table.read(path, format="csv")


@pytest.mark.parametrize("program", ["galfit", "imfit"])
def test_first_frames_match_2025(
    oracle_dir: Path, raw_dir: Path, tmp_path: Path, program: str
) -> None:
    cube = CUBES[0]
    backend = (
        GalfitBackend(zeropoint=ZEROPOINT, pixel_scale=PIXEL_SCALE)
        if program == "galfit"
        else ImfitBackend(galaxy=GALAXY)
    )
    result = run_cube(
        raw_cube_path(raw_dir, cube),
        backend,
        CubeSettings(max_frames=N_FRAMES, centre="chained", peak_smoothing=None),
        tmp_path / "w",
    )
    expected = _expected(oracle_dir, program, cube)

    assert [f.status for f in result.fits] == ["ok"] * N_FRAMES
    for index, frame_fit in enumerate(result.fits):
        assert frame_fit.result is not None
        model = frame_fit.result.model
        row = expected[index]
        # IMFIT PAs are stored as PA - 180 in the 2025 tables.
        pa = model.pa_deg - 180 if program == "imfit" else model.pa_deg
        shape = (model.r_e, model.n, pa)
        want_shape = (row["Eff_rad"], row["Ind"], row["Pos_ang"])
        if index == 0:
            x0, y0 = result.peak.fits_xy
            margin = 0.05  # the fitted centre must not sit on the ±1 px limit
            assert x0 - 1 + margin < model.x < x0 + 1 - margin
            assert y0 - 1 + margin < model.y < y0 + 1 - margin
            assert shape == pytest.approx(want_shape, rel=5e-3), "z = 0"
        else:
            got = (model.x, model.y, *shape)
            want = (row["X_cent"], row["Y_cent"], *want_shape)
            assert got == pytest.approx(want, rel=1e-4), f"z = {frame_fit.z}"
