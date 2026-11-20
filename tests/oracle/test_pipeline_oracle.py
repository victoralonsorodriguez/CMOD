"""End-to-end stage A on M84 F150W (first frames) against the 2025 results.

The z=0 initial conditions differ from 2025 on purpose (PA conversion fixed) and through the
photutils 3 isophotes, so z=0 is compared with a tolerance; from z=0.05 on the inout chain
starts from (nearly) the same fit and the results agree with the 2025 tables.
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
        raw_cube_path(raw_dir, cube), backend, CubeSettings(max_frames=N_FRAMES), tmp_path / "w"
    )
    expected = _expected(oracle_dir, program, cube)

    assert [f.status for f in result.fits] == ["ok"] * N_FRAMES
    for index, frame_fit in enumerate(result.fits):
        assert frame_fit.result is not None
        model = frame_fit.result.model
        row = expected[index]
        # IMFIT PAs are stored as PA - 180 in the 2025 tables.
        pa = model.pa_deg - 180 if program == "imfit" else model.pa_deg
        got = (model.x, model.y, model.r_e, model.n, pa)
        want = (row["X_cent"], row["Y_cent"], row["Eff_rad"], row["Ind"], row["Pos_ang"])
        rel = 1e-4 if index == 0 else 1e-9
        assert got == pytest.approx(want, rel=rel, abs=rel), f"z = {frame_fit.z}"
