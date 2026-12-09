"""``cmod run`` end to end on M84 F150W (first frames) against the 2025 results.

Checks the wiring of configuration, run directory and results tables around the pipeline:
the defaults with ``centre: chained``, ``peak_smoothing: null`` and no IMFIT PA window
(``pa_half_width: null``) must give the 2025 fits from
z = 0.05 on, within the tolerance explained in ``test_pipeline_oracle.py`` (the z=0 centre is
now written in 1-based FITS pixels).
"""

from __future__ import annotations

from pathlib import Path

import pytest
from astropy.table import Table
from legacy_cases import CUBES, oracle_folder, raw_cube_path

from cmod.cli import EXIT_OK, main
from cmod.results import read_results

pytestmark = [pytest.mark.oracle, pytest.mark.galfit, pytest.mark.imfit, pytest.mark.slow]

N_FRAMES = 2


def test_cmod_run_reproduces_2025(oracle_dir: Path, raw_dir: Path, tmp_path: Path) -> None:
    cube = CUBES[0]
    raw_cube_path(raw_dir, cube)  # skips if the input is missing
    argv = ["fit", "--raw-dir", str(raw_dir / "muse"), "--runs-dir", str(tmp_path),
            "--galaxies", "M84", "--filters", "F150W", "--max-frames", str(N_FRAMES),
            "--workers", "2", "--name", "oracle", "--set", "centre=chained",
            "--set", "peak_smoothing=null",
            "--set", "imfit.first_limits.pa_half_width=null",
            "--set", "imfit.inout_limits.pa_half_width=null"]  # fmt: skip
    assert main(argv) == EXIT_OK
    (run_dir,) = tmp_path.iterdir()
    df = read_results(run_dir / "A_fit" / "results")
    assert len(df) == 2 * N_FRAMES
    assert (df["status"] == "ok").all()

    for program in ("galfit", "imfit"):
        folder = oracle_folder(oracle_dir, program, cube).parent
        csv = next(folder.glob(f"*_csv/{cube}_{program.capitalize()}.csv"))
        expected = Table.read(csv, format="csv")[1]  # z = 0.05
        row = df[(df["program"] == program) & (df["z"] == 0.05)].iloc[0]
        got = (row["x"], row["y"], row["r_e"], row["n"])
        want = (expected["X_cent"], expected["Y_cent"], expected["Eff_rad"], expected["Ind"])
        assert got == pytest.approx(want, rel=1e-4), program
