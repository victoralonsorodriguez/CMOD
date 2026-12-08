"""Parity of cmod.initial_conditions with the z=0 fit inputs written in 2025.

Input: the 2025 isophote table of each oracle, so this layer is tested on its own. Every
value matches the 2025 files except the PA, whose conversion was fixed on purpose: the test
checks that the 2025 value is the old (wrong) conversion of the same mean isophote PA, and
that the new value is close to the PA the 2025 fits converged to.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import pytest
from astropy.table import Table
from legacy_cases import CUBES, oracle_folder

from cmod.initial_conditions import InitialGuess, initial_guess

pytestmark = pytest.mark.oracle

GALFIT_LINE = re.compile(r"^\s*(?P<key>\d+)\)\s+(?P<value>\S+)")
IMFIT_LINE = re.compile(r"^(?P<key>\w+)\s+(?P<value>\S+)\s+\S+$")


def _legacy_pa(guess: InitialGuess) -> float:
    """PA written by the 2025 code: degrees converted as if they were radians, minus 90."""
    deg = round(guess.isophote_pa_deg * (180 / math.pi) % 360, 3)
    return round(deg - 90, 3)


def _fitted_pa_z0(folder: Path, cube: str, program: str) -> float:
    """``Pos_ang`` of the z=0 row of the 2025 results table."""
    table = Table.read(next(folder.parent.glob(f"*_csv/{cube}_{program}.csv")), format="csv")
    return float(table["Pos_ang"][0])


def _isophotes(folder: Path, cube: str) -> Table:
    return Table.read(folder / f"{cube}_z0.00_counts_isophote.csv", format="csv")


def _values(path: Path, pattern: re.Pattern[str]) -> dict[str, str]:
    """``{key: value}`` of the parameter lines of a GALFIT or IMFIT input file."""
    values: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if match := pattern.match(line):
            values.setdefault(match["key"], match["value"])
    return values


@pytest.mark.parametrize("cube", CUBES)
def test_galfit_z0_input(oracle_dir: Path, cube: str) -> None:
    folder = oracle_folder(oracle_dir, "galfit", cube)
    guess = initial_guess(_isophotes(folder, cube))
    written = _values(folder / f"{cube}_z0.00_counts_Galfit.script", GALFIT_LINE)
    # Sérsic component: 4) R_e, 5) n, 9) axis ratio, 10) PA.
    assert (written["4"], written["5"], written["9"]) == (
        str(guess.sersic_re),
        str(guess.sersic_n),
        str(guess.axis_ratio),
    )
    assert written["10"] == str(_legacy_pa(guess))
    assert abs(guess.pa_deg - _fitted_pa_z0(folder, cube, "Galfit")) < 5


@pytest.mark.parametrize("cube", CUBES)
def test_imfit_z0_input(oracle_dir: Path, cube: str) -> None:
    folder = oracle_folder(oracle_dir, "imfit", cube)
    guess = initial_guess(_isophotes(folder, cube))
    written = _values(folder / f"{cube}_z0.00_counts_Imfit.txt", IMFIT_LINE)
    assert (written["n"], written["r_e"], written["I_e"], written["ell"]) == (
        str(guess.sersic_n),
        str(guess.sersic_re),
        str(guess.sersic_ie),
        str(guess.ellipticity),
    )
    # 2025: the wrong PA, folded into [0, 180] by +-90 deg in the IMFIT branch.
    pa = _legacy_pa(guess)
    pa = pa + 90 if pa < 0 else pa - 90 if pa > 180 else pa
    assert written["PA"] == str(round(pa, 3))
    assert abs(guess.pa_deg - _fitted_pa_z0(folder, cube, "Imfit")) < 5
