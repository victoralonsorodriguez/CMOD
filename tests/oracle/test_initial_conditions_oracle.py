"""Parity of cmod.initial_conditions with the z=0 fit inputs written in 2025.

Input: the 2025 isophote table of each oracle, so this layer is tested on its own.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest
from astropy.table import Table
from legacy_cases import CUBES, oracle_folder

from cmod.initial_conditions import initial_guess

pytestmark = pytest.mark.oracle

GALFIT_LINE = re.compile(r"^\s*(?P<key>\d+)\)\s+(?P<value>\S+)")
IMFIT_LINE = re.compile(r"^(?P<key>\w+)\s+(?P<value>\S+)\s+\S+$")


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
    assert (written["4"], written["5"], written["9"], written["10"]) == (
        str(guess.sersic_re),
        str(guess.sersic_n),
        str(guess.axis_ratio),
        str(guess.pa_deg),
    )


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
    # The IMFIT writer folds the PA into [0, 180] by +-90 deg (migrated with that writer).
    pa = (
        guess.pa_deg + 90
        if guess.pa_deg < 0
        else guess.pa_deg - 90
        if guess.pa_deg > 180
        else guess.pa_deg
    )
    assert written["PA"] == str(round(pa, 3))
