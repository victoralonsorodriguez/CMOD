"""Parity of cmod.fitting.imfit with the IMFIT files of the 2025 runs (code ``cc8745f``).

- Every configuration file (z > 0) is rebuilt from the previous frame's best-fit file (the
  inout chain) and has the same numbers as the 2025 one.
- The best-fit parser reads the 2025 files.
- Running IMFIT on the 2025 z=0 configuration reproduces the 2025 best fit.
"""

from __future__ import annotations

import itertools
import re
import shutil
from pathlib import Path

import pytest
from legacy_cases import CUBES, GALAXY, oracle_folder

from cmod.fitting import FitResult, imfit

pytestmark = pytest.mark.oracle

FRAME = re.compile(r"_z(?P<z>\d+\.\d\d)_counts\.fits$")


def _numbers(text: str) -> list[list[float | str]]:
    """Tokens of each line of an IMFIT configuration, numbers as floats."""

    def token(t: str) -> float | str:
        try:
            return float(t)
        except ValueError:
            return t

    return [[token(t) for t in re.split(r"[\s,]+", line.strip())] for line in text.splitlines()]


def _frames(folder: Path, cube: str) -> list[str]:
    labels = (m["z"] for p in folder.glob(f"{cube}_z*_counts.fits") if (m := FRAME.search(p.name)))
    return sorted(labels, key=float)


def _bestfit(folder: Path, cube: str, z: str) -> FitResult:
    path = folder / f"{cube}_z{z}_counts_Imfit_bestfit_para.dat"
    return imfit.parse_bestfit(path.read_text())


@pytest.mark.parametrize("cube", CUBES)
def test_inout_chain_rebuilds_every_config(oracle_dir: Path, cube: str) -> None:
    folder = oracle_folder(oracle_dir, "imfit", cube)
    redshifts = _frames(folder, cube)
    assert len(redshifts) == 109
    for previous, z in itertools.pairwise(redshifts):
        start = imfit.inout_start(_bestfit(folder, cube, previous).model)
        ours = imfit.config_text(GALAXY, start, imfit.INOUT_LIMITS)
        theirs = (folder / f"{cube}_z{z}_counts_Imfit.txt").read_text()
        assert _numbers(ours) == _numbers(theirs), z


@pytest.mark.parametrize("cube", CUBES)
def test_parse_bestfit_matches_results_table(oracle_dir: Path, cube: str) -> None:
    folder = oracle_folder(oracle_dir, "imfit", cube)
    result = _bestfit(folder, cube, "0.00")
    assert result.model.i_e is not None
    assert result.model.ellipticity is not None
    assert 0.6 <= result.model.n <= 6
    assert result.chi2 > 0
    assert result.chi2_nu > 0


@pytest.mark.imfit
@pytest.mark.slow
def test_running_imfit_reproduces_the_2025_fit(oracle_dir: Path, tmp_path: Path) -> None:
    cube = CUBES[0]
    folder = oracle_folder(oracle_dir, "imfit", cube)
    frame = f"{cube}_z0.00_counts.fits"
    shutil.copy(folder / frame, tmp_path / frame)
    shutil.copy(folder.parent / "psf_M84_large_flux_norm.fits", tmp_path / "psf.fits")
    shutil.copy(folder / f"{cube}_z0.00_counts_Imfit.txt", tmp_path / "config.txt")

    result = imfit.run_imfit(tmp_path, frame, "config.txt", imfit.ImfitSetup(psf="psf.fits"))

    expected = _bestfit(folder, cube, "0.00")
    assert result.model == expected.model
    assert result.errors == expected.errors
    assert (result.chi2, result.chi2_nu) == (expected.chi2, expected.chi2_nu)
