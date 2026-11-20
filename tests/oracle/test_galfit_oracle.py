"""Parity of cmod.fitting.galfit with the GALFIT files of the 2025 runs.

- The constraints file is byte-identical.
- Every input file (z > 0) is rebuilt from the previous frame's output header (the inout
  chain) and has the same parameters as the 2025 one; only file names and number formatting
  may differ.
- Running GALFIT on the 2025 z=0 input reproduces the 2025 output header.
"""

from __future__ import annotations

import itertools
import re
import shutil
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from legacy_cases import CUBES, PIXEL_SCALE, ZEROPOINT, oracle_folder

from cmod.fitting import galfit
from cmod.fitting.base import SersicModel

pytestmark = pytest.mark.oracle

NAMED_LINES = {"A", "B", "D", "G"}  # file names: input, output, PSF, constraints
LINE = re.compile(r"^\s*(?P<key>[A-Z0-9]+)\)\s+(?P<body>.*?)\s*#")


def _parse_feedme(text: str) -> dict[str, list[str]]:
    """``{key: tokens}`` of every ``key) ... #`` line of a GALFIT input file."""
    return {m["key"]: m["body"].split() for line in text.splitlines() if (m := LINE.match(line))}


def _same_parameters(ours: str, theirs: str) -> None:
    a, b = _parse_feedme(ours), _parse_feedme(theirs)
    assert a.keys() == b.keys()
    for key in a.keys() - NAMED_LINES:
        assert len(a[key]) == len(b[key]), key
        for x, y in zip(a[key], b[key], strict=True):
            try:
                assert float(x) == float(y), key
            except ValueError:
                assert x == y, key


def _model_from_feedme(text: str) -> SersicModel:
    """Initial Sérsic model written in a GALFIT input file."""
    p = _parse_feedme(text)
    return SersicModel(
        x=float(p["1"][0]),
        y=float(p["1"][1]),
        magnitude=float(p["3"][0]),
        r_e=float(p["4"][0]),
        n=float(p["5"][0]),
        axis_ratio=float(p["9"][0]),
        pa_deg=float(p["10"][0]),
    )


def _setup(folder: Path, cube: str) -> galfit.GalfitSetup:
    shape = fits.getdata(folder / f"{cube}_z0.00_counts.fits").shape
    return galfit.GalfitSetup(
        shape=shape,
        zeropoint=ZEROPOINT,
        pixel_scale=PIXEL_SCALE,
        psf="psf.fits",
        constraints="constraints.txt",
    )


FRAME = re.compile(r"_z(?P<z>\d+\.\d\d)_counts\.fits$")


def _frames(folder: Path, cube: str) -> list[str]:
    """Redshift labels of the frames (as in the file names), in order."""
    labels = (m["z"] for p in folder.glob(f"{cube}_z*_counts.fits") if (m := FRAME.search(p.name)))
    return sorted(labels, key=float)


def test_constraints_file_is_identical(oracle_dir: Path) -> None:
    folder = oracle_folder(oracle_dir, "galfit", CUBES[0]).parent
    assert galfit.constraints_text() == (folder / "txt_M84_constraints.txt").read_text()


@pytest.mark.parametrize("cube", CUBES)
def test_inout_chain_rebuilds_every_input(oracle_dir: Path, cube: str) -> None:
    folder = oracle_folder(oracle_dir, "galfit", cube)
    setup = _setup(folder, cube)
    redshifts = _frames(folder, cube)
    assert len(redshifts) == 109
    for previous, z in itertools.pairwise(redshifts):
        header = fits.getheader(folder / f"{cube}_z{previous}_counts_Galfit.fits", ext=2)
        result = galfit.parse_header(header)
        ours = galfit.feedme_text("in.fits", "out.fits", setup, result.model)
        theirs = (folder / f"{cube}_z{z}_counts_Galfit.script").read_text()
        _same_parameters(ours, theirs)


@pytest.mark.parametrize("cube", CUBES)
def test_z0_input_layout(oracle_dir: Path, cube: str) -> None:
    # The z=0 values come from the initial conditions (tested elsewhere); here the layout and
    # the image-level lines are checked with the 2025 numbers.
    folder = oracle_folder(oracle_dir, "galfit", cube)
    theirs = (folder / f"{cube}_z0.00_counts_Galfit.script").read_text()
    model = _model_from_feedme(theirs)
    _same_parameters(galfit.feedme_text("in.fits", "out.fits", _setup(folder, cube), model), theirs)


def test_parse_header_matches_results_table(oracle_dir: Path) -> None:
    cube = CUBES[0]
    folder = oracle_folder(oracle_dir, "galfit", cube)
    result = galfit.parse_header(fits.getheader(folder / f"{cube}_z0.00_counts_Galfit.fits", ext=2))
    assert result.model.r_e == 87.9214
    assert result.errors["r_e"] == 0.1553
    assert result.model.pa_deg == -53.7197
    assert result.chi2_nu == 0.2391502
    assert result.suspect == frozenset()
    assert "H-3" in result.flags


@pytest.mark.galfit
@pytest.mark.slow
def test_running_galfit_reproduces_the_2025_fit(oracle_dir: Path, tmp_path: Path) -> None:
    cube = CUBES[0]
    folder = oracle_folder(oracle_dir, "galfit", cube)
    frame = f"{cube}_z0.00_counts.fits"
    shutil.copy(folder / frame, tmp_path / frame)
    shutil.copy(folder.parent / "psf_M84_large_flux_norm.fits", tmp_path / "psf.fits")
    (tmp_path / "constraints.txt").write_text(galfit.constraints_text())
    theirs = (folder / f"{cube}_z0.00_counts_Galfit.script").read_text()
    feedme = galfit.feedme_text(frame, "out.fits", _setup(folder, cube), _model_from_feedme(theirs))
    (tmp_path / "fit.feedme").write_text(feedme)

    result = galfit.run_galfit(tmp_path, "fit.feedme", "out.fits", timeout=600)

    expected = galfit.parse_header(
        fits.getheader(folder / f"{cube}_z0.00_counts_Galfit.fits", ext=2)
    )
    assert result.model == expected.model
    assert result.errors == expected.errors
    assert np.isclose(result.chi2, expected.chi2, rtol=1e-12)
