"""Stage B end to end for one cube with a real renderer (needs GALFIT)."""

from __future__ import annotations

import math
from pathlib import Path

import pandas as pd
import pytest

from cmod.psf import GaussianPsf, target_psf
from cmod.synthetic.background import GaussianNoise
from cmod.synthetic.build import build_cubes
from cmod.synthetic.cube import read_cube, write_cube
from cmod.synthetic.truth import TargetGrid, truth_table

GRID = TargetGrid(pixel_scale=0.03, zeropoint=28.09, image_size=101)


@pytest.mark.galfit
def test_galfit_cube_holds_the_injected_flux(tmp_path: Path) -> None:
    stage_a = pd.DataFrame([
        {"galaxy": "IC719", "filter": "F444W", "program": "galfit", "stage": "A", "z": z,
         "status": "ok", "suspect": "", "r_e": 40.0, "r_e_arcsec": 8.0, "r_e_kpc": 1.0, "n": 1.5,
         "axis_ratio": 0.7, "ellipticity": 0.3, "pa_deg": 20.0, "magnitude": 10.0,
         "i_e": math.nan}
        for z in (0.5, 1.0)
    ])  # fmt: skip
    truth = truth_table(stage_a, "all", GRID, z_local=0.0073)
    psf = target_psf(GaussianPsf(0.145), GRID.pixel_scale)
    (cube,) = build_cubes(truth, GRID, psf, GaussianNoise(1e-3), "galfit", 1, 1, tmp_path / "w")
    write_cube(tmp_path / "cube.fits", cube)
    back = read_cube(tmp_path / "cube.fits")
    assert back.model is not None
    for plane, magnitude in enumerate(truth["true_magnitude"]):
        flux = float(back.model[plane].sum())
        assert GRID.zeropoint - 2.5 * math.log10(flux) == pytest.approx(magnitude, abs=2e-3)
