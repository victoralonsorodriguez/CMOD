"""Rendering the injected model with GALFIT and makeimage (needs the binaries).

Milestone 2 check: the flux of the noiseless model matches the requested magnitude.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from cmod.fitting.base import SersicModel
from cmod.psf import GaussianPsf, target_psf
from cmod.synthetic.model import render_model
from cmod.synthetic.truth import TargetGrid, sersic_i_e

GRID = TargetGrid(pixel_scale=0.03, zeropoint=28.09, image_size=301)
PSF = target_psf(GaussianPsf(0.145), GRID.pixel_scale)
MAGNITUDE = 20.0


def _model(r_e: float, n: float, q: float = 0.6) -> SersicModel:
    flux = 10 ** (-0.4 * (MAGNITUDE - GRID.zeropoint))
    return SersicModel(x=GRID.centre, y=GRID.centre, r_e=r_e, n=n, pa_deg=30.0,
                       magnitude=MAGNITUDE, axis_ratio=q, i_e=sersic_i_e(flux, r_e, n, q),
                       ellipticity=1 - q)  # fmt: skip


def _magnitude(image: np.ndarray) -> float:
    return GRID.zeropoint - 2.5 * math.log10(float(image.sum()))


@pytest.mark.parametrize(
    "program",
    [
        pytest.param("galfit", marks=pytest.mark.galfit),
        pytest.param("imfit", marks=pytest.mark.imfit),
    ],
)
@pytest.mark.parametrize(("r_e", "n"), [(16.6, 1.0), (8.0, 1.0), (16.6, 2.0)])
def test_model_flux_matches_the_requested_magnitude(
    tmp_path: Path, program: str, r_e: float, n: float
) -> None:
    image = render_model(_model(r_e, n), GRID, PSF, program, tmp_path)  # type: ignore[arg-type]
    assert image.shape == (301, 301)
    # 2e-3 mag: the programs sample the cusp of the profile on pixels (~1e-3 at R_e = 4 px)
    # and the image truncates the wings (< 2e-3 here).
    assert _magnitude(image) == pytest.approx(MAGNITUDE, abs=2e-3)
    assert np.unravel_index(np.argmax(image), image.shape) == (150, 150)  # pixel 151 (FITS)


@pytest.mark.galfit
@pytest.mark.imfit
def test_both_programs_render_the_same_image(tmp_path: Path) -> None:
    model = _model(16.6, 4.0)
    galfit = render_model(model, GRID, PSF, "galfit", tmp_path / "g")
    imfit = render_model(model, GRID, PSF, "imfit", tmp_path / "i")
    # n = 4 loses ~3 % of its light beyond the 301 px edges, the same in both
    assert _magnitude(galfit) - MAGNITUDE == pytest.approx(0.029, abs=2e-3)
    assert _magnitude(galfit) == pytest.approx(_magnitude(imfit), abs=1e-3)
    assert np.max(np.abs(galfit - imfit)) < 2e-2 * float(galfit.max())
