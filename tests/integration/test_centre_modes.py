"""Stage-A centre modes with the real programs (needs GALFIT and IMFIT).

A galaxy rendered 4 px right and 3 px down of the anchor is fitted from a start at the
anchor. ``anchored`` (window ±1 px around the anchor) must keep the centre inside the window;
``chained`` measures the same window from the start, which here is the anchor, so it agrees;
``free`` must find the true centre. This checks that both programs read the absolute GALFIT
range (``1 x a to b``) and the IMFIT limits as intended.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from cmod.fitting import CentreConstraint
from cmod.fitting.base import SersicModel
from cmod.fitting.galfit import GalfitBackend
from cmod.fitting.imfit import PSF_NAME, ImfitBackend
from cmod.psf import GaussianPsf, target_psf
from cmod.recovery.starts import complete
from cmod.synthetic.model import render_model
from cmod.synthetic.truth import TargetGrid

GRID = TargetGrid(pixel_scale=0.03, zeropoint=28.09, image_size=101)
PSF = target_psf(GaussianPsf(0.145), GRID.pixel_scale)
ANCHOR = (51.0, 51.0)
TRUE_CENTRE = (55.0, 48.0)


def _shape(model: SersicModel) -> SersicModel:
    return complete(model, GRID.zeropoint)


@pytest.mark.slow
@pytest.mark.parametrize(
    "program",
    [
        pytest.param("galfit", marks=pytest.mark.galfit),
        pytest.param("imfit", marks=pytest.mark.imfit),
    ],
)
@pytest.mark.parametrize("mode", ["anchored", "chained", "free"])
def test_centre_modes(tmp_path: Path, program: str, mode: str) -> None:
    truth = _shape(SersicModel(x=TRUE_CENTRE[0], y=TRUE_CENTRE[1], r_e=10.0, n=1.5, pa_deg=30.0,
                               magnitude=18.0, axis_ratio=0.7))  # fmt: skip
    image = render_model(truth, GRID, PSF, "galfit", tmp_path / "model")
    image = image + np.random.default_rng(1).normal(0, 1e-3 * image.max(), image.shape)
    start = _shape(SersicModel(x=ANCHOR[0], y=ANCHOR[1], r_e=12.0, n=1.2, pa_deg=25.0,
                               magnitude=18.3, axis_ratio=0.6))  # fmt: skip
    centre = CentreConstraint(mode, ANCHOR if mode == "anchored" else None)  # type: ignore[arg-type]
    workdir = tmp_path / "fit"
    workdir.mkdir()
    fits.writeto(workdir / PSF_NAME, PSF)
    backend = (
        GalfitBackend(zeropoint=GRID.zeropoint, pixel_scale=GRID.pixel_scale)
        if program == "galfit"
        else ImfitBackend(galaxy="test")
    )
    result = backend.fit(image, fits.Header(), start, first=False, workdir=workdir, centre=centre)
    x, y = result.model.x, result.model.y
    if mode == "free":
        assert (x, y) == pytest.approx(TRUE_CENTRE, abs=0.05)
    else:  # the window is ±1 px around the anchor (= the start here)
        assert ANCHOR[0] - 1 - 1e-6 <= x <= ANCHOR[0] + 1 + 1e-6
        assert ANCHOR[1] - 1 - 1e-6 <= y <= ANCHOR[1] + 1 + 1e-6
