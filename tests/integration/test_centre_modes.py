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


# GALFIT needs no PA window: with the 2025 constraint [-90, 90] a galaxy at 92 (= -88) started
# at 80 is found at -88 (GALFIT wraps the angle; a range that does not hold the wrapped value,
# such as [-10, 170], pins it on 90 instead). IMFIT does not wrap: it needs the window.


@pytest.mark.parametrize(
    ("program", "window", "true_pa", "start_pa", "expected"),
    [
        pytest.param("galfit", None, 92.0, 80.0, -88.0, marks=pytest.mark.galfit),
        # IMFIT 2025 (z > 0): [1, 179]; a galaxy at 182 (= 2) started at 170 ends on 179
        pytest.param("imfit", None, 182.0, 170.0, 179.0, marks=pytest.mark.imfit),
        pytest.param("imfit", 90.0, 182.0, 170.0, 2.0, marks=pytest.mark.imfit),
    ],
)
def test_pa_across_the_edge_of_the_2025_limits(
    tmp_path: Path,
    program: str,
    window: float | None,
    true_pa: float,
    start_pa: float,
    expected: float,
) -> None:
    from dataclasses import replace

    from cmod.fitting.imfit import INOUT_LIMITS
    from cmod.results import fold_pa

    truth = _shape(SersicModel(x=TRUE_CENTRE[0], y=TRUE_CENTRE[1], r_e=10.0, n=1.5,
                               pa_deg=true_pa, magnitude=18.0, axis_ratio=0.5))  # fmt: skip
    image = render_model(truth, GRID, PSF, "galfit", tmp_path / "model")
    start = _shape(SersicModel(x=TRUE_CENTRE[0], y=TRUE_CENTRE[1], r_e=11.0, n=1.3,
                               pa_deg=start_pa, magnitude=18.2, axis_ratio=0.6))  # fmt: skip
    workdir = tmp_path / "fit"
    workdir.mkdir()
    fits.writeto(workdir / PSF_NAME, PSF)
    backend = (
        GalfitBackend(zeropoint=GRID.zeropoint, pixel_scale=GRID.pixel_scale)
        if program == "galfit"
        else ImfitBackend(galaxy="test", inout_limits=replace(INOUT_LIMITS, pa_half_width=window))
    )
    result = backend.fit(image, fits.Header(), start, first=False, workdir=workdir)
    assert fold_pa(result.model.pa_deg) == pytest.approx(fold_pa(expected), abs=0.5)
