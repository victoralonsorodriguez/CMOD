"""Milestone 3: closed loop without noise (needs the programs).

A model rendered by a program is refitted by the same program from a perturbed start; the
injected parameters must come back. Without noise the fit is exact to the precision the
programs print (the inverse crime: the same code renders and fits), so the tolerances are
tight and catch any mistake in the conventions (centre, PA, magnitude, I_e).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from cmod.fitting.base import SersicModel
from cmod.psf import GaussianPsf, target_psf
from cmod.recovery.refit import refit
from cmod.recovery.starts import complete, perturbed_truth
from cmod.results import fold_pa
from cmod.synthetic.model import render_model
from cmod.synthetic.truth import TargetGrid

GRID = TargetGrid(pixel_scale=0.03, zeropoint=28.09, image_size=301)
PSF = target_psf(GaussianPsf(0.145), GRID.pixel_scale)

CASES = [  # (r_e px, n, q, PA): M84-like at z = 1, an exponential disc, compact bulge, thin disc
    (6.6951, 2.2001, 0.8214, -53.855),
    (16.6, 1.0, 0.6, 30.0),
    (5.0, 4.0, 0.5, 80.0),
    (30.0, 1.5, 0.3, 10.0),
]
TOLERANCE = {"r_e": 1e-3, "n": 1e-3, "axis_ratio": 1e-3, "pa_deg": 0.1, "magnitude": 1e-3,
             "centre": 0.01}  # fmt: skip
"""Relative for r_e and n; absolute for q, PA (deg), magnitude (mag) and centre (px)."""


@pytest.mark.slow
@pytest.mark.parametrize(
    "program",
    [
        pytest.param("galfit", marks=pytest.mark.galfit),
        pytest.param("imfit", marks=pytest.mark.imfit),
    ],
)
@pytest.mark.parametrize(("r_e", "n", "q", "pa"), CASES)
def test_noiseless_model_is_recovered(
    tmp_path: Path, program: str, r_e: float, n: float, q: float, pa: float
) -> None:
    truth = complete(
        SersicModel(x=151, y=151, r_e=r_e, n=n, pa_deg=pa, magnitude=20.5, axis_ratio=q),
        GRID.zeropoint,
    )
    image = render_model(truth, GRID, PSF, program, tmp_path / "model")  # type: ignore[arg-type]
    sigma = np.full(image.shape, 1e-3 * float(image.max()))
    start = perturbed_truth(truth, np.random.default_rng(len(program) + int(r_e)), GRID.zeropoint)
    result = refit(image, sigma, start, GRID, PSF, program, tmp_path / "fit")  # type: ignore[arg-type]
    fit = result.model
    assert fit.r_e == pytest.approx(r_e, rel=TOLERANCE["r_e"])
    assert fit.n == pytest.approx(n, rel=TOLERANCE["n"])
    assert fit.axis_ratio == pytest.approx(q, abs=TOLERANCE["axis_ratio"])
    assert fold_pa(fit.pa_deg - pa) == pytest.approx(0, abs=TOLERANCE["pa_deg"])
    assert fit.magnitude == pytest.approx(20.5, abs=TOLERANCE["magnitude"])
    assert (fit.x, fit.y) == pytest.approx((151, 151), abs=TOLERANCE["centre"])
    assert not result.suspect
