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


SDSS = TargetGrid(pixel_scale=0.396, zeropoint=22.5, image_size=101)
SDSS_PSF = target_psf(GaussianPsf(1.4), SDSS.pixel_scale)  # FWHM 3.5 px


@pytest.mark.slow
@pytest.mark.parametrize(
    "program",
    [
        pytest.param("galfit", marks=pytest.mark.galfit),
        pytest.param("imfit", marks=pytest.mark.imfit),
    ],
)
def test_noiseless_source_smaller_than_the_psf_is_recovered_from_the_moments(
    tmp_path: Path, program: str
) -> None:
    """Regression (2026-12-09): M84 in V at z = 2, R_e 0.71 px under a 3.5 px PSF, no noise.
    From the moments start (R_e about 2 px, the source convolved with the PSF) IMFIT stopped
    in a local minimum (n + 1, R_e + 25 %, chi2_nu 1350 against 1.00 at the truth); the extra
    starts of stage C (multistart) bring it to the truth. GALFIT needs none."""
    import pandas as pd

    from cmod.recovery.cube import recover_cube
    from cmod.recovery.starts import MultiStart
    from cmod.synthetic.cube import SyntheticCube

    truth = complete(
        SersicModel(x=51, y=51, r_e=0.7131, n=1.5293, pa_deg=-40.26, magnitude=21.0,
                    axis_ratio=0.8192),
        SDSS.zeropoint,
    )  # fmt: skip
    image = render_model(truth, SDSS, SDSS_PSF, program, tmp_path / "model")  # type: ignore[arg-type]
    sigma = np.full(image.shape, 1e-6 * float(image.max()))  # as stage B: tiny Gaussian noise
    image = image + np.random.default_rng(1).normal(0.0, sigma)
    cube = SyntheticCube(image[None], sigma[None], [2.0], [1])
    row = {"z": 2.0, "kpc_per_arcsec": 8.5, "magnitude_shift": 0.0}
    (fit,) = recover_cube(cube, pd.DataFrame([row]), SDSS, SDSS_PSF, program, tmp_path / "fit",  # type: ignore[arg-type]
                          multistart=MultiStart())  # fmt: skip
    assert fit["status"] == "ok", fit["reason"]
    assert fit["r_e"] == pytest.approx(truth.r_e, rel=0.01)
    assert fit["n"] == pytest.approx(truth.n, abs=0.02)
    assert fit["chi2_nu"] == pytest.approx(1.0, abs=0.05)
