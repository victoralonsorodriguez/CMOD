"""Unit tests for cmod.recovery (starts and refit inputs; the fits are in tests/integration)."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from cmod.fitting import galfit, imfit
from cmod.fitting.base import SersicModel
from cmod.recovery.refit import refit
from cmod.recovery.starts import Perturbation, complete, perturbed_truth
from cmod.synthetic.truth import TargetGrid, sersic_total_flux

ZP = 28.09
TRUTH = SersicModel(x=151, y=151, r_e=16.6, n=2.0, pa_deg=30.0, magnitude=20.0, axis_ratio=0.6)


def test_complete_fills_both_parametrisations() -> None:
    full = complete(TRUTH, ZP)
    assert full.ellipticity == pytest.approx(0.4)
    assert full.i_e is not None
    flux = sersic_total_flux(full.i_e, 16.6, 2.0, 0.6)
    assert ZP - 2.5 * math.log10(flux) == pytest.approx(20.0)
    imfit_only = SersicModel(x=1, y=1, r_e=16.6, n=2.0, pa_deg=0, i_e=full.i_e, ellipticity=0.4)
    assert complete(imfit_only, ZP).magnitude == pytest.approx(20.0)
    with pytest.raises(ValueError, match="magnitude or I_e"):
        complete(SersicModel(x=1, y=1, r_e=1, n=1, pa_deg=0, axis_ratio=1), ZP)


def test_perturbed_truth_stays_within_the_limits_and_follows_the_seed() -> None:
    p = Perturbation()
    for seed in range(50):
        start = perturbed_truth(TRUTH, np.random.default_rng(seed), ZP, p)
        assert abs(start.r_e / 16.6 - 1) <= p.r_e
        assert abs(start.n / 2.0 - 1) <= p.n
        assert start.magnitude is not None and abs(start.magnitude - 20.0) <= p.magnitude
        assert start.axis_ratio is not None and 0.05 <= start.axis_ratio <= 1
        assert abs(start.pa_deg - 30.0) <= p.pa_deg
        assert abs(start.x - 151) <= p.centre and abs(start.y - 151) <= p.centre
        assert start.i_e is not None and start.ellipticity is not None
    same = [perturbed_truth(TRUTH, np.random.default_rng(7), ZP) for _ in range(2)]
    assert same[0] == same[1]
    assert perturbed_truth(TRUTH, np.random.default_rng(7), ZP) != perturbed_truth(
        TRUTH, np.random.default_rng(8), ZP
    )
    with pytest.raises(ValueError, match="< 1"):
        Perturbation(r_e=1.0)


def test_stage_a_inputs_are_unchanged_by_the_new_options() -> None:
    setup = galfit.GalfitSetup((10, 10), 25, 0.2, "psf.fits", "c.txt")
    text = galfit.feedme_text("in.fits", "out.fits", setup, TRUTH)
    assert " C) none " in text and " F) none " in text
    assert " C) sigma.fits " in galfit.feedme_text(
        "in.fits", "out.fits", setup, TRUTH, sigma="sigma.fits", mask="mask.fits"
    )
    model = complete(TRUTH, ZP)
    assert "I_e    " in imfit.config_text("g", model)
    stage_a = imfit.command("imfit", "f.fits", "c", imfit.ImfitSetup(psf="p.fits"), "m", "r")
    assert "--gain" in stage_a and "--noise" not in stage_a and "--mask" not in stage_a


def test_refit_inputs_use_sigma_mask_and_wider_limits() -> None:
    model = complete(TRUTH, ZP)
    assert model.i_e is not None
    limits = imfit.ImfitLimits(i_e_factor=1000.0)
    line = next(
        r for r in imfit.config_text("g", model, limits).splitlines() if r.startswith("I_e")
    )
    low, high = (float(v) for v in line.split()[-1].split(","))
    assert low == pytest.approx(model.i_e / 1000) and high == pytest.approx(model.i_e * 1000)
    setup = imfit.ImfitSetup(psf="p.fits", noise="sigma.fits", mask="mask.fits")
    command = imfit.command("imfit", "f.fits", "c", setup, "m", "r")
    assert command[4:8] == ["--noise", "sigma.fits", "--mask", "mask.fits"]
    assert "--gain" not in command


def test_refit_rejects_bad_inputs(tmp_path: Path) -> None:
    grid = TargetGrid(0.03, ZP, 11)
    image, psf = np.zeros((11, 11)), np.ones((3, 3)) / 9
    with pytest.raises(ValueError, match="must be"):
        refit(image, np.ones((5, 5)), TRUTH, grid, psf, "galfit", tmp_path)
    with pytest.raises(ValueError, match="positive"):
        refit(image, np.zeros((11, 11)), TRUTH, grid, psf, "galfit", tmp_path)
