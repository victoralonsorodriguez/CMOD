"""Unit tests for cmod.synthetic.model (input files only; rendering in tests/integration)."""

from __future__ import annotations

import math

import pytest

from cmod.fitting.base import SersicModel
from cmod.synthetic.model import galfit_model_text, makeimage_config_text, true_model
from cmod.synthetic.truth import TargetGrid

GRID = TargetGrid(pixel_scale=0.03, zeropoint=28.09, image_size=301)
TRUTH = {
    "true_x": 151.0, "true_y": 151.0, "true_r_e": 16.6, "true_n": 2.0, "true_pa_deg": 30.0,
    "true_magnitude": 20.5, "true_axis_ratio": 0.6, "true_i_e": 0.25, "true_ellipticity": 0.4,
}  # fmt: skip


def test_true_model_takes_both_parametrisations() -> None:
    model = true_model(TRUTH)
    assert model == SersicModel(151.0, 151.0, 16.6, 2.0, 30.0, 20.5, 0.6, 0.25, 0.4)
    with pytest.raises(ValueError, match="no finite i_e"):
        true_model(TRUTH | {"true_i_e": math.nan})


def test_galfit_model_text_only_renders_the_whole_grid() -> None:
    text = galfit_model_text(true_model(TRUTH), GRID)
    assert " A) none " in text
    assert " P) 1 " in text
    assert " D) psf.fits " in text
    assert " H) 1\t\t301 1\t\t301 " in text
    assert " I) 301\t\t301 " in text
    assert " J) 28.09 " in text
    assert " 1) 151 151 1 1 " in text
    assert " 3) 20.5 " in text and " 4) 16.6 " in text and "10) 30 " in text


def test_makeimage_config_has_the_imfit_parametrisation() -> None:
    text = makeimage_config_text(true_model(TRUTH))
    assert "X0    151\nY0    151\nFUNCTION Sersic\n" in text
    assert "ell    0.4\n" in text and "I_e    0.25\n" in text and "r_e    16.6\n" in text
