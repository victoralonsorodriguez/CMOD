"""Unit tests for cmod.initial_conditions on synthetic profiles."""

from __future__ import annotations

import math

import numpy as np
import pytest
from astropy.table import Table

from cmod import initial_conditions as ic


def _profile(n_iso: int = 120) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sérsic bulge (n=2, R_e=15, I_e=200) plus an exponential disk (I_0=60, h=40)."""
    sma = 1.5 * 1.04 ** np.arange(n_iso)
    bulge = 200 * np.exp(-ic.sersic_b_n(2.0) * ((sma / 15) ** 0.5 - 1))
    disk = 60 * np.exp(-sma / 40)
    intens = bulge + disk
    return sma, intens, 0.02 * intens + 3.0


def _table(pa_deg: float = 40.0, ellipticity: float = 0.2) -> Table:
    sma, intens, err = _profile()
    return Table(
        {
            "sma": sma,
            "intens": intens,
            "intens_err": err,
            "ellipticity": np.full(sma.size, ellipticity),
            "pa": np.full(sma.size, pa_deg),
        }
    )


def test_sersic_b_n_expansion() -> None:
    assert ic.sersic_b_n(1.0) == pytest.approx(2 - 1 / 3 + 0.009876)
    assert ic.sersic_b_n(4.0) == pytest.approx(7.669, abs=1e-3)  # close to the exact 7.669


def test_sersic_model_penalises_parameters_out_of_range() -> None:
    model = ic._sersic_ln_model(ic.ProfileFitSettings())
    r = np.array([1.0, 2.0])
    assert np.all(model(r, 7.0, 10.0, 1.0) == ic.PENALTY)
    assert np.all(model(r, 2.0, 150.0, 1.0) == ic.PENALTY)
    assert model(np.array([10.0]), 2.0, 10.0, 1.5)[0] == pytest.approx(1.5)


def test_default_settings_are_the_2025_values() -> None:
    settings = ic.ProfileFitSettings()
    assert settings.sersic_n_range == (0.6, 6)
    assert settings.sersic_re_range == (1, 100)
    assert settings.sersic_start == (3, 40, 3)
    assert settings.break_start_fraction == pytest.approx(1 / 3)


def test_custom_ranges_change_the_penalty_region() -> None:
    model = ic._sersic_ln_model(ic.ProfileFitSettings(sersic_re_range=(1, 300)))
    assert model(np.array([10.0]), 2.0, 150.0, 1.5)[0] != ic.PENALTY


@pytest.mark.parametrize(
    "kwargs",
    [
        {"sersic_n_range": (6, 0.6)},
        {"sersic_re_range": (50, 50)},
        {"sersic_start": (3, 150, 3)},  # R_e start outside (1, 100)
        {"break_start_fraction": 1.5},
    ],
)
def test_settings_are_validated(kwargs: dict[str, object]) -> None:
    with pytest.raises(ValueError):
        ic.ProfileFitSettings(**kwargs)  # type: ignore[arg-type]


def test_fit_profile_respects_a_tighter_n_range() -> None:
    sma, intens, err = _profile()
    fit = ic.fit_profile(
        sma,
        intens,
        err,
        ic.ProfileFitSettings(sersic_n_range=(0.6, 1.5), sersic_start=(1.0, 40, 3)),
    )
    assert 0.6 < fit.sersic_n < 1.5


def test_fit_profile_splits_bulge_and_disk() -> None:
    sma, intens, err = _profile()
    fit = ic.fit_profile(sma, intens, err)
    assert 5 < fit.break_index < sma.size - 5
    assert sma[fit.break_index - 1] < sma[fit.break_index]
    assert 0.6 < fit.sersic_n < 6
    assert 1 < fit.sersic_re < 100
    assert fit.sersic_ie > 0
    assert fit.disk_h > 0
    assert all(math.isfinite(v) for v in (fit.disk_i0, fit.sersic_ie))


def test_fit_profile_rejects_bad_input() -> None:
    sma, intens, err = _profile()
    with pytest.raises(ValueError, match="same length"):
        ic.fit_profile(sma, intens[:-1], err)
    with pytest.raises(ValueError, match="at least 6"):
        ic.fit_profile(sma[:5], intens[:5], err[:5])


def test_initial_guess_rounds_and_converts_the_pa() -> None:
    guess = ic.initial_guess(_table(pa_deg=40.0, ellipticity=0.2))
    assert guess.ellipticity == 0.2
    assert guess.axis_ratio == 0.8
    assert guess.isophote_pa_deg == pytest.approx(40.0)
    assert guess.pa_deg == -50.0  # 40 deg from +x is -50 deg from +y
    assert guess.profile is not None
    assert guess.sersic_n == round(guess.profile.sersic_n, 3)
    assert guess.sersic_re == round(guess.profile.sersic_re, 3)
    assert guess.sersic_ie == round(guess.profile.sersic_ie, 3)


@pytest.mark.parametrize(
    ("photutils_pa", "fit_pa"),
    [
        (0.0, -90.0),
        (35.95, -54.05),
        (90.0, 0.0),
        (135.0, 45.0),
        (179.0, 89.0),
        (180.0, -90.0),
        (-30.0, 60.0),
        (270.0, 0.0),
    ],
)
def test_photutils_to_fit_pa(photutils_pa: float, fit_pa: float) -> None:
    result = ic.photutils_to_fit_pa(photutils_pa)
    assert result == pytest.approx(fit_pa)
    assert -90 <= result < 90


def test_initial_guess_averages_only_the_outer_isophotes_and_ignores_nan() -> None:
    table = _table()
    break_index = ic.fit_profile(table["sma"], table["intens"], table["intens_err"]).break_index
    table["ellipticity"][:break_index] = 0.9  # inner values must not count
    table["ellipticity"][-1] = np.nan
    assert ic.initial_guess(table).ellipticity == 0.2


def test_manual_guess() -> None:
    guess = ic.manual_guess(r_e=60, n=3.0, axis_ratio=0.81, pa_deg=-52)
    assert (guess.sersic_re, guess.sersic_n, guess.axis_ratio, guess.pa_deg) == (60, 3, 0.81, -52)
    assert guess.ellipticity == 0.19
    assert guess.profile is None
    assert math.isnan(guess.sersic_ie)  # unknown: IMFIT starts from a fifth of the peak
    assert ic.manual_guess(r_e=60, n=3, axis_ratio=0.8, pa_deg=100).pa_deg == -80
    with pytest.raises(ValueError, match="manual"):
        ic.manual_guess(r_e=60, n=3, axis_ratio=1.5, pa_deg=0)
