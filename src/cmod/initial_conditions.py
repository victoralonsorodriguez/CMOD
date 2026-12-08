"""Initial conditions of the Sérsic fit from the z=0 isophote profile.

Migrated from ``legacy/master_2025/py_initial_condition.py`` and the geometry block of
``py_analysis.py``. The surface-brightness profile ``ln I(sma)`` is split in two by a
broken-line fit: the inner part is fitted with a Sérsic profile (bulge-like) and the outer
part with an exponential (disk-like). The Sérsic parameters and the mean outer ellipticity and
position angle are the initial guess of the GALFIT/IMFIT fit at z=0.

The numerics are kept as in 2025, including choices that look wrong; they are listed in
``docs/physics_backlog.md`` and will be revisited after the migration:

- the ``sigma`` passed to ``curve_fit`` is ``ln(intens_err)``, not the error of ``ln I``;
- ``b_n`` uses the truncated asymptotic expansion ``2n - 1/3 + 0.009876/n``;
- results are rounded to 3 decimals, as the 2025 code wrote them.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from astropy.table import Table
from numpy.typing import NDArray
from scipy.optimize import curve_fit

__all__ = [
    "InitialGuess",
    "ProfileFit",
    "ProfileFitSettings",
    "fit_profile",
    "initial_guess",
    "manual_guess",
    "photutils_to_fit_pa",
    "sersic_b_n",
]

logger = logging.getLogger(__name__)

FloatArray = NDArray[np.floating]

DECIMALS = 3
"""Rounding of the initial conditions, as written by the 2025 code."""

PENALTY = 10e10
"""Value returned by the Sérsic model outside its allowed range (keeps curve_fit inside)."""


def sersic_b_n(n: float | FloatArray) -> float | FloatArray:
    """``b_n`` of the Sérsic profile, truncated expansion ``2n - 1/3 + 0.009876/n``."""
    return 2 * n - 1 / 3 + 0.009876 / n


@dataclass(frozen=True)
class ProfileFitSettings:
    """Settings of the profile decomposition; the defaults are the 2025 values.

    Attributes:
        sersic_n_range, sersic_re_range: open intervals ``(low, high)`` allowed for the Sérsic
            index and effective radius (pixels) of the inner fit. Outside them the model
            returns :data:`PENALTY`, which keeps ``curve_fit`` inside.
        sersic_start: initial ``(n, R_e, ln I_e)`` of the Sérsic fit.
        break_start_fraction: initial break of the broken-line fit, as a fraction of the
            largest semi-major axis.
    """

    sersic_n_range: tuple[float, float] = (0.6, 6)
    sersic_re_range: tuple[float, float] = (1, 100)
    sersic_start: tuple[float, float, float] = (3, 40, 3)
    break_start_fraction: float = 1 / 3

    def __post_init__(self) -> None:
        for name in ("sersic_n_range", "sersic_re_range"):
            low, high = getattr(self, name)
            if not low < high:
                raise ValueError(f"{name} must be (low, high) with low < high, got {(low, high)}")
        n0, re0, _ = self.sersic_start
        if not (_inside(n0, self.sersic_n_range) and _inside(re0, self.sersic_re_range)):
            raise ValueError(f"sersic_start {self.sersic_start} is outside the allowed ranges")
        if not 0 < self.break_start_fraction < 1:
            raise ValueError(
                f"break_start_fraction must be in (0, 1), got {self.break_start_fraction}"
            )


def _inside(value: float, interval: tuple[float, float]) -> bool:
    return interval[0] < value < interval[1]


def _sersic_ln_model(settings: ProfileFitSettings) -> Callable[..., FloatArray]:
    """``ln I(r)`` of a Sérsic profile, :data:`PENALTY` outside the allowed n and R_e."""

    def sersic_ln(r: FloatArray, n: float, r_e: float, ln_i_e: float) -> FloatArray:
        if _inside(n, settings.sersic_n_range) and _inside(r_e, settings.sersic_re_range):
            result: FloatArray = ln_i_e - sersic_b_n(n) * ((r / r_e) ** (1 / n) - 1)
            return result
        return np.full_like(r, PENALTY, dtype=float)

    return sersic_ln


def _line(x: FloatArray, slope: float, intercept: float) -> FloatArray:
    result: FloatArray = slope * x + intercept
    return result


def _broken_line(
    x: FloatArray,
    slope_1: float,
    intercept_1: float,
    slope_2: float,
    intercept_2: float,
    x_break: float,
) -> FloatArray:
    result: FloatArray = np.where(x < x_break, slope_1 * x + intercept_1, slope_2 * x + intercept_2)
    return result


@dataclass(frozen=True)
class ProfileFit:
    """Decomposition of the isophote profile (unrounded).

    Attributes:
        break_index: index of the first isophote of the outer (disk-like) part.
        disk_i0, disk_h: central intensity (counts) and scale length (pixels) of the disk.
        sersic_n, sersic_re, sersic_ie: Sérsic index, effective radius (pixels) and intensity
            at R_e (counts) of the inner part.
    """

    break_index: int
    disk_i0: float
    disk_h: float
    sersic_n: float
    sersic_re: float
    sersic_ie: float


def fit_profile(
    sma: FloatArray,
    intens: FloatArray,
    intens_err: FloatArray,
    settings: ProfileFitSettings | None = None,
) -> ProfileFit:
    """Split the profile with a broken line and fit the disk and Sérsic parts.

    Args:
        sma: semi-major axis of each isophote (pixels), increasing.
        intens, intens_err: mean intensity and its error (counts).
        settings: limits and starting values; the 2025 values by default.

    Raises:
        ValueError: if the arrays are inconsistent or too short.
        RuntimeError: if a ``curve_fit`` does not converge.
    """
    settings = settings or ProfileFitSettings()
    sma, intens, intens_err = (np.asarray(a, dtype=float) for a in (sma, intens, intens_err))
    if not sma.shape == intens.shape == intens_err.shape or sma.ndim != 1:
        raise ValueError("sma, intens and intens_err must be 1-D arrays of the same length")
    if sma.size < 6:
        raise ValueError(f"at least 6 isophotes are needed, got {sma.size}")
    ln_i = np.log(intens)
    sigma = np.log(intens_err)  # as in 2025, see module docstring

    p0_break = [1, 0, -1, 0, max(sma) * settings.break_start_fraction]
    params_break, _ = curve_fit(_broken_line, sma, ln_i, p0=p0_break, sigma=sigma)
    x_break = params_break[4]
    outer = sma >= x_break
    if not outer.any():
        raise RuntimeError(f"broken-line fit put the break beyond the profile ({x_break:.2f})")
    break_index = int(np.flatnonzero(sma == sma[outer].min())[0])
    logger.debug("profile break at sma = %.2f (index %d)", x_break, break_index)

    sma_disk = sma[break_index:]
    p0_disk = [-1, np.mean(sma_disk)]
    (slope, intercept), _ = curve_fit(
        _line,
        sma_disk,
        ln_i[break_index:],
        p0=p0_disk,
        sigma=sigma[break_index:],
        nan_policy="omit",
    )

    (n, r_e, ln_i_e), _ = curve_fit(
        _sersic_ln_model(settings),
        sma[:break_index],
        ln_i[:break_index],
        p0=list(settings.sersic_start),
        sigma=sigma[:break_index],
    )
    return ProfileFit(
        break_index=break_index,
        disk_i0=float(np.exp(intercept)),
        disk_h=float(-1 / slope),
        sersic_n=float(n),
        sersic_re=float(r_e),
        sersic_ie=float(np.exp(ln_i_e)),
    )


@dataclass(frozen=True)
class InitialGuess:
    """Initial conditions of the z=0 Sérsic fit, rounded as in 2025.

    Built from the isophotes (:func:`initial_guess`) or given by hand (:func:`manual_guess`);
    the values that only the isophotes provide are then ``None`` / NaN.

    Attributes:
        profile: the profile decomposition (``None`` for a manual guess).
        sersic_ie: intensity at R_e in counts (NaN if unknown: IMFIT then starts from a fifth
            of the peak value).
        isophote_pa_deg: mean PA of the outer isophotes, photutils convention (degrees,
            counter-clockwise from +x), unrounded.
        pa_deg: the PA in the GALFIT/IMFIT convention (counter-clockwise from +y).
    """

    profile: ProfileFit | None
    sersic_n: float
    sersic_re: float
    sersic_ie: float
    disk_i0: float
    disk_h: float
    ellipticity: float
    axis_ratio: float
    isophote_pa_deg: float
    pa_deg: float


def _round(value: float) -> float:
    return round(value, DECIMALS)


def photutils_to_fit_pa(pa_deg: float) -> float:
    """Convert a photutils position angle to the GALFIT/IMFIT convention, in [-90, 90).

    photutils measures the PA of the major axis counter-clockwise from the +x axis; GALFIT
    ("Up=0, Left=90") and IMFIT measure it counter-clockwise from the +y axis. Both are in
    degrees and an orientation is defined modulo 180, hence ``(pa - 90)`` folded into
    [-90, 90). IMFIT input files use [0, 180): add 180 to negative values.

    Note:
        The 2025 code also converted the value as if it were in radians
        (``pa * 180 / pi % 360 - 90``), which gave meaningless initial PAs (213.8 deg instead
        of -54.0 deg for M84 F150W). Fixed on 2026-11-19 with the maintainer's approval.
    """
    from_y_axis = pa_deg - 90
    return (from_y_axis + 90) % 180 - 90


def manual_guess(r_e: float, n: float, axis_ratio: float, pa_deg: float) -> InitialGuess:
    """Initial conditions given by hand (e.g. ``manual_initial`` in the galaxy catalogue).

    Args:
        r_e: effective radius in pixels.
        n: Sérsic index.
        axis_ratio: b/a.
        pa_deg: position angle, counter-clockwise from +y (GALFIT/IMFIT convention).

    Raises:
        ValueError: if a value is out of range.
    """
    if not (r_e > 0 and n > 0 and 0 < axis_ratio <= 1):
        raise ValueError(f"invalid manual initial conditions: {r_e=}, {n=}, {axis_ratio=}")
    nan = float("nan")
    return InitialGuess(
        profile=None,
        sersic_n=float(n),
        sersic_re=float(r_e),
        sersic_ie=nan,
        disk_i0=nan,
        disk_h=nan,
        ellipticity=_round(1 - axis_ratio),
        axis_ratio=float(axis_ratio),
        isophote_pa_deg=nan,
        pa_deg=(float(pa_deg) + 90) % 180 - 90,
    )


def initial_guess(isophotes: Table, settings: ProfileFitSettings | None = None) -> InitialGuess:
    """Initial conditions from an isophote table (``cmod.isophotes.fit_isophotes``).

    Uses the columns ``sma``, ``intens``, ``intens_err``, ``ellipticity`` and ``pa``.
    """
    profile = fit_profile(isophotes["sma"], isophotes["intens"], isophotes["intens_err"], settings)
    outer = slice(profile.break_index, None)
    ellipticity = _round(float(np.nanmean(np.asarray(isophotes["ellipticity"][outer]))))
    # Plain mean: fine while the outer PAs do not straddle the 0/180 wrap (see backlog).
    mean_pa = float(np.nanmean(np.asarray(isophotes["pa"][outer])))
    return InitialGuess(
        profile=profile,
        sersic_n=_round(profile.sersic_n),
        sersic_re=_round(profile.sersic_re),
        sersic_ie=_round(profile.sersic_ie),
        disk_i0=_round(profile.disk_i0),
        disk_h=_round(profile.disk_h),
        ellipticity=ellipticity,
        axis_ratio=_round(1 - ellipticity),
        isophote_pa_deg=mean_pa,
        pa_deg=_round(photutils_to_fit_pa(mean_pa)),
    )
