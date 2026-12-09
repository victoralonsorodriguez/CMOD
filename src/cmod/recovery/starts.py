"""Starts of the stage-C refit (``docs/injection.md``).

- ``moments`` (default): blind, from the image moments of the source at the centre;
- ``isophotes``: blind, isophotes and profile decomposition as stage A at z = 0;
- ``perturbed_truth``: the injected model moved at random (tests of the loop);
- ``inout``: the fit of the previous z rescaled (:func:`rescale`), done by the caller.

A fit can end in a local minimum that depends on its start (IMFIT on sources smaller than the
PSF, started from the PSF-broadened moments). With :class:`MultiStart` a plane whose first fit
is not good enough is fitted again from other starts (:func:`extra_starts`) and the fit with
the lowest chi-squared is kept.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import NDArray
from photutils.segmentation import SourceCatalog, detect_sources
from scipy.optimize import brentq
from scipy.special import gammaincinv

from cmod.fitting.base import SersicModel
from cmod.initial_conditions import initial_guess, photutils_to_fit_pa
from cmod.isophotes import CentralPeak, EllipseFitSettings, fit_isophotes
from cmod.synthetic.truth import sersic_i_e, sersic_total_flux

__all__ = [
    "START_MODES",
    "MultiStart",
    "Perturbation",
    "StartError",
    "StartMode",
    "complete",
    "concentration_to_n",
    "extra_starts",
    "half_light_radius",
    "isophote_start",
    "moments_start",
    "perturbed_truth",
    "rescale",
]

logger = logging.getLogger(__name__)

FloatArray = NDArray[np.floating]

StartMode = Literal["moments", "isophotes", "perturbed_truth", "inout"]
START_MODES: tuple[StartMode, ...] = ("moments", "isophotes", "perturbed_truth", "inout")

DETECTION_SIGMA = 1.5
"""Detection threshold of the source, in units of the sigma map."""
DETECTION_PIXELS = 5
"""Smallest number of connected pixels of a detection."""


class StartError(RuntimeError):
    """No start could be measured (e.g. no source detected at the centre)."""


@dataclass(frozen=True)
class Perturbation:
    """Largest change of each parameter in :func:`perturbed_truth` (uniform in ±value).

    ``r_e`` and ``n`` are relative; the others absolute (magnitudes, degrees, pixels).
    """

    r_e: float = 0.2
    n: float = 0.3
    magnitude: float = 0.3
    axis_ratio: float = 0.1
    pa_deg: float = 10.0
    centre: float = 0.5

    def __post_init__(self) -> None:
        values = (self.r_e, self.n, self.magnitude, self.axis_ratio, self.pa_deg, self.centre)
        if any(v < 0 for v in values):
            raise ValueError("perturbations must be >= 0")
        if self.r_e >= 1 or self.n >= 1:
            raise ValueError("relative perturbations of r_e and n must be < 1")


@dataclass(frozen=True)
class MultiStart:
    """Extra starts of a plane whose first fit has ``chi2_nu > accept_chi2_nu``.

    The extra starts keep the centre, magnitude, axis ratio and PA of the first start; their
    R_e is the first start's with the PSF half-light radius subtracted in quadrature (the
    moments measure the source convolved with the PSF), and n each of ``n``. With ``previous``
    the fit of the previous plane, rescaled as ``inout``, is tried first. The extra starts stop
    at the first fit with ``chi2_nu <= accept_chi2_nu``; the fit with the lowest chi-squared of
    those made is kept.
    """

    enabled: bool = True
    accept_chi2_nu: float = 1.2
    """A fit with chi2_nu up to this value is kept without trying other starts (the sigma map
    of stage C is the injected noise, so a good fit has chi2_nu close to 1)."""
    n: tuple[float, ...] = (1.0, 4.0)
    previous: bool = True
    min_r_e: float = 0.5
    """Smallest R_e (pixels) of an extra start."""

    def __post_init__(self) -> None:
        if self.accept_chi2_nu <= 0 or self.min_r_e <= 0 or any(n <= 0 for n in self.n):
            raise ValueError("accept_chi2_nu, min_r_e and n must be > 0")


def half_light_radius(image: FloatArray) -> float:
    """Radius (pixels) around the peak holding half the flux of ``image`` (e.g. a PSF)."""
    data = np.clip(np.asarray(image, dtype=np.float64), 0, None)
    total = data.sum()
    if not total > 0:
        raise ValueError("the image has no positive flux")
    y0, x0 = np.unravel_index(np.argmax(data), data.shape)
    y, x = np.indices(data.shape)
    radius = np.hypot(x - x0, y - y0).ravel()
    order = np.argsort(radius)
    cumulative = np.cumsum(data.ravel()[order]) / total
    return float(np.interp(0.5, cumulative, radius[order]))


def extra_starts(
    first: SersicModel, psf_r50: float, multistart: MultiStart, zeropoint: float
) -> list[tuple[str, SersicModel]]:
    """(label, start) of the extra starts of ``first`` (see :class:`MultiStart`)."""
    first = complete(first, zeropoint)
    r_e = max(math.sqrt(max(first.r_e**2 - psf_r50**2, 0.0)), multistart.min_r_e)
    starts = []
    for n in multistart.n:
        model = SersicModel(x=first.x, y=first.y, r_e=r_e, n=n, pa_deg=first.pa_deg,
                            magnitude=first.magnitude, axis_ratio=first.axis_ratio)  # fmt: skip
        starts.append((f"psf_n{n:g}", complete(model, zeropoint)))
    return starts


def complete(model: SersicModel, zeropoint: float) -> SersicModel:
    """Model with both parametrisations (GALFIT magnitude and q, IMFIT I_e and ellipticity).

    Raises:
        ValueError: if neither the magnitude nor I_e, or neither q nor the ellipticity, is set.
    """
    q = model.axis_ratio
    if q is None:
        if model.ellipticity is None:
            raise ValueError("the model needs the axis ratio or the ellipticity")
        q = 1 - model.ellipticity
    magnitude, i_e = model.magnitude, model.i_e
    if magnitude is None and i_e is None:
        raise ValueError("the model needs the magnitude or I_e")
    if i_e is None:
        assert magnitude is not None
        i_e = sersic_i_e(10 ** (-0.4 * (magnitude - zeropoint)), model.r_e, model.n, q)
    if magnitude is None:
        magnitude = zeropoint - 2.5 * math.log10(sersic_total_flux(i_e, model.r_e, model.n, q))
    return SersicModel(
        x=model.x,
        y=model.y,
        r_e=model.r_e,
        n=model.n,
        pa_deg=model.pa_deg,
        magnitude=magnitude,
        axis_ratio=q,
        i_e=i_e,
        ellipticity=1 - q,
    )


def perturbed_truth(
    truth: SersicModel,
    rng: np.random.Generator,
    zeropoint: float,
    perturbation: Perturbation | None = None,
) -> SersicModel:
    """The injected model with every parameter moved at random (uniform within ±limits).

    The axis ratio stays within [0.05, 1]; both parametrisations are filled.
    """
    p = perturbation or Perturbation()
    u = rng.uniform(-1.0, 1.0, size=7)
    truth = complete(truth, zeropoint)
    assert truth.magnitude is not None and truth.axis_ratio is not None
    q = min(max(truth.axis_ratio + p.axis_ratio * u[3], 0.05), 1.0)
    moved = SersicModel(
        x=truth.x + p.centre * u[5],
        y=truth.y + p.centre * u[6],
        r_e=truth.r_e * (1 + p.r_e * u[0]),
        n=truth.n * (1 + p.n * u[1]),
        pa_deg=truth.pa_deg + p.pa_deg * u[4],
        magnitude=truth.magnitude + p.magnitude * u[2],
        axis_ratio=q,
    )
    return complete(moved, zeropoint)


def _sersic_radius_ratio(n: float, fraction: float) -> float:
    """Radius enclosing ``fraction`` of the light of a Sérsic profile, in units of R_e."""
    return float((gammaincinv(2 * n, fraction) / gammaincinv(2 * n, 0.5)) ** n)


def concentration_to_n(concentration: float, low: float = 0.3, high: float = 8.0) -> float:
    """Sérsic n of a concentration ``C = 5 log10(r80 / r20)`` (no PSF), clipped to the range."""

    def c_of(n: float) -> float:
        return 5 * math.log10(_sersic_radius_ratio(n, 0.8) / _sersic_radius_ratio(n, 0.2))

    if not math.isfinite(concentration) or concentration <= c_of(low):
        return low
    if concentration >= c_of(high):
        return high
    return float(brentq(lambda n: c_of(n) - concentration, low, high))


def _central_source(
    image: FloatArray, sigma: FloatArray, mask: NDArray[np.integer] | None
) -> SourceCatalog:
    """Catalogue entry of the detected source nearest to the image centre."""
    threshold = DETECTION_SIGMA * sigma
    segments = detect_sources(
        image, threshold, n_pixels=DETECTION_PIXELS, mask=None if mask is None else mask != 0
    )
    if segments is None:
        raise StartError("no source detected")
    catalogue = SourceCatalog(image, segments, mask=None if mask is None else mask != 0)
    centre = (np.asarray(image.shape) - 1) / 2
    distance = np.hypot(catalogue.x_centroid - centre[1], catalogue.y_centroid - centre[0])
    return catalogue[int(np.nanargmin(distance))]


def moments_start(
    image: FloatArray,
    sigma: FloatArray,
    zeropoint: float,
    mask: NDArray[np.integer] | None = None,
) -> SersicModel:
    """Blind start from the image moments of the source nearest to the centre.

    Centre: the centroid. q and PA: the second moments. Magnitude: the flux of the segment.
    R_e: the half-light radius of the segment, along the major axis (``r50 / sqrt(q)``). n:
    from the concentration ``5 log10(r80 / r20)``. The PSF and the noise bias R_e up and n
    down; the fit corrects them.

    Raises:
        StartError: if no source is detected or its moments are not usable.
    """
    source = _central_source(image, sigma, mask)
    flux = float(source.segment_flux)
    a, b = float(source.semimajor_axis.value), float(source.semiminor_axis.value)
    r20, r50, r80 = (float(source.flux_radius(f).value) for f in (0.2, 0.5, 0.8))
    if not (flux > 0 and a > 0 and b > 0 and 0 < r20 < r50 < r80):
        raise StartError(f"unusable moments (flux {flux:g}, a {a:g}, b {b:g})")
    q = min(max(b / a, 0.05), 1.0)
    model = SersicModel(
        x=float(source.x_centroid) + 1,  # FITS pixels
        y=float(source.y_centroid) + 1,
        r_e=r50 / math.sqrt(q),
        n=concentration_to_n(5 * math.log10(r80 / r20)),
        pa_deg=photutils_to_fit_pa(float(source.orientation.value)),
        magnitude=zeropoint - 2.5 * math.log10(flux),
        axis_ratio=q,
    )
    return complete(model, zeropoint)


def isophote_start(
    image: FloatArray,
    sigma: FloatArray,
    zeropoint: float,
    mask: NDArray[np.integer] | None = None,
) -> SersicModel:
    """Blind start from isophotes, as stage A at z = 0, around the moments' centre.

    The isophotes start at the half-light radius of the moments with a coarse step (0.1);
    the profile decomposition gives R_e, n and I_e, the outer isophotes q and PA.

    Raises:
        StartError: if the moments or the isophotes fail.
    """
    moments = moments_start(image, sigma, zeropoint, mask)
    row, col = round(moments.y - 1), round(moments.x - 1)
    peak = CentralPeak(row=row, col=col, value=float(image[row, col]))
    settings = EllipseFitSettings(sma=max(3.0, moments.r_e), step=0.1)
    try:
        guess = initial_guess(fit_isophotes(image, peak, settings))
    except Exception as exc:  # isophotes and curve_fit raise several error types
        raise StartError(f"isophotes failed: {exc}") from exc
    if not (guess.sersic_re > 0 and guess.sersic_n > 0 and guess.sersic_ie > 0):
        raise StartError("the profile decomposition gave no usable Sérsic component")
    model = SersicModel(
        x=moments.x,
        y=moments.y,
        r_e=guess.sersic_re,
        n=guess.sersic_n,
        pa_deg=guess.pa_deg,
        i_e=guess.sersic_ie,
        axis_ratio=guess.axis_ratio,
    )
    return complete(model, zeropoint)


def rescale(
    previous: SersicModel,
    size_ratio: float,
    magnitude_change: float,
    zeropoint: float,
    centre: tuple[float, float] | None = None,
) -> SersicModel:
    """Fit of the previous z moved to the next one (``inout`` start).

    Args:
        previous: best fit at the previous z.
        size_ratio: ``kpc_per_arcsec(z_prev) / kpc_per_arcsec(z)``, times which R_e changes.
        magnitude_change: change of the magnitude law between both z.
        zeropoint: of the grid (to recompute I_e).
        centre: centre of the new start (default: the previous fit's).
    """
    full = complete(previous, zeropoint)
    assert full.magnitude is not None
    x, y = centre if centre is not None else (full.x, full.y)
    moved = SersicModel(
        x=x,
        y=y,
        r_e=full.r_e * size_ratio,
        n=full.n,
        pa_deg=full.pa_deg,
        magnitude=full.magnitude + magnitude_change,
        axis_ratio=full.axis_ratio,
    )
    return complete(moved, zeropoint)
