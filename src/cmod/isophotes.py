"""Galaxy centre and elliptical isophote fitting (photutils) on a counts frame.

Migrated from ``legacy/master_2025/py_max_center_value.py`` and ``py_isophote_fitting.py``.
In the 2025 pipeline the isophotes of the z=0 frame provide the initial conditions of the
Sérsic fits. Plotting is left out on purpose (it will live in its own module).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np
from astropy.table import Table
from numpy.typing import NDArray
from photutils.isophote import Ellipse, EllipseGeometry
from scipy import ndimage

__all__ = [
    "CentralPeak",
    "EllipseFitSettings",
    "IsophoteFitError",
    "central_peak",
    "fit_isophotes",
]

logger = logging.getLogger(__name__)

FloatArray = NDArray[np.floating]


class IsophoteFitError(RuntimeError):
    """No initial position angle led to a converged set of isophotes."""


@dataclass(frozen=True)
class CentralPeak:
    """Galaxy centre near the image centre (0-based array indices) and the frame value there."""

    row: int
    col: int
    value: float

    @property
    def fits_xy(self) -> tuple[float, float]:
        """Centre in 1-based FITS pixel coordinates ``(x, y) = (col + 1, row + 1)``."""
        return float(self.col + 1), float(self.row + 1)


def central_peak(
    frame: FloatArray, crop_factor: int = 10, smoothing: float | None = None
) -> CentralPeak:
    """Brightest point of the central region of a frame, used as the galaxy centre.

    The central region spans ``n // crop_factor`` pixels on each side of the centre along each
    axis, so that bright sources near the edges are ignored. NaNs are ignored.

    Args:
        frame: 2-D frame (NaN where there is no data).
        crop_factor: size of the central region (see above).
        smoothing: sigma (pixels) of a Gaussian applied before looking for the maximum, so
            that the centre is the peak of the light distribution and not a single bright
            pixel or a compact knot (in the rest-frame UV a star-forming knot can outshine the
            nucleus pixel by pixel). NaNs do not spread: the smoothing is normalised by the
            smoothed mask of valid pixels. Among pixels with the same maximum the one closest
            to the image centre (``n // 2`` along each axis) is taken. ``None`` reproduces
            2025 (see the note).

    Returns:
        The position and the value of the (unsmoothed) frame there.

    Note:
        With ``smoothing=None``, as in the 2025 code, the position is the *first* pixel of the
        whole frame with the maximum value (row-major order), which is the central one unless
        the same value also appears earlier in the frame. Voronoi cells and the median filter
        repeat values, so it can even fall just outside the central region.
    """
    frame = np.asarray(frame)
    if frame.ndim != 2:
        raise ValueError(f"expected a 2-D frame, got {frame.ndim} dimensions")
    if crop_factor < 1:
        raise ValueError(f"crop_factor must be a positive integer, got {crop_factor}")
    if smoothing is not None and not smoothing > 0:
        raise ValueError(f"smoothing must be a positive sigma or None, got {smoothing}")
    n_rows, n_cols = frame.shape
    half_rows, half_cols = n_rows // crop_factor, n_cols // crop_factor
    row0, col0 = n_rows // 2 - half_rows, n_cols // 2 - half_cols
    region = (slice(row0, n_rows // 2 + half_rows), slice(col0, n_cols // 2 + half_cols))
    centre = frame[region]
    if centre.size == 0 or np.isnan(centre).all():
        raise ValueError("the central region of the frame is empty or all NaN")
    if smoothing is None:
        value = np.nanmax(centre)
        rows, cols = np.nonzero(frame == value)
        return CentralPeak(row=int(rows[0]), col=int(cols[0]), value=float(value))

    valid = np.isfinite(frame)
    data = ndimage.gaussian_filter(np.where(valid, frame, 0.0), smoothing, mode="constant")
    weight = ndimage.gaussian_filter(valid.astype(float), smoothing, mode="constant")
    with np.errstate(invalid="ignore", divide="ignore"):
        smooth = np.where(valid, data / weight, np.nan)[region]
    rows, cols = np.nonzero(smooth == np.nanmax(smooth))
    rows, cols = rows + row0, cols + col0
    best = int(np.argmin((rows - n_rows // 2) ** 2 + (cols - n_cols // 2) ** 2))
    row, col = int(rows[best]), int(cols[best])
    return CentralPeak(row=row, col=col, value=float(frame[row, col]))


def _default_pa_grid() -> tuple[float, ...]:
    return tuple(float(pa) for pa in np.linspace(2, 178, 177))


@dataclass(frozen=True)
class EllipseFitSettings:
    """Settings of the isophote fit; the defaults are the 2025 values.

    Attributes:
        sma: initial semi-major axis in pixels.
        eps: initial ellipticity.
        initial_pa_deg: initial position angles to try, in order, until one converges.
        step: growth step of the semi-major axis (geometric: ``sma *= 1 + step``).
        minit, sclip, nclip, fflag, fix_center: passed to ``Ellipse.fit_image``.
    """

    sma: float = 50.0
    eps: float = 0.5
    initial_pa_deg: tuple[float, ...] = field(default_factory=_default_pa_grid)
    step: float = 0.01
    minit: int = 30
    sclip: float = 3.0
    nclip: int = 10
    fflag: float = 0.5
    fix_center: bool = True


ISOPHOTE_COLUMNS = (
    "sma",
    "intens",
    "intens_err",
    "ellipticity",
    "ellipticity_err",
    "pa",
    "pa_err",
    "grad",
    "gradient_err",
    "gradient_rel_err",
    "x0",
    "x0_err",
    "y0",
    "y0_err",
    "n_data",
    "n_flag",
    "n_iter",
    "stop_code",
)
"""Columns of the isophote table (photutils >= 3 names; ``pa`` and ``pa_err`` in degrees).

photutils < 3 (used in 2025) called ``gradient_err``, ``gradient_rel_err``, ``n_data``,
``n_flag`` and ``n_iter`` ``grad_error``, ``grad_rerror``, ``ndata``, ``nflag`` and ``niter``.
"""


def _to_plain_table(qtable: Table) -> Table:
    """Copy a photutils table into a plain ``Table`` with :data:`ISOPHOTE_COLUMNS`."""
    return Table(
        {
            name: np.asarray(getattr(qtable[name], "value", qtable[name]))
            for name in ISOPHOTE_COLUMNS
        }
    )


def fit_isophotes(
    frame: FloatArray, centre: CentralPeak, settings: EllipseFitSettings | None = None
) -> Table:
    """Fit elliptical isophotes to a counts frame around a fixed centre.

    NaN pixels (GALFIT padding) are set to 0 before fitting, as in the 2025 code. The initial
    position angles are tried in order until photutils returns at least one isophote beyond
    the central one; an initial angle for which photutils raises an error is skipped (the
    2025 code stopped at the first error and wrote an empty table).

    Args:
        frame: 2-D counts frame.
        centre: galaxy centre (from :func:`central_peak`).
        settings: fit settings; the 2025 values by default.

    Returns:
        The isophote table without its first row (the central pixel, sma = 0), as a plain
        ``Table`` with :data:`ISOPHOTE_COLUMNS` (``pa`` in degrees, no units attached).

    Raises:
        IsophoteFitError: if no initial position angle converges.
    """
    settings = settings or EllipseFitSettings()
    frame = np.asarray(frame)
    if frame.ndim != 2:
        raise ValueError(f"expected a 2-D frame, got {frame.ndim} dimensions")
    image = frame.astype(frame.dtype.newbyteorder("="), copy=True)
    image[np.isnan(image)] = 0

    last_error: Exception | None = None
    for pa_deg in settings.initial_pa_deg:
        logger.debug("isophote fit with initial PA = %.2f deg", pa_deg)
        geometry = EllipseGeometry(
            x0=centre.col,
            y0=centre.row,
            sma=settings.sma,
            eps=settings.eps,
            pa=pa_deg * np.pi / 180.0,  # same expression as 2025 (not np.deg2rad)
        )
        try:
            isolist = Ellipse(image, geometry=geometry).fit_image(
                step=settings.step,
                minit=settings.minit,
                sclip=settings.sclip,
                n_clip=settings.nclip,
                fix_center=settings.fix_center,
                fflag=settings.fflag,
            )
        # photutils reports some failures with generic errors (e.g. IndexError on an empty
        # image); any of them only means that this initial PA did not work.
        except Exception as exc:
            logger.debug("initial PA = %.2f deg failed: %r", pa_deg, exc)
            last_error = exc
            continue
        if len(isolist) > 1:
            logger.debug(
                "isophotes converged with initial PA = %.2f deg (%d)", pa_deg, len(isolist)
            )
            return _to_plain_table(isolist[1:].to_table())
    raise IsophoteFitError(
        f"no isophotes converged for {len(settings.initial_pa_deg)} initial position angles"
    ) from last_error
