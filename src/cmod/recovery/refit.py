"""Stage C: fit one synthetic image with the program of its chain.

The fit uses the sigma map and the mask of the image and constraints of its own, wider than
those of stage A (which keep the centre and the magnitude within ±1 of the start). The
stage-A input writers are reused with options whose defaults keep the stage-A files
unchanged.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Literal

import numpy as np
from astropy.io import fits
from numpy.typing import NDArray

from cmod.fitting import galfit, imfit
from cmod.fitting.base import FitResult, SersicModel
from cmod.recovery.starts import complete
from cmod.synthetic.truth import TargetGrid

__all__ = [
    "RECOVERY_GALFIT_CONSTRAINTS",
    "RECOVERY_IMFIT_LIMITS",
    "RefitSettings",
    "refit",
]

FloatArray = NDArray[np.floating]
Program = Literal["galfit", "imfit"]

IMAGE_NAME = "image.fits"
SIGMA_NAME = "sigma.fits"
MASK_NAME = "mask.fits"
PSF_NAME = "psf.fits"

RECOVERY_GALFIT_CONSTRAINTS = galfit.GalfitConstraints(
    n=(0.2, 8.0),
    r_e=(0.3, 1000.0),
    magnitude_offset=(-3.0, 3.0),
    centre_offset=(-3.0, 3.0),
    axis_ratio=(0.02, 1.0),
    pa_deg=(-180.0, 180.0),
)
"""Provisional GALFIT constraints of the refit (backlog: to be justified)."""

RECOVERY_IMFIT_LIMITS = imfit.ImfitLimits(
    centre_offset=(-3.0, 3.0),
    pa_deg=(-180.0, 360.0),
    ellipticity=(0.0, 0.98),
    n=(0.2, 8.0),
    r_e=(0.3, 1000.0),
    i_e_factor=1000.0,
)
"""Provisional IMFIT limits of the refit (backlog: to be justified)."""


@dataclass(frozen=True)
class RefitSettings:
    """Program settings of the refit."""

    galfit_constraints: galfit.GalfitConstraints = RECOVERY_GALFIT_CONSTRAINTS
    imfit_limits: imfit.ImfitLimits = RECOVERY_IMFIT_LIMITS
    timeout: float = 600.0
    galfit_executable: str = "galfit"
    imfit_executable: str = "imfit"
    imfit_max_threads: int | None = 1
    """IMFIT ``--max-threads`` (:class:`cmod.fitting.imfit.ImfitSetup`)."""


def refit(
    image: FloatArray,
    sigma: FloatArray,
    start: SersicModel,
    grid: TargetGrid,
    psf: FloatArray,
    program: Program,
    workdir: Path,
    mask: NDArray[np.integer] | None = None,
    settings: RefitSettings | None = None,
) -> FitResult:
    """Fit one Sérsic component to a synthetic image; returns the program's best fit.

    Args:
        image: synthetic image in counts of the grid's zeropoint.
        sigma: sigma map of the image (same shape, positive).
        start: initial model (either parametrisation; both are filled).
        grid: target grid (pixel scale, zeropoint).
        psf: target PSF (odd-sized, unit sum).
        program: ``galfit`` or ``imfit``.
        workdir: new or empty directory for the program's files.
        mask: non-zero pixels are ignored.
        settings: constraints, timeout and executables.

    Raises:
        FitError: if the program fails or writes no result.
        ValueError: for images of the wrong shape or a non-positive sigma.
    """
    settings = settings or RefitSettings()
    shape = (grid.image_size, grid.image_size)
    if image.shape != shape or sigma.shape != shape:
        raise ValueError(f"image and sigma must be {shape}, got {image.shape}, {sigma.shape}")
    if not np.all(np.isfinite(sigma) & (sigma > 0)):
        raise ValueError("the sigma map must be finite and positive")
    workdir.mkdir(parents=True, exist_ok=True)
    header = fits.Header()
    header["EXPTIME"] = (1.0, "counts = counts per second")
    header["MAGZP"] = grid.zeropoint
    fits.writeto(workdir / IMAGE_NAME, np.asarray(image, dtype=np.float32), header=header)
    fits.writeto(workdir / SIGMA_NAME, np.asarray(sigma, dtype=np.float32), header=header)
    fits.writeto(workdir / PSF_NAME, np.asarray(psf, dtype=np.float64))
    mask_name = None
    if mask is not None:
        if mask.shape != shape:
            raise ValueError(f"mask must be {shape}, got {mask.shape}")
        fits.writeto(workdir / MASK_NAME, np.asarray(mask, dtype=np.int16))
        mask_name = MASK_NAME
    start = complete(start, grid.zeropoint)
    match program:
        case "galfit":
            return _galfit(start, grid, workdir, mask_name, settings)
        case "imfit":
            return _imfit(start, grid, workdir, mask_name, settings)
        case _:
            raise ValueError(f"unknown program {program!r}")


def _galfit(
    start: SersicModel,
    grid: TargetGrid,
    workdir: Path,
    mask: str | None,
    settings: RefitSettings,
) -> FitResult:
    (workdir / galfit.CONSTRAINTS_NAME).write_text(
        galfit.constraints_text(settings.galfit_constraints)
    )
    setup = galfit.GalfitSetup(
        shape=(grid.image_size, grid.image_size),
        zeropoint=grid.zeropoint,
        pixel_scale=grid.pixel_scale,
        psf=PSF_NAME,
        constraints=galfit.CONSTRAINTS_NAME,
    )
    text = galfit.feedme_text(
        IMAGE_NAME, galfit.OUTPUT_NAME, setup, start, sigma=SIGMA_NAME, mask=mask or "none"
    )
    (workdir / galfit.FEEDME_NAME).write_text(text)
    result = galfit.run_galfit(
        workdir,
        galfit.FEEDME_NAME,
        galfit.OUTPUT_NAME,
        timeout=settings.timeout,
        executable=settings.galfit_executable,
    )
    bounds = galfit.parameter_bounds(start, settings.galfit_constraints)
    return replace(result, model=complete(result.model, grid.zeropoint), bounds=bounds)


def _imfit(
    start: SersicModel,
    grid: TargetGrid,
    workdir: Path,
    mask: str | None,
    settings: RefitSettings,
) -> FitResult:
    if not math.isfinite(start.pa_deg):
        raise ValueError("the start PA is not finite")
    start = replace(start, pa_deg=start.pa_deg % 180)  # inside the limits
    (workdir / imfit.CONFIG_NAME).write_text(
        imfit.config_text("synthetic", start, settings.imfit_limits)
    )
    setup = imfit.ImfitSetup(
        psf=PSF_NAME, noise=SIGMA_NAME, mask=mask, max_threads=settings.imfit_max_threads
    )
    result = imfit.run_imfit(
        workdir,
        IMAGE_NAME,
        imfit.CONFIG_NAME,
        setup,
        timeout=settings.timeout,
        executable=settings.imfit_executable,
    )
    bounds = imfit.parameter_bounds(start, settings.imfit_limits)
    return replace(result, model=complete(result.model, grid.zeropoint), bounds=bounds)
