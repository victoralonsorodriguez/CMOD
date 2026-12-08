"""PSFs: the stage-A PSF (analytic Moffat built with GALFIT, or a file) and target PSFs.

Migrated from ``legacy/master_2025/py_psf.py`` and ``py_psf_script.py``. The 2025 "large"
PSF is a circular Moffat (FWHM 2.0336 px, beta 1.8781) as large as the image (one pixel
larger along an even axis, so that it has a central pixel), normalised to unit sum. Its
parameters are questioned in ``docs/physics_backlog.md``; the reference PSF of the project is
``psf_small_stacked_original_flux_norm.fits``.

Target PSFs (stage B, ``docs/injection.md``) are odd-sized float64 images with unit sum: a
circular Gaussian integrated over the pixels, or a FITS image (:func:`target_psf`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits
from numpy.typing import NDArray
from scipy.special import erf

from cmod.fitting.base import FitError, format_number, run_tool

__all__ = [
    "GaussianPsf",
    "MoffatPsf",
    "build_moffat_psf",
    "gaussian_psf",
    "load_psf",
    "moffat_feedme_text",
    "normalise",
    "psf_shape",
    "target_psf",
]

FloatArray = NDArray[np.floating]

MOFFAT_FEEDME = "psf_moffat.feedme"
MOFFAT_IMAGE = "psf_moffat.fits"


@dataclass(frozen=True)
class MoffatPsf:
    """Circular Moffat PSF; the defaults are the 2025 "large" PSF."""

    fwhm: float = 2.0336
    beta: float = 1.8781

    def __post_init__(self) -> None:
        if not (self.fwhm > 0 and self.beta > 0):
            raise ValueError(f"fwhm and beta must be positive, got {self.fwhm}, {self.beta}")


def psf_shape(image_shape: tuple[int, int]) -> tuple[int, int]:
    """PSF shape ``(rows, cols)`` for an image: the same, plus one pixel along even axes."""
    rows, cols = image_shape
    return rows + (rows % 2 == 0), cols + (cols % 2 == 0)


def moffat_feedme_text(
    shape: tuple[int, int], psf: MoffatPsf, zeropoint: float, pixel_scale: float, output: str
) -> str:
    """GALFIT input that only renders (``P) 1``) a centred, unit-magnitude Moffat."""
    rows, cols = shape
    return (
        "# IMAGE PARAMETERS and GALFIT CONTROL PARAMETERS\n"
        " A) none # Input Data image (FITS file))\n"
        f" B) {output} # Name for the output image)\n"
        " C) none # Noise image name (made from data if blank or 'none')\n"
        " D) none # Input PSF image and (optional) diffusion kernel\n"
        " E) 1 # PSF oversampling factor relative to data\n"
        " F) none # Pixel mask (ASCII file or FITS file with non-0 values)\n"
        " G) none # Parameter constraint file (ASCII)\n"
        f" H) 1\t\t{cols} 1\t\t{rows} # Image region to fit (xmin xmax ymin ymax)\n"
        f" I) {cols}\t\t{rows} # Size of convolution box (x y)\n"
        f" J) {format_number(zeropoint)} # Magnitude photometric zeropoint\n"
        f" K) {pixel_scale} {pixel_scale} # Plate/pixel scale (dx dy)\n"
        " O) regular # Display type (regular, curses, both)\n"
        " P) 1 # Options: 0=normal run; 1,2=make model/imgblock & quit\n"
        "\n# Moffat function\n"
        " 0) moffat     # object type\n"
        f" 1) {cols // 2 + 1} {rows // 2 + 1} 1 1 #  Position centre x, y [pix]\n"
        " 3) 1     1          #  total magnitude\n"
        f" 4) {format_number(psf.fwhm)}     1          #  FWHM   [pix]\n"
        f" 5) {format_number(psf.beta)}     1          #  powerlaw (beta)\n"
        " 9) 1      1          #  axis ratio (b/a)   \n"
        "10) 0     1          #  position angle (PA)  [Degrees: Up=0, Left=90] \n"
        " Z) 0                      #  Skip this model in output image?  (yes=1, no=0)\n"
    )


def normalise(psf: FloatArray) -> FloatArray:
    """PSF divided by its sum, in the PSF's own precision (float32 sum, as in 2025)."""
    psf = np.asarray(psf)
    total = np.sum(psf)
    if not (np.isfinite(total) and total > 0):
        raise ValueError(f"the PSF sum must be positive and finite, got {total}")
    result: FloatArray = psf / total
    return result


def build_moffat_psf(
    image_shape: tuple[int, int],
    psf: MoffatPsf,
    zeropoint: float,
    pixel_scale: float,
    workdir: Path,
    timeout: float = 120.0,
    executable: str = "galfit",
) -> tuple[FloatArray, fits.Header]:
    """Render the Moffat PSF with GALFIT in ``workdir`` and return it normalised.

    Raises:
        FitError: if GALFIT fails or writes no image.
    """
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError(f"timeout must be a positive number of seconds, got {timeout}")
    text = moffat_feedme_text(psf_shape(image_shape), psf, zeropoint, pixel_scale, MOFFAT_IMAGE)
    (workdir / MOFFAT_FEEDME).write_text(text)
    run_tool([executable, MOFFAT_FEEDME], workdir, timeout, log_name="psf_galfit.stdout")
    image = workdir / MOFFAT_IMAGE
    if not image.is_file():
        raise FitError(f"GALFIT wrote no PSF image (see {workdir / 'psf_galfit.stdout'})")
    with fits.open(image) as hdul:
        data = np.asarray(hdul[0].data)
        header = hdul[0].header.copy()
    # Normalise the array as read (big-endian): NumPy 2 sums big-endian and native float32
    # arrays along different code paths, and only the former reproduces the 2025 sum.
    normalised = normalise(data)
    return normalised.astype(normalised.dtype.newbyteorder("=")), header


def load_psf(path: Path) -> FloatArray:
    """Read a PSF image (primary HDU) from a FITS file, without renormalising it."""
    data = np.asarray(fits.getdata(path))
    if data.ndim != 2:
        raise ValueError(f"{path} is not a 2-D image")
    result: FloatArray = data.astype(data.dtype.newbyteorder("="))
    return result


GAUSSIAN_HALF_WIDTH = 4.0
"""Default half-width of a Gaussian PSF image, in FWHMs (the flux beyond is < 1e-20)."""


@dataclass(frozen=True)
class GaussianPsf:
    """Circular Gaussian target PSF.

    Attributes:
        fwhm_arcsec: full width at half maximum.
        size: side of the image in pixels (odd); by default ``2 * GAUSSIAN_HALF_WIDTH`` FWHMs.
    """

    fwhm_arcsec: float
    size: int | None = None

    def __post_init__(self) -> None:
        if not self.fwhm_arcsec > 0:
            raise ValueError(f"fwhm_arcsec must be positive, got {self.fwhm_arcsec}")
        if self.size is not None and (self.size < 1 or self.size % 2 == 0):
            raise ValueError(f"the PSF size must be a positive odd number, got {self.size}")


def gaussian_psf(psf: GaussianPsf, pixel_scale: float) -> FloatArray:
    """Circular Gaussian integrated over each pixel, centred on the central pixel, unit sum.

    Integrating (instead of sampling the centre of each pixel) keeps the FWHM right when the
    PSF is barely sampled.
    """
    if not pixel_scale > 0:
        raise ValueError(f"pixel_scale must be positive, got {pixel_scale}")
    fwhm = psf.fwhm_arcsec / pixel_scale
    size = psf.size or 2 * math.ceil(GAUSSIAN_HALF_WIDTH * fwhm) + 1
    sigma = fwhm / (2 * math.sqrt(2 * math.log(2)))
    edges = np.arange(size + 1, dtype=np.float64) - size / 2
    cdf = 0.5 * (1 + erf(edges / (sigma * math.sqrt(2))))
    profile = np.diff(cdf)
    return _unit_sum(np.outer(profile, profile))


def target_psf(psf: GaussianPsf | Path, pixel_scale: float) -> FloatArray:
    """Target PSF image: odd-sized, float64, unit sum.

    Raises:
        ValueError: if a PSF file is not 2-D with odd sides, or has a non-positive sum.
    """
    if isinstance(psf, GaussianPsf):
        return gaussian_psf(psf, pixel_scale)
    data = load_psf(psf)
    if any(side % 2 == 0 for side in data.shape):
        raise ValueError(f"{psf}: a target PSF needs odd sides, got {data.shape}")
    return _unit_sum(data)


def _unit_sum(psf: FloatArray) -> FloatArray:
    """PSF in float64 divided by its float64 sum."""
    data = np.asarray(psf, dtype=np.float64)
    if not np.all(np.isfinite(data)):
        raise ValueError("the PSF has non-finite values")
    total = float(np.sum(data))
    if not total > 0:
        raise ValueError(f"the PSF sum must be positive, got {total}")
    result: FloatArray = data / total
    return result
