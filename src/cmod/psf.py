"""PSF for the fits: an analytic Moffat built with GALFIT, or a PSF read from a file.

Migrated from ``legacy/master_2025/py_psf.py`` and ``py_psf_script.py``. The 2025 "large"
PSF is a circular Moffat (FWHM 2.0336 px, beta 1.8781) as large as the image (one pixel
larger along an even axis, so that it has a central pixel), normalised to unit sum. Its
parameters are questioned in ``docs/physics_backlog.md``; the reference PSF of the project is
``psf_small_stacked_original_flux_norm.fits``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits
from numpy.typing import NDArray

from cmod.fitting.base import FitError, format_number, run_tool

__all__ = [
    "MoffatPsf",
    "build_moffat_psf",
    "load_psf",
    "moffat_feedme_text",
    "normalise",
    "psf_shape",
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
