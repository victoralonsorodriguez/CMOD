"""Stage B.1: render the injected Sérsic model on the target grid, convolved with its PSF.

The model is made by the program of the chain (``docs/injection.md``: one program per chain):
GALFIT in model mode (``P) 1``) or IMFIT's ``makeimage``. The image is the whole target
grid and the convolution box covers all of it. Nothing is resampled.

The image holds the flux inside the grid only: a profile with much light beyond the edges
(large R_e or n) is truncated, as it would be in a cutout of the same size.
"""

from __future__ import annotations

import math
import shutil
from collections.abc import Mapping
from pathlib import Path
from typing import Literal

import numpy as np
from astropy.io import fits
from numpy.typing import NDArray

from cmod.fitting.base import FitError, SersicModel, format_number, run_tool
from cmod.synthetic.truth import TargetGrid

__all__ = [
    "MODEL_NAME",
    "PSF_NAME",
    "galfit_model_text",
    "makeimage_config_text",
    "render_model",
    "true_model",
]

FloatArray = NDArray[np.floating]
Program = Literal["galfit", "imfit"]

MODEL_NAME = "model.fits"
PSF_NAME = "psf.fits"
GALFIT_INPUT = "model.feedme"
MAKEIMAGE_CONFIG = "model.imfit"


def true_model(truth: Mapping[str, object]) -> SersicModel:
    """Injected model of a truth-table row (both parametrisations filled)."""
    values = {
        "x": "true_x",
        "y": "true_y",
        "r_e": "true_r_e",
        "n": "true_n",
        "pa_deg": "true_pa_deg",
        "magnitude": "true_magnitude",
        "axis_ratio": "true_axis_ratio",
        "i_e": "true_i_e",
        "ellipticity": "true_ellipticity",
    }
    model = {name: float(truth[column]) for name, column in values.items()}  # type: ignore[arg-type]
    bad = [name for name, value in model.items() if not math.isfinite(value)]
    if bad:
        raise ValueError(f"the truth row has no finite {', '.join(bad)} (skipped frame?)")
    return SersicModel(**model)


def galfit_model_text(
    model: SersicModel, grid: TargetGrid, psf: str = PSF_NAME, output: str = MODEL_NAME
) -> str:
    """GALFIT input that only renders (``P) 1``) one Sérsic component, PSF-convolved."""
    if model.magnitude is None or model.axis_ratio is None:
        raise ValueError("GALFIT needs the total magnitude and the axis ratio of the model")
    size = grid.image_size
    return (
        "# IMAGE PARAMETERS and GALFIT CONTROL PARAMETERS\n"
        " A) none # Input Data image (FITS file))\n"
        f" B) {output} # Name for the output image)\n"
        " C) none # Noise image name (made from data if blank or 'none')\n"
        f" D) {psf} # Input PSF image and (optional) diffusion kernel\n"
        " E) 1 # PSF oversampling factor relative to data\n"
        " F) none # Pixel mask (ASCII file or FITS file with non-0 values)\n"
        " G) none # Parameter constraint file (ASCII)\n"
        f" H) 1\t\t{size} 1\t\t{size} # Image region (xmin xmax ymin ymax)\n"
        f" I) {size}\t\t{size} # Size of convolution box (x y)\n"
        f" J) {format_number(grid.zeropoint)} # Magnitude photometric zeropoint\n"
        f" K) {grid.pixel_scale} {grid.pixel_scale} # Plate/pixel scale (dx dy)\n"
        " O) regular # Display type (regular, curses, both)\n"
        " P) 1 # Options: 0=normal run; 1,2=make model/imgblock & quit\n"
        "\n# Component number: 1\n"
        " 0) sersic                 #  Component type\n"
        f" 1) {format_number(model.x)} {format_number(model.y)} 1 1 #  Position centre x, y\n"
        f" 3) {format_number(model.magnitude)}     1          #  Integrated magnitude\n"
        f" 4) {format_number(model.r_e)}     1          #  R_e (effective radius)   [pix]\n"
        f" 5) {format_number(model.n)}     1          #  Sersic index n\n"
        f" 9) {format_number(model.axis_ratio)}      1          #  Axis ratio (b/a)\n"
        f"10) {format_number(model.pa_deg)}     1          "
        "#  Position angle (PA) [deg: Up=0, Left=90]\n"
        " Z) 0                      #  Skip this model in output image?  (yes=1, no=0)\n"
    )


def makeimage_config_text(model: SersicModel) -> str:
    """IMFIT ``makeimage`` configuration with one Sérsic component (fixed values)."""
    if model.i_e is None or model.ellipticity is None:
        raise ValueError("makeimage needs I_e and the ellipticity of the model")
    return (
        "# Injected model (cmod.synthetic)\n"
        f"X0    {format_number(model.x)}\n"
        f"Y0    {format_number(model.y)}\n"
        "FUNCTION Sersic\n"
        f"PA    {format_number(model.pa_deg)}\n"
        f"ell    {format_number(model.ellipticity)}\n"
        f"n    {format_number(model.n)}\n"
        f"I_e    {format_number(model.i_e)}\n"
        f"r_e    {format_number(model.r_e)}\n"
    )


def render_model(
    model: SersicModel,
    grid: TargetGrid,
    psf: FloatArray,
    program: Program,
    workdir: Path,
    timeout: float = 120.0,
    executable: str | None = None,
) -> FloatArray:
    """Render ``model`` on ``grid`` convolved with ``psf``; returns the image (float64).

    The PSF and the program's input go to ``workdir`` (new or empty); the image is kept there
    as :data:`MODEL_NAME`.

    Raises:
        FitError: if the program fails or writes no image.
    """
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError(f"timeout must be a positive number of seconds, got {timeout}")
    workdir.mkdir(parents=True, exist_ok=True)
    fits.writeto(workdir / PSF_NAME, np.asarray(psf, dtype=np.float64), overwrite=True)
    match program:
        case "galfit":
            exe = executable or "galfit"
            (workdir / GALFIT_INPUT).write_text(galfit_model_text(model, grid))
            command = [exe, GALFIT_INPUT]
        case "imfit":
            exe = executable or "makeimage"
            (workdir / MAKEIMAGE_CONFIG).write_text(makeimage_config_text(model))
            size = str(grid.image_size)
            command = [exe, MAKEIMAGE_CONFIG, "--ncols", size, "--nrows", size,
                       "--psf", PSF_NAME, "-o", MODEL_NAME]  # fmt: skip
        case _:
            raise ValueError(f"unknown program {program!r}")
    if shutil.which(exe) is None:
        raise FitError(f"{exe} not found on PATH")
    run_tool(command, workdir, timeout, log_name=f"{program}_model.stdout")
    image = workdir / MODEL_NAME
    if not image.is_file():
        raise FitError(f"{exe} wrote no model image (see {workdir})")
    data = np.asarray(fits.getdata(image), dtype=np.float64)
    if data.shape != (grid.image_size, grid.image_size):
        raise FitError(f"{exe} wrote a {data.shape} image, expected {grid.image_size}^2")
    return data
