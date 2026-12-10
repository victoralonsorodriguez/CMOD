"""GALFIT backend: input file, constraints file, run and output header.

Migrated from ``legacy/master_2025/py_galfit_script.py``, ``py_galfit_constraints_*.py``
and ``galfit_create_dataframe`` in ``py_dataframe.py``. Text builders are pure functions;
:func:`run_galfit` runs the program in a working directory of its own.
"""

from __future__ import annotations

import math
import shutil
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from astropy.io import fits
from numpy.typing import NDArray

from cmod.fitting.base import (
    CHAINED,
    CentreConstraint,
    FitError,
    FitResult,
    SersicModel,
    format_number,
    run_tool,
)
from cmod.initial_conditions import InitialGuess
from cmod.isophotes import CentralPeak
from cmod.photometry import counts_to_magnitude

FloatArray = NDArray[np.floating]

__all__ = [
    "GalfitBackend",
    "GalfitConstraints",
    "GalfitSetup",
    "constraints_text",
    "feedme_text",
    "parse_header",
    "run_galfit",
]

HEADER_KEYS = {
    "x": "1_XC",
    "y": "1_YC",
    "magnitude": "1_MAG",
    "r_e": "1_RE",
    "n": "1_N",
    "axis_ratio": "1_AR",
    "pa_deg": "1_PA",
}
"""SersicModel field -> keyword of the GALFIT output header (extension 2)."""


@dataclass(frozen=True)
class GalfitConstraints:
    """Parameter constraints of component 1; the defaults are the 2025 values.

    ``(low, high)`` ranges are absolute (``low to high`` in GALFIT); ``*_offset`` ranges are
    relative to the initial value.
    """

    n: tuple[float, float] = (0.6, 6)
    r_e: tuple[float, float] = (1, 2000)
    magnitude_offset: tuple[float, float] = (-1.0, 1.0)
    centre_offset: tuple[float, float] = (-1.0, 1.0)
    axis_ratio: tuple[float, float] = (0, 1)
    pa_deg: tuple[float, float] = (-90.0, 90.0)


def constraints_text(
    constraints: GalfitConstraints | None = None, centre: CentreConstraint = CHAINED
) -> str:
    """Content of the GALFIT constraints file (same lines as the 2025 file when chained).

    ``chained`` writes the centre window relative to the initial value (``1 x -1 1``);
    ``anchored`` writes it as an absolute range around the anchor (``1 x 167 to 169``);
    ``free`` leaves the centre out.
    """
    c = constraints or GalfitConstraints()
    if centre.mode == "chained":
        centre_lines = (
            f"1 x {c.centre_offset[0]} {c.centre_offset[1]}  \n"
            f"1 y {c.centre_offset[0]} {c.centre_offset[1]}  \n"
        )
    elif (bounds := centre.bounds(0.0, 0.0, c.centre_offset)) is None:  # free
        centre_lines = ""
    else:  # anchored: the bounds do not depend on the initial value
        (x0, x1), (y0, y1) = bounds
        centre_lines = f"1 x {x0} to {x1}  \n1 y {y0} to {y1}  \n"
    return (
        "# Component   parameter   constraint  (Optional and written with #)Commentary\n"
        "# operation values \n"
        f"1 n {c.n[0]} to {c.n[1]} #polis email correction \n"
        f"1 re {c.r_e[0]} to {c.r_e[1]}  \n"
        f"1 mag {c.magnitude_offset[0]} {c.magnitude_offset[1]}  \n"
        f"{centre_lines}"
        f"1 q {c.axis_ratio[0]} to {c.axis_ratio[1]} \n"
        f"1 pa {c.pa_deg[0]} to {c.pa_deg[1]}"
    )


def parameter_bounds(
    start: SersicModel,
    constraints: GalfitConstraints | None = None,
    centre: CentreConstraint = CHAINED,
) -> dict[str, tuple[float, float]]:
    """Absolute limits of every parameter of a fit started from ``start`` with the constraints
    of :func:`constraints_text` (no ``x``, ``y`` with a free centre)."""
    c = constraints or GalfitConstraints()
    bounds: dict[str, tuple[float, float]] = {}
    if (window := centre.bounds(start.x, start.y, c.centre_offset)) is not None:
        bounds["x"], bounds["y"] = window
    if start.magnitude is not None:
        bounds["magnitude"] = (start.magnitude + c.magnitude_offset[0],
                               start.magnitude + c.magnitude_offset[1])  # fmt: skip
    return {**bounds, "n": c.n, "r_e": c.r_e, "axis_ratio": c.axis_ratio, "pa_deg": c.pa_deg}


@dataclass(frozen=True)
class GalfitSetup:
    """Image-level settings of a GALFIT run (everything but the model)."""

    shape: tuple[int, int]
    """Image shape as ``(rows, cols)``; the whole image is fitted and convolved."""
    zeropoint: float
    pixel_scale: float
    psf: str
    """PSF file name, relative to the working directory."""
    constraints: str
    """Constraints file name, relative to the working directory."""


def feedme_text(
    input_image: str,
    output_image: str,
    setup: GalfitSetup,
    model: SersicModel,
    *,
    sigma: str = "none",
    mask: str = "none",
) -> str:
    """Content of a GALFIT input file fitting one Sérsic component, all parameters free.

    ``sigma`` and ``mask`` are file names (``none``: GALFIT makes the sigma image from the
    data and uses no mask, as in stage A).
    """
    if model.magnitude is None or model.axis_ratio is None:
        raise ValueError("GALFIT needs the total magnitude and the axis ratio of the model")
    rows, cols = setup.shape
    return (
        "# IMAGE PARAMETERS\n"
        f" A) {input_image} # Input Data image (FITS file))\n"
        f" B) {output_image} # Name for the output image)\n"
        f" C) {sigma} # Noise image name (made from data if blank or 'none')\n"
        f" D) {setup.psf} # Input PSF image and (optional) diffusion kernel\n"
        " E) 1 # PSF oversampling factor relative to data\n"
        f" F) {mask} # Pixel mask (ASCII file or FITS file with non-0 values)\n"
        f" G) {setup.constraints} # Parameter constraint file (ASCII)\n"
        f" H) 1\t\t{cols} 1\t\t{rows} # Image region to fit (xmin xmax ymin ymax)\n"
        f" I) {cols}\t\t{rows} # Size of convolution box (x y)\n"
        f" J) {format_number(setup.zeropoint)} # Magnitude photometric zeropoint\n"
        f" K) {setup.pixel_scale} {setup.pixel_scale} # Plate/pixel scale (dx dy)\n"
        " O) regular # Display type (regular, curses, both)\n"
        " P) 0 # Create ouput only? (1=yes; 0=optimize)\n"
        " S) 0 # Modify/create objects interactively?\n"
        "\n# Component number: 1\n"
        " 0) sersic                 #  Component type\n"
        f" 1) {format_number(model.x)} {format_number(model.y)} 1 1 #  Position centre x, y\n"
        f" 3) {format_number(model.magnitude)}     1          #  Integrated magnitude\n"
        f" 4) {format_number(model.r_e)}     1          #  R_e (effective radius)   [pix]\n"
        f" 5) {format_number(model.n)}     1          #  Sersic index n (de Vaucouleurs n=4)\n"
        f" 9) {format_number(model.axis_ratio)}      1          #  Axis ratio (b/a)\n"
        f"10) {format_number(model.pa_deg)}     1          "
        "#  Position angle (PA) [deg: Up=0, Left=90]\n"
        " Z) 0                      #  Skip this model in output image?  (yes=1, no=0)\n"
    )


def _parse_value(text: str) -> tuple[float, float, bool]:
    """Parse ``'value +/- error'``; GALFIT wraps problematic values in ``*``."""
    parts = text.split()
    if len(parts) != 3 or parts[1] != "+/-":
        raise ValueError(f"unexpected GALFIT header value: {text!r}")
    suspect = "*" in text
    value, error = (float(p.strip("*")) for p in (parts[0], parts[2]))
    return value, error, suspect


def parse_header(header: fits.Header) -> FitResult:
    """Best-fit model from the header of the GALFIT output (extension 2).

    Values flagged with ``*`` are kept (without the stars) and listed in ``suspect``; the
    2025 code replaced them with NaN.
    """
    values: dict[str, float] = {}
    errors: dict[str, float] = {}
    suspect: set[str] = set()
    for name, key in HEADER_KEYS.items():
        if key not in header:
            raise ValueError(f"GALFIT header has no {key}")
        values[name], errors[name], is_suspect = _parse_value(str(header[key]))
        if is_suspect:
            suspect.add(name)
    flags = tuple(str(header.get("FLAGS", "")).split())
    return FitResult(
        model=SersicModel(**values),
        errors=errors,
        chi2=float(header["CHISQ"]),
        chi2_nu=float(header["CHI2NU"]),
        suspect=frozenset(suspect),
        flags=flags,
    )


def run_galfit(
    workdir: Path,
    feedme: str,
    output_image: str,
    timeout: float = 600.0,
    executable: str = "galfit",
) -> FitResult:
    """Run GALFIT on ``workdir/feedme`` and parse ``workdir/output_image``.

    GALFIT also writes ``fit.log`` and ``galfit.NN`` restart files in ``workdir``; give each
    fit a directory of its own.

    Raises:
        FitError: if GALFIT fails, times out or does not write the output image.
    """
    if shutil.which(executable) is None:
        raise FitError(f"{executable} not found on PATH")
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError(f"timeout must be a positive number of seconds, got {timeout}")
    run_tool([executable, feedme], workdir, timeout, log_name="galfit.stdout")
    output = workdir / output_image
    if not output.is_file():
        raise FitError(f"GALFIT wrote no output image (see {workdir / 'galfit.stdout'})")
    return parse_header(fits.getheader(output, ext=2))


FRAME_NAME = "frame.fits"
FEEDME_NAME = "fit.feedme"
CONSTRAINTS_NAME = "constraints.txt"
OUTPUT_NAME = "galfit_out.fits"
PSF_NAME = "psf.fits"


@dataclass(frozen=True)
class GalfitBackend:
    """GALFIT as a :class:`~cmod.fitting.base.FitBackend` (2025 behaviour by default)."""

    zeropoint: float
    pixel_scale: float
    constraints: GalfitConstraints = GalfitConstraints()
    timeout: float = 600.0
    executable: str = "galfit"
    name: str = "galfit"
    padding_value: float = math.nan

    def first_model(
        self, guess: InitialGuess, peak: CentralPeak, total_counts: float
    ) -> SersicModel:
        """z=0 model: brightest pixel (1-based FITS pixel), total magnitude to 2 decimals."""
        x, y = peak.fits_xy
        return SersicModel(
            x=x,
            y=y,
            magnitude=round(counts_to_magnitude(total_counts, self.zeropoint), 2),
            r_e=guess.sersic_re,
            n=guess.sersic_n,
            axis_ratio=guess.axis_ratio,
            pa_deg=guess.pa_deg,
        )

    def next_model(self, previous: SersicModel) -> SersicModel:
        """GALFIT starts each frame from the previous best fit, unchanged."""
        return previous

    def fit(
        self,
        frame: FloatArray,
        header: fits.Header,
        start: SersicModel,
        first: bool,
        workdir: Path,
        centre: CentreConstraint = CHAINED,
    ) -> FitResult:
        """Write the frame, constraints and input file to ``workdir`` and run GALFIT."""
        fits.writeto(workdir / FRAME_NAME, frame, header=header)
        (workdir / CONSTRAINTS_NAME).write_text(constraints_text(self.constraints, centre))
        setup = GalfitSetup(
            shape=(int(frame.shape[0]), int(frame.shape[1])),
            zeropoint=self.zeropoint,
            pixel_scale=self.pixel_scale,
            psf=PSF_NAME,
            constraints=CONSTRAINTS_NAME,
        )
        (workdir / FEEDME_NAME).write_text(feedme_text(FRAME_NAME, OUTPUT_NAME, setup, start))
        result = run_galfit(workdir, FEEDME_NAME, OUTPUT_NAME, self.timeout, self.executable)
        return replace(result, bounds=parameter_bounds(start, self.constraints, centre))
