"""IMFIT backend: configuration file, command line, run and best-fit file.

Migrated from ``legacy/master_2025/py_imfit_script.py``, the IMFIT branches of
``py_analysis.py`` and ``imfit_create_dataframe`` in ``py_dataframe.py``. Only the single
Sérsic component used in 2025 is supported.
"""

from __future__ import annotations

import math
import re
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

FloatArray = NDArray[np.floating]

__all__ = [
    "INOUT_LIMITS",
    "ImfitBackend",
    "ImfitLimits",
    "ImfitSetup",
    "command",
    "config_text",
    "inout_start",
    "parse_bestfit",
    "run_imfit",
]

BESTFIT_NAME = "bestfit_parameters_imfit.dat"
"""File IMFIT writes its best-fit parameters to, in the working directory."""


@dataclass(frozen=True)
class ImfitLimits:
    """Parameter limits; the defaults are those the 2025 code used at z=0.

    ``centre_offset`` and ``i_e_offset`` are relative to the initial value; the other ranges
    are absolute.
    """

    centre_offset: tuple[float, float] = (-1, 1)
    pa_deg: tuple[float, float] = (0, 180)
    ellipticity: tuple[float, float] = (0.05, 0.95)
    n: tuple[float, float] = (0.6, 6)
    i_e_low: float = 1
    i_e_offset: float = 50
    r_e: tuple[float, float] = (0, 200)
    i_e_factor: float | None = None
    """If set, I_e ranges over ``[I_e / factor, I_e * factor]`` instead of the 2025 limits."""
    pa_half_width: float | None = None
    """If set, PA ranges over ``[PA - w, PA + w]`` around the initial value instead of
    ``pa_deg``. The PA is periodic, so a fixed window such as ``[0, 180]`` cuts through the
    orientation of galaxies near PA = 0 and pins their fits on its edge."""


INOUT_LIMITS = replace(ImfitLimits(), pa_deg=(1, 179), r_e=(1, 200))
"""Limits the 2025 code (``cc8745f``) used for z > 0."""


@dataclass(frozen=True)
class ImfitSetup:
    """Run-level settings of IMFIT (everything but the model).

    The 2025 runs used ``gain = 4.76``, ``readnoise = 5.0625`` and ``sky = 100`` for noiseless
    synthetic cubes (see ``docs/physics_backlog.md``).
    """

    psf: str
    gain: float = 4.76
    readnoise: float = 5.0625
    sky: float = 100
    noise: str | None = None
    """Sigma image; when given, IMFIT takes the errors from it (no gain, read noise, sky)."""
    mask: str | None = None
    """Mask image (non-zero = ignored)."""
    max_threads: int | None = None
    """``--max-threads``: IMFIT uses every core by default, which on images of a few hundred
    pixels is slower than one thread (4 s against 0.9 s per fit on a 301 x 301 plane, 12
    cores) and oversubscribes the machine when several fits run in parallel. ``None``: the
    IMFIT default (2025)."""


def _range(low: float, high: float) -> str:
    return f"{format_number(low)},{format_number(high)}"


def config_text(
    galaxy: str,
    model: SersicModel,
    limits: ImfitLimits | None = None,
    centre: CentreConstraint = CHAINED,
) -> str:
    """Content of an IMFIT configuration file with one Sérsic component.

    The centre window follows ``centre`` (:class:`~cmod.fitting.base.CentreConstraint`):
    around the initial value (2025), around the anchor, or no limits (``free``).
    """
    if model.i_e is None or model.ellipticity is None:
        raise ValueError("IMFIT needs I_e and the ellipticity of the initial model")
    b = parameter_bounds(model, limits, centre)
    x, y = model.x, model.y
    if "x" not in b:
        x_line, y_line = f"X0    {format_number(x)}\n", f"Y0    {format_number(y)}\n"
    else:
        (x0, x1), (y0, y1) = b["x"], b["y"]
        if not (x0 <= x <= x1 and y0 <= y <= y1):
            raise ValueError(f"initial centre ({x}, {y}) outside the centre window "
                             f"{(b['x'], b['y'])}")  # fmt: skip
        x_line = f"X0    {format_number(x)}    {_range(x0, x1)}\n"
        y_line = f"Y0    {format_number(y)}    {_range(y0, y1)}\n"
    return (
        f"# Configuration file for the galaxy {galaxy}\n"
        f"{x_line}"
        f"{y_line}"
        "FUNCTION Sersic\n"
        f"PA    {format_number(model.pa_deg)}    {_range(*b['pa_deg'])}\n"
        f"ell    {format_number(model.ellipticity)}    {_range(*b['ellipticity'])}\n"
        f"n    {format_number(model.n)}    {_range(*b['n'])}\n"
        f"I_e    {format_number(model.i_e)}    {_range(*b['i_e'])}\n"
        f"r_e    {format_number(model.r_e)}    {_range(*b['r_e'])}\n"
    )


def parameter_bounds(
    model: SersicModel, limits: ImfitLimits | None = None, centre: CentreConstraint = CHAINED
) -> dict[str, tuple[float, float]]:
    """Absolute limits of every parameter of a fit started from ``model`` (no ``x``, ``y``
    with a free centre), as :func:`config_text` writes them."""
    if model.i_e is None:
        raise ValueError("IMFIT needs I_e of the initial model")
    lim = limits or ImfitLimits()
    if lim.i_e_factor is None:
        i_e = (float(lim.i_e_low), round(model.i_e + lim.i_e_offset, 3))
    else:
        i_e = (model.i_e / lim.i_e_factor, model.i_e * lim.i_e_factor)
    if lim.pa_half_width is None:
        pa = (float(lim.pa_deg[0]), float(lim.pa_deg[1]))
    else:
        pa = (model.pa_deg - lim.pa_half_width, model.pa_deg + lim.pa_half_width)
    bounds: dict[str, tuple[float, float]] = {}
    if (window := centre.bounds(model.x, model.y, lim.centre_offset)) is not None:
        bounds["x"], bounds["y"] = window
    return {**bounds, "pa_deg": pa, "ellipticity": lim.ellipticity, "n": lim.n, "i_e": i_e,
            "r_e": lim.r_e}  # fmt: skip


def inout_start(previous: SersicModel, pa_guard: bool = True) -> SersicModel:
    """Initial model for frame k+1 from the best fit of frame k, with the 2025 guards.

    The 2025 code nudged values that sat at or below the lower limits: ``I_e <= 1`` gets +20,
    ``PA <= 1`` becomes 2 and ``r_e <= 1`` becomes 2. The upper PA limit had no guard, so a z=0
    fit that ended on PA = 180 (the z=0 upper limit) made every later frame fail, its start
    being outside the z > 0 range ``[1, 179]``; ``PA >= 179`` now becomes 178, the mirror of
    the lower guard. Without ``pa_guard`` (a PA window around the start, ``pa_half_width``)
    the PA is kept as it is.
    """
    if previous.i_e is None:
        raise ValueError("the previous IMFIT model has no I_e")
    return replace(
        previous,
        i_e=previous.i_e + 20 if previous.i_e <= 1 else previous.i_e,
        pa_deg=_guard_pa(previous.pa_deg) if pa_guard else previous.pa_deg,
        r_e=2 if previous.r_e <= 1 else previous.r_e,
    )


def _guard_pa(pa_deg: float) -> float:
    return 2 if pa_deg <= 1 else 178 if pa_deg >= 179 else pa_deg


def command(
    executable: str, image: str, config: str, setup: ImfitSetup, model_out: str, residual_out: str
) -> list[str]:
    """IMFIT command line (the 2025 one, ``--save-model``/``--save-residual`` included).

    With a sigma image the errors come from it, instead of gain, read noise and sky.
    """
    errors = (
        ["--noise", setup.noise]
        if setup.noise is not None
        else ["--gain", format_number(setup.gain), "--readnoise", format_number(setup.readnoise),
              "--sky", format_number(setup.sky)]
    )  # fmt: skip
    mask = ["--mask", setup.mask] if setup.mask is not None else []
    threads = [] if setup.max_threads is None else ["--max-threads", str(setup.max_threads)]
    return [
        executable,
        image,
        "-c",
        config,
        *errors,
        *mask,
        "--psf",
        setup.psf,
        "--save-model",
        model_out,
        "--save-residual",
        residual_out,
        *threads,
    ]


_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_STATISTIC = re.compile(rf"^#\s+(Best-fit value|Reduced value):\s+({_NUMBER})")
_PARAMETER = re.compile(rf"^(\S+)\s+({_NUMBER})\s+# \+/- ({_NUMBER})")
_FIELDS = {
    "X0": "x",
    "Y0": "y",
    "PA": "pa_deg",
    "ell": "ellipticity",
    "n": "n",
    "I_e": "i_e",
    "r_e": "r_e",
}
"""IMFIT parameter name -> SersicModel field."""


def parse_bestfit(text: str) -> FitResult:
    """Best-fit model from the content of an IMFIT best-fit parameter file.

    Unlike the 2025 parser, negative values are read correctly.
    """
    statistics: dict[str, float] = {}
    values: dict[str, float] = {}
    errors: dict[str, float] = {}
    for line in text.splitlines():
        if match := _STATISTIC.match(line):
            statistics[match[1]] = float(match[2])
        elif (match := _PARAMETER.match(line)) and match[1] in _FIELDS:
            name = _FIELDS[match[1]]
            values[name], errors[name] = float(match[2]), float(match[3])
    missing = sorted(set(_FIELDS.values()) - values.keys())
    if missing or len(statistics) != 2:
        raise ValueError(f"incomplete IMFIT best-fit file (missing: {missing or 'statistics'})")
    return FitResult(
        model=SersicModel(**values),
        errors=errors,
        chi2=statistics["Best-fit value"],
        chi2_nu=statistics["Reduced value"],
    )


def run_imfit(
    workdir: Path,
    image: str,
    config: str,
    setup: ImfitSetup,
    model_out: str = "model.fits",
    residual_out: str = "residual.fits",
    timeout: float = 600.0,
    executable: str = "imfit",
) -> FitResult:
    """Run IMFIT in ``workdir`` and parse the best-fit file it writes there.

    Raises:
        FitError: if IMFIT fails, times out or writes no best-fit file.
    """
    if shutil.which(executable) is None:
        raise FitError(f"{executable} not found on PATH")
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError(f"timeout must be a positive number of seconds, got {timeout}")
    run_tool(
        command(executable, image, config, setup, model_out, residual_out),
        workdir,
        timeout,
        log_name="imfit.stdout",
    )
    bestfit = workdir / BESTFIT_NAME
    if not bestfit.is_file():
        raise FitError(f"IMFIT wrote no best-fit file (see {workdir / 'imfit.stdout'})")
    return parse_bestfit(bestfit.read_text())


FRAME_NAME = "frame.fits"
CONFIG_NAME = "fit.imfit"
PSF_NAME = "psf.fits"


@dataclass(frozen=True)
class ImfitBackend:
    """IMFIT as a :class:`~cmod.fitting.base.FitBackend` (2025 behaviour by default)."""

    galaxy: str
    setup: ImfitSetup = ImfitSetup(psf=PSF_NAME)
    first_limits: ImfitLimits = ImfitLimits()
    inout_limits: ImfitLimits = INOUT_LIMITS
    timeout: float = 600.0
    executable: str = "imfit"
    name: str = "imfit"
    padding_value: float = 0.0

    def first_model(
        self, guess: InitialGuess, peak: CentralPeak, total_counts: float
    ) -> SersicModel:
        """z=0 model: brightest pixel (1-based FITS pixel), PA folded into [0, 180).

        As in 2025, an initial ``I_e <= 1`` is replaced by a fifth of the peak value.
        """
        i_e = guess.sersic_ie if guess.sersic_ie > 1 else round(peak.value / 5, 3)
        x, y = peak.fits_xy
        return SersicModel(
            x=x,
            y=y,
            i_e=i_e,
            r_e=guess.sersic_re,
            n=guess.sersic_n,
            ellipticity=guess.ellipticity,
            pa_deg=round(guess.pa_deg % 180, 3),
        )

    def next_model(self, previous: SersicModel) -> SersicModel:
        """Previous best fit with the 2025 guards (:func:`inout_start`; no PA guard with a PA
        window around the start)."""
        return inout_start(previous, pa_guard=self.inout_limits.pa_half_width is None)

    def fit(
        self,
        frame: FloatArray,
        header: fits.Header,
        start: SersicModel,
        first: bool,
        workdir: Path,
        centre: CentreConstraint = CHAINED,
    ) -> FitResult:
        """Write the frame and configuration to ``workdir`` and run IMFIT."""
        fits.writeto(workdir / FRAME_NAME, frame, header=header)
        limits = self.first_limits if first else self.inout_limits
        (workdir / CONFIG_NAME).write_text(config_text(self.galaxy, start, limits, centre))
        result = run_imfit(
            workdir,
            FRAME_NAME,
            CONFIG_NAME,
            self.setup,
            timeout=self.timeout,
            executable=self.executable,
        )
        return replace(result, bounds=parameter_bounds(start, limits, centre))
