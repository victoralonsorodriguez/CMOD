"""Types shared by the fitting backends."""

from __future__ import annotations

import logging
import math
import subprocess
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Literal, Protocol

import numpy as np
from astropy.io import fits
from numpy.typing import NDArray

if TYPE_CHECKING:
    from cmod.initial_conditions import InitialGuess
    from cmod.isophotes import CentralPeak

__all__ = [
    "CENTRE_MODES",
    "CHAINED",
    "CentreConstraint",
    "CentreMode",
    "FitBackend",
    "FitError",
    "FitResult",
    "SersicModel",
    "at_limit",
    "format_number",
    "run_tool",
]

logger = logging.getLogger(__name__)


class FitError(RuntimeError):
    """A fitting program failed (non-zero exit, timeout or missing output)."""


@dataclass(frozen=True)
class SersicModel:
    """One Sérsic component, in the conventions of GALFIT and IMFIT.

    Attributes:
        x, y: centre in 1-based FITS pixel coordinates, as GALFIT and IMFIT read and write
            them (NumPy ``[row, col]`` is ``(x, y) = (col + 1, row + 1)``).
        r_e: effective radius in pixels.
        n: Sérsic index.
        pa_deg: position angle in degrees, counter-clockwise from +y.
        magnitude, axis_ratio: total magnitude and b/a (GALFIT parametrisation).
        i_e, ellipticity: surface brightness at R_e in counts/pixel and 1 - b/a (IMFIT
            parametrisation).

    Each program reads and writes its own parametrisation; keeping it avoids round-off from
    converting back and forth between consecutive fits.
    """

    x: float
    y: float
    r_e: float
    n: float
    pa_deg: float
    magnitude: float | None = None
    axis_ratio: float | None = None
    i_e: float | None = None
    ellipticity: float | None = None

    def __str__(self) -> str:
        """Fixed-width form for logs (aligned in columns), with the program's parametrisation."""
        parts = [
            f"x={self.x:7.2f}",
            f"y={self.y:7.2f}",
            f"R_e={self.r_e:8.3f}",
            f"n={self.n:6.3f}",
            f"PA={self.pa_deg:7.2f}",
        ]
        optional = {"mag": self.magnitude, "q": self.axis_ratio, "I_e": self.i_e,
                    "ell": self.ellipticity}  # fmt: skip
        parts += [
            f"{name:>3}={value:8.3f}" for name, value in optional.items() if value is not None
        ]
        return " ".join(parts)


CentreMode = Literal["chained", "anchored", "free"]
CENTRE_MODES: tuple[CentreMode, ...] = ("chained", "anchored", "free")


@dataclass(frozen=True)
class CentreConstraint:
    """How the centre of a stage-A fit is constrained.

    The window itself (``centre_offset`` of the program settings, ±1 px by default) is the
    same in every mode; what changes is what it is measured from:

    - ``chained``: the initial value of the frame, i.e. the previous best fit in the inout
      chain (2025 behaviour). The window moves with the fits, so the centre can drift by up to
      one window per frame.
    - ``anchored``: ``anchor``, the centre of the z=0 frame, for every frame. The galaxy does
      not move between frames, so neither can its centre.
    - ``free``: no constraint on the centre.
    """

    mode: CentreMode = "chained"
    anchor: tuple[float, float] | None = None
    """Centre the window is measured from in ``anchored`` mode (1-based FITS pixels)."""

    def __post_init__(self) -> None:
        if self.mode not in CENTRE_MODES:
            raise ValueError(f"unknown centre mode {self.mode!r}; use one of {CENTRE_MODES}")
        if (self.mode == "anchored") != (self.anchor is not None):
            raise ValueError("an anchor is needed in anchored mode, and only there")

    def bounds(
        self, x: float, y: float, offset: tuple[float, float]
    ) -> tuple[tuple[float, float], tuple[float, float]] | None:
        """Absolute ``(x_low, x_high), (y_low, y_high)`` for initial centre ``(x, y)``.

        ``None`` in ``free`` mode (no bounds).
        """
        if self.mode == "free":
            return None
        cx, cy = self.anchor if self.anchor is not None else (x, y)
        return (cx + offset[0], cx + offset[1]), (cy + offset[0], cy + offset[1])


CHAINED = CentreConstraint()


@dataclass(frozen=True)
class FitResult:
    """Best-fit Sérsic model and fit statistics.

    Attributes:
        model: best-fit parameters.
        errors: 1-sigma errors by :class:`SersicModel` field name.
        chi2, chi2_nu: chi-squared and reduced chi-squared.
        suspect: parameters the program flagged as problematic (GALFIT ``*value*``).
        flags: program warnings as reported (GALFIT ``FLAGS`` header).
        bounds: the absolute limits the fit had, by :class:`SersicModel` field name (empty if
            unknown); :func:`at_limit` tells which parameters ended on one.
    """

    model: SersicModel
    errors: dict[str, float]
    chi2: float
    chi2_nu: float
    suspect: frozenset[str] = frozenset()
    flags: tuple[str, ...] = field(default_factory=tuple)
    bounds: Mapping[str, tuple[float, float]] = field(default_factory=dict)


def at_limit(result: FitResult) -> tuple[str, ...]:
    """Parameters of the best fit on (or within a hair of) a limit of the fit, in the order of
    ``result.bounds``. The tolerance is 1e-3 of the range, and at most 1e-3 of the limit
    itself (a wide R_e range must not flag every small radius)."""
    names = []
    for name, (low, high) in result.bounds.items():
        value = getattr(result.model, name, None)
        if value is None or not math.isfinite(value):
            continue
        width = high - low
        for bound in (low, high):
            if abs(value - bound) <= min(1e-3 * width, 1e-3 * max(abs(bound), 1.0)):
                names.append(name)
                break
    return tuple(names)


def format_number(value: float) -> str:
    """Text of a parameter in a fit input: integers without decimals, floats as ``repr``.

    The programs read the numbers, so the exact text does not matter as long as no precision
    is lost (``repr`` round-trips every float).
    """
    if isinstance(value, int) or (isinstance(value, float) and value.is_integer()):
        return str(int(value))
    return repr(float(value))


def run_tool(command: Sequence[str], workdir: Path, timeout: float, log_name: str) -> None:
    """Run a fitting program in ``workdir``, keeping its output in ``workdir/log_name``.

    Raises:
        FitError: if the program cannot be started, times out or exits with non-zero status.
    """
    log_path = workdir / log_name
    logger.debug("running %s in %s", " ".join(command), workdir)
    try:
        with log_path.open("w") as log:
            completed = subprocess.run(
                list(command),
                cwd=workdir,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=timeout,
                check=False,
            )
    except FileNotFoundError as exc:
        raise FitError(f"{command[0]} not found on PATH") from exc
    except subprocess.TimeoutExpired as exc:
        raise FitError(f"{command[0]} timed out after {timeout} s (log: {log_path})") from exc
    if completed.returncode != 0:
        raise FitError(f"{command[0]} exited with status {completed.returncode} (log: {log_path})")


class FitBackend(Protocol):
    """What the pipeline needs from a fitting program.

    A backend turns the z=0 initial conditions into its first model, fits one frame in a
    working directory prepared by the pipeline (which already holds ``psf.fits``) and builds
    the starting model of the next frame from a best fit (the inout chain).
    """

    @property
    def name(self) -> str:
        """Short name used in results and logs (``"galfit"``, ``"imfit"``)."""
        ...

    @property
    def padding_value(self) -> float:
        """Value given to padding pixels before filtering (NaN for GALFIT, 0 for IMFIT)."""
        ...

    def first_model(
        self, guess: InitialGuess, peak: CentralPeak, total_counts: float
    ) -> SersicModel:
        """Initial model of the first (z=0) frame."""
        ...

    def next_model(self, previous: SersicModel) -> SersicModel:
        """Initial model of frame k+1 from the best fit of frame k."""
        ...

    def fit(
        self,
        frame: NDArray[np.floating],
        header: fits.Header,
        start: SersicModel,
        first: bool,
        workdir: Path,
        centre: CentreConstraint = CHAINED,
    ) -> FitResult:
        """Fit one frame in ``workdir``; raise :class:`FitError` if the program fails."""
        ...
