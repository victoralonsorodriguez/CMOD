"""Stage A of CMOD for one cube: chromatic effect only, native resolution.

Chains the migrated layers for one input cube (one galaxy, one filter):

1. surface brightness -> counts, padding replaced by the backend's value;
2. frames split by redshift and prepared (median filter);
3. z=0 frame: centre, and initial conditions from the isophotes (or given by hand);
4. fits: with ``inout`` (default) every frame starts from the previous best fit; without it
   every frame starts from the z=0 initial conditions.

The median filter, the inout chain and the source of the initial conditions are independent
options; together they give the four modes of the bachelor thesis (original, medfilt, inout,
medinout) with either kind of initial conditions. Different cubes are independent and can run
in parallel. Each fit runs in a directory of its own. A failed fit is recorded with its error;
with inout the chain continues from the last successful fit, as in 2025.
"""

from __future__ import annotations

import logging
import shutil
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import numpy as np
from astropy.io import fits
from numpy.typing import NDArray

from cmod import frames, photometry
from cmod.fitting import (
    CENTRE_MODES,
    CentreConstraint,
    CentreMode,
    FitBackend,
    FitError,
    FitResult,
    SersicModel,
)
from cmod.initial_conditions import InitialGuess, ProfileFitSettings, initial_guess, manual_guess
from cmod.isophotes import CentralPeak, EllipseFitSettings, central_peak, fit_isophotes
from cmod.psf import MoffatPsf, build_moffat_psf, load_psf

__all__ = ["CubeError", "CubeResult", "CubeSettings", "FrameFit", "run_cube"]

logger = logging.getLogger(__name__)

FloatArray = NDArray[np.floating]

PSF_NAME = "psf.fits"
"""Name of the PSF inside every fit directory (the backends expect it)."""

STAGE = "A"

PROGRESS_EVERY = 25
"""Frames between two progress messages (INFO) of a cube."""

LABEL_WIDTH = 22
"""Minimum width of the cube label in the z=0 message, so that the parallel cubes line up."""

FrameCallback = Callable[[int, int, float], None]
"""Called as ``(frames_done, n_frames, z)`` before the first frame and after every frame."""


class CubeError(RuntimeError):
    """The cube could not be processed (unreadable input or no initial conditions)."""


@dataclass(frozen=True)
class CubeSettings:
    """Settings of a stage-A run of one cube; the defaults reproduce the 2025 runs except
    ``centre`` (2025: ``chained``) and ``peak_smoothing`` (2025: ``None``).

    Attributes:
        pixel_scale: arcsec/pixel of the input cube.
        zeropoint: photometric zero point (mag).
        median_kernel: median-filter window, or ``None`` for no filter.
        crop_factor: central region searched for the centre (``n // crop_factor``).
        peak_smoothing: sigma (pixels) of the Gaussian smoothing before the maximum is looked
            for (:func:`~cmod.isophotes.central_peak`); ``None`` is the 2025 brightest pixel.
        ellipse: isophote fit settings.
        profile: initial-conditions settings.
        psf: Moffat PSF to render, or the path of a PSF image.
        inout: start each frame from the previous best fit; if ``False``, every frame starts
            from the z=0 initial conditions (and is fitted with the z=0 limits).
        centre: what the centre window is measured from (:class:`CentreConstraint`):
            ``anchored`` to the z=0 centre (default), ``chained`` to each frame's initial value
            (2025; lets the centre drift by one window per frame) or ``free``.
        fallback: if the isophotes fail, start from ``fallback_guess``, else the moments of
            the central source, else :data:`DEFAULT_START` (``False``: the cube fails, 2025).
        fallback_guess: first fallback, the catalogue values of the galaxy.
        initial_guess: initial conditions given by hand; ``None`` computes them from the
            isophotes of the z=0 frame.
        max_frames: fit only the first frames (``None``: all of them).
        keep_workdirs: keep the per-fit directories of successful fits too.
    """

    pixel_scale: float = 0.2
    zeropoint: float = 25.0
    median_kernel: int | None = 3
    crop_factor: int = 10
    peak_smoothing: float | None = 3.0
    ellipse: EllipseFitSettings = field(default_factory=EllipseFitSettings)
    profile: ProfileFitSettings = field(default_factory=ProfileFitSettings)
    psf: MoffatPsf | Path = field(default_factory=MoffatPsf)
    inout: bool = True
    centre: CentreMode = "anchored"
    initial_guess: InitialGuess | None = None
    fallback: bool = True
    fallback_guess: InitialGuess | None = None
    max_frames: int | None = None
    keep_workdirs: bool = False

    def __post_init__(self) -> None:
        if self.centre not in CENTRE_MODES:
            raise ValueError(f"unknown centre mode {self.centre!r}; use one of {CENTRE_MODES}")
        if self.max_frames is not None and self.max_frames < 1:
            raise ValueError(f"max_frames must be positive or None, got {self.max_frames}")

    @property
    def mode(self) -> str:
        """Name of the mode in the bachelor thesis: original, medfilt, inout or medinout."""
        median = self.median_kernel is not None
        if self.inout:
            return "medinout" if median else "inout"
        return "medfilt" if median else "original"

    @property
    def initial_conditions(self) -> str:
        """Source of the z=0 initial conditions: ``isophotes`` or ``manual``."""
        return "isophotes" if self.initial_guess is None else "manual"


@dataclass(frozen=True)
class FrameFit:
    """Outcome of the fit of one frame."""

    z: float
    status: Literal["ok", "failed"]
    start: SersicModel
    result: FitResult | None
    error: str | None
    seconds: float


@dataclass(frozen=True)
class CubeResult:
    """Everything the stage-A run of one cube produced."""

    cube: Path
    backend: str
    stage: str
    peak: CentralPeak
    guess: InitialGuess
    fits: list[FrameFit]
    settings: CubeSettings = field(default_factory=lambda: CubeSettings())
    initial_conditions: str = "isophotes"
    """Where the z=0 start came from: ``isophotes``, ``manual`` or ``fallback_<source>``."""


DEFAULT_START = {"r_e_fraction": 0.1, "n": 2.0, "axis_ratio": 0.7, "pa_deg": 0.0}
"""Last fallback of the z=0 start: R_e a tenth of the frame width, n = 2, q = 0.7, PA = 0."""


def _moments_guess(frame: FloatArray) -> InitialGuess:
    """z=0 start from the moments of the central source (as the stage-C ``moments`` start).

    The MUSE frames carry no noise image: the detection threshold uses a sigma of 1 % of the
    median of the frame, so the segment is the whole galaxy.
    """
    from cmod.recovery.starts import moments_start  # photutils segmentation, only if needed

    valid = np.isfinite(frame)
    if not (frame[valid] > 0).any():
        raise ValueError("no positive pixels")
    level = 0.01 * float(np.median(frame[valid & (frame > 0)]))
    image = np.where(valid, frame, 0.0)
    model = moments_start(image, np.full(frame.shape, level), 25.0, mask=(~valid).astype(np.int8))
    if model.axis_ratio is None:  # complete() always sets it
        raise ValueError("moments without an axis ratio")
    return manual_guess(model.r_e, model.n, model.axis_ratio, model.pa_deg)


def _default_guess(frame: FloatArray) -> InitialGuess:
    d = DEFAULT_START
    return manual_guess(d["r_e_fraction"] * frame.shape[1], d["n"], d["axis_ratio"], d["pa_deg"])


def _z0_guess(
    frame: FloatArray, peak: CentralPeak, settings: CubeSettings, cube_name: str, label: str
) -> tuple[InitialGuess, str]:
    """z=0 initial conditions and their source.

    Given by hand (``manual``), else from the isophotes. If the isophotes fail and
    ``settings.fallback`` is on, the chain goes on: the catalogue values of the galaxy
    (``settings.fallback_guess``), the moments of the central source, and
    :data:`DEFAULT_START`; the source is recorded as ``fallback_<source>``.

    Raises:
        CubeError: if the isophotes fail and the fallback is off.
    """
    if settings.initial_guess is not None:
        return settings.initial_guess, "manual"
    try:
        return initial_guess(fit_isophotes(frame, peak, settings.ellipse), settings.profile), (
            "isophotes"
        )
    except Exception as exc:  # isophotes and curve_fit raise several error types
        if not settings.fallback:
            raise CubeError(f"no initial conditions for {cube_name}: {exc}") from exc
        failure = f"{type(exc).__name__}: {exc}"
    if settings.fallback_guess is not None:
        logger.warning("%s: isophotes failed (%s); z=0 start from the catalogue", label, failure)
        return settings.fallback_guess, "fallback_catalog"
    try:
        guess = _moments_guess(frame)
    except Exception as exc:  # photutils raises several error types
        logger.warning("%s: isophotes failed (%s) and moments failed (%s); default z=0 start",
                       label, failure, exc)  # fmt: skip
        return _default_guess(frame), "fallback_default"
    logger.warning("%s: isophotes failed (%s); z=0 start from the moments", label, failure)
    return guess, "fallback_moments"


def _read_cube(path: Path) -> tuple[FloatArray, fits.Header]:
    if not path.is_file():
        raise CubeError(f"input cube not found: {path}")
    with fits.open(path) as hdul:
        data = np.asarray(hdul[0].data)
        header = hdul[0].header.copy()
    if data.ndim != 3:
        raise CubeError(f"{path} is not a cube (shape {data.shape})")
    if "CDELT3" not in header:
        raise CubeError(f"{path} has no CDELT3 (redshift step)")
    return data, header


def _write_psf(settings: CubeSettings, image_shape: tuple[int, int], workdir: Path) -> Path:
    """Write the PSF for this cube to ``workdir/psf.fits``."""
    target = workdir / PSF_NAME
    if isinstance(settings.psf, Path):
        fits.writeto(target, load_psf(settings.psf))
        return target
    psf_dir = workdir / "psf"
    psf_dir.mkdir()
    data, header = build_moffat_psf(
        image_shape, settings.psf, settings.zeropoint, settings.pixel_scale, psf_dir
    )
    fits.writeto(target, data, header=header)
    return target


def run_cube(
    cube_path: Path,
    backend: FitBackend,
    settings: CubeSettings,
    workdir: Path,
    label: str | None = None,
    on_frame: FrameCallback | None = None,
) -> CubeResult:
    """Run stage A on one cube with one backend.

    Args:
        cube_path: input cube in mag/arcsec^2 (one frame per redshift).
        backend: fitting program.
        settings: run settings.
        workdir: empty or new directory for the PSF and the per-fit directories.
        label: prefix of the log messages (the cube file and program by default).
        on_frame: progress callback (:data:`FrameCallback`), e.g. for a progress bar.

    Raises:
        CubeError: if the cube cannot be read or the z=0 initial conditions fail.
    """
    label = label or f"{cube_path.name} {backend.name}"
    mu, header = _read_cube(cube_path)
    workdir.mkdir(parents=True, exist_ok=True)
    if any(workdir.iterdir()):
        raise CubeError(f"work directory is not empty: {workdir}")

    counts = photometry.surface_brightness_to_counts(mu, settings.pixel_scale, settings.zeropoint)
    counts = photometry.remove_padding(counts, backend.padding_value)
    redshifts = frames.frame_redshifts(counts.shape[0], float(header["CDELT3"]))
    if settings.max_frames is not None:
        redshifts = redshifts[: settings.max_frames]
    report = on_frame or (lambda done, total, z: None)
    report(0, len(redshifts), redshifts[0])
    psf_path = _write_psf(settings, (counts.shape[1], counts.shape[2]), workdir)

    first = frames.prepare_frame(counts[0], settings.median_kernel)
    try:
        peak = central_peak(first, settings.crop_factor, settings.peak_smoothing)
    except ValueError as exc:
        raise CubeError(f"no initial conditions for {cube_path.name}: {exc}") from exc
    guess, source = _z0_guess(first, peak, settings, cube_path.name, label)
    start = initial = backend.first_model(guess, peak, float(np.nansum(first)))
    centre = CentreConstraint(
        settings.centre, (initial.x, initial.y) if settings.centre == "anchored" else None
    )
    logger.info("%-*s z=0 start %-11s %s", LABEL_WIDTH, f"{label}:", f"({source})",
                start)  # fmt: skip

    results: list[FrameFit] = []
    for index, z in enumerate(redshifts):
        if index and index % PROGRESS_EVERY == 0:
            logger.info("%s: %d/%d frames done, next z=%.2f", label, index, len(redshifts), z,
                        extra={"progress": True})  # fmt: skip
        frame = first if index == 0 else frames.prepare_frame(counts[index], settings.median_kernel)
        fit_dir = workdir / f"z{z:.2f}"
        fit_dir.mkdir()
        shutil.copy(psf_path, fit_dir / PSF_NAME)
        t0 = time.perf_counter()
        try:
            first_limits = index == 0 or not settings.inout
            result = backend.fit(
                frame, header, start, first=first_limits, workdir=fit_dir, centre=centre
            )
        except FitError as exc:
            seconds = time.perf_counter() - t0
            logger.warning("%s: z=%.2f fit failed: %s", label, z, exc)
            results.append(FrameFit(z, "failed", start, None, str(exc), seconds))
            report(index + 1, len(redshifts), z)
            continue  # inout: keep the last start, as the 2025 code did
        seconds = time.perf_counter() - t0
        results.append(FrameFit(z, "ok", start, result, None, seconds))
        logger.debug("%s: z=%.2f %s chi2_nu=%.4f (%.1f s)", label, z, result.model,
                     result.chi2_nu, seconds)  # fmt: skip
        start = backend.next_model(result.model) if settings.inout else initial
        if not settings.keep_workdirs:
            shutil.rmtree(fit_dir)
        report(index + 1, len(redshifts), z)
    return CubeResult(cube_path, backend.name, STAGE, peak, guess, results, settings, source)
