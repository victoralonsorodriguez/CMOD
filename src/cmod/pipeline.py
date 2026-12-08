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
from cmod.fitting import FitBackend, FitError, FitResult, SersicModel
from cmod.initial_conditions import InitialGuess, ProfileFitSettings, initial_guess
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
    """Settings of a stage-A run of one cube; the defaults reproduce the 2025 runs.

    Attributes:
        pixel_scale: arcsec/pixel of the input cube.
        zeropoint: photometric zero point (mag).
        median_kernel: median-filter window, or ``None`` for no filter.
        crop_factor: central region searched for the brightest pixel (``n // crop_factor``).
        ellipse: isophote fit settings.
        profile: initial-conditions settings.
        psf: Moffat PSF to render, or the path of a PSF image.
        inout: start each frame from the previous best fit; if ``False``, every frame starts
            from the z=0 initial conditions (and is fitted with the z=0 limits).
        initial_guess: initial conditions given by hand; ``None`` computes them from the
            isophotes of the z=0 frame.
        max_frames: fit only the first frames (``None``: all of them).
        keep_workdirs: keep the per-fit directories of successful fits too.
    """

    pixel_scale: float = 0.2
    zeropoint: float = 25.0
    median_kernel: int | None = 3
    crop_factor: int = 10
    ellipse: EllipseFitSettings = field(default_factory=EllipseFitSettings)
    profile: ProfileFitSettings = field(default_factory=ProfileFitSettings)
    psf: MoffatPsf | Path = field(default_factory=MoffatPsf)
    inout: bool = True
    initial_guess: InitialGuess | None = None
    max_frames: int | None = None
    keep_workdirs: bool = False

    def __post_init__(self) -> None:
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
        peak = central_peak(first, settings.crop_factor)
        guess = settings.initial_guess or initial_guess(
            fit_isophotes(first, peak, settings.ellipse), settings.profile
        )
    except Exception as exc:  # isophotes and curve_fit raise several error types
        raise CubeError(f"no initial conditions for {cube_path.name}: {exc}") from exc
    start = initial = backend.first_model(guess, peak, float(np.nansum(first)))
    logger.info("%-*s z=0 start %-11s %s", LABEL_WIDTH, f"{label}:",
                f"({settings.initial_conditions})", start)  # fmt: skip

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
            result = backend.fit(frame, header, start, first=first_limits, workdir=fit_dir)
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
    return CubeResult(cube_path, backend.name, STAGE, peak, guess, results, settings)
