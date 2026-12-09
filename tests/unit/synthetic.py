"""Synthetic inputs shared by the unit tests: a galaxy cube, a PSF and a fake backend."""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
from astropy.io import fits

from cmod.fitting import CentreConstraint, FitError, FitResult, SersicModel
from cmod.fitting.base import CHAINED
from cmod.initial_conditions import InitialGuess
from cmod.isophotes import CentralPeak, EllipseFitSettings

PIXEL_SCALE, ZEROPOINT = 0.2, 25.0
FAST_ELLIPSE = EllipseFitSettings(sma=6.0, initial_pa_deg=(20.0, 60.0), step=0.08, minit=10)


def galaxy_image(shape: tuple[int, int] = (61, 71)) -> np.ndarray:
    """Bulge + disk counts image, elongated (eps 0.3, PA 30 deg), centred at (30, 35)."""
    rows, cols = np.indices(shape, dtype=float)
    dx, dy = cols - 35, rows - 30
    pa = np.deg2rad(30)
    a = dx * np.cos(pa) + dy * np.sin(pa)
    b = (-dx * np.sin(pa) + dy * np.cos(pa)) / 0.7
    r = np.hypot(a, b)
    return 2000 * np.exp(-7.67 * ((r / 3) ** 0.25 - 1)) + 300 * np.exp(-r / 8)


def write_cube(path: Path, n_frames: int = 4, cdelt3: float | None = 0.05) -> Path:
    counts = np.stack([galaxy_image() * 0.9**k for k in range(n_frames)])
    mu = -2.5 * np.log10(counts) + 2.5 * np.log10(PIXEL_SCALE**2) + ZEROPOINT
    mu[:, :2, :] = 0.0  # padding band, as in the input cubes
    header = fits.Header()
    if cdelt3 is not None:
        header["CDELT3"] = cdelt3
    fits.writeto(path, mu.astype(np.float32), header=header)
    return path


def psf_file(tmp_path: Path) -> Path:
    path = tmp_path / "psf_in.fits"
    psf = np.zeros((5, 5), dtype=np.float32)
    psf[2, 2] = 1.0
    fits.writeto(path, psf)
    return path


@dataclass
class FakeBackend:
    """Records what the pipeline asks for; fails on the frames listed in ``fail_at``."""

    fail_at: set[int] = field(default_factory=set)
    name: str = "fake"
    padding_value: float = math.nan
    calls: list[tuple[SersicModel, bool, Path]] = field(default_factory=list)
    centres: list[CentreConstraint] = field(default_factory=list)
    frames_seen: list[np.ndarray] = field(default_factory=list)

    def first_model(
        self, guess: InitialGuess, peak: CentralPeak, total_counts: float
    ) -> SersicModel:
        x, y = peak.fits_xy
        return SersicModel(
            x=x,
            y=y,
            r_e=guess.sersic_re,
            n=guess.sersic_n,
            pa_deg=guess.pa_deg,
            magnitude=total_counts,
        )

    def next_model(self, previous: SersicModel) -> SersicModel:
        return replace(previous, n=previous.n + 1)

    def fit(
        self,
        frame: np.ndarray,
        header: fits.Header,
        start: SersicModel,
        first: bool,
        workdir: Path,
        centre: CentreConstraint = CHAINED,
    ) -> FitResult:
        index = len(self.calls)
        self.calls.append((start, first, workdir))
        self.centres.append(centre)
        self.frames_seen.append(frame)
        assert (workdir / "psf.fits").is_file()
        if index in self.fail_at:
            raise FitError("simulated failure")
        return FitResult(model=replace(start, r_e=start.r_e + 1), errors={}, chi2=1.0, chi2_nu=1.0)
