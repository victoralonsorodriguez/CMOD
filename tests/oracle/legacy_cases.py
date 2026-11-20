"""Cases shared by the oracle tests: which legacy outputs exist and how to find them."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

PIXEL_SCALE = 0.2
ZEROPOINT = 25.0
GALAXY = "M84"
CUBES = ["m84_VBIN018_SL_zSimJ_F150W", "m84_VBIN018_SL_zSimJ_EucVISab"]
PROGRAMS = sorted(["galfit", "imfit"])
ORACLE_FOLDER = {"galfit": "master_2025/galfit_cc8745f", "imfit": "master_2025/imfit_cc8745f"}
"""Oracle analysis folder (relative to ``data/oracle``) for each program."""
PADDING_VALUE = {"galfit": np.nan, "imfit": 0.0}
"""Value the 2025 code gives to padding pixels for each program."""


def oracle_folder(oracle_dir: Path, program: str, cube: str) -> Path:
    """Per-cube folder of an oracle run; skips the test if it is missing."""
    folder = oracle_dir / ORACLE_FOLDER[program] / cube
    if not folder.is_dir():
        pytest.skip(f"oracle folder missing: {folder}")
    return folder


def raw_cube(raw_dir: Path, cube: str) -> np.ndarray:
    """Input cube in mag/arcsec^2; skips the test if it is missing."""
    path = raw_dir / "muse" / GALAXY / f"{cube}.fits"
    if not path.is_file():
        pytest.skip(f"raw cube missing: {path}")
    return np.asarray(fits.getdata(path))


def z_step(raw_dir: Path, cube: str) -> float:
    """Redshift step of the input cube (``CDELT3``)."""
    return float(fits.getheader(raw_dir / "muse" / GALAXY / f"{cube}.fits")["CDELT3"])


def raw_cube_path(raw_dir: Path, cube: str) -> Path:
    """Path of an input cube; skips the test if it is missing."""
    path = raw_dir / "muse" / GALAXY / f"{cube}.fits"
    if not path.is_file():
        pytest.skip(f"raw cube missing: {path}")
    return path
