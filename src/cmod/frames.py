"""Per-frame preparation of a counts cube: redshift of each frame and median filtering.

Migrated from the frame loop of ``legacy/master_2025/py_analysis.py``. Pure functions; the
caller reads the cube and writes the frames.
"""

from __future__ import annotations

import numpy as np
import scipy.signal
from numpy.typing import NDArray

__all__ = ["frame_redshifts", "median_filter"]

FloatArray = NDArray[np.floating]

REDSHIFT_DECIMALS = 2
"""Decimals of the frame redshift, as in the 2025 code (also used in file names)."""


def frame_redshifts(n_frames: int, z_step: float) -> list[float]:
    """Redshift of each frame: ``round(k * z_step, 2)`` for ``k = 0 .. n_frames - 1``.

    Args:
        n_frames: number of frames in the cube.
        z_step: redshift step between frames (``CDELT3`` in the cube header).
    """
    if n_frames < 0:
        raise ValueError(f"n_frames must be non-negative, got {n_frames}")
    if not np.isfinite(z_step) or z_step <= 0:
        raise ValueError(f"z_step must be a positive finite number, got {z_step}")
    return [round(k * z_step, REDSHIFT_DECIMALS) for k in range(n_frames)]


def median_filter(frame: FloatArray, kernel_size: int = 3) -> FloatArray:
    """Median-filter a frame with a square ``kernel_size`` window (``scipy.signal.medfilt``).

    The 2025 code filters every frame with a 3x3 window before fitting, after the padding has
    already been replaced (``NaN`` for GALFIT, ``0`` for IMFIT); the padding therefore leaks
    into the edge of the galaxy (see ``docs/physics_backlog.md``). Edges of the image are
    zero-padded by ``medfilt``.

    Returns:
        A new array in native byte order with the dtype of ``frame``.
    """
    frame = np.asarray(frame)
    if frame.ndim != 2:
        raise ValueError(f"expected a 2-D frame, got {frame.ndim} dimensions")
    if kernel_size < 1 or kernel_size % 2 == 0:
        raise ValueError(f"kernel_size must be a positive odd integer, got {kernel_size}")
    # Recent SciPy rejects big-endian input (as read from FITS); the values are unchanged.
    native = frame.astype(frame.dtype.newbyteorder("="), copy=False)
    filtered: FloatArray = scipy.signal.medfilt(native, kernel_size=kernel_size)
    return filtered
