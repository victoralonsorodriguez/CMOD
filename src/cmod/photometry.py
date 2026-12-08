"""Photometric conversions between surface brightness, counts and magnitudes.

All functions are pure: arrays in, arrays out, no I/O.

Conventions (as in the 2025 code, ``legacy/master_2025/py_convert_functions.py``):

- Input cubes are surface brightness ``mu`` in mag/arcsec^2.
- Counts per pixel follow ``mu = -2.5 log10(counts) + 2.5 log10(pixel_scale^2) + zeropoint``.
- Padding pixels (outside the Voronoi footprint) are a constant value in the input cubes.

Numerics: the 2025 code ran with NumPy < 2, where a ``float32`` array combined with
``float64`` scalars stays ``float32``. NumPy >= 2 (NEP 50) promotes such expressions to
``float64``. To reproduce the 2025 counts bit for bit under any NumPy version, the conversions
cast the scalar constants to the dtype of the input array and keep the same operation order.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

__all__ = [
    "counts_to_magnitude",
    "padding_mask",
    "remove_padding",
    "surface_brightness_to_counts",
]

FloatArray = NDArray[np.floating]


def _validate_pixel_scale(pixel_scale: float) -> None:
    if not np.isfinite(pixel_scale) or pixel_scale <= 0:
        raise ValueError(f"pixel_scale must be a positive finite number, got {pixel_scale}")


def surface_brightness_to_counts(
    mu: FloatArray, pixel_scale: float, zeropoint: float
) -> FloatArray:
    """Convert surface brightness (mag/arcsec^2) to counts per pixel.

    ``counts = 10 ** ((mu - 2.5 log10(pixel_scale^2) - zeropoint) / -2.5)``

    Args:
        mu: surface brightness image or cube, in mag/arcsec^2 (any floating dtype).
        pixel_scale: pixel size in arcsec/pixel.
        zeropoint: photometric zero point in mag.

    Returns:
        A new array of counts with the same shape and dtype as ``mu``.
    """
    _validate_pixel_scale(pixel_scale)
    mu = np.asarray(mu)
    if not np.issubdtype(mu.dtype, np.floating):
        raise ValueError(f"mu must be a floating-point array, got dtype {mu.dtype}")
    # Native byte order: FITS data are big-endian, and the result should not inherit that.
    dtype = mu.dtype.newbyteorder("=")
    cast = dtype.type
    area_term = cast(2.5 * np.log10(pixel_scale**2))
    exponent = (mu.astype(dtype, copy=False) - area_term - cast(zeropoint)) / cast(-2.5)
    counts: FloatArray = np.power(cast(10), exponent)
    return counts


def padding_mask(data: FloatArray) -> NDArray[np.bool_]:
    """Pixels flagged as padding: those equal to the first pixel of the array.

    The input cubes are padded with a constant value around the galaxy footprint, and their
    first pixel is always padding. For a cube, the reference is the first pixel of the first
    frame, so the same value is masked in every frame.

    Note:
        The 2025 code compares against ``data[0, 0]``, which for a cube is the whole first
        row of the first frame (broadcast per column). That row is entirely padding in the
        input cubes, so both definitions give the same mask; this one does not depend on it.
        A genuine pixel with exactly the padding value would also be masked, as in 2025.
    """
    data = np.asarray(data)
    if data.ndim not in (2, 3):
        raise ValueError(f"expected an image or a cube (2 or 3 dimensions), got {data.ndim}")
    mask: NDArray[np.bool_] = data == data.flat[0]
    return mask


def remove_padding(data: FloatArray, fill_value: float) -> FloatArray:
    """Return a copy of ``data`` with the padding pixels set to ``fill_value``.

    Each fitting backend expects a different fill value (the 2025 code uses NaN for GALFIT
    and 0 for IMFIT); the caller chooses it.
    """
    out = np.array(data, copy=True)
    out[padding_mask(data)] = fill_value
    result: FloatArray = out
    return result


def counts_to_magnitude(counts: float | np.floating, zeropoint: float) -> float:
    """Total magnitude of a source with ``counts`` total counts.

    ``mag = -2.5 log10(counts) + zeropoint``

    Non-positive or NaN totals are treated as one count (magnitude = zero point), as in the
    2025 code. The logarithm is taken in the precision of ``counts`` (a ``float32`` total
    from ``np.nansum`` of a ``float32`` frame stays ``float32``) and the rest in ``float64``,
    which is what NumPy < 2 did in 2025. The result is not rounded; the 2025 code rounds it to
    2 decimals when writing the fit input, which is the job of that writer.
    """
    if not counts > 0:  # also catches NaN
        counts = 1.0
    log_counts = float(np.log10(counts))
    return -2.5 * log_counts + float(zeropoint)
