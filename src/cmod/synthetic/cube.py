"""Synthetic cubes: the output of stage B and the input of stage C (``docs/injection.md``).

One FITS file per (galaxy, filter, program, realization), one plane per injected z:

- primary HDU, named ``IMAGE``: model + background (what stage C fits), float32, with the
  description of the cube in its header, so that viewers (DS9) open it directly;
- ``SIGMA``: sigma map, float32;
- ``MASK``: mask (non-zero = ignored), int16, when the background has one;
- ``MODEL``: noiseless model, float32 (optional);
- ``REDSHIFTS``: table with the plane index, its z and the seed of its background.

Planes are in counts of the target zeropoint (``BUNIT``). ``CRVAL3``/``CDELT3`` give the z of
the planes when they are evenly spaced; the ``REDSHIFTS`` table always does.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table
from numpy.typing import NDArray

__all__ = ["CUBE_EXTENSIONS", "SyntheticCube", "cube_name", "read_cube", "write_cube"]

FloatArray = NDArray[np.floating]

CUBE_EXTENSIONS = ("image", "sigma", "mask", "model")
"""Image extensions a cube can hold (``image`` and ``sigma`` always)."""


STRUCTURAL = frozenset(
    {"SIMPLE", "BITPIX", "EXTEND", "EXTNAME", "BSCALE", "BZERO", "NPLANES",
     "CTYPE3", "CRPIX3", "CRVAL3", "CDELT3"}
)  # fmt: skip
"""Header keywords written by :func:`write_cube` itself (not part of ``meta``)."""


def cube_name(galaxy: str, filter_name: str, program: str, realization: int) -> str:
    """File name of a synthetic cube, e.g. ``IC719_F444W_galfit_r00.fits``."""
    return f"{galaxy}_{filter_name}_{program}_r{realization:02d}.fits"


@dataclass
class SyntheticCube:
    """Planes of a synthetic cube (arrays of shape ``(n_planes, size, size)``).

    Attributes:
        image: model + background.
        sigma: sigma map.
        redshifts: z of each plane.
        seeds: seed of the background of each plane.
        mask: mask (non-zero = ignored), if any.
        model: noiseless model, if kept.
        meta: header keywords of the primary HDU (8 characters at most, FITS values).
    """

    image: FloatArray
    sigma: FloatArray
    redshifts: list[float]
    seeds: list[int]
    mask: NDArray[np.integer] | None = None
    model: FloatArray | None = None
    meta: dict[str, str | float | int | bool] = field(default_factory=dict)

    def __post_init__(self) -> None:
        n = len(self.redshifts)
        if self.image.ndim != 3 or self.image.shape[0] != n or len(self.seeds) != n:
            raise ValueError(
                f"{n} redshifts and {len(self.seeds)} seeds for planes {self.image.shape}"
            )
        for name in ("sigma", "mask", "model"):
            array = getattr(self, name)
            if array is not None and array.shape != self.image.shape:
                raise ValueError(f"{name} {array.shape} differs from image {self.image.shape}")

    @property
    def n_planes(self) -> int:
        return len(self.redshifts)

    def plane(self, z: float) -> int:
        """Index of the plane at redshift ``z``.

        Raises:
            KeyError: if no plane has that z.
        """
        for index, plane_z in enumerate(self.redshifts):
            if math.isclose(plane_z, z, abs_tol=1e-9):
                return index
        raise KeyError(f"no plane at z = {z}")


def _even_step(redshifts: Sequence[float]) -> float | None:
    if len(redshifts) < 2:
        return None
    steps = np.diff(redshifts)
    return float(steps[0]) if np.allclose(steps, steps[0], atol=1e-9) else None


def write_cube(
    path: Path, cube: SyntheticCube, extensions: Sequence[str] = CUBE_EXTENSIONS
) -> None:
    """Write ``cube`` to ``path`` (overwriting it), with the image extensions listed.

    Raises:
        ValueError: for an unknown extension, or without ``image`` and ``sigma``.
    """
    unknown = set(extensions) - set(CUBE_EXTENSIONS)
    if unknown or not {"image", "sigma"} <= set(extensions):
        raise ValueError(f"extensions must include image and sigma, from {CUBE_EXTENSIONS}")
    primary = fits.PrimaryHDU(np.asarray(cube.image, dtype=np.float32))
    primary.header["EXTNAME"] = "IMAGE"
    for key, value in cube.meta.items():
        primary.header[key] = value
    primary.header["NPLANES"] = (cube.n_planes, "number of redshift planes")
    if cube.n_planes:
        step = _even_step(cube.redshifts)
        if step is not None:
            primary.header["CTYPE3"] = ("REDSHIFT", "planes are redshifts")
            primary.header["CRPIX3"] = 1.0
            primary.header["CRVAL3"] = (cube.redshifts[0], "z of the first plane")
            primary.header["CDELT3"] = (step, "z step between planes")
    hdus: list[fits.hdu.base.ExtensionHDU] = []
    arrays = {"sigma": cube.sigma, "model": cube.model}
    for name in ("sigma", "model"):
        array = arrays[name]
        if name in extensions and array is not None:
            hdus.append(fits.ImageHDU(np.asarray(array, dtype=np.float32), name=name.upper()))
    if "mask" in extensions and cube.mask is not None:
        hdus.append(fits.ImageHDU(np.asarray(cube.mask, dtype=np.int16), name="MASK"))
    table = Table(
        {
            "PLANE": np.arange(cube.n_planes, dtype=np.int32),
            "Z": np.asarray(cube.redshifts, dtype=np.float64),
            "SEED": np.asarray(cube.seeds, dtype=np.int64),
        }
    )
    hdus.append(fits.table_to_hdu(table))
    hdus[-1].name = "REDSHIFTS"
    path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([primary, *hdus]).writeto(path, overwrite=True)


def read_cube(path: Path) -> SyntheticCube:
    """Read a synthetic cube written by :func:`write_cube`."""
    with fits.open(path) as hdul:
        names = {hdu.name for hdu in hdul}

        def data(name: str) -> NDArray[np.generic] | None:
            if name not in names:
                return None
            array = np.asarray(hdul[name].data)
            return array.astype(array.dtype.newbyteorder("="))

        table = Table.read(hdul["REDSHIFTS"])
        meta: Mapping[str, object] = hdul[0].header
        keep = {
            key: meta[key]
            for key in meta
            if key not in STRUCTURAL
            and not key.startswith("NAXIS")
            and key not in {"COMMENT", "HISTORY", ""}
        }
        image, sigma = data("IMAGE"), data("SIGMA")
        if image is None or sigma is None:
            raise ValueError(f"{path} has no IMAGE or SIGMA extension")
        return SyntheticCube(
            image=image.astype(np.float64),
            sigma=sigma.astype(np.float64),
            redshifts=[float(z) for z in table["Z"]],
            seeds=[int(s) for s in table["SEED"]],
            mask=data("MASK"),  # type: ignore[arg-type]
            model=None if (model := data("MODEL")) is None else model.astype(np.float64),
            meta=keep,  # type: ignore[arg-type]
        )
