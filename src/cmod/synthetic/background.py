"""Stage B.2: backgrounds the injected models are added to.

A background gives, for an image shape and a random generator, a cutout: the background
image, its sigma map and an optional mask (non-zero = ignored). ``GaussianNoise`` is white
noise with a constant sigma (no real background yet); cutouts of real mosaics come later
(``docs/injection.md``, milestone 5).

Every synthetic plane has its own seed (:func:`plane_seed`), derived from the run seed, the
galaxy, filter, z and realization. The program is not part of it: the GALFIT and IMFIT chains
of a cube see the same background, so they can be compared plane by plane.
"""

from __future__ import annotations

import zlib
from dataclasses import dataclass
from typing import Protocol

import numpy as np
from numpy.typing import NDArray

__all__ = ["Background", "Cutout", "GaussianNoise", "plane_seed"]

FloatArray = NDArray[np.floating]


@dataclass(frozen=True)
class Cutout:
    """A piece of background: image, sigma map and mask (or ``None``), all of one shape."""

    image: FloatArray
    sigma: FloatArray
    mask: NDArray[np.integer] | None = None


class Background(Protocol):
    """Source of background cutouts."""

    @property
    def description(self) -> str:
        """Short description for headers and manifests."""
        ...

    def cutout(self, shape: tuple[int, int], rng: np.random.Generator) -> Cutout:
        """A cutout of ``shape`` chosen or drawn with ``rng``."""
        ...


@dataclass(frozen=True)
class GaussianNoise:
    """White Gaussian noise of constant ``sigma`` (in counts of the target zeropoint)."""

    sigma: float

    def __post_init__(self) -> None:
        if not self.sigma > 0:
            raise ValueError(f"sigma must be positive, got {self.sigma}")

    @property
    def description(self) -> str:
        return f"gaussian sigma={self.sigma:g}"

    def cutout(self, shape: tuple[int, int], rng: np.random.Generator) -> Cutout:
        return Cutout(
            image=rng.normal(0.0, self.sigma, size=shape),
            sigma=np.full(shape, self.sigma, dtype=np.float64),
        )


def plane_seed(seed: int, galaxy: str, filter_name: str, z: float, realization: int) -> int:
    """Seed of one synthetic plane, the same in every run with the same inputs (63 bits)."""
    if seed < 0 or realization < 0:
        raise ValueError("seed and realization must be >= 0")
    name = zlib.crc32(f"{galaxy}/{filter_name}".encode())
    entropy = [seed, name, round(z * 100), realization]
    state = np.random.SeedSequence(entropy).generate_state(1, dtype=np.uint64)[0]
    return int(state) >> 1
