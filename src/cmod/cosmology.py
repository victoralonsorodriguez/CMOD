"""Cosmology: redshift to physical scale (kpc per arcsec) and luminosity distance.

The galaxy catalogue gives redshifts, not scales; the scale is computed here with one stated
cosmology. Which redshift a frame's scale uses depends on where the galaxy is:

- at native resolution (stage A, the cubes as they are), every pixel still subtends the
  galaxy's own distance, so every frame uses the galaxy's local redshift;
- once the galaxy is moved to the redshift of a frame (stage B, the synthetic models on a
  target grid), that frame uses its own redshift; z = 0 has no such counterpart (the scale
  would collapse to 0) and keeps the local redshift.

Replaces the 2025 code, which computed ``FlatLambdaCDM(H0=70, Om0=0.3)`` at the frame
redshift and then overwrote it with a per-galaxy table of NED scales for every frame
(``legacy/master_2025/py_dataframe.py``, ``py_galfit_kpc_correction.py``); the default
cosmology is the one of that code (see ``docs/physics_backlog.md``).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache
from typing import Literal

from astropy import constants
from astropy import units as u
from astropy.cosmology import FlatLambdaCDM

__all__ = [
    "DEFAULT_COSMOLOGY",
    "SPEED_OF_LIGHT_KM_S",
    "Cosmology",
    "RedshiftFrame",
    "kpc_per_arcsec",
    "luminosity_distance_mpc",
    "scale_redshift",
    "velocity_to_redshift",
]

SPEED_OF_LIGHT_KM_S = float(constants.c.to_value(u.km / u.s))

RedshiftFrame = Literal["heliocentric", "cmb"]
"""Reference frame of a galaxy's local redshift: as observed, or in the 3K CMB frame."""


@dataclass(frozen=True)
class Cosmology:
    """A flat ΛCDM cosmology (no radiation, as astropy's ``FlatLambdaCDM`` default).

    Attributes:
        h0: Hubble constant (km/s/Mpc).
        omega_m: matter density at z = 0.
    """

    h0: float = 70.0
    omega_m: float = 0.3

    def __post_init__(self) -> None:
        if self.h0 <= 0:
            raise ValueError(f"h0 must be positive, got {self.h0}")
        if not 0 < self.omega_m <= 1:
            raise ValueError(f"omega_m must be in (0, 1], got {self.omega_m}")


DEFAULT_COSMOLOGY = Cosmology()
"""H0 = 70 km/s/Mpc, Ωm = 0.3, as in the 2025 code; the exact values are still to be decided."""


@cache
def _model(cosmology: Cosmology) -> FlatLambdaCDM:
    return FlatLambdaCDM(H0=cosmology.h0, Om0=cosmology.omega_m)


def kpc_per_arcsec(z: float, cosmology: Cosmology = DEFAULT_COSMOLOGY) -> float:
    """Proper physical size of one arcsec at redshift ``z`` (angular-diameter distance).

    Raises:
        ValueError: if ``z <= 0`` (the scale is 0 at z = 0; use the local redshift).
    """
    if not z > 0:
        raise ValueError(f"the kpc scale needs z > 0, got {z}")
    return float(1 / _model(cosmology).arcsec_per_kpc_proper(z).to_value(u.arcsec / u.kpc))


def luminosity_distance_mpc(z: float, cosmology: Cosmology = DEFAULT_COSMOLOGY) -> float:
    """Luminosity distance at redshift ``z``, in Mpc.

    Raises:
        ValueError: if ``z <= 0``.
    """
    if not z > 0:
        raise ValueError(f"the luminosity distance needs z > 0, got {z}")
    return float(_model(cosmology).luminosity_distance(z).to_value(u.Mpc))


def velocity_to_redshift(cz_km_s: float) -> float:
    """Redshift of a recession velocity ``cz`` (km/s), ``z = cz / c`` as NED quotes it."""
    return cz_km_s / SPEED_OF_LIGHT_KM_S


def scale_redshift(z_frame: float, z_local: float, resampled: bool) -> float:
    """Redshift whose scale applies to a frame.

    Args:
        z_frame: redshift the frame simulates.
        z_local: the galaxy's own redshift.
        resampled: whether the frame was resampled to its apparent size at ``z_frame``.

    Returns:
        ``z_local`` at native resolution or at ``z_frame == 0``; ``z_frame`` otherwise.

    Raises:
        ValueError: if ``z_local <= 0`` or ``z_frame < 0``.
    """
    if not z_local > 0:
        raise ValueError(f"the local redshift must be positive, got {z_local}")
    if z_frame < 0:
        raise ValueError(f"the frame redshift must be >= 0, got {z_frame}")
    if not resampled or z_frame == 0:
        return z_local
    return z_frame
