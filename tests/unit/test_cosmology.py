"""Unit tests for cmod.cosmology."""

from __future__ import annotations

import math

import pytest
from scipy.integrate import quad

from cmod.cosmology import (
    DEFAULT_COSMOLOGY,
    SPEED_OF_LIGHT_KM_S,
    Cosmology,
    kpc_per_arcsec,
    luminosity_distance_mpc,
    scale_redshift,
    velocity_to_redshift,
)

ARCSEC_RAD = math.pi / (180 * 3600)


def _scale_by_hand(z: float, h0: float, omega_m: float) -> float:
    """Proper kpc per arcsec of a flat ΛCDM, integrating 1/E(z) directly."""
    integral, _ = quad(lambda x: 1 / math.sqrt(omega_m * (1 + x) ** 3 + 1 - omega_m), 0, z)
    d_a_mpc = SPEED_OF_LIGHT_KM_S / h0 * integral / (1 + z)
    return d_a_mpc * 1e3 * ARCSEC_RAD


@pytest.mark.parametrize("z", [0.0034, 0.05, 1.0, 5.4])
def test_scale_matches_the_integral(z: float) -> None:
    assert kpc_per_arcsec(z) == pytest.approx(_scale_by_hand(z, 70.0, 0.3), rel=1e-6)
    other = Cosmology(h0=67.8, omega_m=0.308)
    assert kpc_per_arcsec(z, other) == pytest.approx(_scale_by_hand(z, 67.8, 0.308), rel=1e-6)


def test_default_is_the_2025_code_cosmology() -> None:
    assert Cosmology(h0=70.0, omega_m=0.3) == DEFAULT_COSMOLOGY


def test_ned_scale_of_m84() -> None:
    # NED, M84: v(3K CMB) = 1348 km/s, "Scale (Cosmology Corrected)" 0.0958 kpc/arcsec
    # with H0 = 67.8, Om = 0.308 (read 2026-11-20).
    ned = Cosmology(h0=67.8, omega_m=0.308)
    assert kpc_per_arcsec(velocity_to_redshift(1348), ned) == pytest.approx(0.0958, abs=5e-4)


@pytest.mark.parametrize("z", [0.0, -0.1, math.nan])
def test_scale_needs_a_positive_redshift(z: float) -> None:
    with pytest.raises(ValueError, match="z > 0"):
        kpc_per_arcsec(z)


@pytest.mark.parametrize(("h0", "omega_m"), [(0, 0.3), (-70, 0.3), (70, 0), (70, 1.5)])
def test_cosmology_rejects_bad_parameters(h0: float, omega_m: float) -> None:
    with pytest.raises(ValueError):
        Cosmology(h0=h0, omega_m=omega_m)


def test_velocity_to_redshift() -> None:
    assert velocity_to_redshift(SPEED_OF_LIGHT_KM_S) == 1.0
    assert velocity_to_redshift(1348) == pytest.approx(0.0044964, rel=1e-4)


def test_scale_redshift_native_resolution_uses_the_local_z() -> None:
    for z_frame in (0.0, 0.05, 5.4):
        assert scale_redshift(z_frame, 0.0045, resampled=False) == 0.0045


def test_scale_redshift_resampled_uses_the_frame_z_except_at_zero() -> None:
    assert scale_redshift(0.0, 0.0045, resampled=True) == 0.0045
    assert scale_redshift(0.05, 0.0045, resampled=True) == 0.05


def test_scale_redshift_rejects_bad_redshifts() -> None:
    with pytest.raises(ValueError, match="local"):
        scale_redshift(0.05, 0.0, resampled=False)
    with pytest.raises(ValueError, match="frame"):
        scale_redshift(-0.05, 0.0045, resampled=True)


@pytest.mark.parametrize("z", [0.0073, 1.0, 5.4])
def test_luminosity_distance_matches_the_integral(z: float) -> None:
    cosmology = Cosmology(h0=67.8, omega_m=0.308)
    integral, _ = quad(lambda x: 1 / math.sqrt(0.308 * (1 + x) ** 3 + 0.692), 0, z)
    by_hand = SPEED_OF_LIGHT_KM_S / 67.8 * integral * (1 + z)
    assert luminosity_distance_mpc(z, cosmology) == pytest.approx(by_hand, rel=1e-6)


def test_luminosity_distance_needs_a_positive_redshift() -> None:
    with pytest.raises(ValueError, match="z > 0"):
        luminosity_distance_mpc(0.0)
