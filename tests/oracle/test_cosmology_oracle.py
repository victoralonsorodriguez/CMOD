"""The 2025 kpc scales are reproduced from the catalogue redshifts with NED's cosmology.

The 2025 code used a per-galaxy table of scales (``py_galfit_kpc_correction.py``): NED's
"Scale (Cosmology Corrected)", i.e. the redshift in the 3K CMB frame with flat ΛCDM
H0 = 67.8, Ωm = 0.308, as NED gave it in 2024. The CMB velocities in the catalogue were read
from NED on 2026-11-20; NGC788 and NGC3393 changed their NED redshift since, hence their
wider tolerance.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import ModuleType

import pytest

from cmod import catalogs
from cmod.cosmology import Cosmology, kpc_per_arcsec

pytestmark = pytest.mark.oracle

LEGACY_TABLE = Path(__file__).parents[2] / "legacy" / "master_2025" / "py_galfit_kpc_correction.py"
NED = Cosmology(h0=67.8, omega_m=0.308)
CHANGED_IN_NED = {"NGC788", "NGC3393"}


def _legacy_module() -> ModuleType:
    if not LEGACY_TABLE.is_file():
        pytest.skip(f"legacy code missing: {LEGACY_TABLE}")
    spec = importlib.util.spec_from_file_location("legacy_kpc_correction", LEGACY_TABLE)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("name", sorted(catalogs.galaxies()))
def test_cmb_redshift_with_ned_cosmology_gives_the_2025_scale(name: str) -> None:
    legacy_scale = _legacy_module().kpc_correction(name)
    scale = kpc_per_arcsec(catalogs.galaxy_info(name).local_redshift("cmb"), NED)
    tolerance = 0.05 if name in CHANGED_IN_NED else 0.025
    assert scale == pytest.approx(legacy_scale, rel=tolerance)
