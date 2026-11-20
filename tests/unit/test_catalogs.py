"""Unit tests for cmod.catalogs (the YAML reference data shipped with the package)."""

from __future__ import annotations

import pytest
from pydantic import ValidationError

from cmod import catalogs


def test_filters_have_the_2025_values() -> None:
    assert catalogs.filter_info("F150W") == catalogs.FilterInfo(
        system="JWST", wavelength=15007.44, label="F150W"
    )
    assert catalogs.filter_info("EucVISab").label == "IE"
    assert catalogs.filter_info("Hve").system == "Johnson"
    assert catalogs.systems()["Johnson"].title == "SDSS"  # as titled in the 2025 plots
    assert len(catalogs.filters()) == 32


def test_every_cube_filter_of_the_sample_is_known() -> None:
    cube_filters = ["EucHab", "EucJab", "EucVISab", "EucYab", "F070W", "F090W", "F115W", "F150W",
                    "F200W", "F444W", "Hve", "Ive", "Jve", "Kve", "Rve", "Uve", "Vve"]  # fmt: skip
    for name in cube_filters:
        assert catalogs.filter_info(name).wavelength > 0


def test_galaxies_have_the_2025_kpc_scale_and_ned_data() -> None:
    m84 = catalogs.galaxy_info("M84")
    assert (m84.kpc_per_arcsec, m84.redshift, m84.morphology) == (0.095, 0.003392, "E1")
    assert (m84.ra_deg, m84.dec_deg) == (186.27, 12.87)
    assert m84.manual_initial == catalogs.ManualInitial(r_e=60, n=3.0, axis_ratio=0.81, pa_deg=-52)
    assert catalogs.galaxy_info("NGC3393").kpc_per_arcsec == 0.285
    assert len(catalogs.galaxies()) == 15


def test_unknown_names_list_the_known_ones() -> None:
    with pytest.raises(KeyError, match="F150W"):
        catalogs.filter_info("F999W")
    with pytest.raises(KeyError, match="M84"):
        catalogs.galaxy_info("M999")


def test_validation_rejects_bad_entries() -> None:
    with pytest.raises(ValidationError):
        catalogs.FilterInfo(system="JWST", wavelength=-1, label="x")
    with pytest.raises(ValidationError):
        catalogs.GalaxyInfo(
            redshift=0.1, morphology="E", ra_deg=1, dec_deg=1, cz_cmb=1, kpc_per_arcsec=0.1, typo=1
        )  # type: ignore[call-arg]
    with pytest.raises(ValidationError):
        catalogs.ManualInitial(r_e=60, n=3, axis_ratio=1.5, pa_deg=0)
    with pytest.raises(ValidationError, match="unknown systems"):
        catalogs._FilterCatalog.model_validate(
            {"systems": {}, "filters": {"X": {"system": "Nope", "wavelength": 1, "label": "X"}}}
        )


def test_returned_dicts_are_copies() -> None:
    catalogs.filters().clear()
    assert "F150W" in catalogs.filters()


def test_kpc_scale_is_ned_cosmology_corrected_scale() -> None:
    # NED: z in the 3K CMB frame, flat LCDM H0 = 67.8, Om = 0.308 (checked 2026-11-20).
    from astropy.cosmology import FlatLambdaCDM

    cosmo = FlatLambdaCDM(H0=67.8, Om0=0.308)
    for name, galaxy in catalogs.galaxies().items():
        scale = (1 / cosmo.arcsec_per_kpc_proper(galaxy.cz_cmb / 299792.458)).value
        tolerance = 0.05 if name in {"NGC788", "NGC3393"} else 0.025  # NED z changed since
        assert abs(galaxy.kpc_per_arcsec / scale - 1) < tolerance, name
