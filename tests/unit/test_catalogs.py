"""Unit tests for cmod.catalogs (the YAML reference data shipped with the package)."""

from __future__ import annotations

import math

import pytest
from pydantic import ValidationError

from cmod import catalogs


def test_filters_have_the_2025_values() -> None:
    f150w = catalogs.filter_info("F150W")
    assert (f150w.system, f150w.wavelength, f150w.label) == ("JWST", 15007.44, "F150W")
    assert catalogs.filter_info("EucVISab").label == "IE"
    assert catalogs.filter_info("Hve").system == "Johnson"
    assert catalogs.systems()["Johnson"].title == "SDSS"  # as titled in the 2025 plots
    assert len(catalogs.filters()) == 32


def test_every_cube_filter_of_the_sample_is_known() -> None:
    cube_filters = ["EucHab", "EucJab", "EucVISab", "EucYab", "F070W", "F090W", "F115W", "F150W",
                    "F200W", "F444W", "Hve", "Ive", "Jve", "Kve", "Rve", "Uve", "Vve"]  # fmt: skip
    for name in cube_filters:
        assert catalogs.filter_info(name).wavelength > 0


def test_galaxies_have_the_ned_data() -> None:
    m84 = catalogs.galaxy_info("M84")
    assert (m84.z_helio, m84.cz_cmb, m84.morphology) == (0.003392, 1348, "E1")
    assert (m84.ra_deg, m84.dec_deg) == (186.27, 12.87)
    assert m84.manual_initial == catalogs.ManualInitial(r_e=60, n=3.0, axis_ratio=0.81, pa_deg=-52)
    assert len(catalogs.galaxies()) == 15


def test_local_redshift_in_each_frame() -> None:
    m84 = catalogs.galaxy_info("M84")
    assert m84.local_redshift("heliocentric") == 0.003392
    assert m84.local_redshift("cmb") == pytest.approx(1348 / 299792.458)
    assert m84.z_cmb == m84.local_redshift("cmb")
    with pytest.raises(ValueError, match="frame"):
        m84.local_redshift("lsr")  # type: ignore[arg-type]


def test_unknown_names_list_the_known_ones() -> None:
    with pytest.raises(KeyError, match="F150W"):
        catalogs.filter_info("F999W")
    with pytest.raises(KeyError, match="M84"):
        catalogs.galaxy_info("M999")


def test_validation_rejects_bad_entries() -> None:
    with pytest.raises(ValidationError):
        catalogs.FilterInfo(system="JWST", wavelength=-1, label="x", telescope="JWST_NIRCam")
    with pytest.raises(ValidationError):
        catalogs.GalaxyInfo(z_helio=0.1, morphology="E", ra_deg=1, dec_deg=1, cz_cmb=1, typo=1)  # type: ignore[call-arg]
    with pytest.raises(ValidationError):
        catalogs.ManualInitial(r_e=60, n=3, axis_ratio=1.5, pa_deg=0)
    with pytest.raises(ValidationError, match="unknown systems"):
        catalogs._FilterCatalog.model_validate(
            {
                "systems": {},
                "filters": {
                    "X": {
                        "system": "Nope",
                        "wavelength": 1,
                        "label": "X",
                        "telescope": "JWST_NIRCam",
                    }
                },
            }
        )


def test_returned_dicts_are_copies() -> None:
    catalogs.filters().clear()
    assert "F150W" in catalogs.filters()


def test_every_filter_has_a_target_telescope() -> None:
    assert {f.telescope for f in catalogs.filters().values()} <= set(catalogs.telescopes())
    systems: dict[str, tuple[str, ...]] = {
        "Euclid": ("Euclid",),
        "JWST": ("JWST",),
        "HST": ("HST",),
        "Johnson": ("SDSS", "UKIDSS"),
    }
    for name, info in catalogs.filters().items():
        target = catalogs.target_info(name)
        assert target.telescope.startswith(systems[info.system])
        assert target.pixel_scale > 0 and target.psf_fwhm_arcsec > 0


def test_target_info_applies_the_filter_overrides() -> None:
    f444w = catalogs.target_info("F444W")
    assert (f444w.telescope, f444w.pixel_scale, f444w.zeropoint) == ("JWST_NIRCam", 0.03, 28.09)
    assert f444w.psf_fwhm_arcsec == 0.145  # the 2026 default target of stage B
    acs = catalogs.target_info("HSTF814W")
    assert (
        acs.zeropoint == 25.94 and acs.pixel_scale == catalogs.telescopes()["HST_ACS"].pixel_scale
    )
    with pytest.raises(KeyError, match="unknown filter"):
        catalogs.target_info("NOPE")


def test_sigma_per_pixel_from_the_surface_brightness_limit() -> None:
    target = catalogs.target_info("F444W")
    sigma = target.sigma_per_pixel(28.09)  # one count per arcsec^2 at 1 sigma
    assert sigma == pytest.approx(0.03)
    # 1 / pixel_scale^2 pixels of that noise add up to 1 count in 1 arcsec^2
    assert sigma * math.sqrt(1 / 0.03**2) == pytest.approx(1.0)
    assert target.sigma_per_pixel() < sigma  # the placeholder limit is deeper
