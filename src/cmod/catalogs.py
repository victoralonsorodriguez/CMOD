"""Reference data shipped with the package: photometric filters, galaxies and the target
telescopes of stage B (``telescopes.yaml``, placeholder values).

The data live in ``cmod/data/*.yaml`` (versioned with the code, like constants) and are
validated with pydantic when loaded.
"""

from __future__ import annotations

from functools import cache
from importlib import resources
from typing import Any

import yaml
from pydantic import BaseModel, ConfigDict, Field, PositiveFloat, model_validator

from cmod.cosmology import RedshiftFrame, velocity_to_redshift

__all__ = [
    "FilterInfo",
    "GalaxyInfo",
    "TargetInfo",
    "TelescopeInfo",
    "filter_info",
    "filters",
    "galaxies",
    "galaxy_info",
    "systems",
    "target_info",
    "telescopes",
]


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class SystemInfo(_Strict):
    """A photometric system (instrument or filter family)."""

    title: str
    """Name shown in plots."""


class FilterInfo(_Strict):
    """A photometric filter of the input cubes."""

    system: str
    wavelength: PositiveFloat = Field(description="reference wavelength (Å, SVO)")
    label: str
    """Short name shown in plots."""
    telescope: str
    """Target telescope of stages B and C (key of ``telescopes.yaml``)."""
    psf_fwhm_arcsec: PositiveFloat | None = None
    zeropoint: float | None = None
    sb_limit: float | None = None
    """Values of this filter that differ from its telescope's (``None``: the telescope's)."""


class ManualInitial(_Strict):
    """Initial Sérsic parameters set by hand (bachelor thesis)."""

    r_e: PositiveFloat
    n: PositiveFloat
    axis_ratio: float = Field(gt=0, le=1)
    pa_deg: float = Field(ge=-90, le=90)


class GalaxyInfo(_Strict):
    """A galaxy of the sample (NED data from the bachelor thesis, CMB velocity from NED)."""

    z_helio: PositiveFloat = Field(description="heliocentric redshift (NED)")
    morphology: str
    ra_deg: float = Field(ge=0, lt=360)
    dec_deg: float = Field(ge=-90, le=90)
    cz_cmb: PositiveFloat = Field(description="velocity in the 3K CMB frame (km/s, NED)")
    manual_initial: ManualInitial

    @property
    def z_cmb(self) -> float:
        """Redshift in the 3K CMB frame (``cz_cmb / c``)."""
        return velocity_to_redshift(self.cz_cmb)

    def local_redshift(self, frame: RedshiftFrame) -> float:
        """The galaxy's own redshift in the given reference frame."""
        match frame:
            case "heliocentric":
                return self.z_helio
            case "cmb":
                return self.z_cmb
        raise ValueError(f"unknown redshift frame {frame!r}")


class _FilterCatalog(_Strict):
    systems: dict[str, SystemInfo]
    filters: dict[str, FilterInfo]

    @model_validator(mode="after")
    def _known_systems(self) -> _FilterCatalog:
        unknown = {f.system for f in self.filters.values()} - self.systems.keys()
        if unknown:
            raise ValueError(f"filters refer to unknown systems: {sorted(unknown)}")
        return self


class TelescopeInfo(_Strict):
    """A target telescope of stage B: mosaic grid, PSF and depth (placeholders)."""

    title: str
    pixel_scale: PositiveFloat = Field(description="arcsec per pixel")
    zeropoint: float = Field(description="AB magnitude of one count")
    psf_fwhm_arcsec: PositiveFloat | None = None
    sb_limit: float = Field(description="1-sigma surface brightness in 1 arcsec^2 (mag/arcsec^2)")
    units: str = ""


class TargetInfo(_Strict):
    """Target of one filter: its telescope's values with the filter's overrides."""

    telescope: str
    pixel_scale: PositiveFloat
    zeropoint: float
    psf_fwhm_arcsec: PositiveFloat
    sb_limit: float

    def sigma_per_pixel(self, sb_limit: float | None = None) -> float:
        """Noise per pixel, in counts, of a 1-sigma limit ``sb_limit`` in 1 arcsec^2.

        Gaussian noise of ``sigma`` per pixel gives ``sigma / pixel_scale`` in a box of
        1 arcsec^2 (``1 / pixel_scale^2`` pixels): ``sigma = pixel_scale *
        10^(-0.4 (sb_limit - zeropoint))``.
        """
        limit = self.sb_limit if sb_limit is None else sb_limit
        return float(self.pixel_scale * 10 ** (-0.4 * (limit - self.zeropoint)))


class _TelescopeCatalog(_Strict):
    telescopes: dict[str, TelescopeInfo]


class _GalaxyCatalog(_Strict):
    galaxies: dict[str, GalaxyInfo]


def _load(name: str) -> Any:
    text = resources.files("cmod").joinpath("data", name).read_text(encoding="utf-8")
    return yaml.safe_load(text)


@cache
def _filter_catalog() -> _FilterCatalog:
    return _FilterCatalog.model_validate(_load("filters.yaml"))


@cache
def _telescope_catalog() -> _TelescopeCatalog:
    return _TelescopeCatalog.model_validate(_load("telescopes.yaml"))


@cache
def _galaxy_catalog() -> _GalaxyCatalog:
    return _GalaxyCatalog.model_validate(_load("galaxies.yaml"))


def filters() -> dict[str, FilterInfo]:
    """All filters, by the name used in the cube file names (e.g. ``F150W``, ``EucVISab``)."""
    return dict(_filter_catalog().filters)


def systems() -> dict[str, SystemInfo]:
    """All photometric systems, by key."""
    return dict(_filter_catalog().systems)


def galaxies() -> dict[str, GalaxyInfo]:
    """All galaxies of the sample, by name (e.g. ``M84``)."""
    return dict(_galaxy_catalog().galaxies)


def filter_info(name: str) -> FilterInfo:
    """One filter; ``KeyError`` with the known names if it is not in the catalogue."""
    catalog = _filter_catalog().filters
    if name not in catalog:
        raise KeyError(f"unknown filter {name!r}; known: {', '.join(sorted(catalog))}")
    return catalog[name]


def galaxy_info(name: str) -> GalaxyInfo:
    """One galaxy; ``KeyError`` with the known names if it is not in the catalogue."""
    catalog = _galaxy_catalog().galaxies
    if name not in catalog:
        raise KeyError(f"unknown galaxy {name!r}; known: {', '.join(sorted(catalog))}")
    return catalog[name]


def telescopes() -> dict[str, TelescopeInfo]:
    """All target telescopes of stage B, by key (e.g. ``JWST_NIRCam``)."""
    return dict(_telescope_catalog().telescopes)


def target_info(name: str) -> TargetInfo:
    """Target of one filter: its telescope's values with the ones the filter sets.

    Raises:
        KeyError: if the filter is unknown.
        ValueError: if its telescope is unknown or no PSF FWHM is given.
    """
    info = filter_info(name)
    catalog = _telescope_catalog().telescopes
    if info.telescope not in catalog:
        raise ValueError(f"filter {name!r}: unknown telescope {info.telescope!r}")
    values = catalog[info.telescope].model_dump(exclude={"title", "units"})
    values.update(info.model_dump(include={"psf_fwhm_arcsec", "zeropoint", "sb_limit"},
                                  exclude_none=True))  # fmt: skip
    if values["psf_fwhm_arcsec"] is None:
        raise ValueError(f"filter {name!r}: no PSF FWHM (in filters.yaml or telescopes.yaml)")
    return TargetInfo(telescope=info.telescope, **values)
