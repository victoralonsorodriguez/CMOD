"""Run configuration: one validated model, loaded from YAML files layered over the defaults.

The defaults live in :class:`RunConfig` (they reproduce the 2025 runs); a run YAML only lists
what changes. ``configs/defaults/A_fit.yaml`` is a dump of the defaults for reference
(``cmod config --defaults``, :mod:`cmod.defaults`), kept in sync by a test. The settings of
the migrated layers (isophotes, initial conditions, PSF, GALFIT constraints, IMFIT limits,
cosmology) are their own dataclasses, validated here by pydantic: an unknown key or an invalid
value is an error.

Relative paths in the configuration are relative to the current working directory.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import replace
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    FilePath,
    PositiveFloat,
    PositiveInt,
    ValidationError,
    field_validator,
)

from cmod import catalogs
from cmod.cosmology import DEFAULT_COSMOLOGY, Cosmology, RedshiftFrame
from cmod.fitting import CentreMode, FitBackend
from cmod.fitting.galfit import GalfitBackend, GalfitConstraints
from cmod.fitting.imfit import INOUT_LIMITS, PSF_NAME, ImfitBackend, ImfitLimits, ImfitSetup
from cmod.initial_conditions import ProfileFitSettings, manual_guess
from cmod.isophotes import EllipseFitSettings
from cmod.pipeline import CubeSettings
from cmod.psf import MoffatPsf

__all__ = [
    "PROGRAMS",
    "ConfigError",
    "GalfitConfig",
    "ImfitConfig",
    "Program",
    "PsfFile",
    "RunConfig",
    "dump_config",
    "load_config",
    "load_model",
    "merge_settings",
    "parse_override",
    "read_yaml",
]

Program = Literal["galfit", "imfit"]
PROGRAMS: tuple[Program, ...] = ("galfit", "imfit")


class ConfigError(ValueError):
    """The configuration cannot be read or is not valid."""


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class PsfFile(_Strict):
    """A PSF image on disk (e.g. the stacked MUSE PSF)."""

    path: FilePath


PA_HALF_WIDTH = 90.0
"""Default IMFIT PA window: ±90 deg around the start (2025: fixed ``[0, 180]`` / ``[1, 179]``,
``pa_half_width: null``). GALFIT needs none: it wraps the PA across +-90 by itself."""


class GalfitConfig(_Strict):
    """GALFIT settings."""

    constraints: GalfitConstraints = GalfitConstraints()
    timeout: PositiveFloat = Field(default=600.0, description="seconds per fit")
    executable: str = "galfit"


class ImfitConfig(_Strict):
    """IMFIT settings (``gain``, ``readnoise``, ``sky``: the 2025 values, see the backlog).

    The limits are those of 2025 except the PA window, ±``PA_HALF_WIDTH`` around the start.
    """

    gain: PositiveFloat = 4.76
    readnoise: float = Field(default=5.0625, ge=0)
    sky: float = 100
    first_limits: ImfitLimits = ImfitLimits(pa_half_width=PA_HALF_WIDTH)
    inout_limits: ImfitLimits = replace(INOUT_LIMITS, pa_half_width=PA_HALF_WIDTH)
    timeout: PositiveFloat = Field(default=600.0, description="seconds per fit")
    max_threads: PositiveInt | None = Field(
        default=1, description="IMFIT --max-threads (null: every core, 2025; slower here)"
    )
    executable: str = "imfit"


class RunConfig(_Strict):
    """Everything a run needs; the defaults reproduce the 2025 stage-A runs except ``centre``
    and ``peak_smoothing`` (``chained`` and ``null`` in 2025).

    ``centre: chained`` gives the 2025 behaviour (the centre window follows the inout chain
    and can drift by one window per frame); the default ``anchored`` keeps it around the z=0
    centre in every frame; ``free`` leaves the centre unconstrained.
    """

    # what to run
    name: str = Field(default="run", pattern=r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
    raw_dir: Path = Path("data/raw/muse")
    runs_dir: Path = Path("runs")
    galaxies: list[str] | Literal["all"] = "all"
    filters: list[str] | Literal["all"] = "all"
    programs: list[Program] = Field(default_factory=lambda: list(PROGRAMS), min_length=1)
    stage: Literal["A"] = "A"
    max_frames: PositiveInt | None = None

    # how to run it
    workers: PositiveInt = Field(default=1, description="cubes fitted in parallel")
    csv: bool = False
    keep_workdirs: bool = False
    plot: bool = Field(default=True, description="figures of the results at the end (cmod plot)")

    # input cubes
    pixel_scale: PositiveFloat = Field(default=0.2, description="arcsec/pixel")
    zeropoint: float = 25.0

    # analysis (median_kernel and inout give the four modes of the bachelor thesis)
    median_kernel: PositiveInt | None = 3
    inout: bool = True
    centre: CentreMode = "anchored"
    initial_conditions: Literal["isophotes", "catalog"] = "isophotes"
    initial_fallback: bool = Field(
        default=True,
        description="if the isophotes fail: catalogue values, then moments, then a default start",
    )
    crop_factor: PositiveInt = 10
    peak_smoothing: PositiveFloat | None = Field(
        default=3.0, description="sigma (px) of the smoothing before the z=0 maximum; null: 2025"
    )
    ellipse: EllipseFitSettings = EllipseFitSettings()
    profile: ProfileFitSettings = ProfileFitSettings()
    psf: MoffatPsf | PsfFile = MoffatPsf()
    galfit: GalfitConfig = GalfitConfig()
    imfit: ImfitConfig = ImfitConfig()

    # physical scale
    redshift_frame: RedshiftFrame = "cmb"
    cosmology: Cosmology = DEFAULT_COSMOLOGY

    @field_validator("galaxies")
    @classmethod
    def _known_galaxies(cls, value: list[str] | str) -> list[str] | str:
        if value != "all":
            for name in value:
                catalogs.galaxy_info(name)  # KeyError listing the known ones
        return value

    @field_validator("filters")
    @classmethod
    def _known_filters(cls, value: list[str] | str) -> list[str] | str:
        if value != "all":
            for name in value:
                catalogs.filter_info(name)
        return value

    @field_validator("galaxies", "filters", "programs")
    @classmethod
    def _no_duplicates(cls, value: list[str] | str) -> list[str] | str:
        if value != "all" and len(set(value)) != len(value):
            raise ValueError(f"repeated entries in {value}")
        return value

    @field_validator("median_kernel")
    @classmethod
    def _odd_kernel(cls, value: int | None) -> int | None:
        if value is not None and value % 2 == 0:
            raise ValueError(f"the median-filter window must be odd, got {value}")
        return value

    def cube_settings(self, galaxy: str) -> CubeSettings:
        """Settings of :func:`cmod.pipeline.run_cube` for one galaxy.

        With ``initial_conditions: catalog`` the z=0 start is the galaxy's ``manual_initial``
        (``cmod/data/galaxies.yaml``) instead of the isophotes; with the isophotes, the same
        values are the first fallback if they fail (``initial_fallback``).
        """
        manual = catalogs.galaxy_info(galaxy).manual_initial
        catalogue = manual_guess(manual.r_e, manual.n, manual.axis_ratio, manual.pa_deg)
        guess = catalogue if self.initial_conditions == "catalog" else None
        return CubeSettings(
            pixel_scale=self.pixel_scale,
            zeropoint=self.zeropoint,
            median_kernel=self.median_kernel,
            crop_factor=self.crop_factor,
            peak_smoothing=self.peak_smoothing,
            ellipse=self.ellipse,
            profile=self.profile,
            psf=self.psf.path if isinstance(self.psf, PsfFile) else self.psf,
            inout=self.inout,
            centre=self.centre,
            initial_guess=guess,
            fallback=self.initial_fallback,
            fallback_guess=catalogue,
            max_frames=self.max_frames,
            keep_workdirs=self.keep_workdirs,
        )

    def backend(self, program: Program, galaxy: str) -> FitBackend:
        """The fitting backend of ``program`` for one galaxy."""
        if program == "galfit":
            return GalfitBackend(
                zeropoint=self.zeropoint,
                pixel_scale=self.pixel_scale,
                constraints=self.galfit.constraints,
                timeout=self.galfit.timeout,
                executable=self.galfit.executable,
            )
        setup = ImfitSetup(
            psf=PSF_NAME,
            gain=self.imfit.gain,
            readnoise=self.imfit.readnoise,
            sky=self.imfit.sky,
            max_threads=self.imfit.max_threads,
        )
        return ImfitBackend(
            galaxy=galaxy,
            setup=setup,
            first_limits=self.imfit.first_limits,
            inout_limits=self.imfit.inout_limits,
            timeout=self.imfit.timeout,
            executable=self.imfit.executable,
        )


def merge_settings(base: dict[str, Any], update: Mapping[str, Any]) -> dict[str, Any]:
    """Recursive dict update: nested mappings merge, everything else replaces."""
    out = dict(base)
    for key, value in update.items():
        if isinstance(value, Mapping) and isinstance(out.get(key), dict):
            out[key] = merge_settings(out[key], value)
        else:
            out[key] = value
    return out


def read_yaml(path: Path) -> dict[str, Any]:
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise ConfigError(f"cannot read {path}: {exc}") from exc
    except yaml.YAMLError as exc:
        raise ConfigError(f"{path} is not valid YAML: {exc}") from exc
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ConfigError(f"{path} must hold a mapping of settings, not {type(data).__name__}")
    return data


def parse_override(text: str) -> dict[str, Any]:
    """``"ellipse.sma=40"`` -> ``{"ellipse": {"sma": 40}}`` (the value is read as YAML)."""
    key, sep, raw = text.partition("=")
    if not sep or not key.strip():
        raise ConfigError(f"override must be KEY=VALUE, got {text!r}")
    try:
        value: Any = yaml.safe_load(raw)
    except yaml.YAMLError as exc:
        raise ConfigError(f"bad value in override {text!r}: {exc}") from exc
    for part in reversed(key.strip().split(".")):
        value = {part: value}
    return value


def load_model[M: BaseModel](
    model: type[M], paths: Iterable[Path] = (), overrides: Iterable[Mapping[str, Any]] = ()
) -> M:
    """A configuration model: defaults, then each YAML file in order, then each override.

    Raises:
        ConfigError: if a file cannot be read or the result is not a valid configuration.
    """
    data: dict[str, Any] = {}
    for path in paths:
        data = merge_settings(data, read_yaml(path))
    for override in overrides:
        data = merge_settings(data, override)
    try:
        return model.model_validate(data)
    except ValidationError as exc:
        raise ConfigError(f"invalid configuration:\n{exc}") from exc
    except KeyError as exc:  # unknown galaxy or filter
        raise ConfigError(f"invalid configuration: {exc.args[0]}") from exc


def load_config(
    paths: Iterable[Path] = (), overrides: Iterable[Mapping[str, Any]] = ()
) -> RunConfig:
    """Run configuration: defaults, then each YAML file in order, then each override.

    Raises:
        ConfigError: if a file cannot be read or the result is not a valid configuration.
    """
    return load_model(RunConfig, paths, overrides)


class _Dumper(yaml.SafeDumper):
    """Lists of scalars on one line (``[0.6, 6.0]``), everything else in block style."""


def _represent_list(dumper: yaml.SafeDumper, data: list[Any]) -> yaml.Node:
    flow = all(not isinstance(item, (dict, list)) for item in data)
    return dumper.represent_sequence("tag:yaml.org,2002:seq", data, flow_style=flow)


_Dumper.add_representer(list, _represent_list)


def dump_config(config: BaseModel, include: set[str] | None = None) -> str:
    """The configuration as YAML (every setting, after applying the defaults).

    ``include``: only these top-level keys (in the model's order).
    """
    data = config.model_dump(mode="json", include=include)
    return yaml.dump(data, Dumper=_Dumper, sort_keys=False, allow_unicode=True, width=100)
