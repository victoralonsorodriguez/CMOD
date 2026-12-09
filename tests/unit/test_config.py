"""Unit tests for cmod.config."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest
import yaml

from cmod.config import (
    ConfigError,
    PsfFile,
    RunConfig,
    dump_config,
    load_config,
    parse_override,
)
from cmod.cosmology import Cosmology
from cmod.defaults import stage_defaults, stage_model
from cmod.fitting.galfit import GalfitBackend
from cmod.fitting.imfit import INOUT_LIMITS, ImfitBackend, ImfitLimits
from cmod.isophotes import EllipseFitSettings
from cmod.pipeline import CubeSettings
from cmod.psf import MoffatPsf
from cmod.stages import STAGE_DIRS, STAGES, Stage

DEFAULTS_DIR = Path(__file__).parents[2] / "configs" / "defaults"


def _yaml(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def test_defaults_reproduce_the_2025_runs() -> None:
    config = load_config()
    assert config == RunConfig()
    settings = config.cube_settings("M84")
    # the pipeline's own defaults, plus the catalogue values as the fallback of the isophotes
    assert replace(settings, fallback_guess=None) == CubeSettings()
    assert settings.fallback and settings.fallback_guess is not None
    g = settings.fallback_guess
    assert (g.sersic_re, g.sersic_n, g.axis_ratio, g.pa_deg) == (60, 3.0, 0.81, -52)
    assert config.psf == MoffatPsf()
    assert config.cosmology == Cosmology(h0=70, omega_m=0.3)
    # 2025 limits except the PA window, ±90 deg around the start
    assert config.imfit.inout_limits == replace(INOUT_LIMITS, pa_half_width=90)
    assert config.imfit.first_limits == ImfitLimits(pa_half_width=90)
    assert config.backend("imfit", "M84").inout_limits.pa_half_width == 90  # type: ignore[attr-defined]
    assert config.backend("imfit", "M84").setup.max_threads == 1  # type: ignore[attr-defined]


@pytest.mark.parametrize("stage", STAGES)
def test_configs_defaults_files_are_in_sync(stage: Stage) -> None:
    assert (DEFAULTS_DIR / f"{STAGE_DIRS[stage]}.yaml").read_text() == stage_defaults(stage)


@pytest.mark.parametrize("stage", STAGES)
def test_stage_defaults_load_back_into_their_models(stage: Stage) -> None:
    model = stage_model(stage)
    assert model.model_validate(yaml.safe_load(stage_defaults(stage))) == model()


def test_stage_defaults_rejects_unknown_stage() -> None:
    with pytest.raises(ValueError, match="unknown stage"):
        stage_defaults("D")  # type: ignore[arg-type]


def test_dump_round_trips() -> None:
    config = load_config(overrides=[{"galaxies": ["M84"], "ellipse": {"sma": 40}}])
    assert RunConfig.model_validate(yaml.safe_load(dump_config(config))) == config


def test_files_and_overrides_are_layered(tmp_path: Path) -> None:
    base = _yaml(tmp_path / "a.yaml", "name: a\nworkers: 2\nellipse: {sma: 40, step: 0.05}\n")
    run = _yaml(tmp_path / "b.yaml", "name: b\nellipse: {sma: 30}\n")
    config = load_config([base, run], [parse_override("workers=3")])
    assert (config.name, config.workers) == ("b", 3)
    # nested sections merge: sma from b, step from a, the rest from the defaults
    assert config.ellipse == EllipseFitSettings(sma=30, step=0.05)


def test_empty_file_means_defaults(tmp_path: Path) -> None:
    assert load_config([_yaml(tmp_path / "empty.yaml", "")]) == RunConfig()


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("ellipse.sma=40", {"ellipse": {"sma": 40}}),
        ("filters=[F150W, EucVISab]", {"filters": ["F150W", "EucVISab"]}),
        ("max_frames=null", {"max_frames": None}),
        ("name=m84", {"name": "m84"}),
    ],
)
def test_parse_override(text: str, expected: dict[str, object]) -> None:
    assert parse_override(text) == expected


@pytest.mark.parametrize("text", ["ellipse.sma", "=3", "a=[1,"])
def test_parse_override_rejects_bad_text(text: str) -> None:
    with pytest.raises(ConfigError):
        parse_override(text)


@pytest.mark.parametrize(
    ("override", "message"),
    [
        ({"elipse": {"sma": 40}}, "elipse"),  # typo in a section
        ({"ellipse": {"smaa": 40}}, "smaa"),  # typo inside a section
        ({"galaxies": ["M999"]}, "unknown galaxy"),
        ({"filters": ["F999W"]}, "unknown filter"),
        ({"programs": ["galfit", "galfit"]}, "repeated"),
        ({"programs": []}, "programs"),
        ({"median_kernel": 4}, "odd"),
        ({"workers": 0}, "workers"),
        ({"name": "../x"}, "name"),
        ({"profile": {"sersic_n_range": [6, 1]}}, "low < high"),  # the dataclass's own check
        ({"psf": {"path": "missing_psf.fits"}}, "psf"),
        ({"cosmology": {"h0": -1}}, "h0"),
    ],
)
def test_invalid_settings_are_rejected(override: dict[str, object], message: str) -> None:
    with pytest.raises(ConfigError, match=message):
        load_config(overrides=[override])


def test_unreadable_or_bad_files(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="cannot read"):
        load_config([tmp_path / "missing.yaml"])
    with pytest.raises(ConfigError, match="not valid YAML"):
        load_config([_yaml(tmp_path / "bad.yaml", "a: [1,\n")])
    with pytest.raises(ConfigError, match="mapping"):
        load_config([_yaml(tmp_path / "list.yaml", "- a\n- b\n")])


def test_psf_file_goes_to_the_pipeline(tmp_path: Path) -> None:
    psf = tmp_path / "psf.fits"
    psf.write_bytes(b"")
    config = load_config(overrides=[{"psf": {"path": str(psf)}}])
    assert config.psf == PsfFile(path=psf)
    assert config.cube_settings("M84").psf == psf
    moffat = load_config(overrides=[{"psf": {"fwhm": 3.0, "beta": 2.0}}])
    assert moffat.cube_settings("M84").psf == MoffatPsf(fwhm=3.0, beta=2.0)


def test_backends_get_their_settings() -> None:
    config = load_config(
        overrides=[
            {
                "zeropoint": 24.0,
                "galfit": {"timeout": 60, "constraints": {"n": [0.5, 8]}},
                "imfit": {"gain": 1.0, "executable": "/opt/imfit"},
            }
        ]
    )
    galfit = config.backend("galfit", "M84")
    assert isinstance(galfit, GalfitBackend)
    assert (galfit.zeropoint, galfit.timeout, galfit.constraints.n) == (24.0, 60, (0.5, 8))
    imfit = config.backend("imfit", "M84")
    assert isinstance(imfit, ImfitBackend)
    assert (imfit.galaxy, imfit.setup.gain, imfit.executable) == ("M84", 1.0, "/opt/imfit")
    assert imfit.setup.psf == "psf.fits"


def test_modes_and_catalog_initial_conditions() -> None:
    config = load_config(overrides=[{"inout": False, "median_kernel": None}])
    settings = config.cube_settings("M84")
    assert (settings.inout, settings.median_kernel, settings.mode) == (False, None, "original")
    assert settings.initial_guess is None
    catalog = load_config(overrides=[{"initial_conditions": "catalog"}]).cube_settings("M84")
    assert catalog.initial_conditions == "manual"
    assert catalog.initial_guess is not None
    assert (catalog.initial_guess.sersic_re, catalog.initial_guess.pa_deg) == (60, -52)
    with pytest.raises(ConfigError, match="initial_conditions"):
        load_config(overrides=[{"initial_conditions": "file"}])
