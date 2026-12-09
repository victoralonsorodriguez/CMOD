"""Unit tests for the configuration of cmod inject."""

from __future__ import annotations

import pytest

from cmod import catalogs
from cmod.config import ConfigError, dump_config
from cmod.inject import EXTENSIONS, InjectConfig, load_inject_config
from cmod.synthetic.cube import CUBE_EXTENSIONS
from cmod.synthetic.truth import RedshiftRange


def test_defaults_follow_the_design() -> None:
    config = InjectConfig()
    assert config.redshifts == "all" and config.realizations == 1
    assert config.recovery.start == "moments" and config.background.sigma == 0.001
    assert config.on_limit == "inject"
    assert config.recovery.imfit_max_threads == 1
    grid = config.grid("F444W")
    assert grid.image_size == 301 and grid.centre == 151
    assert (grid.pixel_scale, grid.zeropoint) == (0.03, 28.09)  # JWST NIRCam (catalogue)
    psf = config.psf("F444W")
    assert psf.shape[0] % 2 == 1 and psf.sum() == pytest.approx(1.0)
    assert tuple(EXTENSIONS) == CUBE_EXTENSIONS
    assert "recovery:" in dump_config(config)


def test_overrides_and_redshift_ranges() -> None:
    config = load_inject_config(
        overrides=[{"redshifts": {"low": 0.5, "high": 2.0, "step": 0.1}, "workers": 4},
                   {"recovery": {"start": "inout", "inout_first": "isophotes"}}]
    )  # fmt: skip
    assert config.redshift_selection() == RedshiftRange(0.5, 2.0, 0.1)
    assert config.workers == 4 and config.recovery.start == "inout"
    assert load_inject_config(overrides=[{"redshifts": [0.5, 1.0]}]).redshift_selection() == [
        0.5,
        1.0,
    ]


@pytest.mark.parametrize(
    "override",
    [
        {"target": {"image_size": 300}},
        {"realizations": 0},
        {"recovery": {"inout_first": "inout"}},
        {"unknown": 1},
        {"extensions": ["image", "noise"]},
        {"on_limit": "drop"},
        {"background": {"kind": "real"}},
    ],
)
def test_invalid_settings_are_rejected(override: dict[str, object]) -> None:
    with pytest.raises(ConfigError):
        load_inject_config(overrides=[override])


def test_the_target_comes_from_the_telescope_catalogue_per_filter() -> None:
    config = InjectConfig()
    euclid, sdss = config.grid("EucHab"), config.grid("Rve")
    assert (euclid.pixel_scale, euclid.zeropoint) == (0.1, 23.9)
    assert (sdss.pixel_scale, sdss.zeropoint) == (0.396, 22.5)
    # F070W: FWHM 1 px; EucHab: 5 px (0.5" at 0.1"/px)
    assert config.psf("F070W").max() > 10 * config.psf("EucHab").max()
    assert config.noise_sigma("Rve") == config.noise_sigma("F444W") == 0.001  # gaussian


def test_target_values_given_in_the_config_apply_to_every_filter() -> None:
    config = load_inject_config(overrides=[{"target": {"pixel_scale": 0.03, "zeropoint": 28.09,
                                                       "psf_fwhm_arcsec": 0.145}}])  # fmt: skip
    for name in ("EucHab", "Rve", "F070W"):
        grid = config.grid(name)
        assert (grid.pixel_scale, grid.zeropoint) == (0.03, 28.09)
        assert config.psf(name).shape == config.psf("F444W").shape


def test_depth_background_uses_the_surface_brightness_limit() -> None:
    config = load_inject_config(overrides=[{"background": {"kind": "depth"}}])
    target = catalogs.target_info("EucVISab")
    assert config.noise_sigma("EucVISab") == pytest.approx(target.sigma_per_pixel())
    fixed = load_inject_config(overrides=[{"background": {"kind": "depth", "sb_limit": 23.9}}])
    assert fixed.noise_sigma("EucVISab") == pytest.approx(0.1)  # 1 count/arcsec^2, 0.1"/px
