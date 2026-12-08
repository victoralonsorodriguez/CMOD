"""Unit tests for the configuration of cmod inject."""

from __future__ import annotations

import pytest

from cmod.config import ConfigError, dump_config
from cmod.inject import EXTENSIONS, InjectConfig, load_inject_config
from cmod.synthetic.cube import CUBE_EXTENSIONS
from cmod.synthetic.truth import RedshiftRange


def test_defaults_follow_the_design() -> None:
    config = InjectConfig()
    assert config.redshifts == "all" and config.realizations == 1
    assert config.recovery.start == "moments" and config.background.sigma == 0.001
    assert config.grid().image_size == 301 and config.grid().centre == 151
    psf = config.psf()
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
    ],
)
def test_invalid_settings_are_rejected(override: dict[str, object]) -> None:
    with pytest.raises(ConfigError):
        load_inject_config(overrides=[override])
