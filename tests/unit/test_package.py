"""Smoke test: the package imports and exposes a version."""

import cmod


def test_version_is_a_string() -> None:
    assert isinstance(cmod.__version__, str)
    assert cmod.__version__
