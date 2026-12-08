"""Shared fixtures and automatic skipping of tests that need external resources."""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = Path(os.environ.get("CMOD_DATA_DIR", REPO_ROOT / "data"))
ORACLE_DIR = DATA_DIR / "oracle"
RAW_DIR = DATA_DIR / "raw"


def pytest_addoption(parser: pytest.Parser) -> None:
    """Add ``--run-slow`` (tests marked ``slow`` are skipped by default)."""
    parser.addoption(
        "--run-slow", action="store_true", default=False, help="also run tests marked slow"
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    """Skip ``slow`` tests unless ``--run-slow``, and ``galfit``/``imfit``/``oracle`` tests
    when the resource is missing."""
    missing = {
        "slow": not config.getoption("--run-slow"),
        "galfit": shutil.which("galfit") is None,
        "imfit": shutil.which("imfit") is None,
        "oracle": not (ORACLE_DIR.is_dir() and RAW_DIR.is_dir()),
    }
    reasons = {
        "slow": "slow test (run with --run-slow)",
        "galfit": "GALFIT binary not on PATH",
        "imfit": "imfit binary not on PATH",
        "oracle": f"oracle data or raw cubes not found in {DATA_DIR}",
    }
    for item in items:
        for marker, is_missing in missing.items():
            if is_missing and marker in item.keywords:
                item.add_marker(pytest.mark.skip(reason=reasons[marker]))


@pytest.fixture(scope="session")
def oracle_dir() -> Path:
    """Root of the legacy reference runs (git-ignored, local only)."""
    return ORACLE_DIR


@pytest.fixture(scope="session")
def raw_dir() -> Path:
    """Root of the input cubes, ``raw/<survey>/<GAL>/`` (git-ignored, local only)."""
    return RAW_DIR
