"""Unit tests for cmod.provenance."""

from __future__ import annotations

import os
from pathlib import Path

import cmod
from cmod import provenance


def test_file_info_has_size_and_utc_date(tmp_path: Path) -> None:
    path = tmp_path / "cube.fits"
    path.write_bytes(b"x" * 2880)
    os.utime(path, (0, 86400))  # 1970-01-02T00:00:00Z
    assert provenance.file_info(path) == {
        "path": str(path),
        "bytes": 2880,
        "modified_utc": "1970-01-02T00:00:00+00:00",
    }


def test_git_state_outside_a_checkout_is_unknown(tmp_path: Path) -> None:
    assert provenance.git_state(tmp_path) == (None, None)


def test_git_state_of_the_package_checkout() -> None:
    commit, dirty = provenance.git_state()
    assert commit is None or len(commit) == 40
    assert dirty in (None, True, False)


def test_provenance_lists_inputs_sorted(tmp_path: Path) -> None:
    b, a = tmp_path / "b.fits", tmp_path / "a.fits"
    b.write_bytes(b"bb")
    a.write_bytes(b"a")
    meta = provenance.provenance([b, a])
    assert meta["cmod_version"] == cmod.__version__
    inputs = meta["inputs"]
    assert isinstance(inputs, list)
    assert [entry["bytes"] for entry in inputs] == [1, 2]
    assert str(meta["created_utc"]).endswith("+00:00")
