"""Unit tests for cmod.cubes."""

from __future__ import annotations

from pathlib import Path

import pytest

from cmod.cubes import CubeFile, CubeSearchError, filter_name, find_cubes


def _touch(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"")
    return path


@pytest.fixture
def raw(tmp_path: Path) -> Path:
    for name in ("F150W", "EucVISab", "F999W"):  # F999W is not in the catalogue
        _touch(tmp_path / "M84" / f"m84_VBIN018_SL_zSimJ_{name}.fits")
    _touch(tmp_path / "M84" / "continuum.png")
    _touch(tmp_path / "M84" / "notes.fits")
    _touch(tmp_path / "NGC1309" / "n1309_VBIN020_SL_zSimJ_F150W.fits")
    (tmp_path / "NOTAGALAXY").mkdir()
    return tmp_path


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("m84_VBIN018_SL_zSimJ_F150W.fits", "F150W"),
        ("n1309_VBIN020_SL_zSimJ_EucVISab.fits", "EucVISab"),
        ("m84_VBIN018_SL_zSimJ_F150W.fits.gz", None),
        ("psf.fits", None),
    ],
)
def test_filter_name(name: str, expected: str | None) -> None:
    assert filter_name(Path(name)) == expected


def test_all_galaxies_and_filters(raw: Path) -> None:
    cubes = find_cubes(raw)
    assert [(c.galaxy, c.filter) for c in cubes] == [
        ("M84", "EucVISab"),
        ("M84", "F150W"),
        ("NGC1309", "F150W"),
    ]
    assert cubes[1] == CubeFile("M84", "F150W", raw / "M84" / "m84_VBIN018_SL_zSimJ_F150W.fits")


def test_selected_galaxies_and_filters_keep_the_order_given(raw: Path) -> None:
    cubes = find_cubes(raw, ["M84"], ["F150W", "EucVISab"])
    assert [c.filter for c in cubes] == ["F150W", "EucVISab"]


def test_missing_inputs_are_errors(raw: Path, tmp_path: Path) -> None:
    with pytest.raises(CubeSearchError, match="not found"):
        find_cubes(tmp_path / "nowhere")
    with pytest.raises(CubeSearchError, match="IC719"):
        find_cubes(raw, ["M84", "IC719"])
    with pytest.raises(CubeSearchError, match="NGC1309: no cube for EucVISab"):
        find_cubes(raw, ["NGC1309"], ["F150W", "EucVISab"])
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(CubeSearchError, match="no galaxy directories"):
        find_cubes(empty)


def test_two_cubes_of_one_filter_are_an_error(raw: Path) -> None:
    _touch(raw / "M84" / "m84_VBIN099_SL_zSimJ_F150W.fits")
    with pytest.raises(CubeSearchError, match="two cubes for filter F150W"):
        find_cubes(raw, ["M84"])
