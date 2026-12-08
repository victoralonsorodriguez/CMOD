"""Unit tests for scripts/reproduce_legacy.py (no legacy run, no binaries)."""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import pytest
import reproduce_legacy as rl


def _touch(path: Path, content: bytes = b"x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    return path


def test_md5sum_matches_hashlib(tmp_path: Path) -> None:
    data = b"cmod" * 1000
    path = _touch(tmp_path / "f.bin", data)
    assert rl.md5sum(path, chunk_size=7) == hashlib.md5(data).hexdigest()


def test_find_cubes_returns_one_cube_per_filter_in_order(tmp_path: Path) -> None:
    f150 = _touch(tmp_path / "m84_VBIN018_SL_zSimJ_F150W.fits")
    vis = _touch(tmp_path / "m84_VBIN018_SL_zSimJ_EucVISab.fits")
    _touch(tmp_path / "m84_VBIN018_SL_zSimJ_F200W.fits")
    assert rl.find_cubes(tmp_path, ["EucVISab", "F150W"]) == [vis, f150]


def test_find_cubes_does_not_confuse_prefix_filters(tmp_path: Path) -> None:
    # "F150W" must not match a hypothetical "F150W2" cube, nor "VISab" match "EucVISab".
    _touch(tmp_path / "g_zSimJ_F150W2.fits")
    _touch(tmp_path / "g_zSimJ_EucVISab.fits")
    with pytest.raises(FileNotFoundError):
        rl.find_cubes(tmp_path, ["F150W"])
    with pytest.raises(FileNotFoundError):
        rl.find_cubes(tmp_path, ["VISab"])


def test_build_tree_copies_code_and_cubes_without_touching_sources(tmp_path: Path) -> None:
    legacy = tmp_path / "legacy"
    _touch(legacy / "py_analysis.py", b"print('hi')\n")
    _touch(legacy / "__pycache__" / "py_analysis.cpython-310.pyc")
    cube = _touch(tmp_path / "raw" / "m84_zSimJ_F150W.fits", b"cube")

    tree = rl.build_tree(tmp_path / "run" / "galfit", legacy, "M84", [cube])

    assert (tree.code_dir / "py_analysis.py").read_bytes() == b"print('hi')\n"
    assert not (tree.code_dir / "__pycache__").exists()
    assert tree.cubes_dir == tree.root / "M84" / "M84_original_fits"
    assert (tree.cubes_dir / cube.name).read_bytes() == b"cube"
    # The legacy code walks `..` from code/ and finds <GAL>_original_fits there.
    assert tree.cubes_dir.parent.parent == tree.code_dir.parent
    assert cube.read_bytes() == b"cube"
    assert sorted(p.name for p in legacy.rglob("*")) == [
        "__pycache__",
        "py_analysis.cpython-310.pyc",
        "py_analysis.py",
    ]


def test_build_tree_refuses_to_overwrite(tmp_path: Path) -> None:
    (tmp_path / "run").mkdir()
    with pytest.raises(FileExistsError):
        rl.build_tree(tmp_path / "run", tmp_path, "M84", [])


@pytest.mark.parametrize(
    ("program", "frames", "flag", "range_"),
    [("galfit", None, "0", "0"), ("imfit", 6, "1", "6")],
)
def test_legacy_command_flags(
    program: rl.Program, frames: int | None, flag: str, range_: str
) -> None:
    cmd = rl.legacy_command(Path("/venv/bin/python"), program, frames)
    assert cmd[:2] == ["/venv/bin/python", "py_analysis.py"]
    opts = dict(zip(cmd[2::2], cmd[3::2], strict=True))
    assert opts == {"-ap": flag, "-am": "3", "-ar": range_, "-psf": "0", "-ic": "0"}


@pytest.mark.parametrize("frames", [0, -3])
def test_legacy_command_rejects_non_positive_frames(frames: int) -> None:
    with pytest.raises(ValueError, match="frames"):
        rl.legacy_command(Path("python"), "galfit", frames)


def test_legacy_env_puts_tools_then_venv_first(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("PATH", "/usr/bin")
    monkeypatch.setenv("VIRTUAL_ENV", "/somewhere/.venv")
    env = rl.legacy_env(Path("/v/bin/python"), Path("/tools"))
    assert env["PATH"].split(":")[:3] == ["/tools", "/v/bin", "/usr/bin"]
    assert env["MPLBACKEND"] == "Agg"
    assert "VIRTUAL_ENV" not in env


def test_find_analysis_dir_and_count_rows(tmp_path: Path) -> None:
    analysis = tmp_path / "M84_analysis_V01_Galfit"
    _touch(analysis / f"{analysis.name}_csv" / "a_Galfit.csv", b"z,X\n0.0,1\n0.05,2\n")
    _touch(analysis / f"{analysis.name}_csv" / "b_Galfit.csv", b"z,X\n")
    (tmp_path / "M84_analysis_V02_Imfit").mkdir()

    found = rl.find_analysis_dir(tmp_path, "M84", "galfit")
    assert found == analysis
    assert rl.count_csv_rows(analysis) == {"a_Galfit.csv": 2, "b_Galfit.csv": 0}
    assert rl.find_analysis_dir(tmp_path, "IC719", "galfit") is None


def test_tool_version_returns_first_line_or_none() -> None:
    cmd = [sys.executable, "-c", "print(); print('Tool 1.2'); print('more')"]
    assert rl.tool_version(cmd) == "Tool 1.2"
    assert rl.tool_version(["/nonexistent/tool", "--version"]) is None


def test_main_fails_cleanly_without_legacy_python(tmp_path: Path) -> None:
    assert rl.main(["--python", str(tmp_path / "missing")]) == 2
