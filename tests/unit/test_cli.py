"""Unit tests for the ``cmod`` command line."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from synthetic import FAST_ELLIPSE, FakeBackend, psf_file, write_cube

from cmod.cli import EXIT_FAILED_CUBES, EXIT_OK, EXIT_USAGE, main
from cmod.config import RunConfig, dump_config


def _printed_config(capsys: pytest.CaptureFixture[str]) -> dict[str, object]:
    data = yaml.safe_load(capsys.readouterr().out)
    assert isinstance(data, dict)
    return data


def test_config_defaults(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["config", "--defaults"]) == EXIT_OK
    assert capsys.readouterr().out == dump_config(RunConfig())


def test_config_applies_files_overrides_and_shortcuts(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    run_yaml = tmp_path / "run.yaml"
    run_yaml.write_text("name: from_file\nworkers: 2\nellipse: {sma: 40}\n")
    argv = ["config", str(run_yaml), "--set", "ellipse.step=0.05", "--workers", "3",
            "--galaxies", "M84", "--filters", "F150W", "--max-frames", "5", "--csv"]  # fmt: skip
    assert main(argv) == EXIT_OK
    data = _printed_config(capsys)
    assert (data["name"], data["workers"], data["max_frames"], data["csv"]) == (
        "from_file", 3, 5, True,
    )  # fmt: skip
    assert data["galaxies"] == ["M84"]
    assert data["ellipse"]["sma"] == 40  # type: ignore[index]
    assert data["ellipse"]["step"] == 0.05  # type: ignore[index]


def test_bad_configuration_exits_with_usage_error(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["config", "--set", "galaxies=[M999]"]) == EXIT_USAGE
    assert "unknown galaxy" in capsys.readouterr().err
    assert main(["run", "--set", "elipse.sma=3", "--dry-run"]) == EXIT_USAGE


def test_dry_run_lists_the_cubes_and_runs_nothing(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    (tmp_path / "raw" / "M84").mkdir(parents=True)
    write_cube(tmp_path / "raw" / "M84" / "m84_VBIN018_SL_zSimJ_F150W.fits")
    argv = ["run", "--raw-dir", str(tmp_path / "raw"), "--runs-dir", str(tmp_path / "runs"),
            "--galaxies", "M84", "--dry-run"]  # fmt: skip
    assert main(argv) == EXIT_OK
    assert "1 cubes x 2 programs = 2 tasks" in caplog.text
    assert not (tmp_path / "runs").exists()


def test_missing_cubes_exit_with_usage_error(tmp_path: Path) -> None:
    argv = ["run", "--raw-dir", str(tmp_path / "nowhere"), "--galaxies", "M84"]
    assert main(argv) == EXIT_USAGE


def test_run_returns_failure_when_a_cube_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw = tmp_path / "raw" / "M84"
    raw.mkdir(parents=True)
    write_cube(raw / "m84_VBIN018_SL_zSimJ_F150W.fits", n_frames=2)
    monkeypatch.setattr(RunConfig, "backend", lambda self, program, galaxy: FakeBackend())
    psf = psf_file(tmp_path)
    common = ["run", "--raw-dir", str(tmp_path / "raw"), "--runs-dir", str(tmp_path / "runs"),
              "--galaxies", "M84", "--programs", "galfit", "--set", f"psf.path={psf}",
              "--set", f"ellipse={dump_ellipse()}"]  # fmt: skip
    assert main([*common, "--name", "good"]) == EXIT_OK
    (raw / "m84_VBIN018_SL_zSimJ_F150W.fits").write_bytes(b"not a fits file")
    assert main([*common, "--name", "bad"]) == EXIT_FAILED_CUBES
    assert len(list((tmp_path / "runs").iterdir())) == 2


def dump_ellipse() -> str:
    """The fast isophote settings as an inline YAML mapping for ``--set``."""
    data = RunConfig(ellipse=FAST_ELLIPSE).model_dump(mode="json")["ellipse"]
    return yaml.safe_dump(data, default_flow_style=True).strip()


def test_resume_takes_only_the_run_and_the_workers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import json

    raw = tmp_path / "raw" / "M84"
    raw.mkdir(parents=True)
    write_cube(raw / "m84_VBIN018_SL_zSimJ_F150W.fits", n_frames=2)
    monkeypatch.setattr(RunConfig, "backend", lambda self, program, galaxy: FakeBackend())
    psf = psf_file(tmp_path)
    argv = ["run", "--raw-dir", str(tmp_path / "raw"), "--runs-dir", str(tmp_path / "runs"),
            "--galaxies", "M84", "--programs", "galfit", "--set", f"psf.path={psf}",
            "--set", f"ellipse={dump_ellipse()}"]  # fmt: skip
    assert main(argv) == EXIT_OK
    (run_dir,) = (tmp_path / "runs").iterdir()
    assert main(["run", "--resume", str(run_dir)]) == EXIT_USAGE  # already finished
    manifest = run_dir / "A" / "manifest.json"
    content = json.loads(manifest.read_text())
    manifest.write_text(json.dumps({**content, "status": "interrupted"}))
    (run_dir / "A" / "results").rename(run_dir / "A" / "old_results")
    assert main(["run", "--resume", str(run_dir), "--galaxies", "M84"]) == EXIT_USAGE
    assert main(["run", "--resume", str(run_dir), "--workers", "1"]) == EXIT_OK
    assert (run_dir / "A" / "results" / "M84.parquet").is_file()
    assert json.loads(manifest.read_text())["status"] == "finished"
