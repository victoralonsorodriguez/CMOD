"""Unit tests for cmod.run: whole runs on synthetic cubes, with a fake backend."""

from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest
import yaml
from astropy.io import fits
from synthetic import FAST_ELLIPSE, FakeBackend, psf_file, write_cube

from cmod.config import ConfigError, RunConfig
from cmod.cosmology import kpc_per_arcsec
from cmod.cubes import CubeSearchError
from cmod.results import read_results
from cmod.run import resume, run
from cmod.runtime import Task, TaskOutcome, create_run_dir

CUBE = "m84_VBIN018_SL_zSimJ_{}.fits"


def _config(tmp_path: Path, **kwargs: object) -> RunConfig:
    settings: dict[str, object] = {
        "name": "test",
        "raw_dir": tmp_path / "raw",
        "runs_dir": tmp_path / "runs",
        "galaxies": ["M84"],
        "ellipse": FAST_ELLIPSE,
        "psf": {"path": psf_file(tmp_path)},
    }
    return RunConfig.model_validate(settings | kwargs)


@pytest.fixture
def raw(tmp_path: Path) -> Path:
    (tmp_path / "raw" / "M84").mkdir(parents=True)
    for name in ("F150W", "EucVISab"):
        write_cube(tmp_path / "raw" / "M84" / CUBE.format(name), n_frames=3)
    return tmp_path / "raw"


@pytest.fixture
def fake(monkeypatch: pytest.MonkeyPatch) -> dict[str, FakeBackend]:
    """Replace the real programs by fake backends (one per program and cube, recorded)."""
    made: dict[str, FakeBackend] = {}

    def backend(self: RunConfig, program: str, galaxy: str) -> FakeBackend:
        made[f"{program}{len(made)}"] = instance = FakeBackend(
            name=program, fail_at={1} if program == "imfit" else set()
        )
        return instance

    monkeypatch.setattr(RunConfig, "backend", backend)
    return made


def test_run_writes_the_run_directory(raw: Path, tmp_path: Path, fake: object) -> None:
    config = _config(tmp_path, csv=True)
    report = run(config, argv=["cmod", "run"], now=datetime(2026, 11, 20, 12, 0, 0))

    run_dir = tmp_path / "runs" / "20261120_120000_test"
    assert report.run_dir == run_dir
    assert report.ok
    assert sorted(p.name for p in run_dir.iterdir()) == ["A_fit", "cmod.log"]
    assert report.stage_dir == run_dir / "A_fit"
    assert sorted(p.name for p in report.stage_dir.iterdir()) == [
        "config.yaml",
        "logs",
        "manifest.json",
        "results",
        "work",
    ]  # fmt: skip  (checkpoints removed once results/ is written)
    assert report.results == [
        run_dir / "A_fit" / "results" / "M84.parquet",
        run_dir / "A_fit" / "results" / "M84.csv",
    ]

    # one table per galaxy: 2 filters x 2 programs x 3 frames, the failed frames included
    df = read_results(run_dir / "A_fit" / "results")
    assert len(df) == 12
    assert sorted(set(df["program"])) == ["galfit", "imfit"]
    assert (df[df["program"] == "imfit"]["status"] == "failed").sum() == 2
    # stage A: every frame has the local scale (CMB redshift, default cosmology)
    assert np.allclose(df["kpc_per_arcsec"], kpc_per_arcsec(1348 / 299792.458))

    manifest = json.loads((run_dir / "A_fit" / "manifest.json").read_text())
    assert manifest["status"] == "finished"
    assert manifest["command"] == ["cmod", "run"]
    assert {c["program"]: c["frames_failed"] for c in manifest["cubes"]} == {
        "galfit": 0,
        "imfit": 1,
    }
    assert len(manifest["inputs"]) == 3  # two cubes and the PSF, with md5
    assert all(len(item["md5"]) == 32 for item in manifest["inputs"])
    assert set(manifest["environment"]["packages"]) >= {"numpy", "photutils"}

    saved = yaml.safe_load((run_dir / "A_fit" / "config.yaml").read_text())
    assert RunConfig.model_validate(saved) == config
    run_log = (run_dir / "cmod.log").read_text()
    assert "[4/4]" in run_log
    assert "M84 F150W galfit:      z=0 start (isophotes) x=" in run_log
    assert " DEBUG " not in run_log  # the frame by frame detail is in logs/
    assert "py.warnings" not in run_log  # library warnings too
    assert sorted(p.name for p in (run_dir / "A_fit" / "logs").iterdir()) == [
        "M84_EucVISab_galfit.log",
        "M84_EucVISab_imfit.log",
        "M84_F150W_galfit.log",
        "M84_F150W_imfit.log",
    ]
    cube_log = (run_dir / "A_fit" / "logs" / "M84_F150W_imfit.log").read_text()
    assert "M84 F150W imfit: z=0.10" in cube_log  # DEBUG, one line per frame
    assert "z=0.05 fit failed" in cube_log
    assert "galfit" not in cube_log  # only this cube
    # work directories: kept only where a frame failed (imfit)
    assert sorted(p.name for p in (run_dir / "A_fit" / "work" / "M84" / "F150W").iterdir()) == [
        "imfit"
    ]


def test_missing_cubes_create_nothing(tmp_path: Path) -> None:
    (tmp_path / "raw" / "M84").mkdir(parents=True)
    with pytest.raises(CubeSearchError):
        run(_config(tmp_path, filters=["F150W"]))
    assert not (tmp_path / "runs").exists()


def test_a_failing_cube_does_not_stop_the_run(raw: Path, tmp_path: Path, fake: object) -> None:
    flat = raw / "M84" / CUBE.format("EucVISab")
    header = fits.Header()
    header["CDELT3"] = 0.05
    fits.writeto(flat, np.full((3, 41, 41), 20.0, dtype=np.float32), header=header, overwrite=True)

    report = run(_config(tmp_path, programs=["galfit"]))
    assert not report.ok
    by_filter = {o.filter: o for o in report.outcomes}
    assert by_filter["EucVISab"].status == "failed"
    assert "no initial conditions" in (by_filter["EucVISab"].error or "")
    assert by_filter["F150W"].status == "ok"
    manifest = json.loads((report.run_dir / "A_fit" / "manifest.json").read_text())
    assert manifest["status"] == "finished_with_failures"
    assert len(read_results(report.run_dir / "A_fit" / "results")) == 3  # the good cube only
    # one line in the run log, the traceback only in the cube's own log
    run_log = (report.run_dir / "cmod.log").read_text()
    (line,) = [x for x in run_log.splitlines() if "EucVISab galfit: failed: CubeError" in x]
    assert "traceback in A_fit/logs/M84_EucVISab_galfit.log" in line
    assert "Traceback" not in run_log
    assert (
        "Traceback" in (report.run_dir / "A_fit" / "logs" / "M84_EucVISab_galfit.log").read_text()
    )


def test_parallel_workers_log_to_the_run_log(raw: Path, tmp_path: Path) -> None:
    # Flat cubes fail before any program runs, so the real backends are never called.
    for name in ("F150W", "EucVISab"):
        header = fits.Header()
        header["CDELT3"] = 0.05
        data = np.full((2, 41, 41), 20.0, dtype=np.float32)
        fits.writeto(raw / "M84" / CUBE.format(name), data, header=header, overwrite=True)

    report = run(_config(tmp_path, programs=["galfit"], workers=2))
    assert [o.status for o in report.outcomes] == ["failed", "failed"]
    assert report.results == []
    log = (report.run_dir / "cmod.log").read_text()
    assert "SpawnProcess" in log  # records came from the worker processes
    assert log.count("no initial conditions") >= 2
    for name in ("F150W", "EucVISab"):  # each worker also wrote its cube's log
        cube_log = (report.run_dir / "A_fit" / "logs" / f"M84_{name}_galfit.log").read_text()
        assert f"M84 {name} galfit: failed" in cube_log
        assert "SpawnProcess" in cube_log


def test_run_directories_are_never_reused(tmp_path: Path) -> None:
    when = datetime(2026, 1, 2, 3, 4, 5)
    assert create_run_dir(tmp_path, "a", when).name == "20260102_030405_a"
    with pytest.raises(FileExistsError):
        create_run_dir(tmp_path, "a", when)


def test_interrupted_run_keeps_the_checkpoints(
    raw: Path, tmp_path: Path, fake: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    import cmod.run as run_module

    real = run_module.run_task
    calls: list[str] = []

    def stop_after_one(
        task: run_module.CubeTask, config: RunConfig, on_frame: object = None
    ) -> run_module.CubeOutcome:
        if calls:
            raise KeyboardInterrupt
        calls.append(task.label)
        return real(task, config)

    monkeypatch.setattr(run_module, "run_task", stop_after_one)
    with pytest.raises(KeyboardInterrupt):
        run(_config(tmp_path, programs=["galfit"]))
    (run_dir,) = (tmp_path / "runs").iterdir()
    assert [p.name for p in (run_dir / "A_fit" / "checkpoints").iterdir()] == [
        "M84_EucVISab_galfit.parquet"
    ]
    assert not (run_dir / "A_fit" / "results").exists()
    manifest = json.loads((run_dir / "A_fit" / "manifest.json").read_text())
    assert manifest["status"] == "interrupted"

    # --resume: the finished cube is kept, the other runs, the results are written
    # what a cube interrupted halfway leaves in its work directory
    leftover = run_dir / "A_fit" / "work" / "M84" / "F150W" / "galfit" / "z0.05" / "fit.log"
    leftover.parent.mkdir(parents=True)
    leftover.write_text("interrupted")
    monkeypatch.setattr(run_module, "run_task", real)
    report = resume(run_dir, workers=1)
    assert report.ok and report.run_dir == run_dir
    df = read_results(run_dir / "A_fit" / "results")
    assert sorted(set(df["filter"])) == ["EucVISab", "F150W"]
    assert not (run_dir / "A_fit" / "checkpoints").exists()
    manifest = json.loads((run_dir / "A_fit" / "manifest.json").read_text())
    assert manifest["status"] == "finished"
    assert [c["filter"] for c in manifest["cubes"]] == ["EucVISab", "F150W"]
    (resumed,) = manifest["resumed"]
    assert (resumed["kept"], resumed["pending"]) == (1, 1)
    assert "resuming" in (run_dir / "cmod.log").read_text()
    with pytest.raises(ConfigError, match="already finished"):
        resume(run_dir)
    with pytest.raises(ConfigError, match="has no stage A"):
        resume(tmp_path)


@dataclass
class RecordingProgress:
    """Stands in for the progress bars: records the events of a run."""

    planned: dict[str, int] = field(default_factory=dict)
    updates: list[tuple[str, int, int]] = field(default_factory=list)
    finished: list[str] = field(default_factory=list)
    stages: list[str] = field(default_factory=list)

    def stage(self, name: str, title: str) -> None:
        self.stages.append(name)

    def start(self, tasks: Sequence[Task]) -> None:
        self.planned = {task.label: task.frames for task in tasks}

    def update(self, label: str, done: int, total: int, z: float) -> None:
        self.updates.append((label, done, total))

    def finish(self, outcome: TaskOutcome) -> None:
        self.finished.append(outcome.label)


def test_run_reports_the_progress_of_every_cube(raw: Path, tmp_path: Path, fake: object) -> None:
    progress = RecordingProgress()
    run(_config(tmp_path, max_frames=2), progress=progress)

    labels = ["M84 EucVISab galfit", "M84 EucVISab imfit", "M84 F150W galfit", "M84 F150W imfit"]
    assert progress.planned == dict.fromkeys(labels, 2)  # max_frames of the 3 in each cube
    for label in labels:  # before the first frame, then after every frame (failed ones too)
        assert [(d, t) for lb, d, t in progress.updates if lb == label] == [(0, 2), (1, 2), (2, 2)]
    assert sorted(progress.finished) == labels
    assert progress.stages == ["A"]


def test_parallel_workers_send_their_progress(raw: Path, tmp_path: Path) -> None:
    # Flat cubes fail at the initial conditions: one event per cube, then finish.
    for name in ("F150W", "EucVISab"):
        header = fits.Header()
        header["CDELT3"] = 0.05
        data = np.full((2, 41, 41), 20.0, dtype=np.float32)
        fits.writeto(raw / "M84" / CUBE.format(name), data, header=header, overwrite=True)

    progress = RecordingProgress()
    run(_config(tmp_path, programs=["galfit"], workers=2), progress=progress)
    assert sorted(progress.updates) == [("M84 EucVISab galfit", 0, 2), ("M84 F150W galfit", 0, 2)]
    assert sorted(progress.finished) == ["M84 EucVISab galfit", "M84 F150W galfit"]
