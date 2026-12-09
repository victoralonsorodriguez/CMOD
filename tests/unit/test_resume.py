"""Resuming an interrupted stage B or C (stage A: tests/unit/test_run.py)."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest

import cmod.recover_run as recover_run
import cmod.synthetic_run as synthetic_run
from cmod.cli import EXIT_OK, EXIT_USAGE, main
from cmod.config import ConfigError, RunConfig, dump_config
from cmod.stages import StageOutcome
from cmod.synthetic.cube import SyntheticCube, cube_name, write_cube


def _stage_a_run(path: Path) -> Path:
    """A run with a finished stage A of IC719 F444W, galfit and imfit, two frames."""
    a_dir = path / "A_fit"
    (a_dir / "results").mkdir(parents=True)
    (a_dir / "config.yaml").write_text(dump_config(RunConfig(galaxies=["IC719"])))
    (a_dir / "manifest.json").write_text(json.dumps({"status": "finished"}))
    rows = [
        {"galaxy": "IC719", "filter": "F444W", "program": program, "stage": "A", "z": z,
         "status": "ok", "suspect": "", "r_e": 40.0, "r_e_arcsec": 8.0, "r_e_kpc": 1.2,
         "n": 1.8, "axis_ratio": 0.5, "ellipticity": 0.5, "pa_deg": 40.0,
         "magnitude": 11.0 if program == "galfit" else math.nan,
         "i_e": math.nan if program == "galfit" else 90.0}
        for program in ("galfit", "imfit")
        for z in (0.0, 0.5)
    ]  # fmt: skip
    pd.DataFrame(rows).to_parquet(a_dir / "results" / "IC719.parquet")
    return path


def _cube(program: str, realization: int) -> SyntheticCube:
    shape = (1, 5, 5)
    return SyntheticCube(
        image=np.zeros(shape), sigma=np.ones(shape), redshifts=[0.5], seeds=[realization],
        meta={"GALAXY": "IC719", "FILTER": "F444W", "PROGRAM": program, "REALIZ": realization,
              "PIXSCALE": 0.03, "MAGZP": 28.09},
    )  # fmt: skip


def _recording(real: Any, stop_after: int | None = None) -> tuple[Any, list[str]]:
    """``real`` that records the labels of its tasks and, after ``stop_after`` of them, raises
    KeyboardInterrupt (a stage interrupted by the user)."""
    calls: list[str] = []

    def call(task: Any, *args: Any, **kwargs: Any) -> Any:
        if stop_after is not None and len(calls) >= stop_after:
            raise KeyboardInterrupt
        calls.append(task.label)
        return real(task, *args, **kwargs)

    return call, calls


def _manifest(stage_dir: Path) -> dict[str, Any]:
    return dict(json.loads((stage_dir / "manifest.json").read_text()))


def test_stage_b_resumes_the_tasks_without_all_their_cubes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    run = _stage_a_run(tmp_path / "run")
    monkeypatch.setattr(synthetic_run, "build_cubes", lambda rows, grid, psf, background,
                        program, realizations, *a, **k: [_cube(program, r)
                                                         for r in range(realizations)])  # fmt: skip
    config = synthetic_run.load_synthetic_config(
        overrides=[{"realizations": 2, "redshifts": [0.5], "workers": 1}]
    )
    real = synthetic_run._build
    build, calls = _recording(real, stop_after=1)
    monkeypatch.setattr(synthetic_run, "_build", build)
    with pytest.raises(KeyboardInterrupt):
        synthetic_run.synthetic(run, config)
    b = run / "B_synthetic"
    assert calls == ["B IC719 F444W galfit"]
    assert _manifest(b)["status"] == "interrupted"
    # a task whose cubes are not all there runs again
    (b / "synthetic" / cube_name("IC719", "F444W", "galfit", 1)).unlink()
    write_cube(b / "synthetic" / cube_name("IC719", "F444W", "imfit", 0), _cube("imfit", 0),
               ["image", "sigma"])  # fmt: skip

    build, calls = _recording(real)
    monkeypatch.setattr(synthetic_run, "_build", build)
    with pytest.raises(ConfigError, match="no stage B"):
        synthetic_run.resume(tmp_path)
    report = synthetic_run.resume(run, workers=1)
    assert report.ok and calls == ["B IC719 F444W galfit", "B IC719 F444W imfit"]
    manifest = _manifest(b)
    assert manifest["status"] == "finished" and len(manifest["tasks"]) == 2
    assert [r["pending"] for r in manifest["resumed"]] == [2]
    assert len(list((b / "synthetic").glob("IC719_*_r0[01].fits"))) == 4
    assert not list((b / "synthetic").glob("*.part"))

    # once finished it is not resumed again; a later resume keeps every finished task
    with pytest.raises(ConfigError, match="already finished"):
        synthetic_run.resume(run)
    manifest["status"] = "interrupted"
    (b / "manifest.json").write_text(json.dumps(manifest))
    build, calls = _recording(real)
    monkeypatch.setattr(synthetic_run, "_build", build)
    assert synthetic_run.resume(run).ok and calls == []
    assert [r["kept"] for r in _manifest(b)["resumed"]] == [0, 2]


def test_stage_b_resume_needs_the_same_stage_a_results(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    run = _stage_a_run(tmp_path / "run")
    monkeypatch.setattr(synthetic_run, "_build", _recording(lambda t, *a, **k: 0, 0)[0])
    with pytest.raises(KeyboardInterrupt):
        synthetic_run.synthetic(run, synthetic_run.load_synthetic_config())
    table = run / "A_fit" / "results" / "IC719.parquet"
    pd.read_parquet(table).assign(n=2.5).to_parquet(table)
    with pytest.raises(ConfigError, match="stage-A results of IC719 changed"):
        synthetic_run.resume(run)


def _stage_b_run(path: Path) -> Path:
    """A run with a finished stage B: IC719 F444W, galfit and imfit, two realizations."""
    b = path / "B_synthetic"
    for program in ("galfit", "imfit"):
        for realization in (0, 1):
            write_cube(b / "synthetic" / cube_name("IC719", "F444W", program, realization),
                       _cube(program, realization), ["image", "sigma"])  # fmt: skip
    (b / "config.yaml").write_text("{}\n")
    (b / "manifest.json").write_text(json.dumps({"status": "finished", "git_commit": "x"}))
    return path


def _fake_recover(task: Any, on_progress: Any, *, config: Any) -> StageOutcome:
    task.table.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"filter": [task.filter], "program": [task.program],
                  "realization": [task.realization], "z": [0.5],
                  "status": ["ok"]}).to_parquet(task.table)  # fmt: skip
    return StageOutcome(task.label, "ok", 1, 0, 0.0, None)


def test_stage_c_resumes_the_cubes_without_a_checkpoint(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    run = _stage_b_run(tmp_path / "run")
    config = recover_run.load_recover_config(overrides=[{"workers": 1}])
    recover, calls = _recording(_fake_recover, stop_after=3)
    monkeypatch.setattr(recover_run, "_recover", recover)
    with pytest.raises(KeyboardInterrupt):
        recover_run.recover(run, config)
    c = run / "C_recovery"
    assert len(calls) == 3 and _manifest(c)["status"] == "interrupted"
    assert len(list((c / "checkpoints").iterdir())) == 3

    leftover = c / "work" / "IC719" / "F444W" / "imfit" / "r01" / "z0.50" / "fit.log"
    leftover.parent.mkdir(parents=True)
    leftover.write_text("interrupted")
    recover, calls = _recording(_fake_recover)
    monkeypatch.setattr(recover_run, "_recover", recover)
    report = recover_run.resume(run, workers=1)
    assert report.ok and calls == ["C IC719 F444W imfit r01"]
    manifest = _manifest(c)
    assert manifest["status"] == "finished" and len(manifest["tasks"]) == 4
    assert [(r["kept"], r["pending"]) for r in manifest["resumed"]] == [(3, 1)]
    assert len(pd.read_parquet(c / "results" / "IC719.parquet")) == 4
    assert not (c / "checkpoints").exists() and not leftover.exists()
    with pytest.raises(ConfigError, match="already finished"):
        recover_run.resume(run)


def test_stage_c_resume_needs_the_same_stage_b(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    run = _stage_b_run(tmp_path / "run")
    recover, _ = _recording(_fake_recover, stop_after=0)
    monkeypatch.setattr(recover_run, "_recover", recover)
    with pytest.raises(KeyboardInterrupt):
        recover_run.recover(run, recover_run.load_recover_config(overrides=[{"workers": 1}]))
    (run / "B_synthetic" / "manifest.json").write_text(json.dumps({"status": "finished"}))
    with pytest.raises(ConfigError, match=r"stage B of .* changed"):
        recover_run.resume(run)


def test_cli_resume_of_stages_b_and_c(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[tuple[str, Path, int | None]] = []

    def fake(stage: str) -> Any:
        def resume(run_dir: Path, argv: Any = None, progress: Any = None,
                   workers: int | None = None) -> Any:  # fmt: skip
            calls.append((stage, run_dir, workers))
            return type("Report", (), {"ok": True})()

        return resume

    monkeypatch.setattr(synthetic_run, "resume", fake("B"))
    monkeypatch.setattr(recover_run, "resume", fake("C"))
    run = tmp_path / "run"
    assert main(["synthetic", str(run), "--resume", "--workers", "3"]) == EXIT_OK
    assert main(["recover", str(run), "--resume"]) == EXIT_OK
    assert calls == [("B", run, 3), ("C", run, None)]
    # a stage that started keeps its own configuration
    for extra in (["cfg.yaml"], ["--set", "seed=2"], ["--galaxies", "M84"], ["--new-run"],
                  ["--start", "inout"]):  # fmt: skip
        command = "recover" if "--start" in extra else "synthetic"
        assert main([command, str(run), "--resume", *extra]) == EXIT_USAGE

    # cmod run --resume: an interrupted stage resumes, a missing one starts
    calls.clear()
    for name, status in (("A_fit", "finished"), ("B_synthetic", "interrupted")):
        (run / name).mkdir(parents=True)
        (run / name / "config.yaml").write_text("{}\n")
        (run / name / "manifest.json").write_text(json.dumps({"status": status}))
    started: list[str] = []

    def start_c(*args: Any, **kwargs: Any) -> bool:
        started.append("C")
        return True

    monkeypatch.setattr("cmod.cli._run_recover", start_c)
    assert main(["run", "--resume", str(run), "--workers", "2"]) == EXIT_OK
    assert calls == [("B", run, 2)] and started == ["C"]
