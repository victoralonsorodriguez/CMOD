"""Unit tests for cmod.runtime (run infrastructure shared by the commands)."""

from __future__ import annotations

import json
import logging
import warnings
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

import pytest

from cmod.runtime import (
    Manifest,
    ProgressCallback,
    Task,
    TaskOutcome,
    WorkerDied,
    execute,
    manifest_header,
    run_logging,
)

logger = logging.getLogger("cmod.test_runtime")


@dataclass(frozen=True)
class Job:
    label: str
    frames: int
    log: Path


@dataclass(frozen=True)
class Done:
    label: str
    total: int


def count(job: Job, on_progress: ProgressCallback | None) -> Done:
    """A task that logs and reports one step per frame (module level: picklable)."""
    logger.info("%s: starting", job.label)
    for step in range(1, job.frames + 1):
        logger.debug("%s: step %d", job.label, step)
        if on_progress is not None:
            on_progress(step, job.frames, 0.05 * step)
    return Done(job.label, job.frames)


@dataclass
class Recorder:
    started: list[str] = field(default_factory=list)
    updates: list[tuple[str, int, int]] = field(default_factory=list)
    finished: list[str] = field(default_factory=list)

    def stage(self, name: str, title: str) -> None:
        pass

    def start(self, tasks: Sequence[Task]) -> None:
        self.started = [t.label for t in tasks]

    def update(self, label: str, done: int, total: int, z: float) -> None:
        self.updates.append((label, done, total))

    def finish(self, outcome: TaskOutcome) -> None:
        self.finished.append(outcome.label)


@pytest.mark.parametrize("workers", [1, 2])
def test_execute_runs_every_task_with_its_own_log(tmp_path: Path, workers: int) -> None:
    jobs = [Job(f"job{k}", k + 2, tmp_path / "logs" / f"job{k}.log") for k in range(3)]
    done: list[Done] = []
    recorder = Recorder()
    with run_logging(tmp_path):
        execute(jobs, count, workers, done.append, recorder)

    assert sorted(d.label for d in done) == ["job0", "job1", "job2"]
    assert recorder.started == ["job0", "job1", "job2"]
    for job in jobs:
        steps = [(d, t) for label, d, t in recorder.updates if label == job.label]
        assert steps == [(k, job.frames) for k in range(1, job.frames + 1)]
        text = job.log.read_text()
        assert f"{job.label}: step {job.frames}" in text  # DEBUG in the task log
        assert all(other.label not in text for other in jobs if other is not job)
    run_log = (tmp_path / "cmod.log").read_text()
    assert run_log.count(": starting") == 3  # INFO of every task in the run log
    assert "step" not in run_log  # DEBUG stays in the task logs
    if workers == 2:
        assert "SpawnProcess" in run_log


def test_run_logging_keeps_library_warnings_out_of_the_run_log(tmp_path: Path) -> None:
    with run_logging(tmp_path):
        warnings.warn("noisy library warning", RuntimeWarning, stacklevel=1)
        logger.info("useful message")
    text = (tmp_path / "cmod.log").read_text()
    assert "useful message" in text
    assert "noisy library warning" not in text


def test_manifest_is_rewritten_as_it_changes(tmp_path: Path) -> None:
    manifest = Manifest(tmp_path / "manifest.json", {**manifest_header(["cmod", "x"], {})})
    content = json.loads((tmp_path / "manifest.json").read_text())
    assert content["command"] == ["cmod", "x"]
    assert content["status"] == "running"
    assert {"cmod_version", "git_commit", "git_dirty", "environment"} <= content.keys()
    manifest.update(status="finished")
    assert json.loads((tmp_path / "manifest.json").read_text())["status"] == "finished"
    assert not (tmp_path / "manifest.tmp").exists()


def die_sometimes(job: Job, on_progress: ProgressCallback | None) -> Done:
    """Kills its own process: ``die`` always, ``once`` the first time (a marker file)."""
    import os
    import signal
    import time

    logger.info("%s: starting", job.label)
    marker = job.log.with_suffix(".died")
    if job.label.startswith("die") or (job.label.startswith("once") and not marker.exists()):
        marker.touch()
        time.sleep(0.2)  # let the other workers start their tasks
        os.kill(os.getpid(), signal.SIGKILL)
    time.sleep(0.05)
    return Done(job.label, job.frames)


def test_a_dying_worker_does_not_stop_the_run(tmp_path: Path) -> None:
    """A killed worker is logged, the unfinished tasks run in a new pool, and a task that
    kills every process it runs in ends as failed."""
    jobs = [Job(name, 1, tmp_path / f"{name}.log")
            for name in ("a", "b", "once", "c", "d", "die", "e")]  # fmt: skip
    done: list[Done] = []
    crashed: list[str] = []

    def on_crash(job: Job, message: str) -> Done:
        crashed.append(f"{job.label}: {message}")
        return Done(job.label, -1)

    with run_logging(tmp_path):
        execute(jobs, die_sometimes, 3, done.append, on_crash=on_crash)
    assert sorted(d.label for d in done) == sorted(j.label for j in jobs)
    assert [d.label for d in done if d.total == -1] == ["die"]
    assert crashed == ["die: its worker process died 3 times"]
    run_log = (tmp_path / "cmod.log").read_text()
    assert "a worker process died (pid" in run_log and "signal 9" in run_log
    assert "die: failed: its worker process died 3 times" in run_log


def test_a_dying_worker_without_a_crash_outcome_stops_the_run(tmp_path: Path) -> None:
    jobs = [Job(name, 1, tmp_path / f"{name}.log") for name in ("a", "die")]
    with pytest.raises(WorkerDied, match="die: its worker process died"):
        execute(jobs, die_sometimes, 2, lambda done: None)
