"""The three stages of CMOD and where each one lives in a run directory.

A run directory ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/`` holds the run log ``cmod.log`` and one
subdirectory per stage that ran in it::

    A_fit/         stage A, cmod fit: Sérsic fits of the MUSE cubes (:mod:`cmod.run`)
    B_synthetic/   stage B, cmod synthetic: truth tables and synthetic cubes
                   (:mod:`cmod.synthetic_run`)
    C_recovery/    stage C, cmod recover: refit of the synthetic cubes (:mod:`cmod.recover_run`)

Each stage reads the previous one from a run directory and writes its own subdirectory, by
default into that same run.
"""

from __future__ import annotations

import json
import logging
import shutil
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Literal

from cmod.config import ConfigError
from cmod.runtime import Manifest, RunProgress, create_run_dir, utc_now

__all__ = [
    "FINISHED",
    "STAGES",
    "STAGE_DIRS",
    "Stage",
    "StageOutcome",
    "StageReport",
    "clear_workdirs",
    "input_dir",
    "kept_outcomes",
    "output_dir",
    "resumable",
    "run_root",
    "target_dir",
]

logger = logging.getLogger(__name__)

Stage = Literal["A", "B", "C"]
STAGES: tuple[Stage, ...] = ("A", "B", "C")
STAGE_DIRS: dict[Stage, str] = {"A": "A_fit", "B": "B_synthetic", "C": "C_recovery"}
"""Subdirectory of a run with the outputs of each stage."""
FINISHED = ("finished", "finished_with_failures")
"""Manifest statuses of a stage that ran to the end."""


def output_dir(run_dir: Path, stage: Stage) -> Path:
    """Where a stage writes its outputs in ``run_dir``."""
    return run_dir / STAGE_DIRS[stage]


def _is_stage_dir(path: Path) -> bool:
    return (path / "config.yaml").is_file()


def input_dir(path: Path, stage: Stage) -> Path:
    """Outputs of ``stage`` in the run ``path`` (or ``path`` itself if it is that directory).

    Raises:
        ConfigError: if ``path`` has no outputs of ``stage``.
    """
    name = STAGE_DIRS[stage]
    if path.name == name and _is_stage_dir(path):
        return path
    if _is_stage_dir(path / name):
        return path / name
    raise ConfigError(f"{path} has no stage {stage} ({STAGE_DIRS[stage]}/config.yaml)")


def resumable(run_dir: Path, stage: Stage) -> tuple[Path, dict[str, Any]]:
    """Directory and manifest (empty if none was written) of a stage to resume in ``run_dir``.

    Raises:
        ConfigError: if ``run_dir`` has no such stage or it already finished.
    """
    stage_dir = input_dir(run_dir, stage)
    path = stage_dir / "manifest.json"
    previous: dict[str, Any] = json.loads(path.read_text()) if path.is_file() else {}
    if previous.get("status") in FINISHED:
        raise ConfigError(f"stage {stage} of {run_dir} already finished ({previous['status']})")
    return stage_dir, previous


def run_root(stage_dir: Path) -> Path:
    """Run directory of a stage directory found by :func:`input_dir`."""
    return stage_dir.parent if stage_dir.name in STAGE_DIRS.values() else stage_dir


@dataclass(frozen=True)
class StageOutcome:
    """How a task of stage B or C ended (stored in the manifest)."""

    label: str
    status: Literal["ok", "failed"]
    planes_ok: int
    planes_failed: int
    seconds: float
    error: str | None


@dataclass(frozen=True)
class StageReport:
    """What a stage B or C produced."""

    run_dir: Path
    outcomes: list[StageOutcome]
    results: list[Path]

    @property
    def ok(self) -> bool:
        return all(o.status == "ok" for o in self.outcomes)


def executables(programs: Sequence[str]) -> dict[str, list[str]]:
    """Commands that print the versions of GALFIT and IMFIT (for the manifest)."""
    commands = {"galfit": ["galfit", "-help"], "imfit": ["imfit", "--version"]}
    return {p: commands[p] for p in programs}


def target_dir(source: Path, stage: Literal["B", "C"], name: str, runs_dir: Path,
                new_run: bool, now: datetime | None) -> Path:  # fmt: skip
    """Run directory a stage writes into: the source run, or a new one."""
    if new_run:
        return create_run_dir(runs_dir, name, now)
    if output_dir(source, stage).exists():
        raise ConfigError(
            f"{source} already has {output_dir(source, stage).name}/ (--new-run for another one)"
        )
    return source


def outcome_logger(
    outcomes: list[StageOutcome], manifest: Manifest, progress: RunProgress | None, total: int
) -> Callable[[StageOutcome], None]:
    """``on_done`` of :func:`cmod.runtime.execute` for stages B and C: keeps the outcome,
    rewrites the manifest and logs one line."""

    def on_done(outcome: StageOutcome) -> None:
        outcomes.append(outcome)
        if progress is not None:
            progress.finish(outcome)
        manifest.update(tasks=[asdict(o) for o in outcomes])
        logger.info("[%d/%d] %s: %s, %d planes ok, %d failed, %.0f s%s", len(outcomes), total,
                    outcome.label, outcome.status, outcome.planes_ok, outcome.planes_failed,
                    outcome.seconds, f" ({outcome.error})" if outcome.error else "")  # fmt: skip

    return on_done


def finish(
    manifest: Manifest,
    outcomes: list[StageOutcome],
    run_dir: Path,
    written: list[Path],
    stage: str,
    where: Path,
) -> StageReport:
    """Close the manifest of stage B or C and log the outcome."""
    failed = sum(o.status == "failed" for o in outcomes)
    manifest.update(status="finished" if not failed else "finished_with_failures",
                    finished_utc=utc_now())  # fmt: skip
    logger.info("stage %s finished: %d tasks ok, %d failed; outputs in %s", stage,
                len(outcomes) - failed, failed, where)  # fmt: skip
    return StageReport(run_dir, outcomes, written)


def crashed(task: Any, message: str) -> StageOutcome:
    """Outcome of a task that kept killing its worker process."""
    return StageOutcome(task.label, "failed", 0, 0, 0.0, f"WorkerDied: {message}")


def kept_outcomes(previous: dict[str, Any], done: set[str]) -> list[StageOutcome]:
    """Outcomes in a previous manifest of the tasks that are ``done``."""
    return [StageOutcome(**t) for t in previous.get("tasks", []) if t["label"] in done]


def clear_workdirs(workdirs: Sequence[Path]) -> None:
    """Remove what an interrupted attempt left in the work directories of the tasks that run
    again on resume (a task starts in an empty one)."""
    for workdir in workdirs:
        shutil.rmtree(workdir, ignore_errors=True)


def prune_empty(directory: Path) -> None:
    """Remove empty directories below ``directory`` (and itself if empty)."""
    if not directory.is_dir():
        return
    for path in sorted(directory.rglob("*"), key=lambda p: len(p.parts), reverse=True):
        if path.is_dir() and not any(path.iterdir()):
            path.rmdir()
    if not any(directory.iterdir()):
        directory.rmdir()
