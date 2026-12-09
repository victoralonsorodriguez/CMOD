"""A CMOD run: every (cube, program) a configuration selects, into one run directory.

Layout of ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/``: the run log ``cmod.log`` (INFO: progress,
z=0 starts and failures of every cube; stages B and C append to it) and ``A/`` with the stage-A
outputs (``B/`` and ``C/`` come from :mod:`cmod.inject` with ``cmod run --full``)::

    A/config.yaml      resolved configuration (every setting, defaults applied)
    A/manifest.json    code version and commit, environment, inputs (size, date, md5),
                       outcome of every cube; rewritten as the run progresses
    A/logs/<galaxy>_<filter>_<program>.log
                       full log of one cube (DEBUG): every fit command and result, library
                       warnings
    A/checkpoints/<galaxy>_<filter>_<program>.parquet
                       each cube's table, written as soon as the cube ends; removed once the
                       final tables are written, kept if the run is interrupted
    A/results/<galaxy>.parquet (and .csv)
                       final tables, one per galaxy (:mod:`cmod.results`)
    A/work/<galaxy>/<filter>/<program>/
                       PSF and fit directories (failed fits; all of them with keep_workdirs)

Cubes are independent and run in parallel with ``workers > 1`` (:func:`cmod.runtime.execute`);
the frames of a cube are sequential (inout chain). A cube that fails (no initial conditions,
unexpected error) is recorded in the manifest and the run goes on.
"""

from __future__ import annotations

import json
import logging
import shutil
import time
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from datetime import datetime
from functools import partial
from pathlib import Path
from typing import Any, Literal

import pandas as pd
from astropy.io import fits

from cmod import catalogs
from cmod.config import ConfigError, Program, PsfFile, RunConfig, dump_config, load_config
from cmod.cosmology import kpc_per_arcsec, scale_redshift
from cmod.cubes import CubeFile, find_cubes
from cmod.pipeline import FrameCallback, run_cube
from cmod.provenance import file_info, md5sum
from cmod.results import cube_frame, merge, write_results
from cmod.runtime import (
    LOGS,
    Manifest,
    RunProgress,
    announce_stage,
    create_run_dir,
    execute,
    log_task_failure,
    manifest_header,
    run_logging,
    utc_now,
)

__all__ = ["CubeOutcome", "CubeTask", "RunReport", "plan_tasks", "resume", "run", "run_task"]

logger = logging.getLogger(__name__)

CHECKPOINTS = "checkpoints"
"""Run subdirectory with the table of every finished cube, until the final tables exist."""
STAGE_A = "A"
"""Subdirectory of a run with the stage-A outputs (``B`` and ``C`` hold stages B and C)."""


@dataclass(frozen=True)
class CubeTask:
    """One cube fitted with one program."""

    cube: CubeFile
    program: Program
    workdir: Path
    table: Path
    log: Path
    frames: int

    @property
    def label(self) -> str:
        return f"{self.cube.galaxy} {self.cube.filter} {self.program}"


@dataclass(frozen=True)
class CubeOutcome:
    """How one task ended (stored in the manifest)."""

    galaxy: str
    filter: str
    program: str
    status: Literal["ok", "failed"]
    frames_ok: int
    frames_failed: int
    seconds: float
    error: str | None

    @property
    def label(self) -> str:
        return f"{self.galaxy} {self.filter} {self.program}"


@dataclass(frozen=True)
class RunReport:
    """What a run produced."""

    run_dir: Path
    outcomes: list[CubeOutcome]
    results: list[Path]

    @property
    def stage_dir(self) -> Path:
        """Directory of the stage-A outputs (``<run>/A``)."""
        return self.run_dir / STAGE_A

    @property
    def ok(self) -> bool:
        """Whether every cube was processed (single failed frames do not count)."""
        return all(o.status == "ok" for o in self.outcomes)


def plan_tasks(config: RunConfig, cubes: Sequence[CubeFile], run_dir: Path) -> list[CubeTask]:
    """One task per cube and program, in order of galaxy, filter and program."""
    return [
        CubeTask(
            cube=cube,
            program=program,
            workdir=run_dir / "work" / cube.galaxy / cube.filter / program,
            table=run_dir / CHECKPOINTS / f"{cube.galaxy}_{cube.filter}_{program}.parquet",
            log=run_dir / LOGS / f"{cube.galaxy}_{cube.filter}_{program}.log",
            frames=_frame_count(cube.path, config.max_frames),
        )
        for cube in cubes
        for program in config.programs
    ]


def _frame_count(path: Path, max_frames: int | None) -> int:
    """Frames that will be fitted in a cube (from its header; 0 if it cannot be read)."""
    try:
        n_frames = int(fits.getheader(path).get("NAXIS3", 0))
    except (OSError, ValueError):
        n_frames = 0  # the cube fails later, with its error in the manifest
    return n_frames if max_frames is None else min(n_frames, max_frames)


def _local_scale(config: RunConfig, galaxy: str) -> float:
    """kpc/arcsec of every frame: stage A keeps the native resolution, so the local z."""
    z_local = catalogs.galaxy_info(galaxy).local_redshift(config.redshift_frame)
    return kpc_per_arcsec(scale_redshift(0.0, z_local, resampled=False), config.cosmology)


def run_task(
    task: CubeTask, config: RunConfig, on_frame: FrameCallback | None = None
) -> CubeOutcome:
    """Fit one cube and write its table; never raises for a failing cube."""
    t0 = time.perf_counter()
    logger.info("%s: starting", task.label)
    try:
        backend = config.backend(task.program, task.cube.galaxy)
        settings = config.cube_settings(task.cube.galaxy)
        result = run_cube(task.cube.path, backend, settings, task.workdir, task.label, on_frame)
        table = cube_frame(
            result,
            task.cube.galaxy,
            task.cube.filter,
            config.pixel_scale,
            _local_scale(config, task.cube.galaxy),
        )
        task.table.parent.mkdir(parents=True, exist_ok=True)
        table.to_parquet(task.table, index=False)
    except Exception as exc:  # one bad cube must not stop the others
        log_task_failure(logger, task.label, exc, task.log)
        return CubeOutcome(
            task.cube.galaxy,
            task.cube.filter,
            task.program,
            "failed",
            0,
            0,
            time.perf_counter() - t0,
            f"{type(exc).__name__}: {exc}",
        )
    failed = sum(f.status == "failed" for f in result.fits)
    return CubeOutcome(
        task.cube.galaxy,
        task.cube.filter,
        task.program,
        "ok",
        len(result.fits) - failed,
        failed,
        time.perf_counter() - t0,
        None,
    )


def _stage_a_task(
    task: CubeTask, on_frame: FrameCallback | None, *, config: RunConfig
) -> CubeOutcome:
    """:func:`run_task` in the shape :func:`cmod.runtime.execute` calls (picklable partial)."""
    return run_task(task, config, on_frame)


def _crashed(task: CubeTask, message: str) -> CubeOutcome:
    """Outcome of a cube that kept killing its worker process."""
    return CubeOutcome(task.cube.galaxy, task.cube.filter, task.program, "failed", 0, 0, 0.0,
                       f"WorkerDied: {message}")  # fmt: skip


def _inputs(config: RunConfig, cubes: Sequence[CubeFile]) -> list[dict[str, object]]:
    paths = [cube.path for cube in cubes]
    if isinstance(config.psf, PsfFile):
        paths.append(config.psf.path)
    return [{**file_info(path), "md5": md5sum(path)} for path in paths]


def _executables(config: RunConfig) -> dict[str, list[str]]:
    commands = {
        "galfit": [config.galfit.executable, "-help"],
        "imfit": [config.imfit.executable, "--version"],
    }
    return {program: commands[program] for program in config.programs}


def _write_results(
    config: RunConfig, tasks: Sequence[CubeTask], run_dir: Path
) -> tuple[list[Path], pd.DataFrame | None]:
    tables = [pd.read_parquet(task.table) for task in tasks if task.table.is_file()]
    if not tables:
        return [], None
    df = merge(tables)
    inputs: dict[str, list[Path]] = {}
    for task in tasks:
        paths = inputs.setdefault(task.cube.galaxy, [])
        if task.cube.path not in paths:
            paths.append(task.cube.path)
    return write_results(df, run_dir / "results", inputs, csv=config.csv), df


def run(
    config: RunConfig,
    argv: Sequence[str] | None = None,
    now: datetime | None = None,
    progress: RunProgress | None = None,
) -> RunReport:
    """Run every selected cube with every selected program.

    Args:
        config: the run configuration.
        argv: command line recorded in the manifest (``sys.argv`` by default).
        now: start time used in the directory name (now by default).
        progress: receiver of the progress of every cube (e.g. progress bars).

    Raises:
        CubeSearchError: if the selected cubes are not found (nothing is created then).
    """
    cubes = find_cubes(config.raw_dir, config.galaxies, config.filters)
    run_dir = create_run_dir(config.runs_dir, config.name, now)
    (run_dir / STAGE_A).mkdir()
    (run_dir / STAGE_A / "config.yaml").write_text(dump_config(config), encoding="utf-8")
    with run_logging(run_dir):
        return _run(config, cubes, run_dir, argv, progress)


FINISHED = ("finished", "finished_with_failures")


def resume(
    run_dir: Path,
    argv: Sequence[str] | None = None,
    progress: RunProgress | None = None,
    workers: int | None = None,
) -> RunReport:
    """Finish an interrupted stage-A run in its own directory.

    The configuration is the run's ``A/config.yaml`` (``workers`` may change). Cubes whose
    table is in ``A/checkpoints/`` are kept; the others (not started, interrupted or failed)
    run again from their first frame. The manifest keeps the outcomes of the kept cubes and
    lists every resumption (time, command, code commit).

    Raises:
        ConfigError: if ``run_dir`` is not a stage-A run or its stage A already finished.
        CubeSearchError: if the cubes of the run are no longer found.
    """
    stage_dir = run_dir / STAGE_A
    config_path = stage_dir / "config.yaml"
    if not config_path.is_file():
        raise ConfigError(f"{run_dir} is not a run directory (no A/config.yaml)")
    manifest_path = stage_dir / "manifest.json"
    previous: dict[str, Any] = (
        json.loads(manifest_path.read_text()) if manifest_path.is_file() else {}
    )
    if previous.get("status") in FINISHED:
        raise ConfigError(f"stage A of {run_dir} already finished ({previous['status']})")
    config = load_config([config_path], [{"workers": workers}] if workers is not None else [])
    cubes = find_cubes(config.raw_dir, config.galaxies, config.filters)
    with run_logging(run_dir):
        return _run(config, cubes, run_dir, argv, progress, previous=previous)


def _run(
    config: RunConfig,
    cubes: Sequence[CubeFile],
    run_dir: Path,
    argv: Sequence[str] | None,
    progress: RunProgress | None,
    previous: dict[str, Any] | None = None,
) -> RunReport:
    stage_dir = run_dir / STAGE_A
    tasks = plan_tasks(config, cubes, stage_dir)
    logger.info("run %s: %d cubes x %d programs", run_dir, len(cubes), len(config.programs))
    header = manifest_header(argv, _executables(config))
    outcomes: list[CubeOutcome] = []
    pending = list(tasks)
    if previous is None:
        content: dict[str, Any] = {
            **header,
            "inputs": _inputs(config, cubes),
            "cubes": [],
            "results": [],
        }
    else:  # resume: keep the cubes with a checkpoint and their outcomes
        done = {task.label for task in tasks if task.table.is_file()}
        pending = [task for task in tasks if task.label not in done]
        outcomes = [
            CubeOutcome(**c)
            for c in previous.get("cubes", [])
            if f"{c['galaxy']} {c['filter']} {c['program']}" in done
        ]
        content = {**previous, "status": "running", "finished_utc": None}
        content["resumed"] = [*previous.get("resumed", []), {
            "utc": header["started_utc"], "command": header["command"],
            "git_commit": header["git_commit"], "git_dirty": header["git_dirty"],
            "kept": len(tasks) - len(pending), "pending": len(pending),
        }]  # fmt: skip
        content["cubes"] = [asdict(o) for o in outcomes]
        if header["git_commit"] != previous.get("git_commit"):
            logger.warning("resuming with another code commit (%s, the run started with %s)",
                           header["git_commit"], previous.get("git_commit"))  # fmt: skip
        logger.info("resuming %s: %d cubes done, %d to run", run_dir, len(tasks) - len(pending),
                    len(pending))  # fmt: skip
    manifest = Manifest(stage_dir / "manifest.json", content)

    def on_done(outcome: CubeOutcome) -> None:
        outcomes.append(outcome)
        if progress is not None:
            progress.finish(outcome)
        manifest.update(cubes=[asdict(o) for o in outcomes])
        logger.info(
            "[%d/%d] %s: %s, %d frames ok, %d failed, %.0f s%s",
            len(outcomes),
            len(tasks),
            outcome.label,
            outcome.status,
            outcome.frames_ok,
            outcome.frames_failed,
            outcome.seconds,
            f" ({outcome.error})" if outcome.error else "",
        )

    try:
        announce_stage(progress, "A", f"Sérsic fits of the MUSE cubes ({len(pending)} tasks)")
        execute(pending, partial(_stage_a_task, config=config), config.workers, on_done,
                progress, on_crash=_crashed)  # fmt: skip
    except BaseException:
        manifest.update(status="interrupted", finished_utc=utc_now())
        logger.error("run interrupted; finished cubes are in %s", stage_dir / CHECKPOINTS)
        raise

    written, _ = _write_results(config, tasks, stage_dir)
    shutil.rmtree(stage_dir / CHECKPOINTS, ignore_errors=True)  # now in results/
    if not config.keep_workdirs:
        _remove_clean_workdirs(tasks, outcomes)
    failed = sum(o.status == "failed" for o in outcomes)
    manifest.update(
        status="finished" if not failed else "finished_with_failures",
        finished_utc=utc_now(),
        results=[str(path) for path in written],
    )
    logger.info("run finished: %d cubes ok, %d failed; results in %s", len(tasks) - failed,
                failed, stage_dir / "results")  # fmt: skip
    return RunReport(run_dir, outcomes, written)


def _remove_clean_workdirs(tasks: Sequence[CubeTask], outcomes: Sequence[CubeOutcome]) -> None:
    """Remove the work directory of cubes with no failed frame (nothing left to inspect)."""
    clean = {
        (o.galaxy, o.filter, o.program)
        for o in outcomes
        if o.status == "ok" and o.frames_failed == 0
    }
    for task in tasks:
        if (task.cube.galaxy, task.cube.filter, task.program) in clean:
            shutil.rmtree(task.workdir, ignore_errors=True)
            for parent in (task.workdir.parent, task.workdir.parent.parent):
                if parent.is_dir() and not any(parent.iterdir()):
                    parent.rmdir()
