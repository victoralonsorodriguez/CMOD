"""A CMOD run: every (cube, program) a configuration selects, into one run directory.

Layout of ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/``::

    config.yaml        resolved configuration (every setting, defaults applied)
    manifest.json      code version and commit, environment, inputs (size, date, md5),
                       outcome of every cube; rewritten as the run progresses
    cmod.log           full log (DEBUG)
    checkpoints/<galaxy>_<filter>_<program>.parquet
                       each cube's table, written as soon as the cube ends; removed once the
                       final tables are written, kept if the run is interrupted
    results/<galaxy>.parquet (and .csv)
                       final tables, one per galaxy (:mod:`cmod.results`)
    work/<galaxy>/<filter>/<program>/
                       PSF and fit directories (failed fits; all of them with keep_workdirs)

Cubes are independent and run in parallel with ``workers > 1`` (one process each, logging
through a queue); the frames of a cube are sequential (inout chain). A cube that fails (no
initial conditions, unexpected error) is recorded in the manifest and the run goes on.
"""

from __future__ import annotations

import json
import logging
import logging.handlers
import multiprocessing
import shutil
import sys
import time
from collections.abc import Callable, Sequence
from concurrent.futures import Future, ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, Literal

import pandas as pd

import cmod
from cmod import catalogs
from cmod.config import Program, PsfFile, RunConfig, dump_config
from cmod.cosmology import kpc_per_arcsec, scale_redshift
from cmod.cubes import CubeFile, find_cubes
from cmod.pipeline import run_cube
from cmod.provenance import environment, file_info, git_state, md5sum
from cmod.results import cube_frame, merge, write_results

__all__ = ["CubeOutcome", "CubeTask", "RunReport", "create_run_dir", "plan_tasks", "run"]

logger = logging.getLogger(__name__)

CHECKPOINTS = "checkpoints"
"""Run subdirectory with the table of every finished cube, until the final tables exist."""

LOG_FORMAT = "%(asctime)s %(levelname)-7s %(processName)s %(name)s: %(message)s"


@dataclass(frozen=True)
class CubeTask:
    """One cube fitted with one program."""

    cube: CubeFile
    program: Program
    workdir: Path
    table: Path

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


@dataclass(frozen=True)
class RunReport:
    """What a run produced."""

    run_dir: Path
    outcomes: list[CubeOutcome]
    results: list[Path]

    @property
    def ok(self) -> bool:
        """Whether every cube was processed (single failed frames do not count)."""
        return all(o.status == "ok" for o in self.outcomes)


def create_run_dir(runs_dir: Path, name: str, now: datetime | None = None) -> Path:
    """New ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>`` directory.

    Raises:
        FileExistsError: if it already exists (runs are never overwritten).
    """
    stamp = (now or datetime.now()).strftime("%Y%m%d_%H%M%S")
    run_dir = runs_dir / f"{stamp}_{name}"
    run_dir.mkdir(parents=True, exist_ok=False)
    return run_dir


def plan_tasks(config: RunConfig, cubes: Sequence[CubeFile], run_dir: Path) -> list[CubeTask]:
    """One task per cube and program, in order of galaxy, filter and program."""
    return [
        CubeTask(
            cube=cube,
            program=program,
            workdir=run_dir / "work" / cube.galaxy / cube.filter / program,
            table=run_dir / CHECKPOINTS / f"{cube.galaxy}_{cube.filter}_{program}.parquet",
        )
        for cube in cubes
        for program in config.programs
    ]


def _local_scale(config: RunConfig, galaxy: str) -> float:
    """kpc/arcsec of every frame: stage A keeps the native resolution, so the local z."""
    z_local = catalogs.galaxy_info(galaxy).local_redshift(config.redshift_frame)
    return kpc_per_arcsec(scale_redshift(0.0, z_local, resampled=False), config.cosmology)


def run_task(task: CubeTask, config: RunConfig) -> CubeOutcome:
    """Fit one cube and write its table; never raises for a failing cube."""
    t0 = time.perf_counter()
    logger.info("%s: starting", task.label)
    try:
        backend = config.backend(task.program, task.cube.galaxy)
        settings = config.cube_settings(task.cube.galaxy)
        result = run_cube(task.cube.path, backend, settings, task.workdir)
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
        logger.exception("%s: failed", task.label)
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


def _init_worker(queue: Any, level: int) -> None:
    """Worker processes send every log record to the parent through ``queue``."""
    root = logging.getLogger()
    root.handlers = [logging.handlers.QueueHandler(queue)]
    root.setLevel(level)
    logging.captureWarnings(True)


def _utc_now() -> str:
    return datetime.now(tz=UTC).isoformat(timespec="seconds")


class _Manifest:
    """``manifest.json``, rewritten whenever something changes."""

    def __init__(self, path: Path, content: dict[str, Any]) -> None:
        self.path = path
        self.content = content
        self.write()

    def update(self, **changes: Any) -> None:
        self.content.update(changes)
        self.write()

    def write(self) -> None:
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.content, indent=2, default=str) + "\n")
        tmp.replace(self.path)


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


def _execute(
    tasks: Sequence[CubeTask], config: RunConfig, on_done: Callable[[CubeOutcome], None]
) -> None:
    if config.workers == 1 or len(tasks) == 1:
        for task in tasks:
            on_done(run_task(task, config))
        return
    context = multiprocessing.get_context("spawn")
    queue = context.Queue()
    listener = logging.handlers.QueueListener(
        queue, *logging.getLogger().handlers, respect_handler_level=True
    )
    listener.start()
    try:
        with ProcessPoolExecutor(
            max_workers=min(config.workers, len(tasks)),
            mp_context=context,
            initializer=_init_worker,
            initargs=(queue, logging.DEBUG),
        ) as pool:
            futures: dict[Future[CubeOutcome], CubeTask] = {
                pool.submit(run_task, task, config): task for task in tasks
            }
            try:
                for future in as_completed(futures):
                    on_done(future.result())
            except BaseException:
                pool.shutdown(wait=False, cancel_futures=True)
                raise
    finally:
        listener.stop()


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
    config: RunConfig, argv: Sequence[str] | None = None, now: datetime | None = None
) -> RunReport:
    """Run every selected cube with every selected program.

    Args:
        config: the run configuration.
        argv: command line recorded in the manifest (``sys.argv`` by default).
        now: start time used in the directory name (now by default).

    Raises:
        CubeSearchError: if the selected cubes are not found (nothing is created then).
    """
    cubes = find_cubes(config.raw_dir, config.galaxies, config.filters)
    run_dir = create_run_dir(config.runs_dir, config.name, now)
    (run_dir / "config.yaml").write_text(dump_config(config), encoding="utf-8")

    root = logging.getLogger()
    file_handler = logging.FileHandler(run_dir / "cmod.log", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(logging.Formatter(LOG_FORMAT))
    previous_level = root.level
    root.addHandler(file_handler)
    root.setLevel(logging.DEBUG)
    logging.captureWarnings(True)  # numpy/photutils/scipy warnings go to the log too
    try:
        return _run(config, cubes, run_dir, argv)
    finally:
        logging.captureWarnings(False)
        root.removeHandler(file_handler)
        root.setLevel(previous_level)
        file_handler.close()


def _run(
    config: RunConfig, cubes: Sequence[CubeFile], run_dir: Path, argv: Sequence[str] | None
) -> RunReport:
    tasks = plan_tasks(config, cubes, run_dir)
    logger.info("run %s: %d cubes x %d programs", run_dir, len(cubes), len(config.programs))
    commit, dirty = git_state()
    manifest = _Manifest(
        run_dir / "manifest.json",
        {
            "cmod_version": cmod.__version__,
            "git_commit": commit,
            "git_dirty": dirty,
            "command": list(argv if argv is not None else sys.argv),
            "started_utc": _utc_now(),
            "finished_utc": None,
            "status": "running",
            "environment": environment(_executables(config)),
            "inputs": _inputs(config, cubes),
            "cubes": [],
            "results": [],
        },
    )
    if dirty:
        logger.warning("the code has uncommitted changes (git_dirty in the manifest)")

    outcomes: list[CubeOutcome] = []

    def on_done(outcome: CubeOutcome) -> None:
        outcomes.append(outcome)
        manifest.update(cubes=[asdict(o) for o in outcomes])
        logger.info(
            "[%d/%d] %s %s %s: %s, %d frames ok, %d failed, %.0f s%s",
            len(outcomes),
            len(tasks),
            outcome.galaxy,
            outcome.filter,
            outcome.program,
            outcome.status,
            outcome.frames_ok,
            outcome.frames_failed,
            outcome.seconds,
            f" ({outcome.error})" if outcome.error else "",
        )

    try:
        _execute(tasks, config, on_done)
    except BaseException:
        manifest.update(status="interrupted", finished_utc=_utc_now())
        logger.error("run interrupted; finished cubes are in %s", run_dir / CHECKPOINTS)
        raise

    written, _ = _write_results(config, tasks, run_dir)
    shutil.rmtree(run_dir / CHECKPOINTS, ignore_errors=True)  # now in results/
    if not config.keep_workdirs:
        _remove_clean_workdirs(tasks, outcomes)
    failed = sum(o.status == "failed" for o in outcomes)
    manifest.update(
        status="finished" if not failed else "finished_with_failures",
        finished_utc=_utc_now(),
        results=[str(path) for path in written],
    )
    logger.info("run finished: %d cubes ok, %d failed; results in %s", len(tasks) - failed,
                failed, run_dir / "results")  # fmt: skip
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
