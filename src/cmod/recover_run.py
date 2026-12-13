"""``cmod recover``: stage C on a stage-B run (``docs/injection.md``).

Reads the synthetic cubes and truth tables of a run (``B_synthetic/``) and writes
``C_recovery/`` into the same run, or into a new ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/`` with
``new_run``. Each cube is refitted with the grid of its header (``PIXSCALE``, ``MAGZP``) and the
PSF stage B wrote (``synthetic/psf_<filter>.fits``): stage C does not need the stage-B
configuration. The run log ``cmod.log`` (INFO) is at the top of the run directory::

    C_recovery/config.yaml     resolved stage-C configuration
    C_recovery/manifest.json   code, environment, the stage-B run it starts from, outcome of
                               every task, the result files
    C_recovery/checkpoints/    table of every finished cube (removed at the end)
    C_recovery/results/<galaxy>.parquet (and .csv)
                               one row per (filter, program, z, realization): truth, start, fit
    C_recovery/figures/        intrinsic / injected / recovered curves
                               (scripts/plot_injection.py)
    C_recovery/logs/           one log per task (DEBUG)
    C_recovery/work/           fit directories of failed fits (all with keep_workdirs)

One task per synthetic cube. The selection (galaxies, filters, programs, redshifts,
realizations) is ``all`` by default: every cube stage B made, every plane. A selection given
here must be part of what stage B made.
"""

from __future__ import annotations

import json
import logging
import shutil
import time
from collections.abc import Sequence
from dataclasses import asdict, dataclass, replace
from datetime import datetime
from functools import partial
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd
from astropy.io import fits
from pydantic import BaseModel, ConfigDict, Field

from cmod.config import PROGRAMS, ConfigError, Program, dump_config, load_model
from cmod.provenance import md5sum
from cmod.recovery.cube import recover_cube, recovery_frame
from cmod.recovery.refit import RefitSettings
from cmod.recovery.starts import MultiStart, Perturbation, StartMode
from cmod.runtime import (
    LOGS,
    Manifest,
    ProgressCallback,
    RunProgress,
    announce_stage,
    execute,
    log_task_failure,
    manifest_header,
    resumed_manifest,
    run_logging,
    utc_now,
    write_atomic,
)
from cmod.stages import (
    FINISHED,
    StageOutcome,
    StageReport,
    clear_workdirs,
    crashed,
    executables,
    finish,
    input_dir,
    kept_outcomes,
    outcome_logger,
    output_dir,
    prune_empty,
    resumable,
    run_root,
    target_dir,
)
from cmod.synthetic.cube import SyntheticCube, read_cube
from cmod.synthetic.truth import TargetGrid, select_redshifts
from cmod.synthetic_run import SYNTHETIC, TRUTH, RedshiftRangeConfig

__all__ = ["RecoverConfig", "load_recover_config", "recover", "resume"]

logger = logging.getLogger(__name__)

CHECKPOINTS = "checkpoints"
RESULTS = "results"


class RecoverConfig(BaseModel):
    """Configuration of ``cmod recover`` (stage C)."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    name: str = Field(default="recover", pattern=r"^[A-Za-z0-9_.-]+$")
    runs_dir: Path = Path("runs")
    """Where the run directory is created with ``--new-run``."""
    galaxies: list[str] | Literal["all"] = "all"
    filters: list[str] | Literal["all"] = "all"
    programs: list[Program] = Field(default_factory=lambda: list(PROGRAMS))
    redshifts: Literal["all"] | list[float] | RedshiftRangeConfig = "all"
    """Planes refitted in every cube (``all``: every plane)."""
    realizations: list[int] | Literal["all"] = "all"
    start: StartMode = "moments"
    """Start of every fit; ``inout`` starts from the previous plane's fit."""
    inout_first: Literal["moments", "isophotes", "perturbed_truth"] = "moments"
    """Start of the first plane (and after a failure) with ``start: inout``."""
    perturbation: Perturbation = Field(default_factory=Perturbation)
    """Of the ``perturbed_truth`` start."""
    multistart: MultiStart = Field(default_factory=MultiStart)
    """Extra starts of a plane whose first fit has chi2_nu above ``accept_chi2_nu``; the fit
    with the lowest chi-squared is kept (``enabled: false``: one start per plane)."""
    timeout: float = Field(default=600.0, gt=0)
    imfit_max_threads: int | None = Field(default=1, gt=0)
    """IMFIT ``--max-threads`` (null: every core; much slower on these images)."""
    workers: int = Field(default=1, ge=1)
    csv: bool = False
    keep_workdirs: bool = False
    plot: bool = True
    """Figures of the results at the end (cmod plot)."""

    def redshift_selection(self) -> Any:
        if isinstance(self.redshifts, RedshiftRangeConfig):
            return self.redshifts.selection()
        return self.redshifts


def load_recover_config(
    paths: Sequence[Path] = (), overrides: Sequence[dict[str, Any]] = ()
) -> RecoverConfig:
    """Defaults, then YAML files, then overrides (as :func:`cmod.config.load_config`)."""
    return load_model(RecoverConfig, paths, overrides)


@dataclass(frozen=True)
class RecoverTask:
    """Stage C for one synthetic cube."""

    galaxy: str
    filter: str
    program: Program
    realization: int
    cube: Path
    psf: Path
    truth: Path
    table: Path
    workdir: Path
    frames: int
    log: Path

    @property
    def label(self) -> str:
        return f"C {self.galaxy} {self.filter} {self.program} r{self.realization:02d}"


def select_planes(cube: SyntheticCube, redshifts: Any) -> SyntheticCube:
    """The planes of ``cube`` at the selected redshifts (:func:`select_redshifts`)."""
    if redshifts == "all":
        return cube
    try:
        chosen = select_redshifts(cube.redshifts, redshifts)
    except ValueError as exc:
        raise ValueError(f"{exc} (planes of the synthetic cube)") from exc
    index = [cube.plane(z) for z in chosen]

    def take(array: Any) -> Any:
        return None if array is None else np.asarray(array)[index]

    return replace(cube, image=take(cube.image), sigma=take(cube.sigma), mask=take(cube.mask),
                   model=take(cube.model), redshifts=[cube.redshifts[i] for i in index],
                   seeds=[cube.seeds[i] for i in index])  # fmt: skip


def _recover(
    task: RecoverTask, on_progress: ProgressCallback | None, *, config: RecoverConfig
) -> StageOutcome:
    t0 = time.perf_counter()
    logger.info("%s: starting", task.label)
    try:
        cube = select_planes(read_cube(task.cube), config.redshift_selection())
        grid = TargetGrid(float(cube.meta["PIXSCALE"]), float(cube.meta["MAGZP"]),
                          cube.image.shape[-1])  # fmt: skip
        psf = np.asarray(fits.getdata(task.psf), dtype=np.float64)
        truth = pd.read_parquet(task.truth)
        truth = truth[(truth["filter"] == task.filter) & (truth["program"] == task.program)]
        settings = RefitSettings(timeout=config.timeout,
                                 imfit_max_threads=config.imfit_max_threads)  # fmt: skip
        rows = recover_cube(
            cube, truth, grid, psf, task.program, task.workdir,
            start=config.start, inout_first=config.inout_first,
            perturbation=config.perturbation, settings=settings,
            realization=task.realization, label=task.label,
            keep_workdirs=config.keep_workdirs, on_plane=on_progress,
            multistart=config.multistart,
        )  # fmt: skip
        table = recovery_frame(rows)
        task.table.parent.mkdir(parents=True, exist_ok=True)
        write_atomic(task.table, lambda tmp: table.to_parquet(tmp, index=False))
    except Exception as exc:  # one bad cube must not stop the others
        log_task_failure(logger, task.label, exc, task.log)
        return StageOutcome(task.label, "failed", 0, 0, time.perf_counter() - t0,
                            f"{type(exc).__name__}: {exc}")  # fmt: skip
    failed = int((table["status"] != "ok").sum())
    return StageOutcome(task.label, "ok", len(table) - failed, failed,
                        time.perf_counter() - t0, None)  # fmt: skip


def _stage_b(b_dir: Path) -> dict[str, Any]:
    """Manifest of a finished stage B."""
    path = b_dir / "manifest.json"
    manifest: dict[str, Any] = json.loads(path.read_text()) if path.is_file() else {}
    if manifest.get("status") not in FINISHED:
        raise ConfigError(f"{b_dir} is not a finished stage B (status {manifest.get('status')!r})")
    return manifest


@dataclass(frozen=True)
class CubeInfo:
    """A synthetic cube of stage B, from its header."""

    galaxy: str
    filter: str
    program: Program
    realization: int
    path: Path
    planes: int


def _cubes(b_dir: Path) -> list[CubeInfo]:
    cubes = []
    for path in sorted((b_dir / SYNTHETIC).glob("*_r[0-9][0-9].fits")):
        header = fits.getheader(path)
        cubes.append(CubeInfo(str(header["GALAXY"]), str(header["FILTER"]), header["PROGRAM"],
                              int(header["REALIZ"]), path, int(header["NPLANES"])))  # fmt: skip
    return cubes


SELECTION_KEYS = {"galaxies": "galaxy", "filters": "filter", "programs": "program",
                  "realizations": "realization"}  # fmt: skip
"""Selection key of the configuration -> attribute of :class:`CubeInfo`."""


def select_cubes(b_dir: Path, config: RecoverConfig) -> list[CubeInfo]:
    """The synthetic cubes of stage B that the configuration selects.

    Raises:
        ConfigError: if a selected galaxy, filter, program or realization has no cube.
    """
    cubes = _cubes(b_dir)
    if not cubes:
        raise ConfigError(f"{b_dir / SYNTHETIC} has no synthetic cubes")
    for key, attribute in SELECTION_KEYS.items():
        wanted = getattr(config, key)
        if wanted == "all":
            continue
        missing = sorted(set(wanted) - {getattr(cube, attribute) for cube in cubes})
        if missing:
            raise ConfigError(f"no synthetic cubes of {key} {missing} in {b_dir}")
        cubes = [cube for cube in cubes if getattr(cube, attribute) in wanted]
    return cubes


def plan_tasks(cubes: Sequence[CubeInfo], b_dir: Path, c_dir: Path) -> list[RecoverTask]:
    """One task per synthetic cube."""
    return [
        RecoverTask(
            cube.galaxy, cube.filter, cube.program, cube.realization, cube.path,
            b_dir / SYNTHETIC / f"psf_{cube.filter}.fits", b_dir / TRUTH / f"{cube.galaxy}.parquet",
            c_dir / CHECKPOINTS / f"{cube.path.stem}.parquet",
            c_dir / "work" / cube.galaxy / cube.filter / cube.program / f"r{cube.realization:02d}",
            cube.planes, c_dir / LOGS / f"{cube.path.stem}.log",
        )
        for cube in cubes
    ]  # fmt: skip


def recover(
    source: Path,
    config: RecoverConfig,
    argv: Sequence[str] | None = None,
    now: datetime | None = None,
    progress: RunProgress | None = None,
    new_run: bool = False,
) -> StageReport:
    """Run stage C on the synthetic cubes of a run.

    Args:
        source: the run with stage B (or its ``B_synthetic/`` directory).
        new_run: write ``C_recovery/`` into a new ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/``
            instead of ``source``.

    Raises:
        ConfigError: if stage B did not finish, the selection has no cubes, or the run already
            has stage C.
    """
    b_dir = input_dir(source, "B")
    b_manifest = _stage_b(b_dir)
    cubes = select_cubes(b_dir, config)
    run_dir = target_dir(run_root(b_dir), "C", config.name, config.runs_dir, new_run, now)
    c_dir = output_dir(run_dir, "C")
    tasks = plan_tasks(cubes, b_dir, c_dir)
    c_dir.mkdir()
    (c_dir / "config.yaml").write_text(dump_config(config), encoding="utf-8")
    with run_logging(run_dir):
        return _recover_all(b_dir, b_manifest, tasks, config, run_dir, argv, progress)


def resume(
    run_dir: Path,
    argv: Sequence[str] | None = None,
    progress: RunProgress | None = None,
    workers: int | None = None,
) -> StageReport:
    """Finish an interrupted stage C in its own directory.

    The configuration is the run's ``C_recovery/config.yaml`` (``workers`` may change). Cubes
    whose table is in ``C_recovery/checkpoints/`` are kept; the others (not started,
    interrupted or failed) are refitted again from their first plane.

    Raises:
        ConfigError: if ``run_dir`` has no unfinished stage C, or the stage B it started from
            changed.
    """
    c_dir, previous = resumable(run_dir, "C")
    overrides = [{"workers": workers}] if workers is not None else []
    config = load_recover_config([c_dir / "config.yaml"], overrides)
    recorded = previous.get("stage_b", {})
    b_dir = Path(recorded["run"]) if "run" in recorded else input_dir(run_root(c_dir), "B")
    b_manifest = _stage_b(b_dir)
    if recorded and md5sum(b_dir / "manifest.json") != recorded["manifest_md5"]:
        raise ConfigError(f"stage B of {b_dir} changed since stage C started")
    tasks = plan_tasks(select_cubes(b_dir, config), b_dir, c_dir)
    with run_logging(run_root(c_dir)):
        return _recover_all(b_dir, b_manifest, tasks, config, run_root(c_dir), argv, progress,
                            previous=previous)  # fmt: skip


def _recover_all(
    b_dir: Path,
    b_manifest: dict[str, Any],
    tasks: list[RecoverTask],
    config: RecoverConfig,
    run_dir: Path,
    argv: Sequence[str] | None,
    progress: RunProgress | None,
    previous: dict[str, Any] | None = None,
) -> StageReport:
    c_dir = output_dir(run_dir, "C")
    programs = sorted({task.program for task in tasks})
    header = manifest_header(argv, executables(programs))
    outcomes: list[StageOutcome] = []
    pending = tasks
    if previous is None:
        content: dict[str, Any] = {
            **header,
            "stage_b": {
                "run": str(b_dir),
                "manifest_md5": md5sum(b_dir / "manifest.json"),
                "git_commit": b_manifest.get("git_commit"),
            },
            "tasks": [],
            "results": [],
        }
    else:  # resume: keep the cubes with a checkpoint
        done = {task.label for task in tasks if task.table.is_file()}
        pending = [task for task in tasks if task.label not in done]
        outcomes = kept_outcomes(previous, done)
        clear_workdirs([task.workdir for task in pending])
        content = resumed_manifest(previous, header, len(done), len(pending))
        content["tasks"] = [asdict(o) for o in outcomes]
        logger.info("resuming stage C of %s: %d tasks done, %d to run", run_dir, len(done),
                    len(pending))  # fmt: skip
    manifest = Manifest(c_dir / "manifest.json", content)
    announce_stage(progress, "C", f"refit of the synthetic cubes ({len(pending)} tasks)")
    on_done = outcome_logger(outcomes, manifest, progress, len(tasks))
    try:
        execute(pending, partial(_recover, config=config), config.workers, on_done, progress,
                on_crash=crashed)  # fmt: skip
    except BaseException:
        manifest.update(status="interrupted", finished_utc=utc_now())
        logger.error("stage C interrupted; finished cubes are in %s", c_dir / CHECKPOINTS)
        raise
    written = _write_results(tasks, c_dir, config.csv)
    shutil.rmtree(c_dir / CHECKPOINTS, ignore_errors=True)
    prune_empty(c_dir / "work")
    manifest.update(results=[str(p) for p in written])
    return finish(manifest, outcomes, run_dir, written, "C", c_dir / RESULTS)


def _write_results(tasks: Sequence[RecoverTask], c_dir: Path, csv: bool) -> list[Path]:
    written: list[Path] = []
    by_galaxy: dict[str, list[pd.DataFrame]] = {}
    for task in tasks:
        if task.table.is_file():
            by_galaxy.setdefault(task.galaxy, []).append(pd.read_parquet(task.table))
    for galaxy, frames in by_galaxy.items():
        df = pd.concat(frames, ignore_index=True).sort_values(
            ["filter", "program", "realization", "z"], ignore_index=True
        )
        path = c_dir / RESULTS / f"{galaxy}.parquet"
        path.parent.mkdir(exist_ok=True)
        df.to_parquet(path, index=False)
        written.append(path)
        if csv:
            df.to_csv(path.with_suffix(".csv"), index=False)
            written.append(path.with_suffix(".csv"))
    return written
