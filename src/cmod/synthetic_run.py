"""``cmod synthetic``: stage B on a stage-A run (``docs/injection.md``).

Reads the stage-A results of a run (``A_fit/``) and writes ``B_synthetic/`` into the same run,
or into a new ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/`` with ``new_run``. The run log ``cmod.log``
(INFO) is at the top of the run directory::

    B_synthetic/config.yaml    resolved stage-B configuration
    B_synthetic/manifest.json  code, environment, the stage-A run it starts from (path, md5 of
                               its results), target of every filter, outcome of every task
    B_synthetic/truth/<galaxy>.parquet (and .csv)
                               B.1 truth table, skipped frames with their reason
    B_synthetic/synthetic/<galaxy>_<filter>_<program>_rNN.fits
                               synthetic cubes (one plane per z), the input of stage C; the
                               header has the target grid (PIXSCALE, MAGZP)
    B_synthetic/synthetic/psf_<filter>.fits
                               target PSF of every filter
    B_synthetic/logs/          one log per task (DEBUG)
    B_synthetic/work/          model directories of failed tasks (all with keep_workdirs)

One task per (galaxy, filter, program).
"""

from __future__ import annotations

import logging
import time
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from datetime import datetime
from functools import partial
from pathlib import Path
from typing import Any, Literal

import pandas as pd
from astropy.io import fits
from pydantic import BaseModel, ConfigDict, Field, FilePath, field_validator

from cmod import catalogs
from cmod.config import (
    PROGRAMS,
    ConfigError,
    Program,
    RunConfig,
    dump_config,
    load_config,
    load_model,
)
from cmod.provenance import md5sum
from cmod.psf import GaussianPsf, target_psf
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
from cmod.synthetic.background import GaussianNoise
from cmod.synthetic.build import build_cubes
from cmod.synthetic.cube import cube_name, write_cube
from cmod.synthetic.truth import MagnitudeLaw, OnLimit, RedshiftRange, TargetGrid, truth_table

__all__ = [
    "RedshiftRangeConfig",
    "SyntheticConfig",
    "load_synthetic_config",
    "resume",
    "synthetic",
]

logger = logging.getLogger(__name__)

SYNTHETIC = "synthetic"
TRUTH = "truth"
RESULTS = "results"


Extension = Literal["image", "sigma", "mask", "model"]
EXTENSIONS: tuple[Extension, ...] = ("image", "sigma", "mask", "model")


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class RedshiftRangeConfig(_Strict):
    """Frames with ``low <= z <= high``, every ``step``."""

    low: float = 0.0
    high: float = 1e9
    step: float | None = None

    def selection(self) -> RedshiftRange:
        return RedshiftRange(self.low, self.high, self.step)


class TargetConfig(_Strict):
    """Target telescope grid and PSF.

    ``null`` values come from the telescope of each filter (``telescope`` in
    ``cmod/data/filters.yaml``, values in ``cmod/data/telescopes.yaml``; placeholders): JWST
    NIRCam for the JWST filters, Euclid VIS/NISP, HST ACS/WFPC2, SDSS for Johnson U-I and
    UKIDSS for Johnson J-K. A value given here applies to every filter.
    """

    pixel_scale: float | None = Field(default=None, gt=0)
    zeropoint: float | None = None
    image_size: int = Field(default=301, gt=0)
    psf_fwhm_arcsec: float | None = Field(default=None, gt=0)
    psf_path: FilePath | None = None
    """A FITS PSF instead of the Gaussian, for every filter (odd sides; renormalised)."""

    def resolve(self, filter_name: str) -> catalogs.TargetInfo:
        """Target of one filter: the catalogue values with the ones set here."""
        info = catalogs.target_info(filter_name)
        changes = {
            key: value
            for key in ("pixel_scale", "zeropoint", "psf_fwhm_arcsec")
            if (value := getattr(self, key)) is not None
        }
        return info.model_copy(update=changes)

    @field_validator("image_size")
    @classmethod
    def _odd(cls, value: int) -> int:
        if value % 2 == 0:
            raise ValueError("image_size must be odd (one central pixel)")
        return value


class BackgroundConfig(_Strict):
    """Background of the synthetic images (Gaussian noise until real mosaics).

    ``gaussian``: ``sigma`` counts per pixel in every filter. ``depth``: the sigma of each
    filter from a 1-sigma surface-brightness limit in 1 arcsec^2, ``sb_limit`` or, if null, the
    telescope catalogue's (:meth:`cmod.catalogs.TargetInfo.sigma_per_pixel`).
    """

    kind: Literal["gaussian", "depth"] = "gaussian"
    sigma: float = Field(default=0.001, gt=0)
    sb_limit: float | None = None

    def sigma_for(self, target: catalogs.TargetInfo) -> float:
        if self.kind == "gaussian":
            return self.sigma
        return target.sigma_per_pixel(self.sb_limit)


class SyntheticConfig(_Strict):
    """Configuration of ``cmod synthetic`` (stage B). ``all`` selects every galaxy, filter and
    program of the stage-A run."""

    name: str = Field(default="synthetic", pattern=r"^[A-Za-z0-9_.-]+$")
    runs_dir: Path = Path("runs")
    """Where the run directory is created with ``--new-run``."""
    galaxies: list[str] | Literal["all"] = "all"
    filters: list[str] | Literal["all"] = "all"
    programs: list[Program] = Field(default_factory=lambda: list(PROGRAMS))
    redshifts: Literal["all"] | list[float] | RedshiftRangeConfig = "all"
    realizations: int = Field(default=1, ge=1)
    seed: int = Field(default=20261208, ge=0)
    magnitude_law: MagnitudeLaw = "cosmological"
    on_limit: OnLimit = "inject"
    """Frames whose stage-A fit has a parameter on a limit: injected (noted in the truth
    table's ``on_limit`` column) or skipped."""
    target: TargetConfig = Field(default_factory=TargetConfig)
    background: BackgroundConfig = Field(default_factory=BackgroundConfig)
    extensions: list[Extension] = Field(default_factory=lambda: list(EXTENSIONS))
    workers: int = Field(default=1, ge=1)
    csv: bool = False
    keep_workdirs: bool = False

    def redshift_selection(self) -> Literal["all"] | list[float] | RedshiftRange:
        if isinstance(self.redshifts, RedshiftRangeConfig):
            return self.redshifts.selection()
        return self.redshifts

    def grid(self, filter_name: str) -> TargetGrid:
        """Target grid of one filter."""
        t = self.target.resolve(filter_name)
        return TargetGrid(t.pixel_scale, t.zeropoint, self.target.image_size)

    def psf(self, filter_name: str) -> Any:
        """Target PSF image of one filter."""
        t = self.target.resolve(filter_name)
        path = self.target.psf_path
        return target_psf(path if path is not None else GaussianPsf(t.psf_fwhm_arcsec),
                          t.pixel_scale)  # fmt: skip

    def noise_sigma(self, filter_name: str) -> float:
        """Sigma of the Gaussian background of one filter (counts per pixel)."""
        return self.background.sigma_for(self.target.resolve(filter_name))


def load_synthetic_config(
    paths: Sequence[Path] = (), overrides: Sequence[dict[str, Any]] = ()
) -> SyntheticConfig:
    """Defaults, then YAML files, then overrides (as :func:`cmod.config.load_config`)."""
    return load_model(SyntheticConfig, paths, overrides)


@dataclass(frozen=True)
class BuildTask:
    """Stage B for one (galaxy, filter, program)."""

    galaxy: str
    filter: str
    program: Program
    truth: Path
    frames: int
    log: Path

    @property
    def label(self) -> str:
        return f"B {self.galaxy} {self.filter} {self.program}"


def _workdir(stage_dir: Path, task: BuildTask) -> Path:
    return stage_dir / "work" / "models" / task.label.replace(" ", "_")


def _build(
    task: BuildTask, on_progress: ProgressCallback | None, *, config: SyntheticConfig,
    stage_dir: Path,
) -> StageOutcome:  # fmt: skip
    t0 = time.perf_counter()
    logger.info("%s: starting", task.label)
    try:
        truth = pd.read_parquet(task.truth)
        rows = truth[(truth["filter"] == task.filter) & (truth["program"] == task.program)]
        background = GaussianNoise(config.noise_sigma(task.filter))
        cubes = build_cubes(
            rows, config.grid(task.filter), config.psf(task.filter), background, task.program,
            config.realizations, config.seed,
            _workdir(stage_dir, task),
            meta={"STAGE": "B"}, keep_workdirs=config.keep_workdirs,
        )  # fmt: skip
        planes = 0
        for realization, cube in enumerate(cubes):
            path = stage_dir / SYNTHETIC / cube_name(task.galaxy, task.filter, task.program,
                                                     realization)  # fmt: skip
            write_atomic(path, partial(write_cube, cube=cube, extensions=config.extensions))
            planes = cube.n_planes
            if on_progress is not None:
                on_progress(realization + 1, config.realizations, 0.0)
        logger.info("%s: %d cubes of %d planes", task.label, config.realizations, planes)
    except Exception as exc:  # one bad cube must not stop the others
        log_task_failure(logger, task.label, exc, task.log)
        return StageOutcome(task.label, "failed", 0, 0, time.perf_counter() - t0,
                            f"{type(exc).__name__}: {exc}")  # fmt: skip
    return StageOutcome(task.label, "ok", planes, 0, time.perf_counter() - t0, None)


def _stage_a(stage_a_dir: Path) -> tuple[RunConfig, dict[str, Path]]:
    """Configuration and results tables of a stage-A run."""
    results = stage_a_dir / RESULTS
    if not results.is_dir():
        raise ConfigError(f"{stage_a_dir} is not a finished stage-A run (no results/)")
    tables = {path.stem: path for path in sorted(results.glob("*.parquet"))}
    if not tables:
        raise ConfigError(f"{results} has no results tables")
    return load_config([stage_a_dir / "config.yaml"]), tables


def _galaxies(config: SyntheticConfig, tables: dict[str, Path], a_dir: Path) -> list[str]:
    galaxies = list(tables) if config.galaxies == "all" else config.galaxies
    missing = sorted(set(galaxies) - set(tables))
    if missing:
        raise ConfigError(f"no stage-A results for {missing} in {a_dir}")
    return galaxies


def synthetic(
    source: Path,
    config: SyntheticConfig,
    argv: Sequence[str] | None = None,
    now: datetime | None = None,
    progress: RunProgress | None = None,
    new_run: bool = False,
) -> StageReport:
    """Run stage B on the results of a stage-A run.

    Args:
        source: the run with stage A (or its ``A_fit/`` directory).
        new_run: write ``B_synthetic/`` into a new ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/``
            instead of ``source``.

    Raises:
        ConfigError: if the stage-A run is not usable, selects nothing, or the run already has
            stage B.
    """
    a_dir = input_dir(source, "A")
    stage_a_config, tables = _stage_a(a_dir)
    galaxies = _galaxies(config, tables, a_dir)
    run_dir = target_dir(run_root(a_dir), "B", config.name, config.runs_dir, new_run, now)
    b_dir = output_dir(run_dir, "B")
    b_dir.mkdir()
    (b_dir / "config.yaml").write_text(dump_config(config), encoding="utf-8")
    with run_logging(run_dir):
        return _synthetic(a_dir, stage_a_config, tables, galaxies, config, run_dir, argv,
                          progress)  # fmt: skip


def resume(
    run_dir: Path,
    argv: Sequence[str] | None = None,
    progress: RunProgress | None = None,
    workers: int | None = None,
) -> StageReport:
    """Finish an interrupted stage B in its own directory.

    The configuration is the run's ``B_synthetic/config.yaml`` (``workers`` may change). Tasks
    with all their cubes in ``synthetic/`` are kept; the others run again (a task's cubes are
    the same every time: their seeds come from the configuration). The truth tables are
    rebuilt from the same stage-A results.

    Raises:
        ConfigError: if ``run_dir`` has no unfinished stage B, or the stage-A results it
            started from changed.
    """
    b_dir, previous = resumable(run_dir, "B")
    overrides = [{"workers": workers}] if workers is not None else []
    config = load_synthetic_config([b_dir / "config.yaml"], overrides)
    recorded = previous.get("stage_a", {})
    a_dir = Path(recorded["run"]) if "run" in recorded else input_dir(run_root(b_dir), "A")
    stage_a_config, tables = _stage_a(a_dir)
    galaxies = _galaxies(config, tables, a_dir)
    for galaxy, entry in recorded.get("results", {}).items():
        if galaxy in tables and md5sum(tables[galaxy]) != entry["md5"]:
            raise ConfigError(f"the stage-A results of {galaxy} changed since stage B started "
                              f"({tables[galaxy]})")  # fmt: skip
    with run_logging(run_root(b_dir)):
        return _synthetic(a_dir, stage_a_config, tables, galaxies, config, run_root(b_dir),
                          argv, progress, previous=previous)  # fmt: skip


def _built(task: BuildTask, b_dir: Path) -> bool:
    """Whether every cube of ``task`` is in ``synthetic/`` (written atomically)."""
    return all(
        (b_dir / SYNTHETIC / cube_name(task.galaxy, task.filter, task.program, r)).is_file()
        for r in range(task.frames)
    )


def _synthetic(
    a_dir: Path,
    stage_a_config: RunConfig,
    tables: dict[str, Path],
    galaxies: list[str],
    config: SyntheticConfig,
    run_dir: Path,
    argv: Sequence[str] | None,
    progress: RunProgress | None,
    previous: dict[str, Any] | None = None,
) -> StageReport:
    b_dir = output_dir(run_dir, "B")
    a_manifest = a_dir / "manifest.json"
    header = manifest_header(argv, executables(config.programs))
    manifest = Manifest(b_dir / "manifest.json", {
        **header,
        "stage_a": {
            "run": str(a_dir),
            "manifest_md5": md5sum(a_manifest) if a_manifest.is_file() else None,
            "results": {g: {"path": str(tables[g]), "md5": md5sum(tables[g])} for g in galaxies},
        },
        "tasks": [],
    } if previous is None else {**previous, "status": "running", "finished_utc": None})  # fmt: skip
    (b_dir / SYNTHETIC).mkdir(exist_ok=True)
    targets: dict[str, dict[str, object]] = {}

    # B.1: truth tables
    announce_stage(progress, "B", "truth tables and synthetic cubes")
    tasks: list[BuildTask] = []
    for galaxy in galaxies:
        stage_a = pd.read_parquet(tables[galaxy])
        stage_a = stage_a[stage_a["program"].isin(config.programs)]
        if config.filters != "all":
            stage_a = stage_a[stage_a["filter"].isin(config.filters)]
        if stage_a.empty:
            logger.warning("%s: nothing selected in the stage-A results", galaxy)
            continue
        z_local = catalogs.galaxy_info(galaxy).local_redshift(stage_a_config.redshift_frame)
        filters = sorted(set(stage_a["filter"]))
        for filter_name in filters:
            if filter_name not in targets:
                targets[filter_name] = _target_record(config, filter_name)
                fits.writeto(b_dir / SYNTHETIC / f"psf_{filter_name}.fits",
                             config.psf(filter_name), overwrite=True)  # fmt: skip
        grids = {f: config.grid(f) for f in filters}
        truth = truth_table(stage_a, config.redshift_selection(), grids, z_local,
                            stage_a_zeropoint=stage_a_config.zeropoint, law=config.magnitude_law,
                            cosmology=stage_a_config.cosmology,
                            on_limit=config.on_limit)  # fmt: skip
        path = b_dir / TRUTH / f"{galaxy}.parquet"
        path.parent.mkdir(exist_ok=True)
        truth.to_parquet(path, index=False)
        if config.csv:
            truth.to_csv(path.with_suffix(".csv"), index=False)
        skipped = int((truth["status"] != "ok").sum())
        on_limit = int((truth["on_limit"] != "").sum())
        logger.info("%s: truth table, %d rows, %d skipped, %d with a stage-A parameter on a "
                    "limit (%s)", galaxy, len(truth), skipped, on_limit,
                    "injected" if config.on_limit == "inject" else "skipped")  # fmt: skip
        for (filter_name, program), _rows in truth.groupby(["filter", "program"], sort=True):
            tasks.append(BuildTask(
                galaxy, str(filter_name), program, path, config.realizations,
                b_dir / LOGS / f"{galaxy}_{filter_name}_{program}.log",
            ))  # fmt: skip
    if not tasks:
        raise ConfigError("nothing to inject: check galaxies, filters and programs")
    manifest.update(targets=targets)

    outcomes: list[StageOutcome] = []
    pending = tasks
    if previous is not None:  # keep the tasks with all their cubes
        done = {task.label for task in tasks if _built(task, b_dir)}
        pending = [task for task in tasks if task.label not in done]
        outcomes = kept_outcomes(previous, done)
        clear_workdirs([_workdir(b_dir, task) for task in pending])
        manifest.content = resumed_manifest(manifest.content, header, len(done), len(pending))
        manifest.update(tasks=[asdict(o) for o in outcomes])
        logger.info("resuming stage B of %s: %d tasks done, %d to run", run_dir, len(done),
                    len(pending))  # fmt: skip
    on_done = outcome_logger(outcomes, manifest, progress, len(tasks))
    try:
        execute(pending, partial(_build, config=config, stage_dir=b_dir), config.workers,
                on_done, progress, on_crash=crashed)  # fmt: skip
    except BaseException:
        manifest.update(status="interrupted", finished_utc=utc_now())
        logger.error("stage B interrupted; finished cubes are in %s", b_dir / SYNTHETIC)
        raise
    prune_empty(b_dir / "work")
    return finish(manifest, outcomes, run_dir, [], "B", b_dir / SYNTHETIC)


def _target_record(config: SyntheticConfig, filter_name: str) -> dict[str, object]:
    """Target of one filter as stored in the stage-B manifest."""
    target = config.target.resolve(filter_name)
    return {
        **target.model_dump(),
        "image_size": config.target.image_size,
        "psf": str(config.target.psf_path or "gaussian"),
        "noise_sigma": config.noise_sigma(filter_name),
    }
