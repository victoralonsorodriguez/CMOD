"""``cmod inject``: stages B and C on a stage-A run (``docs/injection.md``).

Stages B and C go to ``B/`` and ``C/`` of a run directory: the stage-A run itself with
``cmod run --full``, a new ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/`` otherwise. The run log
``cmod.log`` (INFO) is at the top of the run directory::

    B/config.yaml, C/config.yaml
                       resolved injection configuration (the same file)
    B/manifest.json    code, environment, the stage-A run it starts from (path, commit, md5 of
                       its results), outcome of every stage-B task
    B/truth/<galaxy>.parquet (and .csv)
                       B.1 truth table, skipped frames with their reason
    B/synthetic/<galaxy>_<filter>_<program>_rNN.fits
                       B: synthetic cubes (one plane per z), the input of stage C
    B/synthetic/psf_<filter>.fits
                       target PSF of every filter
    B/logs/, C/logs/   one log per task (DEBUG)
    C/manifest.json    outcome of every stage-C task and the result files
    C/checkpoints/     stage-C table of every finished cube (removed at the end)
    C/results/<galaxy>.parquet (and .csv)
                       C: one row per (filter, program, z, realization): truth, start, fit
    C/figures/         intrinsic / injected / recovered curves (scripts/plot_injection.py)
    B/work/, C/work/   model and fit directories of failed tasks (all with keep_workdirs)

Stage B runs one task per (galaxy, filter, program); stage C one task per synthetic cube.
"""

from __future__ import annotations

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
from cmod.recovery.cube import recover_cube, recovery_frame
from cmod.recovery.refit import RefitSettings
from cmod.recovery.starts import Perturbation, StartMode
from cmod.runtime import (
    LOGS,
    Manifest,
    ProgressCallback,
    RunProgress,
    announce_stage,
    create_run_dir,
    execute,
    log_task_failure,
    manifest_header,
    run_logging,
    utc_now,
)
from cmod.synthetic.background import GaussianNoise
from cmod.synthetic.build import build_cubes
from cmod.synthetic.cube import cube_name, read_cube, write_cube
from cmod.synthetic.truth import MagnitudeLaw, OnLimit, RedshiftRange, TargetGrid, truth_table

__all__ = ["InjectConfig", "InjectReport", "inject", "load_inject_config", "stage_a_dir"]

logger = logging.getLogger(__name__)

CHECKPOINTS = "checkpoints"
STAGE_A, STAGE_B, STAGE_C = "A", "B", "C"
"""Subdirectories of a run, one per stage."""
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


class RecoveryConfig(_Strict):
    """Stage-C refit."""

    start: StartMode = "moments"
    inout_first: Literal["moments", "isophotes", "perturbed_truth"] = "moments"
    perturbation: Perturbation = Field(default_factory=Perturbation)
    timeout: float = Field(default=600.0, gt=0)
    imfit_max_threads: int | None = Field(default=1, gt=0)
    """IMFIT ``--max-threads`` (null: every core; much slower on these images)."""


class InjectConfig(_Strict):
    """Configuration of ``cmod inject`` (stages B and C)."""

    name: str = Field(default="inject", pattern=r"^[A-Za-z0-9_.-]+$")
    runs_dir: Path = Path("runs")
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
    recovery: RecoveryConfig = Field(default_factory=RecoveryConfig)
    extensions: list[Extension] = Field(default_factory=lambda: list(EXTENSIONS))
    workers: int = Field(default=1, ge=1)
    csv: bool = False
    keep_workdirs: bool = False

    def redshift_selection(self) -> Literal["all"] | list[float] | RedshiftRange:
        if isinstance(self.redshifts, RedshiftRangeConfig):
            r = self.redshifts
            return RedshiftRange(r.low, r.high, r.step)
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


def load_inject_config(
    paths: Sequence[Path] = (), overrides: Sequence[dict[str, Any]] = ()
) -> InjectConfig:
    """Defaults, then YAML files, then overrides (as :func:`cmod.config.load_config`)."""
    return load_model(InjectConfig, paths, overrides)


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


@dataclass(frozen=True)
class RecoverTask:
    """Stage C for one synthetic cube."""

    galaxy: str
    filter: str
    program: Program
    realization: int
    cube: Path
    truth: Path
    table: Path
    workdir: Path
    frames: int
    log: Path

    @property
    def label(self) -> str:
        return f"C {self.galaxy} {self.filter} {self.program} r{self.realization:02d}"


@dataclass(frozen=True)
class InjectOutcome:
    """How a task of stage B or C ended (stored in the manifest)."""

    label: str
    status: Literal["ok", "failed"]
    planes_ok: int
    planes_failed: int
    seconds: float
    error: str | None


@dataclass(frozen=True)
class InjectReport:
    """What an injection run produced."""

    run_dir: Path
    outcomes: list[InjectOutcome]
    results: list[Path]

    @property
    def ok(self) -> bool:
        return all(o.status == "ok" for o in self.outcomes)


def _build(
    task: BuildTask, on_progress: ProgressCallback | None, *, config: InjectConfig, run_dir: Path
) -> InjectOutcome:
    t0 = time.perf_counter()
    logger.info("%s: starting", task.label)
    try:
        truth = pd.read_parquet(task.truth)
        rows = truth[(truth["filter"] == task.filter) & (truth["program"] == task.program)]
        background = GaussianNoise(config.noise_sigma(task.filter))
        cubes = build_cubes(
            rows, config.grid(task.filter), config.psf(task.filter), background, task.program,
            config.realizations, config.seed,
            run_dir / "work" / "models" / task.label.replace(" ", "_"),
            meta={"STAGE": "B"}, keep_workdirs=config.keep_workdirs,
        )  # fmt: skip
        planes = 0
        for realization, cube in enumerate(cubes):
            path = run_dir / SYNTHETIC / cube_name(task.galaxy, task.filter, task.program,
                                                   realization)  # fmt: skip
            write_cube(path, cube, config.extensions)
            planes = cube.n_planes
            if on_progress is not None:
                on_progress(realization + 1, config.realizations, 0.0)
        logger.info("%s: %d cubes of %d planes", task.label, config.realizations, planes)
    except Exception as exc:  # one bad cube must not stop the others
        log_task_failure(logger, task.label, exc, task.log)
        return InjectOutcome(task.label, "failed", 0, 0, time.perf_counter() - t0,
                           f"{type(exc).__name__}: {exc}")  # fmt: skip
    return InjectOutcome(task.label, "ok", planes, 0, time.perf_counter() - t0, None)


def _recover(
    task: RecoverTask, on_progress: ProgressCallback | None, *, config: InjectConfig
) -> InjectOutcome:
    t0 = time.perf_counter()
    logger.info("%s: starting", task.label)
    try:
        cube = read_cube(task.cube)
        truth = pd.read_parquet(task.truth)
        truth = truth[(truth["filter"] == task.filter) & (truth["program"] == task.program)]
        settings = RefitSettings(
            timeout=config.recovery.timeout, imfit_max_threads=config.recovery.imfit_max_threads
        )
        rows = recover_cube(
            cube, truth, config.grid(task.filter), config.psf(task.filter), task.program,
            task.workdir,
            start=config.recovery.start, inout_first=config.recovery.inout_first,
            perturbation=config.recovery.perturbation, settings=settings,
            realization=task.realization, label=task.label,
            keep_workdirs=config.keep_workdirs, on_plane=on_progress,
        )  # fmt: skip
        table = recovery_frame(rows)
        task.table.parent.mkdir(parents=True, exist_ok=True)
        table.to_parquet(task.table, index=False)
    except Exception as exc:  # one bad cube must not stop the others
        log_task_failure(logger, task.label, exc, task.log)
        return InjectOutcome(task.label, "failed", 0, 0, time.perf_counter() - t0,
                           f"{type(exc).__name__}: {exc}")  # fmt: skip
    failed = int((table["status"] != "ok").sum())
    return InjectOutcome(task.label, "ok", len(table) - failed, failed,
                       time.perf_counter() - t0, None)  # fmt: skip


def _stage_a(stage_a_dir: Path) -> tuple[RunConfig, dict[str, Path]]:
    """Configuration and results tables of a stage-A run."""
    config_path = stage_a_dir / "config.yaml"
    results = stage_a_dir / RESULTS
    if not config_path.is_file() or not results.is_dir():
        raise ConfigError(f"{stage_a_dir} is not a finished stage-A run (config.yaml, results/)")
    tables = {path.stem: path for path in sorted(results.glob("*.parquet"))}
    if not tables:
        raise ConfigError(f"{results} has no results tables")
    return load_config([config_path]), tables


def stage_a_dir(path: Path) -> Path:
    """Directory with the stage-A outputs: ``<run>/A`` or, for runs before the A/B/C layout and
    for an ``A/`` directory itself, ``path``."""
    return path / STAGE_A if (path / STAGE_A / "config.yaml").is_file() else path


def inject(
    stage_a: Path,
    config: InjectConfig,
    argv: Sequence[str] | None = None,
    now: datetime | None = None,
    progress: RunProgress | None = None,
    run_dir: Path | None = None,
) -> InjectReport:
    """Run stages B and C on the results of a stage-A run.

    Args:
        stage_a: the stage-A run (or its ``A/`` directory).
        run_dir: run directory that gets ``B/`` and ``C/`` (``cmod run --full``: the stage-A
            run itself); by default a new ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>/``.

    Raises:
        ConfigError: if the stage-A run is not usable, selects nothing, or ``run_dir`` already
            has stages B or C.
    """
    stage_a_dir_ = stage_a_dir(stage_a)
    stage_a_config, tables = _stage_a(stage_a_dir_)
    galaxies = list(tables) if config.galaxies == "all" else config.galaxies
    missing = sorted(set(galaxies) - set(tables))
    if missing:
        raise ConfigError(f"no stage-A results for {missing} in {stage_a_dir_}")
    if run_dir is None:
        run_dir = create_run_dir(config.runs_dir, config.name, now)
    elif (run_dir / STAGE_B).exists() or (run_dir / STAGE_C).exists():
        raise ConfigError(f"{run_dir} already has stages B and C (use cmod inject for a new run)")
    for stage in (STAGE_B, STAGE_C):
        (run_dir / stage).mkdir()
        (run_dir / stage / "config.yaml").write_text(dump_config(config), encoding="utf-8")
    with run_logging(run_dir):
        return _inject(stage_a_dir_, stage_a_config, tables, galaxies, config, run_dir, argv,
                       progress)  # fmt: skip


def _executables(programs: Sequence[str]) -> dict[str, list[str]]:
    commands = {"galfit": ["galfit", "-help"], "imfit": ["imfit", "--version"]}
    return {p: commands[p] for p in programs}


def _inject(
    stage_a_dir: Path,
    stage_a_config: RunConfig,
    tables: dict[str, Path],
    galaxies: list[str],
    config: InjectConfig,
    run_dir: Path,
    argv: Sequence[str] | None,
    progress: RunProgress | None,
) -> InjectReport:
    b_dir, c_dir = run_dir / STAGE_B, run_dir / STAGE_C
    stage_a_manifest = stage_a_dir / "manifest.json"
    header = manifest_header(argv, _executables(config.programs))
    manifests = {
        "B": Manifest(b_dir / "manifest.json", {
            **header,
            "stage_a": {
                "run": str(stage_a_dir),
                "manifest_md5": md5sum(stage_a_manifest) if stage_a_manifest.is_file() else None,
                "results": {
                    g: {"path": str(tables[g]), "md5": md5sum(tables[g])} for g in galaxies
                },
            },
            "tasks": [],
        }),
        "C": Manifest(c_dir / "manifest.json", {
            **header, "stage_b": str(b_dir), "tasks": [], "results": [],
        }),
    }  # fmt: skip
    (b_dir / SYNTHETIC).mkdir()
    targets: dict[str, dict[str, object]] = {}

    # B.1: truth tables
    announce_stage(progress, "B", "truth tables and synthetic cubes")
    build_tasks: list[BuildTask] = []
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
                             config.psf(filter_name))  # fmt: skip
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
            build_tasks.append(BuildTask(
                galaxy, str(filter_name), program, path, config.realizations,
                b_dir / LOGS / f"{galaxy}_{filter_name}_{program}.log",
            ))  # fmt: skip
    if not build_tasks:
        raise ConfigError("nothing to inject: check galaxies, filters and programs")
    manifests["B"].update(targets=targets)

    outcomes: list[InjectOutcome] = []

    def on_done(outcome: InjectOutcome) -> None:
        outcomes.append(outcome)
        if progress is not None:
            progress.finish(outcome)
        stage = outcome.label.split(" ", 1)[0]  # "B ..." or "C ..."
        manifests[stage].update(
            tasks=[asdict(o) for o in outcomes if o.label.startswith(f"{stage} ")]
        )
        logger.info("[%d] %s: %s, %d planes ok, %d failed, %.0f s%s", len(outcomes),
                    outcome.label, outcome.status, outcome.planes_ok, outcome.planes_failed,
                    outcome.seconds, f" ({outcome.error})" if outcome.error else "")  # fmt: skip

    try:
        # B: synthetic cubes
        execute(build_tasks, partial(_build, config=config, run_dir=b_dir), config.workers,
                on_done, progress, on_crash=_crashed)  # fmt: skip
        # C: refit every synthetic cube
        recover_tasks = []
        for task in build_tasks:
            for realization in range(config.realizations):
                cube = b_dir / SYNTHETIC / cube_name(task.galaxy, task.filter, task.program,
                                                       realization)  # fmt: skip
                if not cube.is_file():
                    continue
                stem = f"{task.galaxy}_{task.filter}_{task.program}_r{realization:02d}"
                n_planes = int(fits.getheader(cube)["NPLANES"])
                recover_tasks.append(RecoverTask(
                    task.galaxy, task.filter, task.program, realization, cube, task.truth,
                    c_dir / CHECKPOINTS / f"{stem}.parquet",
                    c_dir / "work" / task.galaxy / task.filter / task.program
                    / f"r{realization:02d}",
                    n_planes, c_dir / LOGS / f"{stem}.log",
                ))  # fmt: skip
        announce_stage(progress, "C", f"refit of the synthetic cubes ({len(recover_tasks)} tasks)")
        execute(recover_tasks, partial(_recover, config=config), config.workers, on_done,
                progress, on_crash=_crashed)  # fmt: skip
    except BaseException:
        for manifest in manifests.values():
            manifest.update(status="interrupted", finished_utc=utc_now())
        logger.error("run interrupted; finished cubes are in %s", c_dir / CHECKPOINTS)
        raise

    written = _write_results(recover_tasks, c_dir, config.csv)
    shutil.rmtree(c_dir / CHECKPOINTS, ignore_errors=True)
    _prune_empty(b_dir / "work")
    _prune_empty(c_dir / "work")
    for stage, manifest in manifests.items():
        stage_failed = sum(o.status == "failed" for o in outcomes if o.label.startswith(stage))
        manifest.update(status="finished" if not stage_failed else "finished_with_failures",
                        finished_utc=utc_now())  # fmt: skip
    manifests["C"].update(results=[str(p) for p in written])
    failed = sum(o.status == "failed" for o in outcomes)
    logger.info("injection finished: %d tasks ok, %d failed; results in %s",
                len(outcomes) - failed, failed, c_dir / RESULTS)  # fmt: skip
    return InjectReport(run_dir, outcomes, written)


def _crashed(task: BuildTask | RecoverTask, message: str) -> InjectOutcome:
    """Outcome of a task that kept killing its worker process."""
    return InjectOutcome(task.label, "failed", 0, 0, 0.0, f"WorkerDied: {message}")


def _target_record(config: InjectConfig, filter_name: str) -> dict[str, object]:
    """Target of one filter as stored in the stage-B manifest."""
    target = config.target.resolve(filter_name)
    return {
        **target.model_dump(),
        "image_size": config.target.image_size,
        "psf": str(config.target.psf_path or "gaussian"),
        "noise_sigma": config.noise_sigma(filter_name),
    }


def _write_results(tasks: Sequence[RecoverTask], run_dir: Path, csv: bool) -> list[Path]:
    written: list[Path] = []
    by_galaxy: dict[str, list[pd.DataFrame]] = {}
    for task in tasks:
        if task.table.is_file():
            by_galaxy.setdefault(task.galaxy, []).append(pd.read_parquet(task.table))
    for galaxy, frames in by_galaxy.items():
        df = pd.concat(frames, ignore_index=True).sort_values(
            ["filter", "program", "realization", "z"], ignore_index=True
        )
        path = run_dir / RESULTS / f"{galaxy}.parquet"
        path.parent.mkdir(exist_ok=True)
        df.to_parquet(path, index=False)
        written.append(path)
        if csv:
            df.to_csv(path.with_suffix(".csv"), index=False)
            written.append(path.with_suffix(".csv"))
    return written


def _prune_empty(directory: Path) -> None:
    """Remove empty directories below ``directory`` (and itself if empty)."""
    if not directory.is_dir():
        return
    for path in sorted(directory.rglob("*"), key=lambda p: len(p.parts), reverse=True):
        if path.is_dir() and not any(path.iterdir()):
            path.rmdir()
    if not any(directory.iterdir()):
        directory.rmdir()
