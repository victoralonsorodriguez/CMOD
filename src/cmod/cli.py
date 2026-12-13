"""Command line: one command per stage, ``cmod run`` for a whole pipeline, ``cmod config``.

Each stage has its own settings: the defaults, then the YAML files given, then ``--set
KEY=VALUE`` and the shortcut options (``--galaxies``, ``--filters``…), in that order. A pipeline
file (:mod:`cmod.pipeline_config`) holds the stages to run and one section per stage. Examples::

    cmod fit configs/A_fit/m84_validation.yaml                 # stage A into a new run
    cmod fit --galaxies M84 --filters F150W --programs galfit --max-frames 3 --name quick
    cmod synthetic runs/<run> configs/B_synthetic/all_filters.yaml   # stage B into that run
    cmod recover runs/<run> --start inout                      # stage C into that run
    cmod synthetic runs/<run> configs/pipeline/m84_default.yaml   # run + B_synthetic sections
    cmod run configs/pipeline/all_filters.yaml --galaxies M84  # A, B and C into one new run
    cmod recover runs/<run> --resume                           # finish an interrupted stage C
    cmod run --resume runs/<run>                               # finish what is missing
    cmod plot runs/<run> --programs galfit                     # figures of stage A
    cmod config --stage pipeline configs/pipeline/all_filters.yaml   # resolved settings
    cmod config --defaults --stage C                           # the defaults of a stage
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

from rich.console import Console
from rich.logging import RichHandler

import cmod
from cmod.config import (
    ConfigError,
    RunConfig,
    dump_config,
    load_config,
    parse_override,
    read_yaml,
)
from cmod.cubes import CubeSearchError, find_cubes
from cmod.fitting import CENTRE_MODES
from cmod.progress import ProgressBars
from cmod.stages import FINISHED, STAGE_DIRS, STAGES, Stage, input_dir, output_dir

if TYPE_CHECKING:
    from cmod.pipeline_config import PipelineConfig
    from cmod.recover_run import RecoverConfig
    from cmod.runtime import RunProgress
    from cmod.synthetic_run import SyntheticConfig

__all__ = ["main"]

logger = logging.getLogger("cmod.cli")

EXIT_OK, EXIT_FAILED_CUBES, EXIT_USAGE = 0, 1, 2


def _add_common(parser: argparse.ArgumentParser, set_help: str) -> None:
    parser.add_argument(
        "configs",
        nargs="*",
        type=Path,
        metavar="CONFIG",
        help="YAML files, applied in order: stage files or pipeline files (their run section "
        "and the section of this stage)",
    )
    parser.add_argument("--set", dest="overrides", action="append", default=[],
                        metavar="KEY=VALUE", help=set_help)  # fmt: skip
    parser.add_argument("--name", help="run name (directory suffix)")
    parser.add_argument("--galaxies", nargs="+", metavar="GALAXY", help="e.g. M84 NGC1309")
    parser.add_argument("--filters", nargs="+", metavar="FILTER", help="e.g. F150W EucVISab")
    parser.add_argument("--programs", nargs="+", choices=["galfit", "imfit"])
    parser.add_argument("--workers", type=int, metavar="N", help="tasks run in parallel")
    parser.add_argument("--runs-dir", type=Path, help="where run directories are created")
    parser.add_argument("--csv", action="store_true", default=None, help="also write CSV tables")
    parser.add_argument(
        "--keep-workdirs",
        action="store_true",
        default=None,
        help="keep every fit directory (by default only those of failed fits)",
    )


def _add_fit_arguments(parser: argparse.ArgumentParser) -> None:
    _add_common(parser, "override one setting, e.g. ellipse.sma=40 or psf.path=psf.fits "
                "(repeatable)")  # fmt: skip
    parser.add_argument("--max-frames", type=int, metavar="N", help="fit only the first N frames")
    parser.add_argument(
        "--centre",
        choices=CENTRE_MODES,
        help="centre window around the z=0 centre (anchored, default), the previous fit "
        "(chained, 2025) or none (free)",
    )
    parser.add_argument("--raw-dir", type=Path, help="directory with one folder per galaxy")
    _add_no_plot(parser)


def _add_no_plot(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--no-plot", dest="plot", action="store_false", default=None,
                        help="no figures at the end (cmod plot RUN makes them later)")  # fmt: skip


def _add_stage_a_command(parser: argparse.ArgumentParser) -> None:
    _add_fit_arguments(parser)
    parser.add_argument(
        "--dry-run", action="store_true", help="show the cubes that would run, run nothing"
    )
    parser.add_argument(
        "--resume",
        type=Path,
        metavar="RUN_DIR",
        help="finish an interrupted run in place, with its own configuration (only --workers "
        "may change)",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="debug output on the console")


def _add_later_stage(parser: argparse.ArgumentParser, stage: Stage) -> None:
    previous = STAGE_DIRS["A" if stage == "B" else "B"]
    parser.add_argument("source", type=Path, metavar="RUN", help=f"run directory with {previous}/")
    _add_common(parser, "override one setting, e.g. seed=1 (repeatable)")
    parser.add_argument("--redshifts", nargs="+", type=float, metavar="Z",
                        help="frames (B) or planes (C) to use (default: all)")  # fmt: skip
    parser.add_argument(
        "--new-run",
        action="store_true",
        help=f"write {STAGE_DIRS[stage]}/ into a new run directory instead of RUN",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help=f"finish an interrupted {STAGE_DIRS[stage]}/ of RUN with its own configuration "
        "(only --workers may change)",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="debug output on the console")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cmod", description="Sérsic fits of CMOD cubes with GALFIT and IMFIT."
    )
    parser.add_argument("--version", action="version", version=f"cmod {cmod.__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    fit = commands.add_parser("fit", help="stage A: fit the MUSE cubes into a new run")
    _add_stage_a_command(fit)

    synthetic = commands.add_parser(
        "synthetic", help="stage B: truth tables and synthetic cubes from a stage-A run"
    )
    _add_later_stage(synthetic, "B")
    synthetic.add_argument("--realizations", type=int, metavar="N",
                           help="noise realizations per cube")  # fmt: skip

    recover = commands.add_parser("recover", help="stage C: refit the synthetic cubes of a run")
    _add_later_stage(recover, "C")
    recover.add_argument("--realizations", nargs="+", type=int, metavar="R",
                         help="realizations to refit (default: all)")  # fmt: skip
    recover.add_argument("--start", choices=["moments", "isophotes", "perturbed_truth", "inout"],
                         help="start of the fits")  # fmt: skip
    _add_no_plot(recover)

    run = commands.add_parser(
        "run", help="a pipeline (stages A, B and C by default) into one run, from pipeline files"
    )
    _add_stage_a_command(run)
    run.add_argument("--stages", nargs="+", choices=STAGES, default=None,
                     help="stages to run (default: those of the pipeline file)")  # fmt: skip

    plot = commands.add_parser("plot", help="figures of the results of a stage of a run")
    plot.add_argument("source", type=Path, metavar="RUN", help="run directory")
    plot.add_argument("configs", nargs="*", type=Path, metavar="CONFIG",
                      help="plot YAML files, applied in order")  # fmt: skip
    plot.add_argument("--set", dest="overrides", action="append", default=[],
                      metavar="KEY=VALUE", help="e.g. max_columns=4")  # fmt: skip
    plot.add_argument("--stage", choices=["A", "C"], default=None,
                      help="stage to draw (default: every stage with results)")  # fmt: skip
    plot.add_argument("--galaxies", nargs="+", metavar="GALAXY")
    plot.add_argument("--filters", nargs="+", metavar="FILTER")
    plot.add_argument("--programs", nargs="+", choices=["galfit", "imfit"])
    plot.add_argument("--format", choices=["pdf", "png", "svg"])
    plot.add_argument("--latex", action="store_true", default=None,
                      help="render the text with the system LaTeX")  # fmt: skip
    plot.add_argument("-v", "--verbose", action="store_true", help="debug output on the console")

    config = commands.add_parser("config", help="print the resolved configuration of a stage")
    _add_fit_arguments(config)
    config.add_argument("--stage", choices=[*STAGES, "pipeline"], default="A",
                        help="stage, or pipeline for pipeline files (default: A)")  # fmt: skip
    config.add_argument("--defaults", action="store_true", help="print the defaults only")
    return parser


FIT_SHORTCUTS = ("name", "galaxies", "filters", "programs", "max_frames", "centre", "workers",
                 "raw_dir", "runs_dir", "csv", "keep_workdirs", "plot")  # fmt: skip
"""Command-line options of stage A that set the configuration key of the same name."""
LATER_SHORTCUTS = ("name", "galaxies", "filters", "programs", "redshifts", "realizations",
                   "workers", "runs_dir", "csv", "keep_workdirs", "plot")  # fmt: skip
"""The same for stages B and C (``--start`` too in C)."""


def _overrides(args: argparse.Namespace, options: Sequence[str]) -> list[dict[str, Any]]:
    overrides: list[dict[str, Any]] = [parse_override(text) for text in args.overrides]
    shortcuts = {
        option: str(value) if isinstance(value, Path) else value
        for option in options
        if (value := getattr(args, option, None)) is not None
    }
    if getattr(args, "start", None) is not None:
        shortcuts["start"] = args.start
    overrides.append(shortcuts)
    return overrides


def _stage_settings(paths: Sequence[Path], stage: Stage) -> list[dict[str, Any]]:
    """The settings of ``stage`` in stage files and pipeline files (``run`` and its section)."""
    from cmod.pipeline_config import stage_settings

    return stage_settings(paths, stage)


def _config(args: argparse.Namespace) -> RunConfig:
    return load_config((), [*_stage_settings(args.configs, "A"),
                            *_overrides(args, FIT_SHORTCUTS)])  # fmt: skip


SHARED_SHORTCUTS = ("name", "galaxies", "filters", "programs", "workers", "runs_dir", "csv",
                    "keep_workdirs", "plot")  # fmt: skip
"""Shortcut options that every stage has: with ``cmod run`` they set every stage."""


def _pipeline_config(args: argparse.Namespace) -> PipelineConfig:
    """The pipeline files; ``--set`` keys are dotted from the section (``A_fit.ellipse.sma``,
    ``run.workers``). The shortcut options win over the files: the shared ones
    (:data:`SHARED_SHORTCUTS`) set every stage, the others stage A. With ``--resume`` stage A
    keeps the run's settings (only ``--workers`` may change)."""
    from cmod.pipeline_config import load_pipeline_config

    resume = getattr(args, "resume", None) is not None
    overrides: list[dict[str, Any]] = [parse_override(text) for text in args.overrides]
    (shortcuts,) = _overrides(argparse.Namespace(**{**vars(args), "overrides": []}),
                              FIT_SHORTCUTS)  # fmt: skip
    shared = {k: v for k, v in shortcuts.items() if k in SHARED_SHORTCUTS}
    for stage, name in STAGE_DIRS.items():
        if stage == "A" and not resume:
            overrides.append({name: shortcuts})
        elif stage != "A" and shared:
            overrides.append({name: {k: v for k, v in shared.items()
                                     if stage != "B" or k != "plot"}})  # fmt: skip
    if getattr(args, "stages", None) is not None:
        overrides.append({"stages": args.stages})
    return load_pipeline_config(args.configs, overrides, resume=resume)


def _synthetic_config(paths: Sequence[Path], overrides: Sequence[dict[str, Any]] = ()) -> Any:
    from cmod.synthetic_run import load_synthetic_config

    return load_synthetic_config((), [*_stage_settings(paths, "B"), *overrides])


def _recover_config(paths: Sequence[Path], overrides: Sequence[dict[str, Any]] = ()) -> Any:
    from cmod.recover_run import load_recover_config

    return load_recover_config((), [*_stage_settings(paths, "C"), *overrides])


CONSOLE_HANDLER = "cmod-console"


def _is_progress(record: logging.LogRecord) -> bool:
    """Progress messages every few frames, replaced by the bars on a terminal."""
    return bool(getattr(record, "progress", False))


def _setup_console(verbose: bool, console: Console) -> None:
    """Console log: rich on a terminal (with progress bars), plain text otherwise."""
    root = logging.getLogger()
    for old in [h for h in root.handlers if h.get_name() == CONSOLE_HANDLER]:
        root.removeHandler(old)  # main() called twice in one process (tests)
    handler: logging.Handler
    if console.is_terminal:
        handler = RichHandler(console=console, show_path=False, log_time_format="%H:%M:%S")
        handler.addFilter(lambda record: not _is_progress(record))
    else:
        handler = logging.StreamHandler(sys.stderr)
        handler.setFormatter(
            logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%H:%M:%S")
        )
    handler.set_name(CONSOLE_HANDLER)
    if not verbose:  # library warnings (numpy, photutils, scipy) only in the cube logs
        handler.addFilter(lambda record: record.name != "py.warnings")
    handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    root.addHandler(handler)
    root.setLevel(logging.DEBUG if verbose else logging.INFO)
    for noisy in ("matplotlib", "PIL"):
        logging.getLogger(noisy).setLevel(logging.WARNING)


def _dry_run(config: RunConfig) -> int:
    cubes = find_cubes(config.raw_dir, config.galaxies, config.filters)
    for cube in cubes:
        logger.info("%-10s %-9s %s", cube.galaxy, cube.filter, cube.path)
    logger.info(
        "%d cubes x %d programs = %d tasks, %d workers; nothing run",
        len(cubes),
        len(config.programs),
        len(cubes) * len(config.programs),
        config.workers,
    )
    return EXIT_OK


def _with_progress[ReportT](
    console: Console, call: Callable[[RunProgress | None], ReportT]
) -> ReportT:
    """``call(progress)`` with progress bars on a terminal, without them otherwise."""
    if console.is_terminal:
        with ProgressBars(console) as bars:
            return call(bars)
    return call(None)


def _figures(run_dir: Path, stage: Stage, enabled: bool) -> None:
    """The figures of a stage that just ended (``plot: true``); a figure that fails is only
    a warning, the results are already written."""
    if not enabled:
        return
    from cmod.plotting import load_plot_config, plot_stage

    try:
        written = plot_stage(run_dir, stage, load_plot_config())
    except Exception as exc:  # the stage itself ended
        logger.warning("no figures of stage %s: %s (cmod plot %s)", stage, exc, run_dir)
        return
    if written:
        logger.info("%d figures in %s", len(written), written[0].parent.parent)


def _stored_plot(run_dir: Path, stage: Stage, plot: bool | None) -> bool:
    """``plot`` of a resumed stage: the option if given, else that of its config.yaml."""
    if plot is not None:
        return plot
    config = output_dir(run_dir, stage) / "config.yaml"
    return bool(read_yaml(config).get("plot", True)) if config.is_file() else True


def _run_synthetic(source: Path, config: SyntheticConfig, argv: Sequence[str],
                   console: Console, new_run: bool = False) -> bool:  # fmt: skip
    from cmod.synthetic_run import synthetic

    report = _with_progress(console, lambda progress: synthetic(
        source, config, argv=argv, progress=progress, new_run=new_run))  # fmt: skip
    return report.ok


def _run_recover(source: Path, config: RecoverConfig, argv: Sequence[str],
                 console: Console, new_run: bool = False) -> bool:  # fmt: skip
    from cmod.recover_run import recover

    report = _with_progress(console, lambda progress: recover(
        source, config, argv=argv, progress=progress, new_run=new_run))  # fmt: skip
    _figures(report.run_dir, "C", config.plot)
    return report.ok


RESUME_OPTIONS = frozenset({"workers", "plot"})
"""Settings that may change when a run is resumed."""


def _check_resume_options(args: argparse.Namespace, shortcuts: Sequence[str]) -> None:
    """With ``--resume`` a stage that started keeps the run's configuration: only ``--workers``
    may change (with ``cmod run`` the pipeline files still set the stages not started yet)."""
    changed = [option for option in shortcuts if getattr(args, option, None) is not None]
    if getattr(args, "start", None) is not None:
        changed.append("start")
    extra = [*(f"--{o.replace('_', '-')}" for o in changed if o not in RESUME_OPTIONS),
             *(["--dry-run"] if getattr(args, "dry_run", False) else []),
             *(["--new-run"] if getattr(args, "new_run", False) else [])]  # fmt: skip
    if args.command != "run":
        extra += [*(["CONFIG"] if args.configs else []), *(["--set"] if args.overrides else [])]
    if extra:
        raise ConfigError(f"--resume uses the run's own configuration; not allowed: {extra}")


def _stage_status(run_dir: Path, stage: Stage) -> tuple[Path | None, str | None]:
    """Directory of ``stage`` in ``run_dir`` and its manifest status."""
    try:
        directory = input_dir(run_dir, stage)
    except ConfigError:
        return None, None
    manifest = directory / "manifest.json"
    status = json.loads(manifest.read_text()).get("status") if manifest.is_file() else None
    return directory, status


def _stage_a(args: argparse.Namespace, config: RunConfig | None, argv: Sequence[str],
             console: Console, run_a: bool) -> tuple[Path, bool]:  # fmt: skip
    """Run (or resume) stage A; the run directory and whether every cube ended well."""
    if config is not None:
        from cmod.run import run

        report = _with_progress(console, lambda progress: run(config, argv=argv,
                                                              progress=progress))  # fmt: skip
        _figures(report.run_dir, "A", config.plot)
        return report.run_dir, report.ok
    run_dir: Path = args.resume
    _, status = _stage_status(run_dir, "A")
    if not run_a or status in FINISHED:
        if run_a:
            logger.info("stage A of %s already finished", run_dir)
        return run_dir, True
    from cmod.run import resume

    report = _with_progress(console, lambda progress: resume(
        run_dir, argv=argv, progress=progress, workers=args.workers))  # fmt: skip
    _figures(run_dir, "A", _stored_plot(run_dir, "A", args.plot))
    return run_dir, report.ok


def _pipeline(args: argparse.Namespace, argv: Sequence[str], console: Console) -> int:
    """``cmod fit`` (stage A) and ``cmod run`` (the stages of a pipeline into one run)."""
    if args.dry_run and args.resume is not None:
        raise ConfigError("--dry-run only lists the cubes of a new stage A")
    if args.resume is not None:
        _check_resume_options(args, FIT_SHORTCUTS)
    pipeline = _pipeline_config(args) if args.command == "run" else None  # validated up front
    stages: list[Stage] = pipeline.stages if pipeline is not None else ["A"]
    if args.resume is not None:
        config_a = None
    elif stages[0] != "A":
        raise ConfigError("a new run starts at stage A; for an existing run use --resume RUN "
                          "(or cmod synthetic / cmod recover)")  # fmt: skip
    else:
        config_a = pipeline.A_fit if pipeline is not None else _config(args)
    if args.dry_run and config_a is not None:  # (--resume excluded above)
        return _dry_run(config_a)
    run_dir, ok = _stage_a(args, config_a, argv, console, "A" in stages)
    for stage in stages:
        if stage == "A":
            continue
        directory, status = _stage_status(run_dir, stage)
        if directory is not None and status in FINISHED:
            logger.info("stage %s of %s already finished (%s)", stage, run_dir, directory.name)
            continue
        if pipeline is None:  # cmod fit: stage A only
            break
        if output_dir(run_dir, stage).exists():  # started, did not finish
            if args.resume is None:
                raise ConfigError(f"stage {stage} of {run_dir} did not finish ({status}); "
                                  "use --resume")  # fmt: skip
            ok = _resume_stage(stage, run_dir, args.workers, argv, console, args.plot) and ok
        elif stage == "B":
            ok = _run_synthetic(run_dir, pipeline.B_synthetic, argv, console) and ok
        else:
            ok = _run_recover(run_dir, pipeline.C_recovery, argv, console) and ok
    return EXIT_OK if ok else EXIT_FAILED_CUBES


def _resume_stage(stage: Stage, run_dir: Path, workers: int | None, argv: Sequence[str],
                  console: Console, plot: bool | None = None) -> bool:  # fmt: skip
    """Finish an interrupted stage B or C with its own configuration."""
    if stage == "B":
        from cmod.synthetic_run import resume
    else:
        from cmod.recover_run import resume
    logger.info("resuming stage %s of %s with its own configuration", stage, run_dir)
    report = _with_progress(console, lambda progress: resume(
        run_dir, argv=argv, progress=progress, workers=workers))  # fmt: skip
    if stage == "C":
        _figures(run_dir, "C", _stored_plot(run_dir, "C", plot))
    return report.ok


def _later_stage(args: argparse.Namespace, argv: Sequence[str], console: Console) -> int:
    """``cmod synthetic`` and ``cmod recover``."""
    if args.resume:
        _check_resume_options(args, LATER_SHORTCUTS)
        stage: Stage = "B" if args.command == "synthetic" else "C"
        ok = _resume_stage(stage, args.source, args.workers, argv, console,
                           getattr(args, "plot", None))  # fmt: skip
        return EXIT_OK if ok else EXIT_FAILED_CUBES
    overrides = _overrides(args, LATER_SHORTCUTS)
    if args.command == "synthetic":
        ok = _run_synthetic(args.source, _synthetic_config(args.configs, overrides), argv,
                            console, new_run=args.new_run)  # fmt: skip
    else:
        ok = _run_recover(args.source, _recover_config(args.configs, overrides), argv,
                          console, new_run=args.new_run)  # fmt: skip
    return EXIT_OK if ok else EXIT_FAILED_CUBES


PLOT_SHORTCUTS = ("galaxies", "filters", "programs", "format", "latex")


def _plot(args: argparse.Namespace) -> int:
    """``cmod plot``: the figures of one stage, or of every stage of the run with results."""
    from cmod.plotting import load_plot_config, plot_stage

    config = load_plot_config(args.configs, _overrides(args, PLOT_SHORTCUTS))
    stages: list[Stage] = [args.stage] if args.stage else [
        s for s in ("A", "C") if (output_dir(args.source, s) / "results").is_dir()
    ]  # fmt: skip
    if not stages:
        raise ConfigError(f"{args.source} has no results of stage A or C to draw")
    for stage in stages:
        written = plot_stage(args.source, stage, config)
        logger.info("stage %s: %d figures in %s", stage, len(written),
                    written[0].parent.parent if written else args.source)  # fmt: skip
    return EXIT_OK


def _print_config(args: argparse.Namespace) -> int:
    from cmod.defaults import stage_defaults

    try:
        if args.defaults and args.stage == "pipeline":
            from cmod.pipeline_config import PipelineConfig

            config: Any = PipelineConfig()
        elif args.defaults:
            sys.stdout.write(stage_defaults(args.stage))
            return EXIT_OK
        elif args.stage == "A":
            config = _config(args)
        elif args.stage == "pipeline":
            config = _pipeline_config(args)
        else:
            stage_a_only = [f"--{o.replace('_', '-')}" for o in FIT_SHORTCUTS
                            if getattr(args, o) is not None]  # fmt: skip
            if stage_a_only:
                raise ConfigError(f"options of stage A with --stage {args.stage}: "
                                  f"{stage_a_only} (use --set)")  # fmt: skip
            load = _synthetic_config if args.stage == "B" else _recover_config
            config = load(args.configs, _overrides(args, ()))
    except ConfigError as exc:
        sys.stderr.write(f"cmod: {exc}\n")
        return EXIT_USAGE
    sys.stdout.write(dump_config(config))
    return EXIT_OK


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the ``cmod`` command; returns the exit status."""
    args = _parser().parse_args(argv)
    if args.command == "config":
        return _print_config(args)

    console = Console(stderr=True)
    _setup_console(args.verbose, console)
    command = ["cmod", *(argv if argv is not None else sys.argv[1:])]
    try:
        if args.command in ("synthetic", "recover"):
            return _later_stage(args, command, console)
        if args.command == "plot":
            return _plot(args)
        return _pipeline(args, command, console)
    except (ConfigError, CubeSearchError) as exc:
        logger.error("%s", exc)
        return EXIT_USAGE
    except KeyboardInterrupt:
        logger.error("interrupted")
        return 130


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
