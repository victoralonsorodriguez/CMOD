"""Command line: ``cmod run`` and ``cmod config``.

Settings come from the defaults, then the YAML files given, then ``--set KEY=VALUE`` and the
shortcut options (``--galaxies``, ``--filters``…), in that order. Examples::

    cmod run configs/runs/m84_validation.yaml
    cmod run --galaxies M84 --filters F150W --programs galfit --max-frames 3 --name quick
    cmod run configs/runs/all.yaml --workers 4 --set psf.path=data/psf/psf_small.fits
    cmod config configs/runs/m84_validation.yaml     # print the resolved configuration
    cmod config --defaults                           # print every default
"""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

from rich.console import Console
from rich.logging import RichHandler

import cmod
from cmod.config import ConfigError, RunConfig, dump_config, load_config, parse_override
from cmod.cubes import CubeSearchError, find_cubes
from cmod.fitting import CENTRE_MODES
from cmod.progress import ProgressBars

if TYPE_CHECKING:
    from cmod.run import RunReport

__all__ = ["main"]

logger = logging.getLogger("cmod.cli")

EXIT_OK, EXIT_FAILED_CUBES, EXIT_USAGE = 0, 1, 2


def _add_config_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "configs", nargs="*", type=Path, metavar="CONFIG", help="YAML files, applied in order"
    )
    parser.add_argument(
        "--set",
        dest="overrides",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="override one setting, e.g. ellipse.sma=40 or psf.path=psf.fits (repeatable)",
    )
    parser.add_argument("--name", help="run name (directory suffix)")
    parser.add_argument("--galaxies", nargs="+", metavar="GALAXY", help="e.g. M84 NGC1309")
    parser.add_argument("--filters", nargs="+", metavar="FILTER", help="e.g. F150W EucVISab")
    parser.add_argument("--programs", nargs="+", choices=["galfit", "imfit"])
    parser.add_argument("--max-frames", type=int, metavar="N", help="fit only the first N frames")
    parser.add_argument(
        "--centre",
        choices=CENTRE_MODES,
        help="centre window around the z=0 centre (anchored, default), the previous fit "
        "(chained, 2025) or none (free)",
    )
    parser.add_argument("--workers", type=int, metavar="N", help="cubes fitted in parallel")
    parser.add_argument("--raw-dir", type=Path, help="directory with one folder per galaxy")
    parser.add_argument("--runs-dir", type=Path, help="where run directories are created")
    parser.add_argument("--csv", action="store_true", default=None, help="also write CSV tables")
    parser.add_argument(
        "--keep-workdirs",
        action="store_true",
        default=None,
        help="keep every fit directory (by default only those of failed fits)",
    )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cmod", description="Sérsic fits of CMOD cubes with GALFIT and IMFIT."
    )
    parser.add_argument("--version", action="version", version=f"cmod {cmod.__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    run = commands.add_parser("run", help="fit cubes into a new run directory")
    _add_config_arguments(run)
    run.add_argument(
        "--dry-run", action="store_true", help="show the cubes that would run, run nothing"
    )
    run.add_argument(
        "--resume",
        type=Path,
        metavar="RUN_DIR",
        help="finish an interrupted run in place, with its own configuration (only --workers, "
        "--full, --inject-config and -v may be given)",
    )
    run.add_argument(
        "--full",
        action="store_true",
        help="after stage A, run stages B and C (cmod inject) into the same run directory",
    )
    run.add_argument(
        "--inject-config",
        nargs="+",
        type=Path,
        default=[],
        metavar="CONFIG",
        help="YAML files of stages B and C (with --full)",
    )
    run.add_argument("-v", "--verbose", action="store_true", help="debug output on the console")

    inject = commands.add_parser(
        "inject", help="stages B and C (synthetic injection and recovery) on a stage-A run"
    )
    inject.add_argument("stage_a", type=Path, metavar="STAGE_A_RUN", help="stage-A run directory")
    inject.add_argument(
        "configs", nargs="*", type=Path, metavar="CONFIG", help="YAML files, applied in order"
    )
    inject.add_argument("--set", dest="overrides", action="append", default=[],
                        metavar="KEY=VALUE", help="override a setting, e.g. seed=1")  # fmt: skip
    inject.add_argument("--name", help="run name (directory suffix)")
    inject.add_argument("--galaxies", nargs="+", metavar="GALAXY")
    inject.add_argument("--filters", nargs="+", metavar="FILTER")
    inject.add_argument("--programs", nargs="+", choices=["galfit", "imfit"])
    inject.add_argument("--redshifts", nargs="+", type=float, metavar="Z",
                        help="frames to inject (default: all)")  # fmt: skip
    inject.add_argument("--realizations", type=int, metavar="N")
    inject.add_argument("--start", choices=["moments", "isophotes", "perturbed_truth", "inout"],
                        help="start of the stage-C fits")  # fmt: skip
    inject.add_argument("--workers", type=int, metavar="N")
    inject.add_argument("--runs-dir", type=Path)
    inject.add_argument("--csv", action="store_true", default=None)
    inject.add_argument("--keep-workdirs", action="store_true", default=None)
    inject.add_argument("-v", "--verbose", action="store_true", help="debug output on the console")

    config = commands.add_parser("config", help="print the resolved configuration")
    _add_config_arguments(config)
    config.add_argument("--defaults", action="store_true", help="print the defaults only")
    return parser


SHORTCUTS = {
    "name": "name",
    "galaxies": "galaxies",
    "filters": "filters",
    "programs": "programs",
    "max_frames": "max_frames",
    "centre": "centre",
    "workers": "workers",
    "raw_dir": "raw_dir",
    "runs_dir": "runs_dir",
    "csv": "csv",
    "keep_workdirs": "keep_workdirs",
}
"""Command-line option -> configuration key."""


def _config(args: argparse.Namespace) -> RunConfig:
    overrides: list[dict[str, Any]] = [parse_override(text) for text in args.overrides]
    shortcuts = {
        key: value
        for option, key in SHORTCUTS.items()
        if (value := getattr(args, option)) is not None
    }
    for key in ("raw_dir", "runs_dir"):
        if key in shortcuts:
            shortcuts[key] = str(shortcuts[key])
    overrides.append(shortcuts)
    return load_config(args.configs, overrides)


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


INJECT_SHORTCUTS = {
    "name": "name",
    "galaxies": "galaxies",
    "filters": "filters",
    "programs": "programs",
    "redshifts": "redshifts",
    "realizations": "realizations",
    "workers": "workers",
    "runs_dir": "runs_dir",
    "csv": "csv",
    "keep_workdirs": "keep_workdirs",
}


def _inject(args: argparse.Namespace, argv: Sequence[str], console: Console) -> int:
    from cmod.inject import inject, load_inject_config  # heavy imports only when running

    overrides: list[dict[str, Any]] = [parse_override(text) for text in args.overrides]
    shortcuts: dict[str, Any] = {
        key: value
        for option, key in INJECT_SHORTCUTS.items()
        if (value := getattr(args, option)) is not None
    }
    if "runs_dir" in shortcuts:
        shortcuts["runs_dir"] = str(shortcuts["runs_dir"])
    if args.start is not None:
        shortcuts["recovery"] = {"start": args.start}
    overrides.append(shortcuts)
    config = load_inject_config(args.configs, overrides)
    if console.is_terminal:
        with ProgressBars(console) as bars:
            report = inject(args.stage_a, config, argv=argv, progress=bars)
    else:
        report = inject(args.stage_a, config, argv=argv)
    return EXIT_OK if report.ok else EXIT_FAILED_CUBES


RESUME_OPTIONS = frozenset({"workers"})
"""Settings that may change when a run is resumed."""


def _resume(args: argparse.Namespace, argv: Sequence[str], console: Console) -> RunReport:
    from cmod.run import resume

    changed = [option for option in SHORTCUTS if getattr(args, option) is not None]
    extra = [*(["CONFIG"] if args.configs else []), *(["--set"] if args.overrides else []),
             *(f"--{o.replace('_', '-')}" for o in changed if o not in RESUME_OPTIONS),
             *(["--dry-run"] if args.dry_run else [])]  # fmt: skip
    if extra:
        raise ConfigError(f"--resume uses the run's own configuration; not allowed: {extra}")
    if console.is_terminal:
        with ProgressBars(console) as bars:
            return resume(args.resume, argv=argv, progress=bars, workers=args.workers)
    return resume(args.resume, argv=argv, workers=args.workers)


def _full(
    stage_a: Path, configs: Sequence[Path], argv: Sequence[str], console: Console, ok: bool
) -> int:
    """Stages B and C on the stage-A run just made, into its ``B/`` and ``C/``."""
    from cmod.inject import inject, load_inject_config

    config = load_inject_config(configs)
    if console.is_terminal:
        with ProgressBars(console) as bars:
            report = inject(stage_a, config, argv=argv, progress=bars, run_dir=stage_a)
    else:
        report = inject(stage_a, config, argv=argv, run_dir=stage_a)
    return EXIT_OK if ok and report.ok else EXIT_FAILED_CUBES


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the ``cmod`` command; returns the exit status."""
    args = _parser().parse_args(argv)
    if args.command == "config":
        try:
            config = RunConfig() if args.defaults else _config(args)
        except ConfigError as exc:
            sys.stderr.write(f"cmod: {exc}\n")
            return EXIT_USAGE
        sys.stdout.write(dump_config(config))
        return EXIT_OK

    console = Console(stderr=True)
    _setup_console(args.verbose, console)
    try:
        command = ["cmod", *(argv if argv is not None else sys.argv[1:])]
        if args.command == "inject":
            return _inject(args, command, console)
        if args.resume is not None:
            report = _resume(args, command, console)
        else:
            config = _config(args)
            if args.dry_run:
                return _dry_run(config)
            from cmod.run import run  # heavy imports only when running

            if console.is_terminal:
                with ProgressBars(console) as bars:
                    report = run(config, argv=command, progress=bars)
            else:
                report = run(config, argv=command)
        if args.full:
            return _full(report.run_dir, args.inject_config, command, console, report.ok)
    except (ConfigError, CubeSearchError) as exc:
        logger.error("%s", exc)
        return EXIT_USAGE
    except KeyboardInterrupt:
        logger.error("interrupted")
        return 130
    return EXIT_OK if report.ok else EXIT_FAILED_CUBES


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
