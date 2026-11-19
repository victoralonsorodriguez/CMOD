"""Re-run the frozen 2025 Master code (``legacy/master_2025``) to regenerate oracle outputs.

The legacy code expects a fixed layout: it walks ``..`` from its own folder for directories
named ``<GAL>_original_fits/`` and writes ``<GAL>_analysis_V<NN>_<Program>/`` next to them.
This script builds that layout inside ``runs/`` around a *copy* of the code, runs it serially
with the pinned legacy environment, and records a manifest. ``legacy/`` is never modified.

Example::

    uv run python scripts/reproduce_legacy.py --program galfit --filters F150W --quick
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import platform
import shutil
import subprocess
import sys
import time
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Literal

logger = logging.getLogger("reproduce_legacy")

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_LEGACY_DIR = REPO_ROOT / "legacy" / "master_2025"
DEFAULT_RAW_DIR = REPO_ROOT / "data" / "raw" / "muse"
DEFAULT_RUNS_DIR = REPO_ROOT / "runs"
DEFAULT_VENV_PYTHON = REPO_ROOT / ".venv-legacy" / "bin" / "python"

Program = Literal["galfit", "imfit"]
PROGRAM_FLAG: dict[Program, str] = {"galfit": "0", "imfit": "1"}
PROGRAM_LEGACY_NAME: dict[Program, str] = {"galfit": "Galfit", "imfit": "Imfit"}
QUICK_FRAMES = 6
LEGACY_PACKAGES = ("numpy", "scipy", "astropy", "photutils", "pandas", "matplotlib")


@dataclass(frozen=True)
class LegacyTree:
    """Directory layout expected by the legacy code for one program run."""

    root: Path
    code_dir: Path
    galaxy_dir: Path
    cubes_dir: Path


@dataclass
class ProgramRun:
    """Outcome of one legacy program run, as stored in the manifest."""

    program: Program
    command: list[str]
    returncode: int
    seconds: float
    analysis_dir: str | None
    csv_rows: dict[str, int] = field(default_factory=dict)
    psf_md5: str | None = None
    ok: bool = False


def md5sum(path: Path, chunk_size: int = 1 << 20) -> str:
    """Return the hex MD5 digest of a file."""
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def find_cubes(galaxy_raw_dir: Path, filters: Sequence[str]) -> list[Path]:
    """Return the cube of each filter (``*_zSimJ_<filter>.fits``) in ``galaxy_raw_dir``.

    Raises:
        FileNotFoundError: if a filter has no cube.
        ValueError: if a filter matches more than one cube.
    """
    cubes: list[Path] = []
    for band in filters:
        matches = sorted(galaxy_raw_dir.glob(f"*_zSimJ_{band}.fits"))
        if not matches:
            raise FileNotFoundError(f"no cube for filter {band!r} in {galaxy_raw_dir}")
        if len(matches) > 1:
            raise ValueError(f"filter {band!r} matches several cubes: {matches}")
        cubes.append(matches[0])
    return cubes


def clone_file(src: Path, dst: Path) -> None:
    """Copy ``src`` to ``dst``, as an APFS clone (no extra disk space) when possible."""
    if sys.platform == "darwin":
        result = subprocess.run(["cp", "-c", str(src), str(dst)], check=False)
        if result.returncode == 0:
            return
        logger.debug("cp -c failed for %s, falling back to a plain copy", src)
    shutil.copy2(src, dst)


def build_tree(root: Path, legacy_dir: Path, galaxy: str, cubes: Sequence[Path]) -> LegacyTree:
    """Create ``root/{code, <GAL>/<GAL>_original_fits}`` with a copy of the code and cubes."""
    if root.exists():
        raise FileExistsError(f"run directory already exists: {root}")
    code_dir = root / "code"
    galaxy_dir = root / galaxy
    cubes_dir = galaxy_dir / f"{galaxy}_original_fits"
    shutil.copytree(
        legacy_dir, code_dir, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".DS_Store")
    )
    cubes_dir.mkdir(parents=True)
    for cube in cubes:
        clone_file(cube, cubes_dir / cube.name)
    return LegacyTree(root=root, code_dir=code_dir, galaxy_dir=galaxy_dir, cubes_dir=cubes_dir)


def legacy_command(python: Path, program: Program, frames: int | None) -> list[str]:
    """Command line for ``py_analysis.py``: median filter + inout, large PSF, isophote ICs.

    ``frames=None`` analyses the full cube (legacy ``-ar 0``).
    """
    if frames is not None and frames < 1:
        raise ValueError(f"frames must be >= 1 or None, got {frames}")
    return [
        str(python),
        "py_analysis.py",
        "-ap", PROGRAM_FLAG[program],
        "-am", "3",
        "-ar", str(frames or 0),
        "-psf", "0",
        "-ic", "0",
    ]  # fmt: skip


def legacy_env(python: Path, bin_dir: Path | None) -> dict[str, str]:
    """Environment for the legacy run: tools and legacy venv first on PATH, headless plots."""
    path_parts = [str(python.parent)]
    if bin_dir is not None:
        path_parts.insert(0, str(bin_dir))
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join([*path_parts, env.get("PATH", "")])
    env["MPLBACKEND"] = "Agg"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.pop("VIRTUAL_ENV", None)
    return env


def find_analysis_dir(galaxy_dir: Path, galaxy: str, program: Program) -> Path | None:
    """Return the ``<GAL>_analysis_V<NN>_<Program>`` folder written by the legacy run."""
    found = sorted(galaxy_dir.glob(f"{galaxy}_analysis_V*_{PROGRAM_LEGACY_NAME[program]}"))
    return found[-1] if found else None


def count_csv_rows(analysis_dir: Path) -> dict[str, int]:
    """Number of data rows of each per-filter CSV in ``<analysis>/<analysis>_csv/``."""
    csv_dir = analysis_dir / f"{analysis_dir.name}_csv"
    rows: dict[str, int] = {}
    for csv_path in sorted(csv_dir.glob("*.csv")):
        with csv_path.open() as handle:
            rows[csv_path.name] = max(sum(1 for _ in handle) - 1, 0)
    return rows


def tool_version(command: Sequence[str]) -> str | None:
    """First non-empty output line of a version command, or ``None`` if it cannot run."""
    try:
        result = subprocess.run(
            list(command), capture_output=True, text=True, timeout=30, check=False
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    for line in (result.stdout + result.stderr).splitlines():
        if line.strip():
            return line.strip()
    return None


def package_versions(python: Path) -> dict[str, str]:
    """Versions of the legacy environment packages, read with that interpreter."""
    code = (
        "import importlib.metadata as m, json, platform;"
        f"pk={list(LEGACY_PACKAGES)!r};"
        "print(json.dumps({'python': platform.python_version(),"
        " **{p: m.version(p) for p in pk}}))"
    )
    result = subprocess.run(
        [str(python), "-c", code], capture_output=True, text=True, timeout=60, check=True
    )
    versions: dict[str, str] = json.loads(result.stdout)
    return versions


def git_state(repo: Path) -> dict[str, str | bool]:
    """Current commit of ``repo`` and whether the working tree has uncommitted changes."""

    def git(*args: str) -> str:
        return subprocess.run(
            ["git", "-C", str(repo), *args], capture_output=True, text=True, check=True
        ).stdout.strip()

    return {"commit": git("rev-parse", "HEAD"), "dirty": bool(git("status", "--porcelain"))}


def run_program(
    tree: LegacyTree,
    galaxy: str,
    program: Program,
    python: Path,
    frames: int | None,
    bin_dir: Path | None,
    timeout: float,
) -> ProgramRun:
    """Run ``py_analysis.py`` for one program and check its outputs.

    The legacy code swallows analysis errors and exits with 0, so success is judged by the
    CSVs it leaves behind (one per cube, with the expected number of rows), not the exit code.
    """
    command = legacy_command(python, program, frames)
    log_path = tree.root / f"legacy_{program}.log"
    logger.info("running legacy %s in %s (log: %s)", program, tree.code_dir, log_path)
    start = time.monotonic()
    with log_path.open("w") as log:
        try:
            result = subprocess.run(
                command,
                cwd=tree.code_dir,
                env=legacy_env(python, bin_dir),
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=timeout,
                check=False,
            )
            returncode = result.returncode
        except subprocess.TimeoutExpired:
            logger.error("legacy %s timed out after %.0f s", program, timeout)
            returncode = -1
    seconds = time.monotonic() - start

    analysis_dir = find_analysis_dir(tree.galaxy_dir, galaxy, program)
    run = ProgramRun(
        program=program,
        command=command,
        returncode=returncode,
        seconds=round(seconds, 1),
        analysis_dir=str(analysis_dir.relative_to(tree.root)) if analysis_dir else None,
    )
    if analysis_dir is None:
        logger.error("legacy %s wrote no analysis folder; see %s", program, log_path)
        return run

    run.csv_rows = count_csv_rows(analysis_dir)
    psf = analysis_dir / f"psf_{galaxy}_large_flux_norm.fits"
    run.psf_md5 = md5sum(psf) if psf.is_file() else None
    n_cubes = len(list(tree.cubes_dir.glob("*.fits")))
    rows_ok = all(n > 0 and (frames is None or n == frames) for n in run.csv_rows.values())
    run.ok = returncode == 0 and len(run.csv_rows) == n_cubes and rows_ok
    level = logging.INFO if run.ok else logging.ERROR
    logger.log(level, "legacy %s: ok=%s rows=%s (%.0f s)", program, run.ok, run.csv_rows, seconds)
    return run


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """Command-line interface."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--galaxy", default="M84")
    parser.add_argument("--filters", nargs="+", default=["F150W", "EucVISab"])
    parser.add_argument(
        "--program", choices=["galfit", "imfit", "both"], default="both", help="fitting program"
    )
    frames = parser.add_mutually_exclusive_group()
    frames.add_argument("--frames", type=int, default=None, help="first N frames (default: all)")
    frames.add_argument("--quick", action="store_true", help=f"first {QUICK_FRAMES} frames")
    parser.add_argument("--name", default="legacy_master", help="suffix of the run folder")
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW_DIR)
    parser.add_argument("--legacy-dir", type=Path, default=DEFAULT_LEGACY_DIR)
    parser.add_argument("--runs-dir", type=Path, default=DEFAULT_RUNS_DIR)
    parser.add_argument("--python", type=Path, default=DEFAULT_VENV_PYTHON)
    parser.add_argument(
        "--bin-dir",
        type=Path,
        default=Path(os.environ["CMOD_BIN_DIR"]) if "CMOD_BIN_DIR" in os.environ else None,
        help="folder with galfit/imfit, prepended to PATH (default: $CMOD_BIN_DIR)",
    )
    parser.add_argument("--timeout", type=float, default=4 * 3600, help="seconds per program")
    parser.add_argument("-v", "--verbose", action="store_true")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """Build the run tree(s), run the legacy code and write ``manifest.json``.

    Returns 0 only if every program run produced the expected CSVs.
    """
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    if not args.python.is_file():
        logger.error("legacy interpreter not found: %s (see legacy/README.md)", args.python)
        return 2
    frames: int | None = QUICK_FRAMES if args.quick else args.frames
    programs: list[Program] = ["galfit", "imfit"] if args.program == "both" else [args.program]

    cubes = find_cubes(args.raw_dir / args.galaxy, args.filters)
    run_root = args.runs_dir / f"{datetime.now():%Y%m%d_%H%M%S}_{args.name}"
    run_root.mkdir(parents=True)
    logger.info("run folder: %s", run_root)

    env = legacy_env(args.python, args.bin_dir)
    manifest: dict[str, object] = {
        "created": datetime.now().isoformat(timespec="seconds"),
        "repo": git_state(REPO_ROOT),
        "legacy_dir": str(args.legacy_dir.relative_to(REPO_ROOT)),
        "galaxy": args.galaxy,
        "filters": args.filters,
        "frames": frames,
        "host": {"platform": platform.platform(), "machine": platform.machine()},
        "packages": package_versions(args.python),
        "tools": {
            "galfit": tool_version([shutil.which("galfit", path=env["PATH"]) or "galfit", "-help"]),
            "imfit": tool_version(
                [shutil.which("imfit", path=env["PATH"]) or "imfit", "--version"]
            ),
        },
        "inputs": {cube.name: md5sum(cube) for cube in cubes},
        "runs": [],
    }
    runs: list[dict[str, object]] = []
    for program in programs:
        tree = build_tree(run_root / program, args.legacy_dir, args.galaxy, cubes)
        result = run_program(
            tree, args.galaxy, program, args.python, frames, args.bin_dir, args.timeout
        )
        runs.append(asdict(result))
        manifest["runs"] = runs
        (run_root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    all_ok = all(bool(run["ok"]) for run in runs)
    logger.info("manifest: %s (all ok: %s)", run_root / "manifest.json", all_ok)
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
