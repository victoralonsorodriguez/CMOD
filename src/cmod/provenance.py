"""Provenance of results: code version and commit, and the input files they come from."""

from __future__ import annotations

import hashlib
import platform
import subprocess
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from importlib import metadata
from pathlib import Path

import cmod

__all__ = [
    "PACKAGES",
    "environment",
    "file_info",
    "git_state",
    "md5sum",
    "provenance",
    "tool_version",
]

PACKAGES = ("numpy", "scipy", "astropy", "photutils", "pandas", "pyarrow", "pydantic", "pyyaml")
"""Packages whose versions are recorded in a run manifest."""


def git_state(path: Path | None = None) -> tuple[str | None, bool | None]:
    """``(commit, dirty)`` of the git checkout containing ``path`` (the package by default).

    ``(None, None)`` when the code is not in a git checkout (e.g. installed from a wheel).
    """
    where = path or Path(cmod.__file__).parent
    try:
        commit = subprocess.run(
            ["git", "-C", str(where), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
            timeout=10,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "-C", str(where), "status", "--porcelain", "--untracked-files=no"],
            capture_output=True,
            text=True,
            check=True,
            timeout=10,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return None, None
    return commit, bool(status.strip())


def _utc(timestamp: float) -> str:
    return datetime.fromtimestamp(timestamp, tz=UTC).isoformat(timespec="seconds")


def file_info(path: Path) -> dict[str, object]:
    """Name, size in bytes and last modification time (UTC) of an input file."""
    stat = path.stat()
    return {"path": str(path), "bytes": stat.st_size, "modified_utc": _utc(stat.st_mtime)}


def provenance(inputs: Sequence[Path]) -> dict[str, object]:
    """Version, commit and creation time of a result, plus size and date of its inputs."""
    commit, dirty = git_state()
    return {
        "cmod_version": cmod.__version__,
        "git_commit": commit,
        "git_dirty": dirty,
        "created_utc": datetime.now(tz=UTC).isoformat(timespec="seconds"),
        "inputs": [file_info(p) for p in sorted(inputs)],
    }


def md5sum(path: Path, chunk_size: int = 1 << 20) -> str:
    """MD5 of a file, read in chunks."""
    digest = hashlib.md5()
    with path.open("rb") as stream:
        while chunk := stream.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def tool_version(command: Sequence[str]) -> str | None:
    """First output line of a program's version or help command; ``None`` if it cannot run."""
    try:
        completed = subprocess.run(
            list(command), capture_output=True, text=True, timeout=30, check=False
        )
    except (OSError, subprocess.SubprocessError):
        return None
    lines = (completed.stdout + completed.stderr).splitlines()
    return next((line.strip() for line in lines if line.strip()), None)


def environment(executables: Mapping[str, Sequence[str]]) -> dict[str, object]:
    """Python, platform, package and fitting-program versions.

    Args:
        executables: program name -> command that prints its version (first line kept).
    """
    packages: dict[str, str | None] = {}
    for name in PACKAGES:
        try:
            packages[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            packages[name] = None
    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": packages,
        "programs": {name: tool_version(cmd) for name, cmd in executables.items()},
    }
