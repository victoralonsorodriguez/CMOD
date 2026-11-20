"""Provenance of results: code version and commit, and the input files they come from."""

from __future__ import annotations

import subprocess
from collections.abc import Sequence
from datetime import UTC, datetime
from pathlib import Path

import cmod

__all__ = ["file_info", "git_state", "provenance"]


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
