"""Finding the input cubes: ``<raw_dir>/<GALAXY>/<prefix>_zSimJ_<FILTER>.fits``.

The galaxy is the directory name (as in the catalogue, e.g. ``M84``); the filter is the last
part of the file name (e.g. ``m84_VBIN018_SL_zSimJ_F150W.fits`` -> ``F150W``).
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from cmod import catalogs

__all__ = ["CUBE_PATTERN", "CubeFile", "CubeSearchError", "filter_name", "find_cubes"]

CUBE_PATTERN = re.compile(r"^.+_zSimJ_(?P<filter>[A-Za-z0-9]+)\.fits$")
"""File name of an input cube; the group ``filter`` is the filter name."""


class CubeSearchError(ValueError):
    """The requested cubes are not where they should be."""


@dataclass(frozen=True)
class CubeFile:
    """One input cube: one galaxy seen through one filter."""

    galaxy: str
    filter: str
    path: Path


def filter_name(path: Path) -> str | None:
    """Filter of a cube file name, or ``None`` if the name is not that of an input cube."""
    match = CUBE_PATTERN.match(path.name)
    return match["filter"] if match else None


def _galaxy_cubes(galaxy_dir: Path) -> dict[str, Path]:
    cubes: dict[str, Path] = {}
    for path in sorted(galaxy_dir.glob("*.fits")):
        name = filter_name(path)
        if name is None:
            continue
        if name in cubes:
            raise CubeSearchError(f"two cubes for filter {name} in {galaxy_dir}")
        cubes[name] = path
    return cubes


def find_cubes(
    raw_dir: Path,
    galaxies: Sequence[str] | Literal["all"] = "all",
    filters: Sequence[str] | Literal["all"] = "all",
) -> list[CubeFile]:
    """Input cubes of the requested galaxies and filters, sorted by galaxy and filter.

    ``"all"`` galaxies are those of the catalogue with a directory in ``raw_dir``; ``"all"``
    filters are those present for each galaxy. Cubes of filters missing from the catalogue
    are ignored with ``"all"``.

    Raises:
        CubeSearchError: if ``raw_dir``, a requested galaxy directory or a requested filter is
            missing, or a directory holds two cubes of one filter.
    """
    if not raw_dir.is_dir():
        raise CubeSearchError(f"input directory not found: {raw_dir}")
    known = catalogs.galaxies()
    if galaxies == "all":
        names = sorted(name for name in known if (raw_dir / name).is_dir())
        if not names:
            raise CubeSearchError(f"no galaxy directories in {raw_dir}")
    else:
        names = list(galaxies)
        if missing := [name for name in names if not (raw_dir / name).is_dir()]:
            raise CubeSearchError(f"no directory in {raw_dir} for {', '.join(missing)}")

    found: list[CubeFile] = []
    for galaxy in names:
        cubes = _galaxy_cubes(raw_dir / galaxy)
        if filters == "all":
            selected = sorted(name for name in cubes if name in catalogs.filters())
        else:
            selected = list(filters)
            if missing := [name for name in selected if name not in cubes]:
                raise CubeSearchError(
                    f"{galaxy}: no cube for {', '.join(missing)} in {raw_dir / galaxy}"
                )
        found += [CubeFile(galaxy, name, cubes[name]) for name in selected]
    if not found:
        raise CubeSearchError(f"no input cubes found in {raw_dir}")
    return found
