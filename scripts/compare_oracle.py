"""Compare a legacy analysis folder against an oracle, layer by layer.

Both folders have the layout written by ``legacy/master_2025`` (``<GAL>_analysis_*``)::

    <analysis>/
        psf_<GAL>_large_flux_norm.fits         PSF (when generated)
        *_csv/<cube>_<Program>.csv             fit results, one row per frame
        <cube>/<cube>_counts.fits              counts cube
        <cube>/<cube>_z<z>_counts.fits         counts frame per redshift
        <cube>/<cube>_z0.00_counts_isophote.csv  isophote table used as initial conditions

Layers are compared in data-flow order (cube counts -> frame counts -> isophotes -> PSF ->
results), so the first failing layer points to where the data diverge. The default tolerance
is exact equality. Writes ``comparison.csv`` (one row per compared item) and ``comparison.md``
(summary per layer and cube) to ``--out``.

Usage::

    uv run python scripts/compare_oracle.py --run runs/<stamp>/imfit/M84/M84_analysis_V01_Imfit \
        --oracle data/oracle/master_2025/imfit
"""

from __future__ import annotations

import argparse
import csv
import logging
import math
import re
import sys
from collections.abc import Iterable, Sequence
from dataclasses import asdict, dataclass, fields
from pathlib import Path

import numpy as np
from astropy.io import fits

logger = logging.getLogger("compare_oracle")

LAYERS = ("cube_counts", "frame_counts", "isophote", "psf", "results", "coverage")
"""Layers in data-flow order."""

KEY_COLUMNS = (
    "X_cent",
    "Y_cent",
    "Mag",
    "I_e",
    "Eff_rad",
    "Eff_rad_arcsec",
    "Ind",
    "Ax_rat",
    "Pos_ang",
)
"""Result columns compared by default (kpc columns are derived and never compared)."""

FRAME_RE = re.compile(r"_z(?P<z>\d+\.\d+)_counts\.fits$")


@dataclass(frozen=True)
class Diff:
    """Outcome of comparing one item (a frame, a table column, a PSF...)."""

    layer: str
    cube: str
    item: str
    n_values: int
    n_diff: int
    max_abs: float
    max_rel: float
    passed: bool
    note: str = ""


def compare_arrays(
    layer: str,
    cube: str,
    item: str,
    actual: np.ndarray,
    expected: np.ndarray,
    rtol: float = 0.0,
    atol: float = 0.0,
) -> Diff:
    """Compare two arrays element-wise; NaNs in the same place count as equal."""
    if actual.shape != expected.shape:
        note = f"shape {actual.shape} != {expected.shape}"
        return Diff(layer, cube, item, int(actual.size), -1, math.nan, math.nan, False, note)
    a = np.asarray(actual, dtype=np.float64)
    b = np.asarray(expected, dtype=np.float64)
    note = "" if actual.dtype == expected.dtype else f"dtype {actual.dtype} != {expected.dtype}"
    nan_a, nan_b = np.isnan(a), np.isnan(b)
    nan_mismatch = nan_a != nan_b
    both = ~(nan_a | nan_b)
    abs_diff = np.abs(a - b)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel_diff = np.where(b != 0, abs_diff / np.abs(b), np.where(abs_diff == 0, 0.0, np.inf))
    differs = (both & (abs_diff > 0)) | nan_mismatch
    outside = (both & (abs_diff > atol + rtol * np.abs(b))) | nan_mismatch
    max_abs = float(abs_diff[both].max()) if both.any() else 0.0
    max_rel = float(rel_diff[both].max()) if both.any() else 0.0
    passed = not outside.any() and not note
    return Diff(layer, cube, item, int(a.size), int(differs.sum()), max_abs, max_rel, passed, note)


def read_table(path: Path) -> dict[str, list[str]]:
    """Read a CSV file into ``{column: values}`` (values kept as strings)."""
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"{path} has no header")
        columns: dict[str, list[str]] = {name: [] for name in reader.fieldnames}
        for row in reader:
            for name in reader.fieldnames:
                columns[name].append(row[name])
    return columns


def to_float(values: Sequence[str]) -> np.ndarray | None:
    """Convert a column to floats, or return None if any value is not numeric."""
    try:
        return np.array([float(v) for v in values], dtype=np.float64)
    except ValueError:
        return None


def compare_tables(
    layer: str,
    cube: str,
    actual: dict[str, list[str]],
    expected: dict[str, list[str]],
    columns: Iterable[str] | None = None,
    rtol: float = 0.0,
    atol: float = 0.0,
) -> list[Diff]:
    """Compare the columns of two tables with the same rows; one Diff per column."""
    names = [c for c in expected if c in actual] if columns is None else list(columns)
    diffs: list[Diff] = []
    for name in names:
        if name not in actual or name not in expected:
            where = "run" if name not in actual else "oracle"
            diffs.append(
                Diff(layer, cube, name, 0, -1, math.nan, math.nan, False, f"missing in {where}")
            )
            continue
        a, b = to_float(actual[name]), to_float(expected[name])
        if a is None or b is None:
            n_diff = sum(x != y for x, y in zip(actual[name], expected[name], strict=False))
            same_len = len(actual[name]) == len(expected[name])
            note = "text column" if same_len else "row count differs"
            diffs.append(
                Diff(
                    layer,
                    cube,
                    name,
                    len(actual[name]),
                    n_diff,
                    math.nan,
                    math.nan,
                    same_len and n_diff == 0,
                    note,
                )
            )
            continue
        diffs.append(compare_arrays(layer, cube, name, a, b, rtol, atol))
    return diffs


def redshift_column(table: dict[str, list[str]]) -> str:
    """Name of the redshift column (``z`` for GALFIT, ``Z`` for IMFIT)."""
    for name in table:
        if name.lower() == "z":
            return name
    raise ValueError("results table has no z column")


def select_rows(table: dict[str, list[str]], keep: Sequence[int]) -> dict[str, list[str]]:
    """Return a table with only the given row indices."""
    return {name: [values[i] for i in keep] for name, values in table.items()}


def align_on_z(
    actual: dict[str, list[str]], expected: dict[str, list[str]]
) -> tuple[dict[str, list[str]], dict[str, list[str]], list[str], list[str]]:
    """Keep the redshifts present in both tables, in the oracle's order.

    Returns both reduced tables, the common redshifts and those only in the run.
    """
    za = [f"{float(v):.4f}" for v in actual[redshift_column(actual)]]
    zb = [f"{float(v):.4f}" for v in expected[redshift_column(expected)]]
    index_a = {z: i for i, z in enumerate(za)}
    common = [z for z in zb if z in index_a]
    only_run = [z for z in za if z not in set(zb)]
    keep_a = [index_a[z] for z in common]
    keep_b = [i for i, z in enumerate(zb) if z in index_a]
    return select_rows(actual, keep_a), select_rows(expected, keep_b), common, only_run


def find_cube_dirs(analysis_dir: Path) -> dict[str, Path]:
    """Map cube name -> folder, for the subfolders that hold ``<cube>_counts.fits``."""
    return {
        p.name: p
        for p in sorted(analysis_dir.iterdir())
        if p.is_dir() and (p / f"{p.name}_counts.fits").is_file()
    }


def find_results_csv(analysis_dir: Path, cube: str) -> Path | None:
    """Results table of a cube (``*_csv/<cube>_<Program>.csv``), if present."""
    matches = sorted(analysis_dir.glob(f"*_csv/{cube}_*.csv"))
    return matches[0] if matches else None


def frame_files(cube_dir: Path) -> dict[str, Path]:
    """Map redshift string (as in the file name) -> counts frame."""
    frames: dict[str, Path] = {}
    for path in sorted(cube_dir.iterdir()):
        match = FRAME_RE.search(path.name)
        if match and path.name.startswith(cube_dir.name):
            frames[match["z"]] = path
    return frames


def compare_fits(
    layer: str, cube: str, item: str, actual: Path, expected: Path, rtol: float, atol: float
) -> Diff:
    """Compare the primary data of two FITS files."""
    a = fits.getdata(actual)
    b = fits.getdata(expected)
    return compare_arrays(layer, cube, item, np.asarray(a), np.asarray(b), rtol, atol)


def compare_cube(
    run_dir: Path,
    oracle_dir: Path,
    cube: str,
    columns: Sequence[str] | None,
    rtol: float,
    atol: float,
) -> list[Diff]:
    """Compare every layer of one cube; items missing in the run are skipped, not failed."""
    run_cube, oracle_cube = run_dir / cube, oracle_dir / cube
    diffs = [
        compare_fits(
            "cube_counts",
            cube,
            "cube",
            run_cube / f"{cube}_counts.fits",
            oracle_cube / f"{cube}_counts.fits",
            rtol,
            atol,
        )
    ]

    run_frames, oracle_frames = frame_files(run_cube), frame_files(oracle_cube)
    for z in sorted(run_frames, key=float):
        if z not in oracle_frames:
            diffs.append(
                Diff(
                    "frame_counts",
                    cube,
                    f"z={z}",
                    0,
                    -1,
                    math.nan,
                    math.nan,
                    False,
                    "frame missing in oracle",
                )
            )
            continue
        diffs.append(
            compare_fits(
                "frame_counts", cube, f"z={z}", run_frames[z], oracle_frames[z], rtol, atol
            )
        )

    iso_name = f"{cube}_z0.00_counts_isophote.csv"
    if (run_cube / iso_name).is_file() and (oracle_cube / iso_name).is_file():
        diffs += compare_tables(
            "isophote",
            cube,
            read_table(run_cube / iso_name),
            read_table(oracle_cube / iso_name),
            rtol=rtol,
            atol=atol,
        )

    run_csv, oracle_csv = find_results_csv(run_dir, cube), find_results_csv(oracle_dir, cube)
    if run_csv is None or oracle_csv is None:
        where = "run" if run_csv is None else "oracle"
        diffs.append(
            Diff(
                "results",
                cube,
                "table",
                0,
                -1,
                math.nan,
                math.nan,
                False,
                f"results CSV missing in {where}",
            )
        )
        return diffs
    oracle_table = read_table(oracle_csv)
    n_oracle = len(oracle_table[redshift_column(oracle_table)])
    actual, expected, common, only_run = align_on_z(read_table(run_csv), oracle_table)
    note = f"{len(common)} of {n_oracle} oracle frames"
    if only_run:
        note += f"; {len(only_run)} frames not in oracle"
    passed = bool(common) and not only_run
    diffs.append(
        Diff(
            "coverage",
            cube,
            "frames",
            len(common) + len(only_run),
            len(only_run),
            math.nan,
            math.nan,
            passed,
            note,
        )
    )
    selected = None if columns is None else [c for c in columns if c in expected or c in actual]
    diffs += compare_tables("results", cube, actual, expected, selected, rtol, atol)
    return diffs


def compare_analysis(
    run_dir: Path,
    oracle_dir: Path,
    columns: Sequence[str] | None = KEY_COLUMNS,
    rtol: float = 0.0,
    atol: float = 0.0,
) -> list[Diff]:
    """Compare a run analysis folder against an oracle analysis folder.

    Only the cubes present in the run are compared (an oracle may hold more filters).
    ``columns=None`` compares every shared results column.
    """
    run_cubes = find_cube_dirs(run_dir)
    if not run_cubes:
        raise FileNotFoundError(f"no cube folders (<cube>/<cube>_counts.fits) in {run_dir}")
    oracle_cubes = find_cube_dirs(oracle_dir)
    diffs: list[Diff] = []
    for psf in sorted(run_dir.glob("psf_*_flux_norm.fits")):
        if (oracle_dir / psf.name).is_file():
            diffs.append(compare_fits("psf", "-", psf.name, psf, oracle_dir / psf.name, rtol, atol))
        else:
            diffs.append(
                Diff("psf", "-", psf.name, 0, -1, math.nan, math.nan, True, "not saved in oracle")
            )
    for cube in run_cubes:
        if cube not in oracle_cubes:
            diffs.append(
                Diff(
                    "cube_counts",
                    cube,
                    "cube",
                    0,
                    -1,
                    math.nan,
                    math.nan,
                    False,
                    "cube missing in oracle",
                )
            )
            continue
        logger.info("comparing %s", cube)
        diffs += compare_cube(run_dir, oracle_dir, cube, columns, rtol, atol)
    order = {layer: i for i, layer in enumerate(LAYERS)}
    return sorted(diffs, key=lambda d: (d.cube, order[d.layer]))


def summarise(diffs: Sequence[Diff]) -> list[dict[str, str]]:
    """One summary row per (cube, layer): items, failures and the worst differences."""
    rows: list[dict[str, str]] = []
    keys = sorted({(d.cube, d.layer) for d in diffs}, key=lambda k: (k[0], LAYERS.index(k[1])))
    for cube, layer in keys:
        group = [d for d in diffs if d.cube == cube and d.layer == layer]
        failed = [d for d in group if not d.passed]
        max_rel = max((d.max_rel for d in group if not math.isnan(d.max_rel)), default=math.nan)
        worst = max(group, key=lambda d: -1.0 if math.isnan(d.max_rel) else d.max_rel)
        rows.append(
            {
                "cube": cube,
                "layer": layer,
                "items": str(len(group)),
                "failed": str(len(failed)),
                "max_rel": "-" if math.isnan(max_rel) else f"{max_rel:.3g}",
                "worst_item": worst.item if not math.isnan(max_rel) and max_rel > 0 else "-",
                "status": "ok" if not failed else "FAIL",
                "notes": "; ".join(sorted({d.note for d in group if d.note})),
            }
        )
    return rows


def write_report(
    diffs: Sequence[Diff], out_dir: Path, run_dir: Path, oracle_dir: Path, rtol: float, atol: float
) -> tuple[Path, Path]:
    """Write ``comparison.csv`` (all items) and ``comparison.md`` (summary)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path, md_path = out_dir / "comparison.csv", out_dir / "comparison.md"
    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[f.name for f in fields(Diff)])
        writer.writeheader()
        writer.writerows(asdict(d) for d in diffs)

    summary = summarise(diffs)
    header = list(summary[0]) if summary else []
    lines = [
        "# Oracle comparison",
        "",
        f"- run: `{run_dir}`",
        f"- oracle: `{oracle_dir}`",
        f"- tolerance: rtol={rtol:g}, atol={atol:g}",
        f"- result: **{'PASS' if all(d.passed for d in diffs) else 'FAIL'}**",
        "",
        "| " + " | ".join(header) + " |",
        "| " + " | ".join("---" for _ in header) + " |",
    ]
    lines += ["| " + " | ".join(row.values()) + " |" for row in summary]
    md_path.write_text("\n".join(lines) + "\n")
    return csv_path, md_path


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    """Command-line interface."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--run", type=Path, required=True, help="analysis folder of the run")
    parser.add_argument("--oracle", type=Path, required=True, help="analysis folder of the oracle")
    parser.add_argument("--out", type=Path, help="report folder (default: parent of --run)")
    parser.add_argument("--rtol", type=float, default=0.0, help="relative tolerance (default 0)")
    parser.add_argument("--atol", type=float, default=0.0, help="absolute tolerance (default 0)")
    parser.add_argument(
        "--all-columns", action="store_true", help="compare every shared results column"
    )
    parser.add_argument("-v", "--verbose", action="store_true")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    """Run the comparison; exit 0 if everything matches, 1 if not, 2 on missing input."""
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    if args.rtol < 0 or args.atol < 0:
        logger.error("tolerances must be non-negative")
        return 2
    for path in (args.run, args.oracle):
        if not path.is_dir():
            logger.error("not a folder: %s", path)
            return 2
    try:
        diffs = compare_analysis(
            args.run, args.oracle, None if args.all_columns else KEY_COLUMNS, args.rtol, args.atol
        )
    except FileNotFoundError as exc:
        logger.error("%s", exc)
        return 2
    out_dir = args.out if args.out is not None else args.run.parent
    csv_path, md_path = write_report(diffs, out_dir, args.run, args.oracle, args.rtol, args.atol)
    failed = [d for d in diffs if not d.passed]
    logger.info("%d items compared, %d outside tolerance", len(diffs), len(failed))
    logger.info("report: %s, %s", md_path, csv_path)
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
