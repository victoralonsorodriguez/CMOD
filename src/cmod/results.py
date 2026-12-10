"""Results tables: one row per frame and analysis setup, one file per galaxy.

Migrated from ``galfit_create_dataframe``/``imfit_create_dataframe`` in
``legacy/master_2025/py_dataframe.py``. Differences from the 2025 CSVs, all on purpose:

- one table per galaxy with every filter, program and stage, keys as columns (2025 wrote one
  CSV per filter and program); the filter's photometric system and wavelength are columns;
- GALFIT and IMFIT share the same columns: GALFIT fits the total ``magnitude``, IMFIT the
  surface brightness ``i_e`` at R_e, and the other one is derived from the Sérsic integral
  (``F = 2 pi q R_e^2 I_e n e^{b_n} b_n^{-2n} Gamma(2n)``, :func:`sersic_total_flux`) with no
  error (``*_err`` NaN); both ``axis_ratio`` and ``ellipticity`` are filled;
- the position angle is folded into [-90, 90) for both programs (2025 stored IMFIT's as
  ``PA - 180``, which matches only for PA > 90);
- derived values are not rounded (2025 rounded arcsec and kpc to 3 decimals);
- failed fits are rows with ``status = "failed"`` and their error message;
- the analysis setup is in the rows: ``mode`` (original, medfilt, inout, medinout, as in the
  bachelor thesis), ``initial_conditions`` (isophotes or manual) and ``centre`` (chained,
  anchored or free; 2025 was chained), so tables of different runs can be put together;
- each file carries its provenance (code version, commit, input sizes and dates).

The kpc scale is an input of each row; :mod:`cmod.cosmology` says which redshift it comes
from (the galaxy's local one at native resolution, as in stage A).
"""

from __future__ import annotations

import json
import math
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from cmod import catalogs
from cmod.fitting import FitResult
from cmod.fitting.base import at_limit
from cmod.pipeline import CubeResult, FrameFit
from cmod.provenance import provenance
from cmod.synthetic.truth import sersic_i_e, sersic_total_flux

__all__ = [
    "COLUMNS",
    "KEYS",
    "cube_frame",
    "fold_pa",
    "frame_row",
    "merge",
    "read_results",
    "write_results",
]

PARAMETERS = ("x", "y", "magnitude", "i_e", "r_e", "n", "axis_ratio", "ellipticity", "pa_deg")
"""Fitted parameters; each has a ``<name>_err`` column."""

KEYS = ("galaxy", "filter", "program", "stage", "mode", "initial_conditions", "centre", "z")
"""Columns that identify a row."""

COLUMNS = (
    "galaxy", "filter", "system", "wavelength", "program", "stage", "mode",
    "initial_conditions", "centre", "z", "status", "error",
    *(c for p in PARAMETERS for c in (p, f"{p}_err")),
    "r_e_arcsec", "r_e_arcsec_err", "kpc_per_arcsec", "r_e_kpc", "r_e_kpc_err",
    "chi2", "chi2_nu", "suspect", "flags", "at_limit", "seconds",
)  # fmt: skip
"""Columns of a results table, in order (``wavelength`` in Å). ``at_limit``: the fitted
parameters that ended on a limit of the fit (centre window, n, R_e…), space-separated."""

TEXT_COLUMNS = frozenset(
    {
        "galaxy",
        "filter",
        "system",
        "program",
        "stage",
        "mode",
        "initial_conditions",
        "centre",
        "status",
        "error",
        "suspect",
        "flags",
        "at_limit",
    }
)
"""Columns holding text; all the others are floats."""

METADATA_KEY = b"cmod"
NAN = math.nan


def fold_pa(pa_deg: float) -> float:
    """Position angle folded into [-90, 90) (orientations are defined modulo 180)."""
    return (pa_deg + 90) % 180 - 90


def _complete_photometry(values: dict[str, float | None], zeropoint: float) -> None:
    """Derive the magnitude from I_e (IMFIT) or I_e from the magnitude (GALFIT), in place."""
    shape = [values[p] for p in ("r_e", "n", "axis_ratio")]
    if not all(v is not None and math.isfinite(v) and v > 0 for v in shape):
        return
    r_e, n, q = (float(v) for v in shape)  # type: ignore[arg-type]
    magnitude, i_e = values["magnitude"], values["i_e"]
    if magnitude is None and i_e is not None and i_e > 0:
        values["magnitude"] = zeropoint - 2.5 * math.log10(sersic_total_flux(i_e, r_e, n, q))
    elif i_e is None and magnitude is not None and math.isfinite(magnitude):
        values["i_e"] = sersic_i_e(10 ** (-0.4 * (magnitude - zeropoint)), r_e, n, q)


def _parameters(result: FitResult, zeropoint: float | None = None) -> dict[str, float]:
    """Fitted values and errors, completing q/ellipticity (and the photometry, given the
    zero point) and folding the PA."""
    model, errors = result.model, result.errors
    values: dict[str, float | None] = {p: getattr(model, p) for p in PARAMETERS}
    errs: dict[str, float | None] = {p: errors.get(p) for p in PARAMETERS}
    if values["axis_ratio"] is None and values["ellipticity"] is not None:
        values["axis_ratio"] = 1 - values["ellipticity"]
        errs["axis_ratio"] = errs["ellipticity"]
    if values["ellipticity"] is None and values["axis_ratio"] is not None:
        values["ellipticity"] = 1 - values["axis_ratio"]
        errs["ellipticity"] = errs["axis_ratio"]
    if zeropoint is not None:
        _complete_photometry(values, zeropoint)
    values["pa_deg"] = fold_pa(model.pa_deg)
    row: dict[str, float] = {}
    for p in PARAMETERS:
        value, err = values[p], errs[p]
        row[p] = NAN if value is None else float(value)
        row[f"{p}_err"] = NAN if err is None else float(err)
    return row


def frame_row(
    frame_fit: FrameFit,
    galaxy: str,
    filter_name: str,
    program: str,
    stage: str,
    pixel_scale: float,
    kpc_per_arcsec: float,
    mode: str = "medinout",
    initial_conditions: str = "isophotes",
    centre: str = "chained",
    zeropoint: float | None = None,
) -> dict[str, object]:
    """One results row for one fitted (or failed) frame.

    ``mode``, ``initial_conditions`` and ``centre`` describe the analysis setup (defaults: as
    in 2025). With the ``zeropoint`` of the frame, the magnitude of IMFIT and the I_e of
    GALFIT are derived from the Sérsic integral (2025 left them empty).

    Raises:
        KeyError: if the filter is not in the catalogue (``cmod/data/filters.yaml``).
    """
    info = catalogs.filter_info(filter_name)
    row: dict[str, object] = {
        "galaxy": galaxy,
        "filter": filter_name,
        "system": info.system,
        "wavelength": info.wavelength,
        "program": program,
        "stage": stage,
        "mode": mode,
        "initial_conditions": initial_conditions,
        "centre": centre,
        "z": frame_fit.z,
        "status": frame_fit.status,
        "error": frame_fit.error or "",
        "seconds": frame_fit.seconds,
    }
    if frame_fit.result is None:
        row.update({c: NAN for p in PARAMETERS for c in (p, f"{p}_err")})
        row.update({"chi2": NAN, "chi2_nu": NAN, "suspect": "", "flags": "", "at_limit": ""})
    else:
        row.update(_parameters(frame_fit.result, zeropoint))
        row.update(
            {
                "chi2": frame_fit.result.chi2,
                "chi2_nu": frame_fit.result.chi2_nu,
                "suspect": ",".join(sorted(frame_fit.result.suspect)),
                "flags": " ".join(frame_fit.result.flags),
                "at_limit": " ".join(at_limit(frame_fit.result)),
            }
        )
    r_e, r_e_err = float(row["r_e"]), float(row["r_e_err"])  # type: ignore[arg-type]
    row["r_e_arcsec"] = r_e * pixel_scale
    row["r_e_arcsec_err"] = r_e_err * pixel_scale
    row["kpc_per_arcsec"] = kpc_per_arcsec
    row["r_e_kpc"] = r_e * pixel_scale * kpc_per_arcsec
    row["r_e_kpc_err"] = r_e_err * pixel_scale * kpc_per_arcsec
    return row


def _frame(rows: Sequence[Mapping[str, object]]) -> pd.DataFrame:
    df = pd.DataFrame(list(rows), columns=list(COLUMNS))
    dtypes = {c: (object if c in TEXT_COLUMNS else "float64") for c in COLUMNS}
    return df.astype(dtypes)


def cube_frame(
    result: CubeResult, galaxy: str, filter_name: str, pixel_scale: float, kpc_per_arcsec: float
) -> pd.DataFrame:
    """Results of one cube, one row per frame, sorted by z."""
    setup = result.settings
    rows = [
        frame_row(
            f,
            galaxy,
            filter_name,
            result.backend,
            result.stage,
            pixel_scale,
            kpc_per_arcsec,
            mode=setup.mode,
            initial_conditions=result.initial_conditions,
            centre=setup.centre,
            zeropoint=setup.zeropoint,
        )
        for f in sorted(result.fits, key=lambda f: f.z)
    ]
    return _frame(rows)


def merge(frames: Iterable[pd.DataFrame]) -> pd.DataFrame:
    """Concatenate cube tables, sorted by the key columns."""
    parts = list(frames)
    if not parts:
        return _frame([])
    if any(list(part.columns) != list(COLUMNS) for part in parts):
        raise ValueError("not CMOD results tables (columns differ)")
    df = pd.concat(parts, ignore_index=True)
    return df.sort_values(list(KEYS), ignore_index=True)


def write_results(
    df: pd.DataFrame,
    out_dir: Path,
    inputs: Mapping[str, Sequence[Path]],
    csv: bool = False,
) -> list[Path]:
    """Write one ``<galaxy>.parquet`` per galaxy in ``out_dir`` (and ``.csv`` if asked).

    Args:
        df: results of one or more galaxies.
        out_dir: output directory (created if needed).
        inputs: input cubes of each galaxy; their size and date go into the file metadata,
            with the code version and commit (see :func:`cmod.provenance.provenance`).
        csv: also write a CSV next to each parquet file.

    Raises:
        FileExistsError: if an output file exists (results are never overwritten).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    for galaxy, part in df.groupby("galaxy", sort=True):
        name = str(galaxy)
        paths = [out_dir / f"{name}.parquet"] + ([out_dir / f"{name}.csv"] if csv else [])
        if existing := [p for p in paths if p.exists()]:
            raise FileExistsError(f"results already exist: {existing}")
        part = part.sort_values(list(KEYS), ignore_index=True)
        arrow = pa.Table.from_pandas(part, preserve_index=False)
        meta = json.dumps(provenance(list(inputs.get(name, []))), default=str)
        arrow = arrow.replace_schema_metadata({**(arrow.schema.metadata or {}), METADATA_KEY: meta})
        pq.write_table(arrow, paths[0])
        if csv:
            part.to_csv(paths[1], index=False)
        written += paths
    return written


def read_results(path: Path) -> pd.DataFrame:
    """Read one ``<galaxy>.parquet`` or every one in a directory, as one table.

    The provenance of each file is in ``df.attrs["provenance"]`` (file stem -> metadata).
    """
    files = sorted(path.glob("*.parquet")) if path.is_dir() else [path]
    if not files:
        raise FileNotFoundError(f"no results (*.parquet) in {path}")
    frames, meta = [], {}
    for file in files:
        arrow = pq.read_table(file)
        df = arrow.to_pandas()
        if "centre" not in df.columns:  # tables written before the centre modes: 2025 chain
            df["centre"] = "chained"
        if "at_limit" not in df.columns:  # tables written before the limits were recorded
            df["at_limit"] = ""
        if missing := [c for c in COLUMNS if c not in df.columns]:
            raise ValueError(f"{file} is not a CMOD results table (missing {missing})")
        raw = (arrow.schema.metadata or {}).get(METADATA_KEY)
        meta[file.stem] = json.loads(raw) if raw else {}
        frames.append(df[list(COLUMNS)])
    result = merge(frames)
    result.attrs["provenance"] = meta
    return result
