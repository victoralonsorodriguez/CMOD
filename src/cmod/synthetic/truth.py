"""Stage B.1: truth table, the Sérsic models injected at each redshift (pure functions).

For each selected stage-A frame (one galaxy, filter and program), the fitted Sérsic model is
moved to the frame's redshift on a target grid:

- ``r_e_kpc`` from stage A (local scale of the galaxy), ``r_e_arcsec = r_e_kpc /
  kpc_per_arcsec(z)``, ``r_e = r_e_arcsec / pixel_scale`` of the target. The physical size is
  kept, the angular size follows the redshift: ``intrinsic_r_e_arcsec`` (the stage-A cube, at
  the local distance) and ``true_r_e_arcsec`` differ by ``kpc_per_arcsec(z_local) /
  kpc_per_arcsec(z)``;
- n, q and PA copied; centre at the central pixel of the target image;
- the z = 0 frame is the galaxy at its own (local) redshift: scale and distance at ``z_local``
  (``z_scale`` column), no magnitude shift. Nearby galaxies are much larger than the image
  there; the light of the model outside the image is given by ``true_flux_fraction`` and
  ``truncated`` flags the planes that lose more than 1 %;
- total magnitude shifted by the magnitude law (:func:`magnitude_shift`).

Frames that cannot be injected (failed or suspect stage-A fit) stay in the table with
``status = "skipped"`` and a ``reason``. A stage-A parameter on a limit of the fit is noted in
``on_limit``; the frame is injected (``on_limit="inject"``, default: the Sérsic model is still
valid, but the value was set by the constraint, not by the data) or skipped (``"skip"``). The
target grid can differ per filter (:func:`truth_table`). All the provisional choices are
listed in ``docs/physics_backlog.md``.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Literal

import pandas as pd
from scipy.special import gamma, gammainc, gammaincinv

from cmod.cosmology import DEFAULT_COSMOLOGY, Cosmology, kpc_per_arcsec, luminosity_distance_mpc
from cmod.fitting.galfit import GalfitConstraints
from cmod.fitting.imfit import INOUT_LIMITS

__all__ = [
    "TRUTH_COLUMNS",
    "Limits",
    "MagnitudeLaw",
    "OnLimit",
    "RedshiftRange",
    "RedshiftSelection",
    "TargetGrid",
    "magnitude_shift",
    "select_redshifts",
    "sersic_flux_fraction",
    "sersic_i_e",
    "sersic_total_flux",
    "stage_a_limits",
    "truth_table",
]

MagnitudeLaw = Literal["cosmological", "none"]
"""How the total magnitude changes with z (``none``: size only)."""

OnLimit = Literal["inject", "skip"]
"""What to do with a frame whose stage-A fit has a parameter on a limit."""

Limits = Mapping[str, tuple[float, float]]
"""Absolute ``(low, high)`` range of each fitted parameter (results column names)."""

TRUNCATION_LIMIT = 0.99
"""A plane is ``truncated`` when the image holds less than this fraction of the model's light."""

Z_DECIMALS = 2
"""Frame redshifts are ``round(k * CDELT3, 2)`` (:func:`cmod.frames.frame_redshifts`)."""

TRUTH_COLUMNS = (
    "galaxy", "filter", "program", "z", "status", "reason", "on_limit",
    "intrinsic_r_e", "intrinsic_r_e_arcsec", "intrinsic_r_e_kpc", "intrinsic_n",
    "intrinsic_axis_ratio", "intrinsic_pa_deg", "intrinsic_magnitude",
    "z_scale", "kpc_per_arcsec", "pixel_scale", "zeropoint", "magnitude_shift",
    "true_x", "true_y", "true_magnitude", "true_i_e", "true_r_e", "true_r_e_arcsec",
    "true_r_e_kpc", "true_n", "true_axis_ratio", "true_ellipticity", "true_pa_deg",
    "true_flux_fraction", "truncated",
)  # fmt: skip
"""Columns of the truth table, in order (``*_r_e`` in pixels of the grid of each stage)."""


@dataclass(frozen=True)
class RedshiftRange:
    """Frames with ``low <= z <= high``, every ``step`` from the first one."""

    low: float = 0.0
    high: float = math.inf
    step: float | None = None

    def __post_init__(self) -> None:
        if self.high < self.low:
            raise ValueError(f"empty redshift range [{self.low}, {self.high}]")
        if self.step is not None and not self.step > 0:
            raise ValueError(f"the redshift step must be positive, got {self.step}")


RedshiftSelection = Literal["all"] | Sequence[float] | RedshiftRange
"""Which stage-A frames are injected: every frame, a list, or a range."""


@dataclass(frozen=True)
class TargetGrid:
    """Pixel grid of the target telescope.

    Attributes:
        pixel_scale: arcsec per pixel.
        zeropoint: magnitude of one count (``m = zeropoint - 2.5 log10(counts)``).
        image_size: side of the square image in pixels; odd, so there is one central pixel.
    """

    pixel_scale: float
    zeropoint: float
    image_size: int = 301

    def __post_init__(self) -> None:
        if not self.pixel_scale > 0:
            raise ValueError(f"pixel_scale must be positive, got {self.pixel_scale}")
        if self.image_size < 1 or self.image_size % 2 == 0:
            raise ValueError(f"image_size must be a positive odd number, got {self.image_size}")

    @property
    def centre(self) -> float:
        """Central pixel along both axes, in 1-based FITS coordinates."""
        return (self.image_size + 1) / 2


def select_redshifts(
    available: Sequence[float], selection: RedshiftSelection, z_step: float = 0.05
) -> list[float]:
    """Redshifts of the stage-A frames to inject, in increasing order.

    Args:
        available: redshifts of the stage-A frames.
        selection: ``"all"`` (every frame, z = 0 included), a list of redshifts (each must be a
            frame), or a :class:`RedshiftRange`.
        z_step: redshift step of the cubes; a range step must be a multiple of it.

    Raises:
        ValueError: for a z that is not a frame in a list, a step that is not a
            multiple of ``z_step``, or an empty selection.
    """
    frames = sorted({round(float(z), Z_DECIMALS) for z in available if z >= 0})
    if isinstance(selection, str):
        if selection != "all":
            raise ValueError(f"unknown redshift selection {selection!r}")
        chosen = frames
    elif isinstance(selection, RedshiftRange):
        chosen = [z for z in frames if selection.low <= z <= selection.high]
        if selection.step is not None and chosen:
            ratio = selection.step / z_step
            if not math.isclose(ratio, round(ratio), abs_tol=1e-9):
                raise ValueError(
                    f"the redshift step {selection.step} is not a multiple of {z_step}"
                )
            every = round(ratio)
            chosen = [z for z in chosen if round((z - chosen[0]) / z_step) % every == 0]
    else:
        wanted = [round(float(z), Z_DECIMALS) for z in selection]
        bad = [z for z in wanted if z not in frames]
        if bad:
            raise ValueError(f"not stage-A frames: {bad}")
        chosen = sorted(set(wanted))
    if not chosen:
        raise ValueError("no stage-A frame selected")
    return chosen


def magnitude_shift(
    z: float,
    z_local: float,
    law: MagnitudeLaw = "cosmological",
    cosmology: Cosmology = DEFAULT_COSMOLOGY,
) -> float:
    """Change of the total magnitude when the galaxy moves from ``z_local`` to ``z``.

    ``cosmological`` (provisional, see the backlog):
    ``5 log10[D_L(z) / D_L(z_local)] - 2.5 log10[(1 + z) / (1 + z_local)]``.
    """
    match law:
        case "none":
            return 0.0
        case "cosmological":
            ratio = luminosity_distance_mpc(z, cosmology) / luminosity_distance_mpc(
                z_local, cosmology
            )
            return 5 * math.log10(ratio) - 2.5 * math.log10((1 + z) / (1 + z_local))
        case _:
            raise ValueError(f"unknown magnitude law {law!r}")


def _b_n(n: float) -> float:
    """Sérsic b_n: half of the light within R_e (``gamma(2n, b_n) = Gamma(2n) / 2``)."""
    return float(gammaincinv(2 * n, 0.5))


def sersic_total_flux(i_e: float, r_e: float, n: float, axis_ratio: float) -> float:
    """Total flux of an elliptical Sérsic profile (same units as ``i_e`` times pixels²).

    ``F = 2 pi q r_e^2 I_e n e^{b_n} b_n^{-2n} Gamma(2n)``.
    """
    b = _b_n(n)
    return float(
        2 * math.pi * axis_ratio * r_e**2 * i_e * n * math.exp(b) * b ** (-2 * n) * gamma(2 * n)
    )


def sersic_i_e(total_flux: float, r_e: float, n: float, axis_ratio: float) -> float:
    """Surface brightness at R_e of a Sérsic profile with the given total flux."""
    return total_flux / sersic_total_flux(1.0, r_e, n, axis_ratio)


def sersic_flux_fraction(half_size: float, r_e: float, n: float, axis_ratio: float) -> float:
    """Fraction of a Sérsic profile's light inside a centred square of half-side ``half_size``.

    Uses the light inside the ellipse of semi-major axis ``half_size``, which lies inside the
    square whatever the PA, so it is a lower bound (exact for a circle in its inscribed
    circle); NaN for invalid parameters.
    """
    if not (r_e > 0 and n > 0 and 0 < axis_ratio <= 1 and half_size > 0):
        return math.nan
    return float(gammainc(2 * n, _b_n(n) * (half_size / r_e) ** (1 / n)))


def stage_a_limits(program: str) -> dict[str, tuple[float, float]]:
    """Absolute limits of the default stage-A fits at z > 0 (GALFIT constraints, IMFIT limits)."""
    match program:
        case "galfit":
            c = GalfitConstraints()
            return {"n": c.n, "r_e": c.r_e, "axis_ratio": c.axis_ratio}
        case "imfit":
            lim = INOUT_LIMITS
            return {"n": lim.n, "r_e": lim.r_e, "ellipticity": lim.ellipticity}
        case _:
            raise ValueError(f"unknown program {program!r}")


def _skip_reason(row: Mapping[str, object], limits: Limits) -> str | None:
    """Why the frame cannot be injected (failed, suspect or non-finite stage-A fit)."""
    if row["status"] != "ok":
        return "stage-A fit failed"
    suspect = str(row.get("suspect") or "")
    if suspect:
        return f"stage-A parameters flagged as suspect: {suspect}"
    for name in limits:
        if not math.isfinite(float(row[name])):  # type: ignore[arg-type]
            return f"stage-A {name} is not finite"
    return None


def _limit_note(row: Mapping[str, object], limits: Limits) -> str:
    """The stage-A parameters on a limit of the fit (``""`` if none)."""
    notes = []
    for name, (low, high) in limits.items():
        value = float(row[name])  # type: ignore[arg-type]
        tolerance = 1e-4 * (high - low)
        if value <= low + tolerance or value >= high - tolerance:
            notes.append(f"stage-A {name} = {value:g} on its limit [{low:g}, {high:g}]")
    return "; ".join(notes)


def _intrinsic_magnitude(row: Mapping[str, object], zeropoint: float) -> float:
    """Stage-A total magnitude: fitted by GALFIT, from the Sérsic parameters for IMFIT."""
    magnitude = float(row["magnitude"])  # type: ignore[arg-type]
    if math.isfinite(magnitude):
        return magnitude
    values = [float(row[c]) for c in ("i_e", "r_e", "n", "axis_ratio")]  # type: ignore[arg-type]
    if not all(math.isfinite(v) and v > 0 for v in values):
        return math.nan
    return zeropoint - 2.5 * math.log10(sersic_total_flux(*values))


def truth_table(
    stage_a: pd.DataFrame,
    redshifts: RedshiftSelection,
    grid: TargetGrid | Mapping[str, TargetGrid],
    z_local: float,
    *,
    stage_a_zeropoint: float = 25.0,
    law: MagnitudeLaw = "cosmological",
    cosmology: Cosmology = DEFAULT_COSMOLOGY,
    limits: Mapping[str, Limits] | None = None,
    on_limit: OnLimit = "inject",
    z_step: float = 0.05,
) -> pd.DataFrame:
    """Truth table of every (galaxy, filter, program) of a stage-A results table.

    Args:
        stage_a: stage-A results (``cmod.results`` columns) of one galaxy.
        redshifts: frames to inject (:func:`select_redshifts`).
        grid: target pixel grid, one for every filter or one per filter name.
        z_local: the galaxy's own redshift (for the magnitude law).
        stage_a_zeropoint: zeropoint of the stage-A counts (IMFIT magnitudes).
        law: magnitude law.
        cosmology: cosmology of the scales and distances.
        limits: absolute limits of the stage-A fit per program (:func:`stage_a_limits` by
            default); a parameter on a limit is noted in ``on_limit``.
        on_limit: inject such frames (default) or skip them.
        z_step: redshift step of the cubes.

    Returns:
        One row per selected frame with :data:`TRUTH_COLUMNS`.

    Raises:
        ValueError: if the table holds more than one galaxy, or another stage than A.
    """
    if stage_a.empty:
        return pd.DataFrame(columns=list(TRUTH_COLUMNS))
    if stage_a["galaxy"].nunique() != 1:
        raise ValueError("the stage-A table must hold one galaxy")
    if set(stage_a["stage"]) != {"A"}:
        raise ValueError(f"expected stage A only, got {sorted(set(stage_a['stage']))}")
    if on_limit not in ("inject", "skip"):
        raise ValueError(f"on_limit must be 'inject' or 'skip', got {on_limit!r}")
    rows: list[dict[str, object]] = []
    for (filter_name, program), cube in stage_a.groupby(["filter", "program"], sort=True):
        if isinstance(grid, TargetGrid):
            filter_grid = grid
        elif str(filter_name) in grid:
            filter_grid = grid[str(filter_name)]
        else:
            raise ValueError(f"no target grid for filter {filter_name!r}")
        program_limits = (limits or {}).get(str(program)) or stage_a_limits(str(program))
        by_z = {round(float(r["z"]), Z_DECIMALS): r for r in cube.to_dict("records")}
        for z in select_redshifts(list(by_z), redshifts, z_step):
            rows.append(
                _truth_row(
                    by_z[z],
                    z,
                    filter_grid,
                    z_local,
                    stage_a_zeropoint,
                    law,
                    cosmology,
                    program_limits,
                    on_limit,
                )
            )
    return pd.DataFrame(rows, columns=list(TRUTH_COLUMNS))


def _truth_row(
    row: Mapping[str, object],
    z: float,
    grid: TargetGrid,
    z_local: float,
    stage_a_zeropoint: float,
    law: MagnitudeLaw,
    cosmology: Cosmology,
    limits: Limits,
    on_limit: OnLimit = "inject",
) -> dict[str, object]:
    z_scale = z if z > 0 else z_local  # nothing is at z = 0: the galaxy where it is
    scale = kpc_per_arcsec(z_scale, cosmology)
    shift = magnitude_shift(z_scale, z_local, law, cosmology)
    intrinsic_magnitude = _intrinsic_magnitude(row, stage_a_zeropoint)
    r_e_kpc = float(row["r_e_kpc"])  # type: ignore[arg-type]
    r_e_arcsec = r_e_kpc / scale
    r_e = r_e_arcsec / grid.pixel_scale
    n, axis_ratio = float(row["n"]), float(row["axis_ratio"])  # type: ignore[arg-type]
    magnitude = intrinsic_magnitude + shift
    flux = 10 ** (-0.4 * (magnitude - grid.zeropoint))
    reason = _skip_reason(row, limits)
    note = "" if reason else _limit_note(row, limits)
    if note and on_limit == "skip":
        reason = note
    i_e = sersic_i_e(flux, r_e, n, axis_ratio) if reason is None else math.nan
    fraction = sersic_flux_fraction((grid.image_size - 1) / 2, r_e, n, axis_ratio)
    return {
        "galaxy": row["galaxy"],
        "filter": row["filter"],
        "program": row["program"],
        "z": z,
        "status": "skipped" if reason else "ok",
        "reason": reason or "",
        "on_limit": note,
        "intrinsic_r_e": row["r_e"],
        "intrinsic_r_e_arcsec": row["r_e_arcsec"],
        "intrinsic_r_e_kpc": r_e_kpc,
        "intrinsic_n": n,
        "intrinsic_axis_ratio": axis_ratio,
        "intrinsic_pa_deg": row["pa_deg"],
        "intrinsic_magnitude": intrinsic_magnitude,
        "z_scale": z_scale,
        "kpc_per_arcsec": scale,
        "pixel_scale": grid.pixel_scale,
        "zeropoint": grid.zeropoint,
        "magnitude_shift": shift,
        "true_x": grid.centre,
        "true_y": grid.centre,
        "true_magnitude": magnitude,
        "true_i_e": i_e,
        "true_r_e": r_e,
        "true_r_e_arcsec": r_e_arcsec,
        "true_r_e_kpc": r_e_kpc,
        "true_n": n,
        "true_axis_ratio": axis_ratio,
        "true_ellipticity": 1 - axis_ratio,
        "true_pa_deg": row["pa_deg"],
        "true_flux_fraction": fraction,
        "truncated": bool(fraction < TRUNCATION_LIMIT),
    }
