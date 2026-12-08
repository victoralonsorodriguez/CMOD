"""Stage C for one synthetic cube: refit every plane and compare with the truth.

The planes are fitted in order of z (needed by the ``inout`` start). A plane whose start or
fit fails stays in the table with ``status = "failed"`` and the reason, like stage A.
"""

from __future__ import annotations

import logging
import math
import shutil
import time
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from cmod.fitting.base import FitError, FitResult, SersicModel
from cmod.recovery.refit import Program, RefitSettings, refit
from cmod.recovery.starts import (
    Perturbation,
    StartError,
    StartMode,
    complete,
    isophote_start,
    moments_start,
    perturbed_truth,
    rescale,
)
from cmod.results import fold_pa
from cmod.synthetic.cube import SyntheticCube
from cmod.synthetic.model import true_model
from cmod.synthetic.truth import TRUTH_COLUMNS, TargetGrid

__all__ = ["RECOVERY_COLUMNS", "recover_cube", "recovery_frame"]

logger = logging.getLogger(__name__)

FloatArray = NDArray[np.floating]

PARAMETERS = ("x", "y", "magnitude", "i_e", "r_e", "n", "axis_ratio", "ellipticity", "pa_deg")
START_PARAMETERS = ("x", "y", "magnitude", "r_e", "n", "axis_ratio", "pa_deg")
TRUTH_KEPT = tuple(c for c in TRUTH_COLUMNS if c not in {"status", "reason"})

RECOVERY_COLUMNS = (
    *TRUTH_KEPT, "realization", "seed", "stage", "status", "reason", "start_mode",
    *(f"start_{p}" for p in START_PARAMETERS),
    *(c for p in PARAMETERS for c in (p, f"{p}_err")),
    "r_e_arcsec", "r_e_kpc", "chi2", "chi2_nu", "suspect", "flags", "seconds",
)  # fmt: skip
"""Columns of the stage-C results: the truth, the start and the recovered parameters."""

PlaneCallback = Callable[[int, int, float], None]


def _start(
    mode: StartMode,
    image: FloatArray,
    sigma: FloatArray,
    mask: NDArray[np.integer] | None,
    truth: Mapping[str, object],
    grid: TargetGrid,
    seed: int,
    perturbation: Perturbation | None,
) -> SersicModel:
    match mode:
        case "moments":
            return moments_start(image, sigma, grid.zeropoint, mask)
        case "isophotes":
            return isophote_start(image, sigma, grid.zeropoint, mask)
        case "perturbed_truth":
            rng = np.random.default_rng([seed, 1])  # not the generator of the background
            return perturbed_truth(true_model(truth), rng, grid.zeropoint, perturbation)
        case _:
            raise ValueError(f"{mode!r} is not a start of a single plane")


def _fitted(result: FitResult, grid: TargetGrid, kpc_per_arcsec: float) -> dict[str, object]:
    """Recovered values and errors (both parametrisations, PA folded, R_e in arcsec and kpc)."""
    model = complete(result.model, grid.zeropoint)
    errors = dict(result.errors)
    if "ellipticity" in errors and "axis_ratio" not in errors:
        errors["axis_ratio"] = errors["ellipticity"]
    if "axis_ratio" in errors and "ellipticity" not in errors:
        errors["ellipticity"] = errors["axis_ratio"]
    row: dict[str, object] = {}
    for name in PARAMETERS:
        value = getattr(model, name)
        row[name] = math.nan if value is None else float(value)
        row[f"{name}_err"] = float(errors.get(name, math.nan))
    row["pa_deg"] = fold_pa(float(row["pa_deg"]))  # type: ignore[arg-type]
    row["r_e_arcsec"] = model.r_e * grid.pixel_scale
    row["r_e_kpc"] = model.r_e * grid.pixel_scale * kpc_per_arcsec
    row["chi2"], row["chi2_nu"] = result.chi2, result.chi2_nu
    row["suspect"] = ",".join(sorted(result.suspect))
    row["flags"] = " ".join(result.flags)
    return row


def recover_cube(
    cube: SyntheticCube,
    truth: pd.DataFrame,
    grid: TargetGrid,
    psf: FloatArray,
    program: Program,
    workdir: Path,
    *,
    start: StartMode = "moments",
    inout_first: StartMode = "moments",
    perturbation: Perturbation | None = None,
    settings: RefitSettings | None = None,
    realization: int = 0,
    label: str = "",
    keep_workdirs: bool = False,
    on_plane: PlaneCallback | None = None,
) -> list[dict[str, object]]:
    """Refit every plane of a synthetic cube; one results row per plane.

    Args:
        cube: synthetic cube (stage B).
        truth: truth-table rows of its galaxy, filter and program (one per plane at least).
        grid, psf: target grid and PSF of the cube.
        program: program of the chain.
        workdir: directory for the fit directories (``z1.00/``…).
        start: start of each plane; ``inout`` starts from the previous plane's fit.
        inout_first: start of the first plane (and after a failure) with ``inout``.
        perturbation: of the ``perturbed_truth`` start.
        settings: constraints, timeout and executables of the fits.
        realization: index of the cube (goes to the rows).
        label: prefix of the log messages.
        keep_workdirs: keep the fit directories of good fits too.
        on_plane: progress callback ``(done, total, z)``.
    """
    if inout_first == "inout":
        raise ValueError("inout_first must be a start of a single plane")
    by_z = {round(float(row["z"]), 2): row for row in truth.to_dict("records")}
    rows: list[dict[str, object]] = []
    previous: tuple[SersicModel, Mapping[str, object]] | None = None
    total = cube.n_planes
    report = on_plane or (lambda done, n, z: None)
    report(0, total, cube.redshifts[0] if total else 0.0)
    for index, (z, seed) in enumerate(zip(cube.redshifts, cube.seeds, strict=True)):
        t0 = time.perf_counter()
        truth_row = by_z[round(z, 2)]
        image, sigma = cube.image[index], cube.sigma[index]
        mask = None if cube.mask is None else cube.mask[index]
        row: dict[str, object] = {c: truth_row.get(c) for c in TRUTH_KEPT}
        row.update({"realization": realization, "seed": seed, "stage": "C"})
        mode: StartMode = start
        try:
            if start == "inout" and previous is not None:
                fit, prev_truth = previous
                first_model = rescale(
                    fit,
                    float(prev_truth["kpc_per_arcsec"]) / float(truth_row["kpc_per_arcsec"]),  # type: ignore[arg-type]
                    float(truth_row["magnitude_shift"]) - float(prev_truth["magnitude_shift"]),  # type: ignore[arg-type]
                    grid.zeropoint,
                )
            else:
                mode = inout_first if start == "inout" else start
                first_model = _start(mode, image, sigma, mask, truth_row, grid, seed, perturbation)
            row["start_mode"] = mode
            row.update({f"start_{p}": getattr(first_model, p) for p in START_PARAMETERS})
            fit_dir = workdir / f"z{z:.2f}"
            result = refit(image, sigma, first_model, grid, psf, program, fit_dir, mask, settings)
        except (StartError, FitError) as exc:
            logger.warning("%s: z=%.2f %s failed: %s", label, z, row.get("start_mode", mode), exc)
            row.update({"status": "failed", "reason": f"{type(exc).__name__}: {exc}"})
            row.setdefault("start_mode", mode)
            previous = None
        else:
            row.update(_fitted(result, grid, float(truth_row["kpc_per_arcsec"])))
            row.update({"status": "ok", "reason": ""})
            previous = (result.model, truth_row)
            if not keep_workdirs:
                shutil.rmtree(fit_dir, ignore_errors=True)
            logger.debug("%s: z=%.2f %s chi2_nu=%.4f", label, z, result.model, result.chi2_nu)
        row["seconds"] = time.perf_counter() - t0
        rows.append(row)
        report(index + 1, total, z)
    return rows


def recovery_frame(rows: Sequence[Mapping[str, object]]) -> pd.DataFrame:
    """Results table of stage C with :data:`RECOVERY_COLUMNS` in order."""
    return pd.DataFrame(list(rows), columns=list(RECOVERY_COLUMNS))
