"""Stage B for one (galaxy, filter, program): synthetic cubes from the truth table.

The model of every injected z is rendered once (:func:`cmod.synthetic.model.render_model`)
and reused by every realization, which only draws a new background
(:func:`cmod.synthetic.background.plane_seed` gives each plane its seed). Skipped frames of
the truth table have no plane.
"""

from __future__ import annotations

import shutil
from collections.abc import Callable, Iterator
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from cmod.fitting.base import SersicModel
from cmod.synthetic.background import Background, plane_seed
from cmod.synthetic.cube import SyntheticCube
from cmod.synthetic.model import Program, render_model, true_model
from cmod.synthetic.truth import TargetGrid

__all__ = ["Renderer", "build_cubes", "render_models"]

FloatArray = NDArray[np.floating]

Renderer = Callable[[SersicModel, Path], FloatArray]
"""Renders a model into a work directory (default: :func:`render_model` of the chain)."""


def render_models(
    truth: pd.DataFrame,
    renderer: Renderer,
    workdir: Path,
    keep_workdirs: bool = False,
) -> tuple[list[float], FloatArray]:
    """Noiseless model of every injected (``status == "ok"``) row, in increasing z.

    Returns:
        The redshifts and the models, shape ``(n_planes, size, size)``.
    """
    rows = truth[truth["status"] == "ok"].sort_values("z")
    redshifts: list[float] = []
    planes: list[FloatArray] = []
    for row in rows.to_dict("records"):
        z = float(row["z"])
        plane_dir = workdir / f"model_z{z:.2f}"
        planes.append(renderer(true_model(row), plane_dir))
        redshifts.append(z)
        if not keep_workdirs:
            shutil.rmtree(plane_dir, ignore_errors=True)
    if not planes:
        return [], np.empty((0, 0, 0))
    return redshifts, np.stack(planes)


def build_cubes(
    truth: pd.DataFrame,
    grid: TargetGrid,
    psf: FloatArray,
    background: Background,
    program: Program,
    realizations: int,
    seed: int,
    workdir: Path,
    *,
    renderer: Renderer | None = None,
    meta: dict[str, str | float | int | bool] | None = None,
    keep_workdirs: bool = False,
) -> Iterator[SyntheticCube]:
    """Synthetic cubes of one (galaxy, filter, program), one per realization.

    Args:
        truth: truth-table rows of one galaxy, filter and program.
        grid: target grid.
        psf: target PSF.
        background: background of the realizations.
        program: program of the chain (renders the model).
        realizations: number of cubes.
        seed: seed of the run.
        workdir: directory for the model renders.
        renderer: model renderer (default: the chain's program with ``grid`` and ``psf``).
        meta: extra header keywords of every cube.
        keep_workdirs: keep the render directories.

    Raises:
        ValueError: if the truth rows hold more than one galaxy, filter or program, or
            ``realizations < 1``.
    """
    if realizations < 1:
        raise ValueError(f"realizations must be >= 1, got {realizations}")
    keys = truth[["galaxy", "filter", "program"]].drop_duplicates()
    if len(keys) != 1:
        raise ValueError("the truth rows must hold one galaxy, filter and program")
    galaxy, filter_name, truth_program = keys.iloc[0]
    if truth_program != program:
        raise ValueError(f"truth rows of {truth_program}, chain of {program}")
    render = renderer or (
        lambda model, directory: render_model(model, grid, psf, program, directory)
    )
    redshifts, models = render_models(truth, render, workdir, keep_workdirs)
    shape = (grid.image_size, grid.image_size)
    header: dict[str, str | float | int | bool] = {
        "CMODTYPE": "synthetic cube",
        "GALAXY": str(galaxy),
        "FILTER": str(filter_name),
        "PROGRAM": program,
        "PIXSCALE": grid.pixel_scale,
        "MAGZP": grid.zeropoint,
        "BUNIT": "counts",
        "BKG": background.description,
        "SEED": seed,
        **(meta or {}),
    }
    for realization in range(realizations):
        seeds = [plane_seed(seed, str(galaxy), str(filter_name), z, realization) for z in redshifts]
        images, sigmas, masks = [], [], []
        for model, plane_seed_value in zip(models, seeds, strict=True):
            cutout = background.cutout(shape, np.random.default_rng(plane_seed_value))
            images.append(model + cutout.image)
            sigmas.append(cutout.sigma)
            masks.append(cutout.mask)
        has_mask = any(mask is not None for mask in masks)
        yield SyntheticCube(
            image=np.stack(images) if images else np.empty((0, *shape)),
            sigma=np.stack(sigmas) if sigmas else np.empty((0, *shape)),
            redshifts=list(redshifts),
            seeds=seeds,
            mask=np.stack([m if m is not None else np.zeros(shape, np.int16) for m in masks])
            if has_mask
            else None,
            model=models if len(redshifts) else np.empty((0, *shape)),
            meta=header | {"REALIZ": realization},
        )
