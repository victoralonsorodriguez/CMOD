"""Stage B by hand (``cmod synthetic`` does it for real): truth table and cubes of a stage-A run.

Example::

    uv run python scripts/demo_synthetic.py runs/<stage-A run> --galaxy M84 --filter F150W \
        --redshifts 0.5 1.0 2.0 --realizations 2

Writes ``runs/<stamp>_demo_synthetic/`` with ``truth/<galaxy>.parquet`` (+ csv) and
``synthetic/<galaxy>_<filter>_<program>_rNN.fits`` (open them in DS9 as cubes).
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

from cmod.catalogs import galaxy_info
from cmod.psf import GaussianPsf, target_psf
from cmod.runtime import create_run_dir
from cmod.stages import input_dir
from cmod.synthetic.background import GaussianNoise
from cmod.synthetic.build import build_cubes
from cmod.synthetic.cube import cube_name, write_cube
from cmod.synthetic.model import Program
from cmod.synthetic.truth import TargetGrid, truth_table

logger = logging.getLogger("demo_synthetic")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage_a", type=Path, help="stage-A run directory")
    parser.add_argument("--galaxy", required=True)
    parser.add_argument("--filter", required=True)
    parser.add_argument("--programs", nargs="+", default=["galfit", "imfit"])
    parser.add_argument("--redshifts", nargs="+", type=float, help="default: every frame")
    parser.add_argument("--realizations", type=int, default=1)
    parser.add_argument("--sigma", type=float, default=0.01, help="Gaussian noise (counts)")
    parser.add_argument("--pixel-scale", type=float, default=0.03)
    parser.add_argument("--zeropoint", type=float, default=28.09)
    parser.add_argument("--psf-fwhm", type=float, default=0.145, help="arcsec")
    parser.add_argument("--image-size", type=int, default=301)
    parser.add_argument("--seed", type=int, default=20261208)
    parser.add_argument("--runs-dir", type=Path, default=Path("runs"))
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")

    stage_a = pd.read_parquet(input_dir(args.stage_a, "A") / "results" / f"{args.galaxy}.parquet")
    stage_a = stage_a[(stage_a["filter"] == args.filter) & stage_a["program"].isin(args.programs)]
    grid = TargetGrid(args.pixel_scale, args.zeropoint, args.image_size)
    z_local = galaxy_info(args.galaxy).local_redshift("cmb")
    truth = truth_table(stage_a, args.redshifts or "all", grid, z_local)

    run_dir = create_run_dir(args.runs_dir, "demo_synthetic")
    (run_dir / "truth").mkdir()
    truth.to_parquet(run_dir / "truth" / f"{args.galaxy}.parquet", index=False)
    truth.to_csv(run_dir / "truth" / f"{args.galaxy}.csv", index=False)
    logger.info("truth table: %d rows, %d skipped", len(truth), (truth["status"] != "ok").sum())

    psf = target_psf(GaussianPsf(args.psf_fwhm), grid.pixel_scale)
    background = GaussianNoise(args.sigma)
    for program, rows in truth.groupby("program"):
        chain: Program = "galfit" if program == "galfit" else "imfit"
        cubes = build_cubes(rows, grid, psf, background, chain, args.realizations, args.seed,
                            run_dir / "work", meta={"STAGEA": str(args.stage_a)})  # fmt: skip
        for realization, cube in enumerate(cubes):
            path = run_dir / "synthetic" / cube_name(args.galaxy, args.filter, str(program),
                                                     realization)  # fmt: skip
            write_cube(path, cube)
            logger.info("%s: %d planes", path, cube.n_planes)
    work = run_dir / "work"
    if work.is_dir() and not any(work.iterdir()):
        work.rmdir()
    logger.info("done: %s", run_dir)


if __name__ == "__main__":
    main()
