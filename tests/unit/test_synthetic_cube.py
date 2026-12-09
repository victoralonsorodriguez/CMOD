"""Unit tests for cmod.synthetic background, cube and build (fake renderer, no binaries)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from cmod.fitting.base import SersicModel
from cmod.synthetic.background import GaussianNoise, plane_seed
from cmod.synthetic.build import build_cubes
from cmod.synthetic.cube import SyntheticCube, cube_name, read_cube, write_cube
from cmod.synthetic.truth import TargetGrid

GRID = TargetGrid(pixel_scale=0.03, zeropoint=28.09, image_size=21)


def test_gaussian_noise_has_its_sigma_and_follows_the_generator() -> None:
    noise = GaussianNoise(sigma=0.5)
    cut = noise.cutout((200, 200), np.random.default_rng(1))
    assert cut.image.std() == pytest.approx(0.5, rel=0.02)
    assert np.all(cut.sigma == 0.5) and cut.mask is None
    again = noise.cutout((200, 200), np.random.default_rng(1)).image
    assert np.array_equal(cut.image, again)
    assert noise.description == "gaussian sigma=0.5"
    with pytest.raises(ValueError, match="positive"):
        GaussianNoise(0.0)


def test_plane_seeds_are_stable_and_distinct() -> None:
    base = plane_seed(42, "IC719", "F444W", 1.0, 0)
    assert base == plane_seed(42, "IC719", "F444W", 1.0, 0)
    others = {
        plane_seed(43, "IC719", "F444W", 1.0, 0),
        plane_seed(42, "M84", "F444W", 1.0, 0),
        plane_seed(42, "IC719", "F150W", 1.0, 0),
        plane_seed(42, "IC719", "F444W", 1.05, 0),
        plane_seed(42, "IC719", "F444W", 1.0, 1),
    }
    assert base not in others and len(others) == 5
    assert 0 <= base < 2**63
    with pytest.raises(ValueError):
        plane_seed(-1, "IC719", "F444W", 1.0, 0)


def _cube(n: int = 3, step: float = 0.05) -> SyntheticCube:
    rng = np.random.default_rng(0)
    shape = (n, 21, 21)
    return SyntheticCube(
        image=rng.normal(size=shape),
        sigma=np.ones(shape),
        redshifts=[0.5 + step * k for k in range(n)],
        seeds=list(range(n)),
        mask=np.zeros(shape, dtype=np.int16),
        model=rng.normal(size=shape),
        meta={"GALAXY": "IC719", "PIXSCALE": 0.03},
    )


def test_cube_round_trip(tmp_path: Path) -> None:
    cube = _cube()
    path = tmp_path / cube_name("IC719", "F444W", "galfit", 0)
    assert path.name == "IC719_F444W_galfit_r00.fits"
    write_cube(path, cube)
    back = read_cube(path)
    assert np.allclose(back.image, cube.image, atol=1e-6)  # float32 on disk
    assert np.array_equal(back.sigma, cube.sigma)
    assert back.mask is not None and back.model is not None
    assert back.redshifts == pytest.approx(cube.redshifts) and back.seeds == cube.seeds
    assert back.meta["GALAXY"] == "IC719" and back.meta["PIXSCALE"] == 0.03
    assert back.plane(0.55) == 1
    header = fits.getheader(path)  # the primary HDU holds the IMAGE cube (DS9 opens it)
    assert header["EXTNAME"] == "IMAGE" and header["NAXIS3"] == 3
    assert fits.getdata(path).shape == (3, 21, 21)
    assert set(back.meta) == {"GALAXY", "PIXSCALE"}
    assert header["NPLANES"] == 3 and header["CRVAL3"] == 0.5
    assert header["CDELT3"] == pytest.approx(0.05)


def test_cube_extensions_and_uneven_redshifts(tmp_path: Path) -> None:
    cube = _cube()
    cube.redshifts = [0.5, 1.0, 2.0]
    write_cube(tmp_path / "c.fits", cube, extensions=("image", "sigma"))
    back = read_cube(tmp_path / "c.fits")
    assert back.mask is None and back.model is None
    assert "CDELT3" not in fits.getheader(tmp_path / "c.fits")
    with pytest.raises(KeyError):
        back.plane(1.5)
    with pytest.raises(ValueError, match="image and sigma"):
        write_cube(tmp_path / "d.fits", cube, extensions=("image",))
    with pytest.raises(ValueError, match="redshifts"):
        SyntheticCube(np.zeros((2, 3, 3)), np.zeros((2, 3, 3)), [0.5], [1])


def _truth(program: str = "galfit") -> pd.DataFrame:
    rows = []
    for z, status in ((0.5, "ok"), (1.0, "skipped"), (2.0, "ok")):
        rows.append({
            "galaxy": "IC719", "filter": "F444W", "program": program, "z": z, "status": status,
            "true_x": 11.0, "true_y": 11.0, "true_r_e": 2.0 + z, "true_n": 1.0,
            "true_pa_deg": 0.0, "true_magnitude": 20.0, "true_axis_ratio": 1.0,
            "true_i_e": 1.0, "true_ellipticity": 0.0,
        })  # fmt: skip
    return pd.DataFrame(rows)


def fake_render(model: SersicModel, workdir: Path) -> np.ndarray:
    """A round blob of width R_e (stands in for GALFIT)."""
    workdir.mkdir(parents=True, exist_ok=True)
    y, x = np.mgrid[1:22, 1:22]
    return np.exp(-((x - model.x) ** 2 + (y - model.y) ** 2) / model.r_e**2)


def test_build_cubes_reuse_the_models_and_draw_one_background_per_realization(
    tmp_path: Path,
) -> None:
    noise = GaussianNoise(0.1)
    cubes = list(build_cubes(_truth(), GRID, np.ones((1, 1)), noise, "galfit", 2, 7,
                             tmp_path / "w", renderer=fake_render))  # fmt: skip
    assert len(cubes) == 2
    first, second = cubes
    assert first.redshifts == [0.5, 2.0]  # the skipped frame has no plane
    assert first.model is not None and second.model is not None
    assert np.array_equal(first.model, second.model)
    assert not np.array_equal(first.image, second.image)
    assert first.seeds != second.seeds
    assert first.meta["REALIZ"] == 0 and second.meta["REALIZ"] == 1
    assert first.meta["BKG"] == "gaussian sigma=0.1" and first.meta["PROGRAM"] == "galfit"
    background = first.image - first.model
    assert background.std() == pytest.approx(0.1, rel=0.2)
    assert not any((tmp_path / "w").iterdir())  # render directories removed

    # the IMFIT chain of the same cube sees the same background
    (imfit_cube, *_) = build_cubes(_truth("imfit"), GRID, np.ones((1, 1)), noise, "imfit", 1,
                                   7, tmp_path / "w2", renderer=fake_render)  # fmt: skip
    assert np.array_equal(imfit_cube.image, first.image)


def test_build_cubes_checks_its_inputs(tmp_path: Path) -> None:
    noise = GaussianNoise(0.1)
    with pytest.raises(ValueError, match="realizations"):
        next(build_cubes(_truth(), GRID, np.ones((1, 1)), noise, "galfit", 0, 7, tmp_path))
    with pytest.raises(ValueError, match="chain of imfit"):
        next(build_cubes(_truth(), GRID, np.ones((1, 1)), noise, "imfit", 1, 7, tmp_path))
