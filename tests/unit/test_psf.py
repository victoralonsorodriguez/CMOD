"""Unit tests for cmod.psf (no GALFIT binary needed)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from cmod import psf
from cmod.psf import GaussianPsf, gaussian_psf, target_psf


@pytest.mark.parametrize(
    ("image", "expected"),
    [((318, 340), (319, 341)), ((319, 341), (319, 341)), ((10, 11), (11, 11))],
)
def test_psf_shape_is_odd_along_both_axes(
    image: tuple[int, int], expected: tuple[int, int]
) -> None:
    assert psf.psf_shape(image) == expected


def test_moffat_feedme_is_centred_and_has_the_2025_parameters() -> None:
    lines = psf.moffat_feedme_text((319, 341), psf.MoffatPsf(), 25, 0.2, "out.fits").splitlines()
    assert " H) 1\t\t341 1\t\t319 # Image region to fit (xmin xmax ymin ymax)" in lines
    assert " 1) 171 160 1 1 #  Position centre x, y [pix]" in lines
    assert " 4) 2.0336     1          #  FWHM   [pix]" in lines
    assert " 5) 1.8781     1          #  powerlaw (beta)" in lines
    assert " P) 1 # Options: 0=normal run; 1,2=make model/imgblock & quit" in lines


def test_moffat_parameters_are_validated() -> None:
    with pytest.raises(ValueError, match="positive"):
        psf.MoffatPsf(fwhm=0)


def test_normalise_gives_unit_sum_in_the_same_precision() -> None:
    image = np.arange(1, 10, dtype=np.float32).reshape(3, 3)
    out = psf.normalise(image)
    assert out.dtype == np.float32
    assert float(out.sum()) == pytest.approx(1.0, rel=1e-6)
    with pytest.raises(ValueError, match="positive"):
        psf.normalise(np.zeros((3, 3)))


def test_load_psf_reads_native_2d_images(tmp_path: Path) -> None:
    fits.writeto(tmp_path / "p.fits", np.ones((5, 5), dtype=">f4"))
    data = psf.load_psf(tmp_path / "p.fits")
    assert data.dtype.isnative
    assert data.shape == (5, 5)
    fits.writeto(tmp_path / "c.fits", np.ones((2, 5, 5), dtype=np.float32))
    with pytest.raises(ValueError, match="2-D"):
        psf.load_psf(tmp_path / "c.fits")


def test_build_moffat_psf_validates_the_timeout(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="timeout"):
        psf.build_moffat_psf((5, 5), psf.MoffatPsf(), 25, 0.2, tmp_path, timeout=0)


def test_gaussian_target_psf_is_odd_unit_sum_and_has_the_right_width() -> None:
    psf = gaussian_psf(GaussianPsf(fwhm_arcsec=0.145), pixel_scale=0.03)
    assert psf.dtype == np.float64
    assert psf.shape[0] == psf.shape[1] and psf.shape[0] % 2 == 1
    assert psf.sum() == pytest.approx(1.0, abs=1e-15)
    centre = psf.shape[0] // 2
    assert np.unravel_index(np.argmax(psf), psf.shape) == (centre, centre)
    # second moment of the pixel-integrated Gaussian: sigma^2 + 1/12 (box of one pixel)
    sigma = 0.145 / 0.03 / (2 * np.sqrt(2 * np.log(2)))
    offsets = np.arange(psf.shape[0]) - centre
    variance = float(np.sum(psf.sum(axis=0) * offsets**2))
    assert variance == pytest.approx(sigma**2 + 1 / 12, rel=1e-6)
    assert gaussian_psf(GaussianPsf(0.145, size=11), 0.03).shape == (11, 11)


def test_target_psf_from_a_file_is_renormalised(tmp_path: Path) -> None:
    path = tmp_path / "psf.fits"
    fits.writeto(path, np.full((5, 5), 2.0, dtype=np.float32))
    psf = target_psf(path, 0.03)
    assert psf.dtype == np.float64
    assert psf.sum() == pytest.approx(1.0)
    fits.writeto(path, np.ones((4, 5), dtype=np.float32), overwrite=True)
    with pytest.raises(ValueError, match="odd"):
        target_psf(path, 0.03)
    with pytest.raises(ValueError, match="odd"):
        GaussianPsf(0.145, size=10)
