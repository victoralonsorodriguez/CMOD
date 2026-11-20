"""Parity of cmod.psf with the 2025 Moffat "large" PSF (rendered with GALFIT)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from legacy_cases import CUBES, PIXEL_SCALE, ZEROPOINT, oracle_folder

from cmod import psf

pytestmark = [pytest.mark.oracle, pytest.mark.galfit]


@pytest.mark.parametrize("program", ["galfit", "imfit"])
def test_moffat_psf_is_bit_identical(oracle_dir: Path, tmp_path: Path, program: str) -> None:
    folder = oracle_folder(oracle_dir, program, CUBES[0])
    frame_shape = fits.getdata(folder / f"{CUBES[0]}_z0.00_counts.fits").shape
    expected = np.asarray(fits.getdata(folder.parent / "psf_M84_large_flux_norm.fits"))

    data, _ = psf.build_moffat_psf(frame_shape, psf.MoffatPsf(), ZEROPOINT, PIXEL_SCALE, tmp_path)

    assert data.dtype == expected.dtype.newbyteorder("=")
    np.testing.assert_array_equal(data, expected)
