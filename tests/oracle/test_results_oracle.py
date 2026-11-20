"""The results rows built from the 2025 fit outputs agree with the 2025 CSV tables.

Every frame (109 per cube) is parsed from the 2025 GALFIT headers / IMFIT best-fit files and
turned into a results row; the columns are compared with the CSV the 2025 code wrote. The
2025 code rounded the derived columns to 3 decimals, hence the tolerances there.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from astropy.io import fits
from astropy.table import Table
from legacy_cases import CUBES, GALAXY, PIXEL_SCALE, oracle_folder

from cmod import catalogs
from cmod.fitting import FitResult, SersicModel, galfit, imfit
from cmod.pipeline import FrameFit
from cmod.results import frame_row

pytestmark = pytest.mark.oracle

ROUNDED = 6e-4  # derived columns rounded to 3 decimals (twice for kpc) in 2025
DUMMY_START = SersicModel(x=0, y=0, r_e=1, n=1, pa_deg=0)

# results column -> (2025 GALFIT column, 2025 IMFIT column, absolute tolerance)
COLUMN_MAP = {
    "x": ("X_cent", "X_cent", 0),
    "x_err": ("X_cent_err", "X_cent_err", 0),
    "y": ("Y_cent", "Y_cent", 0),
    "y_err": ("Y_cent_err", "Y_cent_err", 0),
    "r_e": ("Eff_rad", "Eff_rad", 0),
    "r_e_err": ("Eff_rad_err", "Eff_rad_err", 0),
    "r_e_arcsec": ("Eff_rad_arcsec", "Eff_rad_arcsec", ROUNDED),
    "r_e_arcsec_err": ("Eff_rad_arcsec_err", "Eff_rad_arcsec_err", ROUNDED),
    "kpc_per_arcsec": ("kpc_per_arcsec", "kpc_per_arcsec", 0),
    "r_e_kpc": ("Eff_rad_kpc", "Eff_rad_kpc", ROUNDED),
    "r_e_kpc_err": ("Eff_rad_kpc_err", "Eff_rad_kpc_err", ROUNDED),
    "n": ("Ind", "Ind", 0),
    "n_err": ("Ind_err", "Ind_err", 0),
    "axis_ratio": ("Ax_rat", "Ax_rat", ROUNDED),  # 2025 IMFIT: round(1 - ell, 3)
    "axis_ratio_err": ("Ax_rat_err", "Ax_rat_err", 0),
    "pa_deg_err": ("Pos_ang_err", "Pos_ang_err", 0),
    "chi2": ("Chi2", "Chi2", 0),
    "chi2_nu": ("Chi2nu", "Chi2nu", 0),
    "magnitude": ("Mag", None, 0),
    "magnitude_err": ("Mag_err", None, 0),
    "i_e": (None, "I_e", 0),
    "i_e_err": (None, "I_e_err", 0),
}


def _results(folder: Path, cube: str, program: str) -> list[tuple[str, FitResult]]:
    """``(z label, result)`` of every 2025 fit of a cube."""
    out = []
    if program == "galfit":
        for path in sorted(folder.glob(f"{cube}_z*_counts_Galfit.fits")):
            z = path.name.split("_z")[-1].split("_")[0]
            out.append((z, galfit.parse_header(fits.getheader(path, ext=2))))
    else:
        for path in sorted(folder.glob(f"{cube}_z*_counts_Imfit_bestfit_para.dat")):
            z = path.name.split("_z")[-1].split("_")[0]
            out.append((z, imfit.parse_bestfit(path.read_text())))
    return sorted(out, key=lambda item: float(item[0]))


@pytest.mark.parametrize("cube", CUBES)
@pytest.mark.parametrize("program", ["galfit", "imfit"])
def test_rows_match_the_2025_tables(oracle_dir: Path, program: str, cube: str) -> None:
    folder = oracle_folder(oracle_dir, program, cube)
    csv = next(folder.parent.glob(f"*_csv/{cube}_{program.capitalize()}.csv"))
    expected = Table.read(csv, format="csv")
    results = _results(folder, cube, program)
    assert len(results) == len(expected) == 109

    column_index = 0 if program == "galfit" else 1
    filter_name = cube.rsplit("_", 1)[-1]
    kpc_per_arcsec = catalogs.galaxy_info(GALAXY).kpc_per_arcsec
    for (z, result), want in zip(results, expected, strict=True):
        fit = FrameFit(float(z), "ok", DUMMY_START, result, None, 0.0)
        row = frame_row(fit, GALAXY, filter_name, program, "A", PIXEL_SCALE, kpc_per_arcsec)
        assert row["z"] == pytest.approx(want[expected.colnames[0]])
        for ours, legacy in COLUMN_MAP.items():
            legacy_name, tolerance = legacy[column_index], legacy[2]
            if legacy_name is None:
                continue
            assert row[ours] == pytest.approx(want[legacy_name], abs=tolerance, rel=1e-12), (
                z,
                ours,
            )
        # PA: GALFIT as is; 2025 stored IMFIT's as PA - 180, equal to the fold for PA > 90.
        legacy_pa = want["Pos_ang"]
        assert row["pa_deg"] == pytest.approx(legacy_pa if legacy_pa >= -90 else legacy_pa + 180)
