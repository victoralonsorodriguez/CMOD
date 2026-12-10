"""Unit tests for cmod.results."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest

from cmod.fitting import FitResult, SersicModel
from cmod.initial_conditions import InitialGuess, ProfileFit
from cmod.isophotes import CentralPeak
from cmod.pipeline import CubeResult, FrameFit
from cmod.results import COLUMNS, cube_frame, fold_pa, frame_row, merge, read_results, write_results
from cmod.synthetic.truth import sersic_total_flux

START = SersicModel(x=0, y=0, r_e=1, n=1, pa_deg=0)
GALFIT = FitResult(
    model=SersicModel(x=176.8, y=159.0, r_e=88.0, n=2.4, pa_deg=-53.7, magnitude=8.68,
                      axis_ratio=0.83),
    errors={"x": 0.01, "y": 0.01, "r_e": 0.2, "n": 0.003, "pa_deg": 0.1, "magnitude": 0.001,
            "axis_ratio": 0.0005},
    chi2=100.0, chi2_nu=0.5, suspect=frozenset({"n"}), flags=("H-3", "A-4"),
)  # fmt: skip
IMFIT = FitResult(
    model=SersicModel(x=176.7, y=159.0, r_e=96.0, n=2.5, pa_deg=125.8, i_e=25.3,
                      ellipticity=0.166),
    errors={"r_e": 0.24, "ellipticity": 0.0008},
    chi2=200.0, chi2_nu=0.6,
)  # fmt: skip


def _row(result: FitResult | None, status: str = "ok", error: str | None = None) -> dict[str, Any]:
    fit = FrameFit(0.05, status, START, result, error, 1.5)  # type: ignore[arg-type]
    return frame_row(fit, "M84", "F150W", "galfit", "A", pixel_scale=0.2, kpc_per_arcsec=0.095)


@pytest.mark.parametrize(
    ("pa", "folded"), [(-53.7, -53.7), (125.8, -54.2), (30.0, 30.0), (90.0, -90.0), (-100.0, 80.0)]
)
def test_fold_pa(pa: float, folded: float) -> None:
    assert fold_pa(pa) == pytest.approx(folded)


def test_galfit_row_has_every_column_and_derived_values() -> None:
    row = _row(GALFIT)
    assert set(row) == set(COLUMNS)
    assert row["r_e_arcsec"] == pytest.approx(17.6)
    assert row["r_e_kpc"] == pytest.approx(17.6 * 0.095)
    assert row["r_e_arcsec_err"] == pytest.approx(0.04)
    assert row["ellipticity"] == pytest.approx(0.17)
    assert row["ellipticity_err"] == 0.0005
    assert math.isnan(row["i_e"])
    assert row["suspect"] == "n"
    assert row["flags"] == "H-3 A-4"
    assert row["seconds"] == 1.5


def test_imfit_row_completes_the_axis_ratio_and_folds_the_pa() -> None:
    row = _row(IMFIT)
    assert row["axis_ratio"] == pytest.approx(0.834)
    assert row["axis_ratio_err"] == 0.0008
    assert row["pa_deg"] == pytest.approx(-54.2)
    assert math.isnan(row["magnitude"])
    assert math.isnan(row["x_err"])  # error not given


def test_failed_frame_is_a_row_with_its_error() -> None:
    row = _row(None, status="failed", error="GALFIT exited with status 1")
    assert row["status"] == "failed"
    assert row["error"] == "GALFIT exited with status 1"
    assert math.isnan(row["r_e"])
    assert math.isnan(row["r_e_kpc"])


def _cube_result(backend: str, fits: list[FrameFit]) -> CubeResult:
    guess = InitialGuess(ProfileFit(1, 1, 1, 1, 1, 1), 1, 1, 1, 1, 1, 0.1, 0.9, 0.0, 0.0)
    return CubeResult(Path("cube.fits"), backend, "A", CentralPeak(1, 1, 1.0), guess, fits)


def _cube(backend: str, result: FitResult, galaxy: str = "M84", z: float = 0.0) -> pd.DataFrame:
    fits = [FrameFit(z, "ok", START, result, None, 0.1)]
    return cube_frame(_cube_result(backend, fits), galaxy, "F150W", 0.2, 0.095)


def test_row_has_the_filter_system_and_wavelength() -> None:
    row = _row(GALFIT)
    assert (row["system"], row["wavelength"]) == ("JWST", 15007.44)
    with pytest.raises(KeyError, match="unknown filter"):
        frame_row(FrameFit(0.0, "ok", START, GALFIT, None, 0.0), "M84", "F999W", "galfit", "A",
                  0.2, 0.095)  # fmt: skip


def test_cube_frame_is_sorted_by_z_and_typed() -> None:
    fits = [FrameFit(z, "ok", START, GALFIT, None, 0.1) for z in (0.1, 0.0, 0.05)]
    fits.append(FrameFit(0.15, "failed", START, None, "boom", 0.1))
    df = cube_frame(_cube_result("galfit", fits), "M84", "F150W", 0.2, 0.095)
    assert list(df.columns) == list(COLUMNS)
    assert list(df["z"]) == [0.0, 0.05, 0.1, 0.15]
    assert list(df["status"]) == ["ok", "ok", "ok", "failed"]
    assert df["r_e"].dtype == "float64"
    assert pd.isna(df["r_e"].iloc[3])
    assert set(df["centre"]) == {"anchored"}  # the setup of the cube (CubeSettings default)


def test_cube_frame_of_an_empty_cube_keeps_the_columns() -> None:
    df = cube_frame(_cube_result("galfit", []), "M84", "F150W", 0.2, 0.095)
    assert list(df.columns) == list(COLUMNS)
    assert df.empty


def test_merge_sorts_by_keys_and_checks_columns() -> None:
    merged = merge([_cube("imfit", IMFIT), _cube("galfit", GALFIT)])
    assert list(merged["program"]) == ["galfit", "imfit"]
    assert merge([]).empty
    with pytest.raises(ValueError, match="columns"):
        merge([pd.DataFrame({"a": [1]})])


def test_write_one_file_per_galaxy_with_provenance(tmp_path: Path) -> None:
    cube = tmp_path / "m84_F150W.fits"
    cube.write_bytes(b"x" * 1234)
    df = merge([_cube("galfit", GALFIT, "M84"), _cube("galfit", GALFIT, "IC719")])
    written = write_results(df, tmp_path / "results", {"M84": [cube]}, csv=True)
    assert sorted(p.name for p in written) == [
        "IC719.csv",
        "IC719.parquet",
        "M84.csv",
        "M84.parquet",
    ]

    one = read_results(tmp_path / "results" / "M84.parquet")
    assert list(one["galaxy"]) == ["M84"]
    assert one["r_e"].iloc[0] == 88.0
    meta = one.attrs["provenance"]["M84"]
    assert meta["inputs"] == [
        {"path": str(cube), "bytes": 1234, "modified_utc": meta["inputs"][0]["modified_utc"]}
    ]
    assert {"cmod_version", "git_commit", "git_dirty", "created_utc"} <= meta.keys()

    both = read_results(tmp_path / "results")
    assert sorted(both["galaxy"]) == ["IC719", "M84"]
    assert pd.read_csv(tmp_path / "results" / "M84.csv")["filter"].iloc[0] == "F150W"

    with pytest.raises(FileExistsError):
        write_results(df, tmp_path / "results", {})


def test_read_results_rejects_other_files(tmp_path: Path) -> None:
    pd.DataFrame({"a": [1.0]}).to_parquet(tmp_path / "other.parquet")
    with pytest.raises(ValueError, match="not a CMOD results table"):
        read_results(tmp_path / "other.parquet")
    with pytest.raises(FileNotFoundError):
        read_results(tmp_path / "empty_dir_does_not_exist")


def test_read_results_of_tables_before_the_centre_column(tmp_path: Path) -> None:
    df = _cube("galfit", GALFIT).drop(columns="centre")
    df.to_parquet(tmp_path / "M84.parquet")
    assert list(read_results(tmp_path)["centre"]) == ["chained"]


def test_the_other_photometric_parameter_is_derived_with_the_zero_point() -> None:
    imfit_fit = FrameFit(0.05, "ok", START, IMFIT, None, 1.0)
    row = frame_row(imfit_fit, "M84", "F150W", "imfit", "A", 0.2, 0.095, zeropoint=25.0)
    flux = sersic_total_flux(25.3, 96.0, 2.5, 1 - 0.166)
    assert row["magnitude"] == pytest.approx(25.0 - 2.5 * math.log10(flux))
    assert math.isnan(float(row["magnitude_err"]))  # type: ignore[arg-type]  # derived
    galfit_fit = FrameFit(0.05, "ok", START, GALFIT, None, 1.0)
    row = frame_row(galfit_fit, "M84", "F150W", "galfit", "A", 0.2, 0.095, zeropoint=25.0)
    back = sersic_total_flux(float(row["i_e"]), 88.0, 2.4, 0.83)  # type: ignore[arg-type]
    assert 25.0 - 2.5 * math.log10(back) == pytest.approx(8.68)  # round trip
    assert math.isnan(float(row["i_e_err"]))  # type: ignore[arg-type]
    df = _cube("imfit", IMFIT)  # cube_frame passes the zero point of the cube settings
    assert np.isfinite(df["magnitude"].iloc[0])


def test_a_parameter_on_a_limit_of_the_fit_is_noted() -> None:
    from dataclasses import replace

    # anchored window [176, 178] x [158, 160]; x pinned at 178, n near (not on) its limit
    pinned = replace(GALFIT, model=replace(GALFIT.model, x=178.0, n=5.99),
                     bounds={"x": (176.0, 178.0), "y": (158.0, 160.0), "n": (0.6, 6.0),
                             "r_e": (1.0, 2000.0)})  # fmt: skip
    assert _row(pinned)["at_limit"] == "x"
    small = replace(pinned, model=replace(pinned.model, x=177.0, r_e=1.0005))
    assert _row(small)["at_limit"] == "r_e"  # 1e-3 of the limit, not of the 2000 px range
    assert _row(replace(small, model=replace(small.model, r_e=1.5)))["at_limit"] == ""
    assert _row(GALFIT)["at_limit"] == "" and _row(None, "failed", "x")["at_limit"] == ""


def test_tables_without_at_limit_are_still_read(tmp_path: Path) -> None:
    _cube("galfit", GALFIT).drop(columns="at_limit").to_parquet(tmp_path / "M84.parquet")
    assert (read_results(tmp_path / "M84.parquet")["at_limit"] == "").all()
