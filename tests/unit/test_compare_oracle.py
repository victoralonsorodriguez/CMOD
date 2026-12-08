"""Unit tests for scripts/compare_oracle.py on tiny synthetic analysis folders."""

from __future__ import annotations

import math
from pathlib import Path

import compare_oracle as co
import numpy as np
import pytest
from astropy.io import fits

CUBE = "g_zSimJ_F150W"
ALL_Z = ("0.00", "0.05")
RESULTS_HEADER = "z,X_cent,Eff_rad,Eff_rad_kpc,Ind\n"


def _write_analysis(
    root: Path,
    scale: float = 1.0,
    z_values: tuple[str, ...] = ("0.00", "0.05"),
    eff_rad: tuple[float, ...] = (10.0, 11.0),
    kpc: tuple[float, ...] = (1.0, 1.1),
    psf: bool = True,
) -> Path:
    """Build a minimal analysis folder with the legacy layout.

    The counts cube always has every frame (as in the legacy code); ``z_values`` selects the
    frames that are written and fitted, like ``-ar N``.
    """
    cube_dir = root / CUBE
    cube_dir.mkdir(parents=True)
    rng = np.random.default_rng(0)
    frames = rng.random((len(ALL_Z), 4, 5)).astype(np.float32)
    fits.writeto(cube_dir / f"{CUBE}_counts.fits", frames * scale)
    for z, frame in zip(ALL_Z, frames, strict=True):
        if z not in z_values:
            continue
        fits.writeto(cube_dir / f"{CUBE}_z{z}_counts.fits", frame * scale)
    (cube_dir / f"{CUBE}_z0.00_counts_isophote.csv").write_text("sma,pa\n1.0,40.0\n2.0,41.0\n")
    rows = [
        f"{float(z)},176.0,{r},{k},2.5" for z, r, k in zip(z_values, eff_rad, kpc, strict=False)
    ]
    csv_dir = root / "G_analysis_V01_Galfit_csv"
    csv_dir.mkdir()
    (csv_dir / f"{CUBE}_Galfit.csv").write_text(RESULTS_HEADER + "\n".join(rows) + "\n")
    if psf:
        fits.writeto(root / "psf_G_large_flux_norm.fits", np.full((3, 3), 1 / 9))
    return root


def _by_layer(diffs: list[co.Diff], layer: str) -> list[co.Diff]:
    return [d for d in diffs if d.layer == layer]


def test_compare_arrays_exact_and_tolerance() -> None:
    a = np.array([1.0, 2.0, np.nan])
    b = np.array([1.0, 2.002, np.nan])
    exact = co.compare_arrays("l", "c", "i", a, b)
    assert not exact.passed
    assert exact.n_diff == 1
    assert exact.max_abs == pytest.approx(0.002)
    assert exact.max_rel == pytest.approx(0.002 / 2.002)
    assert co.compare_arrays("l", "c", "i", a, b, rtol=1e-2).passed


def test_compare_arrays_flags_shape_dtype_and_nan_mismatch() -> None:
    assert "shape" in co.compare_arrays("l", "c", "i", np.zeros(2), np.zeros(3)).note
    dtype = co.compare_arrays("l", "c", "i", np.zeros(2, np.float32), np.zeros(2))
    assert not dtype.passed
    assert "dtype" in dtype.note
    nan = co.compare_arrays("l", "c", "i", np.array([np.nan]), np.array([1.0]), rtol=1.0)
    assert not nan.passed
    assert nan.n_diff == 1


def test_compare_arrays_zero_reference_gives_infinite_relative_error() -> None:
    diff = co.compare_arrays("l", "c", "i", np.array([1e-9]), np.array([0.0]), atol=1e-6)
    assert diff.passed
    assert math.isinf(diff.max_rel)


def test_compare_tables_numeric_text_and_missing_columns() -> None:
    actual = {"z": ["0.0", "0.05"], "name": ["a", "b"], "x": ["1", "2"]}
    expected = {"z": ["0.0", "0.05"], "name": ["a", "c"], "x": ["1", "2"]}
    diffs = {d.item: d for d in co.compare_tables("t", "c", actual, expected, ["x", "name", "y"])}
    assert diffs["x"].passed
    assert not diffs["name"].passed
    assert diffs["name"].n_diff == 1
    assert diffs["y"].note == "missing in run"


def test_align_on_z_keeps_common_frames_in_oracle_order() -> None:
    run = {"Z": ["0.05", "0.0", "9.0"], "v": ["b", "a", "x"]}
    oracle = {"z": ["0.0", "0.05", "0.1"], "v": ["a", "b", "c"]}
    a, b, common, only_run = co.align_on_z(run, oracle)
    assert common == ["0.0000", "0.0500"]
    assert only_run == ["9.0000"]
    assert a["v"] == b["v"] == ["a", "b"]


def test_redshift_column_is_required() -> None:
    with pytest.raises(ValueError, match="z column"):
        co.redshift_column({"x": []})


def test_identical_folders_pass(tmp_path: Path) -> None:
    run = _write_analysis(tmp_path / "run")
    oracle = _write_analysis(tmp_path / "oracle")
    diffs = co.compare_analysis(run, oracle)
    assert all(d.passed for d in diffs)
    assert {d.layer for d in diffs} == set(co.LAYERS)
    # Default result columns: key columns present in the table, never kpc.
    assert {d.item for d in _by_layer(diffs, "results")} == {"X_cent", "Eff_rad", "Ind"}
    # Layers are reported in data-flow order within a cube.
    layers = [d.layer for d in diffs if d.cube == CUBE]
    assert layers == sorted(layers, key=co.LAYERS.index)


def test_counts_difference_is_reported_at_every_frame(tmp_path: Path) -> None:
    run = _write_analysis(tmp_path / "run", scale=1.001)
    oracle = _write_analysis(tmp_path / "oracle")
    diffs = co.compare_analysis(run, oracle)
    assert not any(d.passed for d in _by_layer(diffs, "cube_counts"))
    assert [d.passed for d in _by_layer(diffs, "frame_counts")] == [False, False]
    assert all(d.passed for d in co.compare_analysis(run, oracle, rtol=2e-3))


def test_results_difference_and_all_columns(tmp_path: Path) -> None:
    run = _write_analysis(tmp_path / "run", eff_rad=(10.0, 12.0), kpc=(9.0, 9.0))
    oracle = _write_analysis(tmp_path / "oracle")
    results = {d.item: d for d in _by_layer(co.compare_analysis(run, oracle), "results")}
    assert not results["Eff_rad"].passed
    assert results["Eff_rad"].max_rel == pytest.approx(1 / 11)
    assert "Eff_rad_kpc" not in results
    every = co.compare_analysis(run, oracle, columns=None)
    assert "Eff_rad_kpc" in {d.item for d in _by_layer(every, "results")}


def test_quick_run_compares_only_its_frames(tmp_path: Path) -> None:
    run = _write_analysis(tmp_path / "run", z_values=("0.00",), eff_rad=(10.0,))
    oracle = _write_analysis(tmp_path / "oracle")
    diffs = co.compare_analysis(run, oracle)
    assert all(d.passed for d in diffs)
    (coverage,) = _by_layer(diffs, "coverage")
    assert coverage.note == "1 of 2 oracle frames"


def test_psf_missing_in_oracle_is_noted_not_failed(tmp_path: Path) -> None:
    run = _write_analysis(tmp_path / "run")
    oracle = _write_analysis(tmp_path / "oracle", psf=False)
    (psf,) = _by_layer(co.compare_analysis(run, oracle), "psf")
    assert psf.passed
    assert psf.note == "not saved in oracle"


def test_empty_run_folder_raises(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        co.compare_analysis(tmp_path, tmp_path)


def test_main_writes_report_and_exit_codes(tmp_path: Path) -> None:
    run = _write_analysis(tmp_path / "run")
    oracle = _write_analysis(tmp_path / "oracle")
    out = tmp_path / "report"
    assert co.main(["--run", str(run), "--oracle", str(oracle), "--out", str(out)]) == 0
    assert "**PASS**" in (out / "comparison.md").read_text()
    assert (out / "comparison.csv").read_text().startswith("layer,cube,item,")

    bad = _write_analysis(tmp_path / "bad", eff_rad=(1.0, 1.0))
    assert co.main(["--run", str(bad), "--oracle", str(oracle), "--out", str(out)]) == 1
    assert "**FAIL**" in (out / "comparison.md").read_text()
    assert co.main(["--run", str(tmp_path / "nope"), "--oracle", str(oracle)]) == 2
    assert co.main(["--run", str(run), "--oracle", str(oracle), "--rtol", "-1"]) == 2
