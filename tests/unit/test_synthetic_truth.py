"""Unit tests for cmod.synthetic.truth (stage B.1 truth table)."""

from __future__ import annotations

import math

import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.special import gammaincinv

from cmod.cosmology import kpc_per_arcsec, luminosity_distance_mpc
from cmod.synthetic.truth import (
    TRUTH_COLUMNS,
    RedshiftRange,
    TargetGrid,
    magnitude_shift,
    select_redshifts,
    sersic_i_e,
    sersic_total_flux,
    truth_table,
)

GRID = TargetGrid(pixel_scale=0.03, zeropoint=28.09)
Z_LOCAL = 0.0073
FRAMES = [round(0.05 * k, 2) for k in range(41)]  # z = 0 ... 2


def _stage_a(program: str = "galfit", **changes: dict[float, dict[str, object]]) -> pd.DataFrame:
    """Stage-A table of IC719 F444W: R_e = 4 kpc, n = 2, q = 0.5 at every z."""
    rows = []
    for z in FRAMES:
        row: dict[str, object] = {
            "galaxy": "IC719", "filter": "F444W", "program": program, "stage": "A", "z": z,
            "status": "ok", "suspect": "", "x": 177.0, "y": 159.0, "r_e": 40.0, "r_e_arcsec": 8.0,
            "r_e_kpc": 4.0,
            "n": 2.0, "axis_ratio": 0.5, "ellipticity": 0.5, "pa_deg": 30.0,
            "magnitude": 10.0 if program == "galfit" else math.nan,
            "i_e": math.nan if program == "galfit" else 50.0,
        }  # fmt: skip
        row.update(changes.get("at", {}).get(z, {}))
        rows.append(row)
    return pd.DataFrame(rows)


def test_control_case_4_kpc_at_z_1_is_16_6_px() -> None:
    table = truth_table(_stage_a(), [1.0], GRID, Z_LOCAL)
    (row,) = table.to_dict("records")
    assert row["true_r_e"] == pytest.approx(4 / kpc_per_arcsec(1.0) / 0.03)
    assert row["true_r_e"] == pytest.approx(16.6, abs=0.1)
    assert row["true_r_e_arcsec"] == pytest.approx(row["true_r_e"] * 0.03)
    assert (row["true_x"], row["true_y"]) == (151.0, 151.0)  # central pixel of 301 x 301
    assert (row["true_n"], row["true_axis_ratio"], row["true_pa_deg"]) == (2.0, 0.5, 30.0)
    assert list(table.columns) == list(TRUTH_COLUMNS)


def test_magnitude_moves_with_the_law_and_matches_the_injected_flux() -> None:
    (row,) = truth_table(_stage_a(), [1.0], GRID, Z_LOCAL).to_dict("records")
    assert row["intrinsic_magnitude"] == 10.0
    assert row["true_magnitude"] == pytest.approx(10.0 + row["magnitude_shift"])
    flux = sersic_total_flux(row["true_i_e"], row["true_r_e"], 2.0, 0.5)
    assert 28.09 - 2.5 * math.log10(flux) == pytest.approx(row["true_magnitude"])

    (size_only,) = truth_table(_stage_a(), [1.0], GRID, Z_LOCAL, law="none").to_dict("records")
    assert size_only["true_magnitude"] == 10.0


def test_magnitude_shift_cosmological() -> None:
    expected = 5 * math.log10(
        luminosity_distance_mpc(1.0) / luminosity_distance_mpc(Z_LOCAL)
    ) - 2.5 * math.log10(2.0 / (1 + Z_LOCAL))
    assert magnitude_shift(1.0, Z_LOCAL) == pytest.approx(expected)
    assert 0 < magnitude_shift(0.5, Z_LOCAL) < magnitude_shift(1.0, Z_LOCAL)  # fainter with z
    assert magnitude_shift(1.0, Z_LOCAL, "none") == 0.0
    with pytest.raises(ValueError, match="unknown"):
        magnitude_shift(1.0, Z_LOCAL, "bad")  # type: ignore[arg-type]


@pytest.mark.parametrize("n", [0.7, 1.0, 2.5, 4.0])
def test_sersic_total_flux_matches_the_integral(n: float) -> None:
    i_e, r_e, q = 3.0, 12.0, 0.6
    b = float(gammaincinv(2 * n, 0.5))
    integral, _ = quad(
        lambda r: i_e * math.exp(-b * ((r / r_e) ** (1 / n) - 1)) * 2 * math.pi * r, 0, math.inf
    )
    assert sersic_total_flux(i_e, r_e, n, q) == pytest.approx(q * integral, rel=1e-6)
    assert sersic_i_e(sersic_total_flux(i_e, r_e, n, q), r_e, n, q) == pytest.approx(i_e)


def test_imfit_magnitude_comes_from_the_sersic_parameters() -> None:
    (row,) = truth_table(_stage_a("imfit"), [1.0], GRID, Z_LOCAL).to_dict("records")
    expected = 25.0 - 2.5 * math.log10(sersic_total_flux(50.0, 40.0, 2.0, 0.5))
    assert row["intrinsic_magnitude"] == pytest.approx(expected)
    assert row["status"] == "ok"


def test_unreliable_frames_are_kept_with_their_reason() -> None:
    stage_a = _stage_a(
        at={
            0.5: {"status": "failed", "r_e": math.nan},
            1.0: {"suspect": "n"},
            1.5: {"n": 6.0},
        }
    )
    table = truth_table(stage_a, [0.5, 1.0, 1.5, 2.0], GRID, Z_LOCAL).set_index("z")
    assert table.loc[0.5, "reason"] == "stage-A fit failed"
    assert table.loc[1.0, "reason"] == "stage-A parameters flagged as suspect: n"
    # on a limit: injected by default, with a note
    assert table.loc[1.5, "on_limit"].startswith("stage-A n = 6 on its limit")
    assert table.loc[1.5, "reason"] == "" and table.loc[1.5, "true_i_e"] > 0
    assert list(table["status"]) == ["skipped", "skipped", "ok", "ok"]
    assert list(table["on_limit"] != "") == [False, False, True, False]
    assert math.isnan(table.loc[1.0, "true_i_e"])  # nothing to render
    skip = truth_table(stage_a, [1.5, 2.0], GRID, Z_LOCAL, on_limit="skip").set_index("z")
    assert skip.loc[1.5, "status"] == "skipped"
    assert skip.loc[1.5, "reason"].startswith("stage-A n = 6 on its limit")
    with pytest.raises(ValueError, match="on_limit"):
        truth_table(stage_a, [2.0], GRID, Z_LOCAL, on_limit="drop")  # type: ignore[arg-type]


def test_every_filter_can_have_its_own_grid() -> None:
    stage_a = pd.concat([_stage_a(), _stage_a().assign(filter="EucVISab")], ignore_index=True)
    euclid = TargetGrid(0.1, 23.9, 101)
    table = truth_table(stage_a, [1.0], {"F444W": GRID, "EucVISab": euclid}, Z_LOCAL)
    by_filter = table.set_index("filter")
    assert by_filter.loc["EucVISab", "pixel_scale"] == 0.1
    assert by_filter.loc["F444W", "pixel_scale"] == GRID.pixel_scale
    ratio = by_filter.loc["F444W", "true_r_e"] / by_filter.loc["EucVISab", "true_r_e"]
    assert ratio == pytest.approx(0.1 / GRID.pixel_scale)
    with pytest.raises(ValueError, match="no target grid"):
        truth_table(stage_a, [1.0], {"F444W": GRID}, Z_LOCAL)


def test_imfit_limits_are_checked_on_the_ellipticity() -> None:
    stage_a = _stage_a("imfit", at={1.0: {"ellipticity": 0.95, "axis_ratio": 0.05}})
    (row,) = truth_table(stage_a, [1.0], GRID, Z_LOCAL).to_dict("records")
    assert row["on_limit"].startswith("stage-A ellipticity = 0.95 on its limit")


def test_select_redshifts() -> None:
    assert select_redshifts(FRAMES, "all") == FRAMES  # z = 0 is the galaxy at its local z
    assert select_redshifts(FRAMES, [2.0, 0.5, 0.5]) == [0.5, 2.0]
    assert select_redshifts(FRAMES, RedshiftRange(0.5, 1.0, 0.1)) == [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    assert select_redshifts(FRAMES, RedshiftRange(high=0.15)) == [0.0, 0.05, 0.1, 0.15]
    with pytest.raises(ValueError, match="not stage-A frames"):
        select_redshifts(FRAMES, [0.0, 3.0])
    with pytest.raises(ValueError, match="not stage-A frames"):
        select_redshifts(FRAMES, [-0.05])
    with pytest.raises(ValueError, match="multiple"):
        select_redshifts(FRAMES, RedshiftRange(step=0.07))
    with pytest.raises(ValueError, match="no stage-A frame"):
        select_redshifts(FRAMES, RedshiftRange(3.0, 4.0))
    with pytest.raises(ValueError, match="empty"):
        RedshiftRange(2.0, 1.0)


def test_target_grid_must_be_odd() -> None:
    assert TargetGrid(0.03, 28.09, 11).centre == 6.0
    with pytest.raises(ValueError, match="odd"):
        TargetGrid(0.03, 28.09, 300)
    with pytest.raises(ValueError, match="pixel_scale"):
        TargetGrid(0.0, 28.09)


def test_truth_table_needs_one_galaxy_at_stage_a() -> None:
    two = pd.concat([_stage_a(), _stage_a().assign(galaxy="M84")])
    with pytest.raises(ValueError, match="one galaxy"):
        truth_table(two, "all", GRID, Z_LOCAL)
    with pytest.raises(ValueError, match="stage A"):
        truth_table(_stage_a().assign(stage="C"), "all", GRID, Z_LOCAL)
    assert truth_table(_stage_a().iloc[:0], "all", GRID, Z_LOCAL).empty


def test_z0_is_the_galaxy_at_its_local_redshift() -> None:
    table = truth_table(_stage_a(), [0.0, 1.0], GRID, Z_LOCAL).set_index("z")
    local = table.loc[0.0]
    assert local["z_scale"] == Z_LOCAL and table.loc[1.0, "z_scale"] == 1.0
    assert local["magnitude_shift"] == 0.0 and local["true_magnitude"] == 10.0
    assert local["true_r_e"] == pytest.approx(4 / kpc_per_arcsec(Z_LOCAL) / 0.03)
    assert local["true_r_e"] > 800  # 4 kpc at ~31 Mpc: far larger than the 301 px image
    assert local["truncated"] and local["true_flux_fraction"] < 0.5
    assert not table.loc[1.0, "truncated"]
    assert table.loc[1.0, "true_flux_fraction"] > 0.99
    # same physical size; the angular size is the stage-A one only at the local redshift
    assert (table["intrinsic_r_e_arcsec"] == 8.0).all()  # the cube is always at z_local
    assert (table["true_r_e_kpc"] == table["intrinsic_r_e_kpc"]).all()
    assert table.loc[1.0, "true_r_e_arcsec"] == pytest.approx(4 / kpc_per_arcsec(1.0))


def test_flux_fraction_is_a_lower_bound_that_grows_with_the_image() -> None:
    from cmod.synthetic.truth import sersic_flux_fraction

    assert sersic_flux_fraction(1e6, 10.0, 4.0, 0.5) == pytest.approx(1.0)
    assert sersic_flux_fraction(10.0, 10.0, 1.0, 1.0) == pytest.approx(0.5)  # R_e: half light
    assert sersic_flux_fraction(150, 16.6, 4.0, 1.0) < sersic_flux_fraction(300, 16.6, 4.0, 1.0)
    assert math.isnan(sersic_flux_fraction(150, 0.0, 4.0, 1.0))
