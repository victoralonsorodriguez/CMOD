"""cmod plot: layout, settings and the figures of a stage-A run."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cmod.cli import EXIT_OK, EXIT_USAGE, main
from cmod.config import ConfigError

pytest.importorskip("matplotlib")

from cmod.plotting import (
    load_plot_config,
    panel_layout,
    parameter_figure,
    plot_stage,
)


def test_panels_are_grouped_by_system_and_wrapped() -> None:
    filters = ["F444W", "EucVISab", "F070W", "Uve", "F090W", "F115W", "F150W", "F200W", "F277W"]
    layout = panel_layout(filters, max_columns=4)
    assert layout == [
        ("EucVISab", 0, 0),  # Euclid
        ("F070W", 1, 0), ("F090W", 1, 1), ("F115W", 1, 2), ("F150W", 1, 3),  # JWST, wrapped
        ("F200W", 2, 0), ("F277W", 2, 1), ("F444W", 2, 2),
        ("Uve", 3, 0),  # Johnson
    ]  # fmt: skip


def test_plot_settings_default_to_plots_yaml() -> None:
    config = load_plot_config()
    assert config.pairs[0] == ("n", "magnitude")
    assert ("r_e_kpc", "r_e_arcsec") in config.pairs
    styles = config.styles()
    assert styles["n"].color == "red" and styles["magnitude"].label == "Magnitude"
    changed = load_plot_config(overrides=[{"parameters": {"n": {"label": "n", "color": "k"}}}])
    assert changed.styles()["n"].color == "k" and changed.styles()["x"].color == "dodgerblue"
    with pytest.raises(ConfigError):
        load_plot_config(overrides=[{"ticks": 1}])


def _stage_a_run(path: Path) -> Path:
    a_dir = path / "A_fit"
    (a_dir / "results").mkdir(parents=True)
    (a_dir / "config.yaml").write_text("{}\n")
    z = np.round(np.arange(0, 1.01, 0.25), 2)
    rows = []
    for program in ("galfit", "imfit"):
        for name, wavelength in (("F150W", 15007.44), ("F444W", 44043.15), ("EucVISab", 4970.77)):
            for i, zi in enumerate(z):
                rows.append({"galaxy": "M84", "filter": name, "wavelength": wavelength,
                             "program": program, "stage": "A", "z": zi,
                             "status": "failed" if i == 4 else "ok",
                             "n": 2.0 - zi, "magnitude": 10.0 + zi, "r_e_kpc": 5.0 + zi,
                             "r_e_arcsec": 30.0 + zi, "x": 100.0, "y": 101.0 - zi,
                             "axis_ratio": 0.8, "pa_deg": 40.0 + zi})  # fmt: skip
    pd.DataFrame(rows).to_parquet(a_dir / "results" / "M84.parquet")
    return path


def test_each_layout_writes_into_its_own_folder(tmp_path: Path) -> None:
    run = _stage_a_run(tmp_path / "run")
    written = plot_stage(run, "A", load_plot_config(overrides=[{"programs": ["galfit"]}]))
    figures = run / "A_fit" / "figures"
    assert [p.relative_to(figures).as_posix() for p in written] == [
        "by_pair/M84_galfit_n_magnitude.pdf", "by_pair/M84_galfit_r_e_kpc_r_e_arcsec.pdf",
        "by_pair/M84_galfit_x_y.pdf", "by_pair/M84_galfit_axis_ratio_pa_deg.pdf",
        "by_system/M84_galfit_Euclid.pdf", "ratios/M84_galfit_Euclid.pdf",  # one per system
        "by_system/M84_galfit_JWST.pdf", "ratios/M84_galfit_JWST.pdf",
    ]  # fmt: skip
    assert all(p.stat().st_size > 0 for p in written)
    only = plot_stage(run, "A", load_plot_config(overrides=[{"programs": ["galfit"],
                                                             "layouts": ["ratios"]}]))  # fmt: skip
    assert [p.parent.name for p in only] == ["ratios", "ratios"]


def test_a_panel_has_both_parameters_and_even_ticks(tmp_path: Path) -> None:
    run = _stage_a_run(tmp_path / "run")
    table = pd.read_parquet(run / "A_fit" / "results" / "M84.parquet")
    table = table[table["program"] == "galfit"]
    fig = parameter_figure(table, ("n", "magnitude"), load_plot_config(), "title")
    assert fig.get_suptitle() == "title"
    panels = [ax for ax in fig.axes if ax.get_title()]
    assert [ax.get_title() for ax in panels] == ["IE", "F150W", "F444W"]
    ax = panels[1]
    assert ax.get_ylabel() == "Sérsic index" and ax.get_xlabel() == "Redshift"
    # the failed plane (z = 1) is left out; ticks from the minimum to the maximum
    assert np.allclose(ax.get_yticks(), np.linspace(1.25, 2.0, 5))
    assert np.allclose(ax.get_xticks(), np.linspace(0, 1, 5))  # every plane of the table
    twin = next(a for a in fig.axes if a is not ax and a.bbox.bounds == ax.bbox.bounds
                and a.get_ylabel() == "Magnitude")  # fmt: skip
    assert np.allclose(twin.get_yticks(), np.linspace(10.0, 10.75, 5))
    with pytest.raises(ConfigError, match="cannot plot"):
        parameter_figure(table, ("n", "unknown"), load_plot_config(), "title")


def test_cmod_plot_command(tmp_path: Path) -> None:
    run = _stage_a_run(tmp_path / "run")
    argv = ["plot", str(run), "--programs", "imfit", "--filters", "F150W", "--format", "png",
            "--set", "pairs=[[n, magnitude]]"]  # fmt: skip
    assert main(argv) == EXIT_OK
    names = sorted(p.relative_to(run / "A_fit" / "figures").as_posix()
                   for p in (run / "A_fit" / "figures").rglob("*.png"))  # fmt: skip
    assert names == ["by_pair/M84_imfit_n_magnitude.png", "by_system/M84_imfit_JWST.png",
                     "ratios/M84_imfit_JWST.png"]  # fmt: skip
    assert main(["plot", str(run), "--galaxies", "NGC307"]) == EXIT_USAGE
    assert main(["plot", str(run), "--filters", "F090W"]) == EXIT_USAGE
    assert main(["plot", str(tmp_path)]) == EXIT_USAGE  # no stage A


def test_stage_c_draws_the_median_of_the_realizations(tmp_path: Path) -> None:
    from cmod.plotting import median_over_realizations

    rows = [{"galaxy": "M84", "filter": "F150W", "program": "galfit", "z": z, "realization": r,
             "status": "failed" if (z == 1.0 or (z == 0.5 and r == 2)) else "ok",
             "n": 1.0 + r, "magnitude": 10.0 + z, "r_e_kpc": 2.0, "r_e_arcsec": 1.0 / (1 + z),
             "x": 50.0, "y": 50.0, "axis_ratio": 0.7, "pa_deg": 30.0}
            for z in (0.5, 1.0) for r in (0, 1, 2)]  # fmt: skip
    table = pd.DataFrame(rows)
    median = median_over_realizations(table).sort_values("z", ignore_index=True)
    assert median["status"].tolist() == ["ok", "failed"]  # no realization converged at z = 1
    assert median.loc[0, "n"] == 1.5  # realizations 0 and 1
    single = table[table["realization"] == 0]
    assert median_over_realizations(single) is single

    c_dir = tmp_path / "run" / "C_recovery"
    (c_dir / "results").mkdir(parents=True)
    (c_dir / "config.yaml").write_text("{}\n")
    table.to_parquet(c_dir / "results" / "M84.parquet")  # no wavelength column: filters.yaml
    config = load_plot_config(overrides=[{"pairs": [["n", "magnitude"]], "layouts": ["by_pair"]}])
    (path,) = plot_stage(tmp_path / "run", "C", config)
    assert path == c_dir / "figures" / "by_pair" / "M84_galfit_n_magnitude.pdf"
    with pytest.raises(ConfigError, match="stage B has no fitted parameters"):
        plot_stage(tmp_path / "run", "B", config)


def test_cmod_plot_draws_every_stage_with_results(tmp_path: Path) -> None:
    run = _stage_a_run(tmp_path / "run")
    c_dir = run / "C_recovery"
    (c_dir / "results").mkdir(parents=True)
    (c_dir / "config.yaml").write_text("{}\n")
    table = pd.read_parquet(run / "A_fit" / "results" / "M84.parquet")
    table.drop(columns="wavelength").assign(realization=0).to_parquet(
        c_dir / "results" / "M84.parquet"
    )
    assert (
        main(
            [
                "plot",
                str(run),
                "--programs",
                "galfit",
                "--set",
                "pairs=[[n, magnitude]]",
                "--set",
                "layouts=[by_pair]",
            ]
        )
        == EXIT_OK
    )
    for stage_dir in (run / "A_fit", c_dir):
        assert [p.name for p in (stage_dir / "figures" / "by_pair").iterdir()] == [
            "M84_galfit_n_magnitude.pdf"
        ]


def test_stages_a_and_c_draw_their_figures_at_the_end(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import cmod.plotting
    import cmod.recover_run
    from cmod.stages import StageReport

    drawn: list[tuple[Path, str]] = []

    def record(run: Path, stage: str, config: object) -> list[Path]:
        drawn.append((run, stage))
        return []

    monkeypatch.setattr(cmod.plotting, "plot_stage", record)
    monkeypatch.setattr(cmod.recover_run, "recover",
                        lambda source, config, **k: StageReport(source, [], []))  # fmt: skip
    run = tmp_path / "run"
    assert main(["recover", str(run)]) == EXIT_OK
    assert main(["recover", str(run), "--no-plot"]) == EXIT_OK
    assert drawn == [(run, "C")]

    def broken(run: Path, stage: str, config: object) -> list[Path]:
        raise ValueError("no data")

    monkeypatch.setattr(cmod.plotting, "plot_stage", broken)
    assert main(["recover", str(run)]) == EXIT_OK  # a figure that fails is only a warning


def test_a_log_parameter_has_ticks_even_in_log(tmp_path: Path) -> None:
    run = _stage_a_run(tmp_path / "run")
    table = pd.read_parquet(run / "A_fit" / "results" / "M84.parquet")
    table = table[(table["program"] == "galfit") & (table["filter"] == "F150W")]
    table = table.assign(r_e_arcsec=[18.0, 2.0, 0.5, 0.3, 0.3])
    fig = parameter_figure(table, ("r_e_kpc", "r_e_arcsec"), load_plot_config(), "title")
    arcsec = next(a for a in fig.axes if a.get_ylabel() == "Effective radius [arcsec] (log)")
    assert arcsec.get_yscale() == "log"
    assert np.allclose(arcsec.get_yticks(), np.geomspace(0.3, 18.0, 5))
    # three minor ticks between majors, evenly in log (not the 2..9 of every decade)
    minor = arcsec.yaxis.get_minorticklocs()
    assert len(minor) == 12 and np.allclose(minor[:3], np.geomspace(0.3, 0.3 * 60**0.25, 5)[1:4])


def test_a_system_sheet_has_a_row_per_pair_and_a_column_per_filter(tmp_path: Path) -> None:
    from cmod.plotting import system_figure

    run = _stage_a_run(tmp_path / "run")
    table = pd.read_parquet(run / "A_fit" / "results" / "M84.parquet")
    table = table[table["program"] == "galfit"]
    config = load_plot_config(overrides=[{"pairs": [["n", "magnitude"], ["x", "y"]]}])
    fig = system_figure(table, ["F150W", "F444W"], config, "title")
    panels = [ax for ax in fig.axes if ax.get_title()]
    assert [ax.get_title() for ax in panels] == ["F150W", "F444W"] * 2
    assert [ax.get_ylabel() for ax in panels] == ["Sérsic index"] * 2 + [
        "X center position [pix]"
    ] * 2


def test_ratios_divide_by_the_reddest_filter_and_by_z0(tmp_path: Path) -> None:
    from cmod.plotting import ratio_figure, reference_filter

    run = _stage_a_run(tmp_path / "run")
    table = pd.read_parquet(run / "A_fit" / "results" / "M84.parquet")
    table = table[table["program"] == "galfit"]
    table.loc[table["filter"] == "F150W", "n"] *= 0.5  # half the n of F444W at every z
    assert reference_filter(table, ["F150W", "F444W"]) == "F444W"
    config = load_plot_config(overrides=[{"ratios": ["n"]}])
    fig = ratio_figure(table, ["F150W", "F444W"], config, "title")
    by_label = {ax.get_ylabel(): ax for ax in fig.axes}

    def points(label: str) -> np.ndarray:
        return np.asarray(by_label[label].collections[0].get_offsets())[:, 1]

    to_red = points("Sérsic index F150W/F444W")
    to_z0 = points("Sérsic index F150W/F150W(z=0)")
    assert np.allclose(to_red, 0.5)
    n = (2.0 - np.array([0.0, 0.25, 0.5, 0.75])) * 0.5  # the failed plane (z = 1) is left out
    assert np.allclose(to_z0, n / n[0])
    assert np.allclose(points("Sérsic index F444W/F444W"), 1)
    # the 2024 colours of plots.yaml: magenta to the reddest filter, black to z = 0
    assert by_label["Sérsic index F150W/F444W"].yaxis.label.get_color() == "magenta"
    assert by_label["Sérsic index F150W/F150W(z=0)"].yaxis.label.get_color() == "black"


def test_ticks_get_the_decimals_that_tell_them_apart() -> None:
    from cmod.plotting import _decimals

    assert _decimals(np.linspace(1.0, 2.0, 5)) == 2
    assert _decimals(np.linspace(0.81, 0.83, 5)) == 3
    assert _decimals(None) == 2


def _stage_c_run(path: Path, realizations: int = 1) -> Path:
    c_dir = path / "C_recovery"
    (c_dir / "results").mkdir(parents=True)
    (c_dir / "config.yaml").write_text("{}\n")
    rows = []
    for name in ("F150W", "F444W"):
        for z in (0.5, 1.0, 1.5):
            for r in range(realizations):
                truth = {
                    "true_n": 2.0,
                    "true_magnitude": 20.0 + z,
                    "true_r_e_kpc": 3.0,
                    "true_r_e_arcsec": 0.5,
                    "true_axis_ratio": 0.8,
                    "true_pa_deg": 10.0,
                    "intrinsic_n": 2.0,
                    "intrinsic_magnitude": 10.0,
                }
                rows.append({"galaxy": "M84", "filter": name, "program": "galfit", "z": z,
                             "realization": r, "status": "ok", **truth,
                             "n": 2.5 + r, "magnitude": 20.0 + z, "r_e_kpc": 3.3,
                             "r_e_arcsec": 0.4, "axis_ratio": 0.8, "pa_deg": 12.0,
                             "x": 50.0, "y": 50.0})  # fmt: skip
    pd.DataFrame(rows).to_parquet(c_dir / "results" / "M84.parquet")
    return path


def test_stage_c_compares_the_recovered_values_with_the_truth_on_one_axis(
    tmp_path: Path,
) -> None:
    from cmod.plotting import comparison_parameter_figure

    run = _stage_c_run(tmp_path / "run")
    config = load_plot_config(overrides=[{"layouts": ["comparison"],
                                          "comparison": ["n", "r_e_kpc"]}])  # fmt: skip
    written = plot_stage(run, "C", config)
    names = sorted(str(p.relative_to(run / "C_recovery" / "figures")) for p in written)
    assert names == ["comparison/by_parameter/M84_galfit_n.pdf",
                     "comparison/by_parameter/M84_galfit_r_e_kpc.pdf",
                     "comparison/by_system/M84_galfit_JWST.pdf"]  # fmt: skip

    table = pd.read_parquet(run / "C_recovery" / "results" / "M84.parquet")
    fig = comparison_parameter_figure(table, table, "n", config, "title")
    panels = [ax for ax in fig.axes if ax.get_title()]
    assert len(panels) == 2  # one y axis per filter: no twin axes
    residuals = [ax for ax in fig.axes if ax.get_ylabel() == "C - truth"]
    assert len(residuals) == 2  # a residual panel under each one
    np.testing.assert_allclose(np.asarray(residuals[0].collections[0].get_offsets())[:, 1],
                               [0.5] * 3)  # 2.5 - 2.0  # fmt: skip
    ax = panels[0]
    stage_a, truth = ax.get_lines()
    assert stage_a.get_linestyle() == "--"
    np.testing.assert_allclose(np.asarray(truth.get_ydata(), dtype=float), [2.0] * 3)
    np.testing.assert_allclose(np.asarray(ax.collections[0].get_offsets())[:, 1], [2.5] * 3)
    low, high = ax.get_ylim()
    assert low < 2.0 and high > 2.5  # one range for both
    assert [t.get_text() for t in fig.legends[0].get_texts()] == [
        "Stage A (local distance)", "Injected (truth at z)", "Recovered (stage C)"]  # fmt: skip
    magnitude = comparison_parameter_figure(table, table, "magnitude", config, "title")
    low, high = next(ax for ax in magnitude.axes if ax.get_title()).get_ylim()
    assert low < 10.0 and high > 21.5  # stage A (10) and the dimmed truth (20.5 to 21.5)
    no_a = comparison_parameter_figure(table, table, "r_e_kpc", config, "title")
    assert len(next(ax for ax in no_a.axes if ax.get_title()).get_lines()) == 1
    ratio = next(ax for ax in no_a.axes if ax.get_ylabel() == "C / truth")
    np.testing.assert_allclose(np.asarray(ratio.collections[0].get_offsets())[:, 1], [1.1] * 3)
    pa = comparison_parameter_figure(table, table, "pa_deg", config, "title")
    pa_res = next(ax for ax in pa.axes if ax.get_ylabel() == "C - truth")
    assert 0.0 in pa_res.get_yticks() or pa_res.get_yticks()[0] == 0.0  # the reference
    flat = load_plot_config(overrides=[{"residuals": False}])
    plain = comparison_parameter_figure(table, table, "n", flat, "title")
    assert len(plain.axes) == 2  # two panels, no residuals


def test_residuals_are_ratios_for_sizes_and_wrap_angles() -> None:
    from cmod.plotting import residual

    styles = load_plot_config().styles()
    np.testing.assert_allclose(residual(np.array([3.3]), np.array([3.0]), styles["r_e_kpc"]),
                               [1.1])  # fmt: skip
    np.testing.assert_allclose(residual(np.array([2.5]), np.array([2.0]), styles["n"]), [0.5])
    pa = styles["pa_deg"]
    np.testing.assert_allclose(residual(np.array([89.0, 10.0]), np.array([-89.0, 5.0]), pa),
                               [-2.0, 5.0])  # 178 is -2 for an angle of period 180  # fmt: skip


def test_comparison_spread_over_realizations_and_only_in_stage_c(tmp_path: Path) -> None:
    from cmod.plotting import comparison_parameter_figure, median_over_realizations

    run = _stage_c_run(tmp_path / "run", realizations=3)
    raw = pd.read_parquet(run / "C_recovery" / "results" / "M84.parquet")
    config = load_plot_config(overrides=[{"layouts": ["comparison"]}])
    fig = comparison_parameter_figure(median_over_realizations(raw), raw, "n", config, "title")
    ax = next(ax for ax in fig.axes if ax.get_title())
    np.testing.assert_allclose(np.asarray(ax.collections[-1].get_offsets())[:, 1], [3.5] * 3)
    bars = ax.collections[0].get_segments()  # type: ignore[attr-defined]  # 16th to 84th percentile of n = 2.5, 3.5, 4.5
    np.testing.assert_allclose(np.array([s[:, 1] for s in bars], dtype=float), [[2.82, 4.18]] * 3)

    with pytest.raises(ConfigError, match="no injected truth"):
        comparison_parameter_figure(raw.drop(columns="true_n"), raw, "n", config, "title")
    a_run = _stage_a_run(tmp_path / "a")
    assert plot_stage(a_run, "A", config) == []  # stage A has no truth: no comparison
