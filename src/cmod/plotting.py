"""``cmod plot``: the parameters of a stage against z, one panel per filter.

The figure of the 2024 analysis: one panel per filter (a row per photometric system, at most
``max_columns`` panels a row), two parameters per panel, each on its own y axis and in its own
colour, the redshift at the bottom and the emitted wavelength at the top. The ticks are evenly
spaced from the minimum to the maximum of every axis, so both can be read at a glance. One
figure per (galaxy, program, pair of parameters), written to ``<stage>/figures/``: stage A
(``A_fit/``) or stage C (``C_recovery/``, the median of the realizations at every z).

The styles and the default pairs are in ``cmod/data/plots.yaml``; a plot configuration may
change any of them.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from importlib import resources
from itertools import pairwise
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
import pandas as pd
import yaml
from pydantic import BaseModel, ConfigDict, Field, PositiveFloat, PositiveInt

from cmod import catalogs
from cmod.config import ConfigError, Program, load_model
from cmod.stages import Stage, input_dir

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

__all__ = [
    "ParameterStyle",
    "PlotConfig",
    "comparison_parameter_figure",
    "comparison_system_figure",
    "load_plot_config",
    "median_over_realizations",
    "panel_layout",
    "plot_stage",
    "ratio_figure",
    "reference_filter",
    "residual",
    "system_figure",
]

logger = logging.getLogger(__name__)

FIGURES = "figures"


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)


class ParameterStyle(_Strict):
    """How one parameter (a column of the results tables) is drawn."""

    label: str
    color: str
    marker: str = "o"
    size: PositiveFloat = 8.0
    alpha: float = Field(default=0.9, gt=0, le=1)
    log: bool = False
    """Logarithmic axis (ticks still from the minimum to the maximum, evenly in log); the
    label says so."""
    ratio_colors: tuple[str, str] | None = None
    """Colours of its ``ratios`` panels: to the reddest filter, to z = 0 (default: its colour
    and black)."""
    residual: Literal["difference", "ratio"] = "difference"
    """Residual of the ``comparison`` panels: recovered minus truth, or recovered over truth
    (sizes, whose errors scale with the size)."""
    period: PositiveFloat | None = None
    """Period of an angle (PA: 180°): a difference is wrapped to [-period/2, period/2)."""


def _shipped() -> dict[str, Any]:
    text = resources.files("cmod").joinpath("data", "plots.yaml").read_text(encoding="utf-8")
    data: dict[str, Any] = yaml.safe_load(text)
    return data


Layout = Literal["by_pair", "by_system", "ratios", "comparison"]
LAYOUTS: tuple[Layout, ...] = ("by_pair", "by_system", "ratios", "comparison")


class PlotConfig(_Strict):
    """Settings of ``cmod plot`` (defaults: everything in the run, the pairs of plots.yaml)."""

    galaxies: list[str] | Literal["all"] = "all"
    filters: list[str] | Literal["all"] = "all"
    programs: list[Program] | Literal["all"] = "all"
    pairs: list[tuple[str, str]] = Field(
        default_factory=lambda: [tuple(p) for p in _shipped()["pairs"]]
    )
    """Figures to make: [left axis, right axis], columns of the results tables."""
    parameters: dict[str, ParameterStyle] = Field(default_factory=dict)
    """Styles that replace or add to those of plots.yaml."""
    layouts: list[Layout] = Field(default_factory=lambda: list(LAYOUTS), min_length=1)
    """Kinds of figure, each in its own folder of ``figures/``: ``by_pair`` (one per pair, every
    filter), ``by_system`` (one per photometric system, every pair), ``ratios`` (one per
    system: each filter over the reddest of the system, and over itself at z = 0) and, for
    stage C only, ``comparison`` (the injected truth and the recovered values of one parameter
    on one axis, in ``comparison/by_parameter`` and ``comparison/by_system``)."""
    ratios: list[str] = Field(default_factory=lambda: ["n", "r_e_kpc"], min_length=1)
    """Parameters of the ``ratios`` figures."""
    comparison: list[str] = Field(
        default_factory=lambda: list(_shipped()["comparison"]), min_length=1
    )
    """Parameters of the ``comparison`` figures (each needs its ``true_`` column in stage C)."""
    residuals: bool = True
    """A residual panel (recovered against truth) under every ``comparison`` panel."""
    max_columns: PositiveInt = 6
    ticks: int = Field(default=5, ge=2)
    format: Literal["pdf", "png", "svg"] = "pdf"
    dpi: PositiveInt = 150
    latex: bool = False
    """Render the text with the system LaTeX (needs a LaTeX installation)."""

    def styles(self) -> dict[str, ParameterStyle]:
        shipped = {k: ParameterStyle(**v) for k, v in _shipped()["parameters"].items()}
        return {**shipped, **self.parameters}


def load_plot_config(
    paths: Sequence[Path] = (), overrides: Sequence[dict[str, Any]] = ()
) -> PlotConfig:
    """Defaults, then YAML files, then overrides (as :func:`cmod.config.load_config`)."""
    return load_model(PlotConfig, paths, overrides)


def panel_layout(filters: Sequence[str], max_columns: int) -> list[tuple[str, int, int]]:
    """(filter, row, column) of every panel: the systems in the order of filters.yaml, a new
    row for every system and every ``max_columns`` filters of one system."""
    known = catalogs.filters()
    order = {name: i for i, name in enumerate(known)}
    by_system: dict[str, list[str]] = {}
    for name in sorted(filters, key=lambda f: order.get(f, len(order))):
        system = known[name].system if name in known else "other"
        by_system.setdefault(system, []).append(name)
    layout = []
    row = 0
    for names in by_system.values():
        for i, name in enumerate(names):
            layout.append((name, row + i // max_columns, i % max_columns))
        row += (len(names) - 1) // max_columns + 1
    return layout


def _even_ticks(values: np.ndarray, count: int, log: bool = False) -> np.ndarray | None:
    finite = values[np.isfinite(values) & (values > 0 if log else True)]
    if finite.size == 0:
        return None
    low, high = float(finite.min()), float(finite.max())
    if low == high:
        return np.array([low])
    return np.geomspace(low, high, count) if log else np.linspace(low, high, count)


def _decimals(ticks: np.ndarray | None, least: int = 2, most: int = 6) -> int:
    """Decimals that tell the ticks apart (at least ``least``): a small range such as an axis
    ratio from 0.81 to 0.83 needs three."""
    if ticks is None or len(ticks) < 2:
        return least
    for decimals in range(least, most + 1):
        if len({f"{t:.{decimals}f}" for t in ticks}) == len(ticks):
            return decimals
    return most


def _between(ticks: np.ndarray, log: bool = False) -> list[float]:
    """Minor ticks: three between consecutive major ticks (evenly in log for a log axis)."""
    space = np.geomspace if log else np.linspace
    return [float(t) for a, b in pairwise(ticks) for t in space(a, b, 5)[1:-1]]


def _side(ax: Axes, z: np.ndarray, values: np.ndarray, style: ParameterStyle, ticks: int,
          z_ticks: np.ndarray) -> None:  # fmt: skip
    ax.scatter(z, values, s=style.size, c=style.color, marker=style.marker, alpha=style.alpha,
               linewidths=0, zorder=3)  # fmt: skip
    _y_axis(ax, values, style, ticks, style.color)
    ax.set_xticks(z_ticks)


def _y_axis(ax: Axes, values: np.ndarray, style: ParameterStyle, ticks: int, color: str,
            reference: float | None = None) -> None:  # fmt: skip
    """Label, scale and ticks (evenly from the minimum to the maximum of ``values``; with a
    ``reference`` inside the range, the minimum, the reference and the maximum)."""
    from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullFormatter

    label = f"{style.label} (log)" if style.log else style.label
    ax.set_ylabel(label, color=color, fontweight="bold")
    ax.tick_params(axis="y", labelcolor=color)
    if style.log:
        ax.set_yscale("log")
    y_ticks = _even_ticks(values, ticks, style.log)
    if reference is not None and y_ticks is not None and y_ticks[0] < reference < y_ticks[-1]:
        y_ticks = np.array([y_ticks[0], reference, y_ticks[-1]])
    if y_ticks is not None:
        ax.set_yticks(y_ticks)
        if style.log:
            factor = (y_ticks[-1] / y_ticks[0]) ** 0.05 if len(y_ticks) > 1 else 1.5
            ax.set_ylim(y_ticks[0] / factor, y_ticks[-1] * factor)
        else:
            margin = 0.05 * (y_ticks[-1] - y_ticks[0]) or 0.5
            ax.set_ylim(y_ticks[0] - margin, y_ticks[-1] + margin)
    ax.yaxis.set_major_formatter(FormatStrFormatter(f"%.{_decimals(y_ticks)}f"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    if y_ticks is not None and len(y_ticks) > 1:  # three minor ticks between majors
        ax.yaxis.set_minor_locator(FixedLocator(_between(y_ticks, style.log)))


Series = tuple[np.ndarray, np.ndarray, ParameterStyle]
"""Points of one axis of a panel: z, values and how they are drawn."""


def _panel(ax: Axes, left: Series, right: Series, ticks: int, z_ticks: np.ndarray,
           wavelength: float, title: str) -> None:  # fmt: skip
    """Two series on their own y axes, redshift at the bottom, emitted wavelength on top."""
    _side(ax, *left, ticks, z_ticks)
    _side(ax.twinx(), *right, ticks, z_ticks)
    _redshift_axes(ax, z_ticks, wavelength, title)


def _z_axis(ax: Axes, z_ticks: np.ndarray, labels: bool = True) -> None:
    """Grid and redshift ticks (with their labels only if ``labels``)."""
    from matplotlib.ticker import FixedLocator, FormatStrFormatter

    ax.set_xticks(z_ticks)
    ax.grid(True, color="0.7", linewidth=0.8, zorder=0)
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.xaxis.set_minor_locator(FixedLocator(_between(z_ticks)))
    if labels:
        ax.set_xlabel("Redshift")
    else:
        ax.tick_params(axis="x", labelbottom=False)


def _redshift_axes(ax: Axes, z_ticks: np.ndarray, wavelength: float, title: str,
                   bottom: bool = True) -> None:  # fmt: skip
    """Grid, redshift at the bottom (its labels only if ``bottom``), emitted wavelength (nm) at
    the top and the title."""
    from matplotlib.ticker import FixedLocator, FormatStrFormatter

    _z_axis(ax, z_ticks, bottom)
    # top: emitted wavelength (nm) of the filter's reference wavelength (Å)
    rest_nm = wavelength / 10.0

    def to_wl(values: Any) -> Any:
        return rest_nm / (1.0 + np.asarray(values, dtype=float))

    def to_z(values: Any) -> Any:
        with np.errstate(divide="ignore"):
            return rest_nm / np.asarray(values, dtype=float) - 1.0

    top = ax.secondary_xaxis("top", functions=(to_wl, to_z))
    top.xaxis.set_major_locator(FixedLocator(to_wl(z_ticks)))
    minor = _between(z_ticks)
    top.xaxis.set_minor_locator(FixedLocator(list(to_wl(minor))))
    top.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    top.tick_params(axis="x", labelsize="small")
    top.set_xlabel("Emitted wavelength [nm]", fontsize="small")
    ax.set_title(title, fontweight="bold")


def _wavelength(table: pd.DataFrame, name: str) -> float:
    """Reference wavelength (Å) of a filter: the stage-A column, else filters.yaml."""
    if "wavelength" in table.columns:
        return float(table.loc[table["filter"] == name, "wavelength"].iloc[0])
    info = catalogs.filters().get(name)
    if info is None:
        raise ConfigError(f"filter {name!r}: no wavelength (not in filters.yaml)")
    return info.wavelength


def _label(name: str) -> str:
    info = catalogs.filters().get(name)
    return info.label if info is not None else name


def system_of(name: str) -> str:
    """Photometric system of a filter (``other`` if not in filters.yaml)."""
    info = catalogs.filters().get(name)
    return info.system if info is not None else "other"


def _series(rows: pd.DataFrame, column: str, style: ParameterStyle) -> Series:
    return rows["z"].to_numpy(dtype=float), rows[column].to_numpy(dtype=float), style


def _check(columns: Sequence[str], table: pd.DataFrame, styles: dict[str, ParameterStyle]) -> None:
    missing = [c for c in columns if c not in styles or c not in table.columns]
    if missing:
        raise ConfigError(f"cannot plot {missing}: not a styled column of the results tables")


def _new_figure(n_rows: int, n_cols: int, height: float = 3.9) -> tuple[Figure, Any]:
    from matplotlib.figure import Figure

    fig = Figure(figsize=(4.6 * n_cols, height * n_rows), layout="constrained")
    return fig, fig.add_gridspec(n_rows, n_cols)


def _z_ticks(table: pd.DataFrame, count: int) -> np.ndarray:
    z = table["z"].to_numpy(dtype=float)
    return np.linspace(np.nanmin(z), np.nanmax(z), count)


def _ok(table: pd.DataFrame, name: str) -> pd.DataFrame:
    rows = table[(table["filter"] == name) & (table["status"] == "ok")]
    return rows.sort_values("z")


def parameter_figure(table: pd.DataFrame, pair: tuple[str, str], config: PlotConfig,
                     title: str) -> Figure:  # fmt: skip
    """``by_pair``: one panel per filter of ``table`` (one galaxy and program) with the
    ``pair``, a row per photometric system."""
    styles = config.styles()
    _check(pair, table, styles)
    layout = panel_layout(sorted(set(table["filter"])), config.max_columns)
    fig, grid = _new_figure(max(r for _, r, _ in layout) + 1, max(c for _, _, c in layout) + 1)
    z_ticks = _z_ticks(table, config.ticks)
    for name, row, col in layout:
        rows = _ok(table, name)
        _panel(fig.add_subplot(grid[row, col]), _series(rows, pair[0], styles[pair[0]]),
               _series(rows, pair[1], styles[pair[1]]), config.ticks, z_ticks,
               _wavelength(table, name), _label(name))  # fmt: skip
    fig.suptitle(title, fontweight="bold", fontsize="x-large")
    return fig


def _system_grid(filters: Sequence[str], groups: int, max_columns: int) -> tuple[int, int]:
    """Rows and columns of a figure with ``groups`` rows of panels, one panel per filter."""
    per_group = (len(filters) - 1) // max_columns + 1
    return groups * per_group, min(len(filters), max_columns)


def _position(group: int, index: int, n_filters: int, max_columns: int) -> tuple[int, int]:
    per_group = (n_filters - 1) // max_columns + 1
    return group * per_group + index // max_columns, index % max_columns


def system_figure(table: pd.DataFrame, filters: Sequence[str], config: PlotConfig,
                  title: str) -> Figure:  # fmt: skip
    """``by_system``: the filters of one system as columns, every pair as its own row(s)."""
    styles = config.styles()
    _check([c for pair in config.pairs for c in pair], table, styles)
    fig, grid = _new_figure(*_system_grid(filters, len(config.pairs), config.max_columns))
    z_ticks = _z_ticks(table, config.ticks)
    for group, pair in enumerate(config.pairs):
        for index, name in enumerate(filters):
            rows = _ok(table, name)
            row, col = _position(group, index, len(filters), config.max_columns)
            _panel(fig.add_subplot(grid[row, col]), _series(rows, pair[0], styles[pair[0]]),
                   _series(rows, pair[1], styles[pair[1]]), config.ticks, z_ticks,
                   _wavelength(table, name), _label(name))  # fmt: skip
    fig.suptitle(title, fontweight="bold", fontsize="x-large")
    return fig


RATIO_COLOR = "black"
"""Colour of the ratio to z = 0 of a parameter without ``ratio_colors``."""


def _short(style: ParameterStyle) -> str:
    """The label without its unit (``Effective radius [kpc]`` -> ``Effective radius``)."""
    return style.label.split(" [")[0]


def reference_filter(table: pd.DataFrame, filters: Sequence[str]) -> str:
    """The reddest filter (largest reference wavelength) among ``filters``."""
    return max(filters, key=lambda name: _wavelength(table, name))


def ratio_figure(table: pd.DataFrame, filters: Sequence[str], config: PlotConfig,
                 title: str) -> Figure:  # fmt: skip
    """``ratios``: for every parameter of ``config.ratios`` and filter of one system, the
    parameter over that of the reddest filter of the system at the same z (left axis) and over
    its own value at the lowest z, normally z = 0 (right axis)."""
    styles = config.styles()
    _check(config.ratios, table, styles)
    reference = reference_filter(table, filters)
    ref_rows = _ok(table, reference).set_index("z")
    fig, grid = _new_figure(*_system_grid(filters, len(config.ratios), config.max_columns))
    z_ticks = _z_ticks(table, config.ticks)
    for group, column in enumerate(config.ratios):
        style = styles[column]
        for index, name in enumerate(filters):
            rows = _ok(table, name)
            z = rows["z"].to_numpy(dtype=float)
            values = rows[column].to_numpy(dtype=float)
            to_reference = values / ref_rows[column].reindex(z).to_numpy(dtype=float)
            to_first = values / values[0] if len(values) else values
            label = _label(name)
            to_red_color, to_z0_color = style.ratio_colors or (style.color, RATIO_COLOR)
            left = (z, to_reference, style.model_copy(
                update={"label": f"{_short(style)} {label}/{_label(reference)}",
                        "color": to_red_color, "log": False}))  # fmt: skip
            right = (z, to_first, style.model_copy(
                update={"label": f"{_short(style)} {label}/{label}(z={z[0]:g})" if len(z) else "",
                        "color": to_z0_color, "log": False}))  # fmt: skip
            row, col = _position(group, index, len(filters), config.max_columns)
            _panel(
                fig.add_subplot(grid[row, col]),
                left,
                right,
                config.ticks,
                z_ticks,
                _wavelength(table, name),
                label,
            )
    fig.suptitle(title, fontweight="bold", fontsize="x-large")
    return fig


TRUTH_COLOR = "black"
"""Colour of the injected truth in the ``comparison`` figures."""
TRUE = "true_"
"""Prefix of the columns of the injected truth in the stage-C results."""
INTRINSIC = "intrinsic_"
"""Prefix of the stage-A values (the galaxy at its local distance) in the stage-C results."""
INTRINSIC_COLOR = "0.55"
"""Colour of the stage-A curve in the ``comparison`` figures (dashed)."""
LABELS = ("Stage A (local distance)", "Injected (truth at z)", "Recovered (stage C)")


def _spread(raw: pd.DataFrame | None, name: str, column: str,
            z: np.ndarray) -> np.ndarray | None:  # fmt: skip
    """16th and 84th percentiles of ``column`` over the realizations that converged at every z
    of ``z`` (shape (2, len(z))); None with a single realization."""
    if raw is None or "realization" not in raw.columns or raw["realization"].nunique() <= 1:
        return None
    rows = raw[(raw["filter"] == name) & (raw["status"] == "ok")]
    grouped = rows.groupby("z")[column]
    low = grouped.quantile(0.16).reindex(z).to_numpy(dtype=float)
    high = grouped.quantile(0.84).reindex(z).to_numpy(dtype=float)
    return np.vstack([low, high])


def _comparison_panel(fig: Figure, cell: Any, table: pd.DataFrame, raw: pd.DataFrame | None,
                      name: str, column: str, style: ParameterStyle, config: PlotConfig,
                      z_ticks: np.ndarray, wavelength: float, title: str) -> None:  # fmt: skip
    """Stage A (dashed line), injected truth (line) and recovered values (points) of one
    parameter on one y axis, so all share the same range. Stage A and the truth differ only where
    the distance enters (magnitude, sizes in arcsec and pixels); elsewhere they coincide. With
    ``config.residuals``, a panel underneath with the recovered values against the truth."""
    if config.residuals:
        upper, lower = cell.subgridspec(2, 1, height_ratios=(3, 1), hspace=0.0)
        ax = fig.add_subplot(upper)
        res_ax: Axes | None = fig.add_subplot(lower, sharex=ax)
    else:
        ax, res_ax = fig.add_subplot(cell), None
    every = table[table["filter"] == name].sort_values("z")
    z_true = every["z"].to_numpy(dtype=float)
    truth = every[TRUE + column].to_numpy(dtype=float)
    curves = [truth]
    if INTRINSIC + column in every.columns:
        intrinsic = every[INTRINSIC + column].to_numpy(dtype=float)
        ax.plot(z_true, intrinsic, color=INTRINSIC_COLOR, linewidth=1.2, linestyle="--",
                zorder=2, label=LABELS[0])  # fmt: skip
        curves.append(intrinsic)
    rows = _ok(table, name)
    z = rows["z"].to_numpy(dtype=float)
    recovered = rows[column].to_numpy(dtype=float)
    ax.plot(z_true, truth, color=TRUTH_COLOR, linewidth=1.2, zorder=2, label=LABELS[1])
    spread = _spread(raw, name, column, z)
    if spread is not None:
        ax.errorbar(z, recovered, yerr=np.abs(spread - recovered), fmt="none",
                    ecolor=style.color, alpha=0.35, linewidth=0.8, zorder=2)  # fmt: skip
    ax.scatter(z, recovered, s=style.size, c=style.color, marker=style.marker, alpha=style.alpha,
               linewidths=0, zorder=3, label=LABELS[2])  # fmt: skip
    _y_axis(ax, np.concatenate([*curves, recovered]), style, config.ticks, "black")
    _redshift_axes(ax, z_ticks, wavelength, title, bottom=res_ax is None)
    if res_ax is not None:
        truth_at = every.set_index("z")[TRUE + column].reindex(z).to_numpy(dtype=float)
        _residual_panel(res_ax, z, recovered, truth_at, spread, style, z_ticks)


def residual(recovered: np.ndarray, truth: np.ndarray, style: ParameterStyle) -> np.ndarray:
    """Recovered against truth: their ratio or their difference (an angle's wrapped to
    [-period/2, period/2))."""
    if style.residual == "ratio":
        with np.errstate(divide="ignore", invalid="ignore"):
            return recovered / truth
    difference = recovered - truth
    if style.period is not None:
        half = style.period / 2
        difference = (difference + half) % style.period - half
    return difference


RESIDUAL_TICKS = 3


def _residual_panel(ax: Axes, z: np.ndarray, recovered: np.ndarray, truth: np.ndarray,
                    spread: np.ndarray | None, style: ParameterStyle,
                    z_ticks: np.ndarray) -> None:  # fmt: skip
    """Recovered against truth at every z, with a line where they agree (1 or 0)."""
    values = residual(recovered, truth, style)
    reference = 1.0 if style.residual == "ratio" else 0.0
    ax.axhline(reference, color=TRUTH_COLOR, linewidth=1.0, zorder=2)
    if spread is not None:
        bars = np.vstack([residual(spread[0], truth, style), residual(spread[1], truth, style)])
        ax.errorbar(z, values, yerr=np.abs(bars - values), fmt="none", ecolor=style.color,
                    alpha=0.35, linewidth=0.8, zorder=2)  # fmt: skip
    ax.scatter(z, values, s=style.size, c=style.color, marker=style.marker, alpha=style.alpha,
               linewidths=0, zorder=3)  # fmt: skip
    label = "C / truth" if style.residual == "ratio" else "C - truth"
    _y_axis(ax, np.append(values, reference), style.model_copy(update={"label": label,
            "log": False}), RESIDUAL_TICKS, "black", reference)  # fmt: skip
    _z_axis(ax, z_ticks)


def _comparison_height(config: PlotConfig) -> float:
    return 5.0 if config.residuals else 3.9


def _check_truth(columns: Sequence[str], table: pd.DataFrame,
                 styles: dict[str, ParameterStyle]) -> None:  # fmt: skip
    _check(columns, table, styles)
    missing = [TRUE + c for c in columns if TRUE + c not in table.columns]
    if missing:
        raise ConfigError(f"cannot compare: no injected truth {missing} (stage C only)")


def _legend(fig: Figure) -> None:
    from matplotlib.lines import Line2D

    handles = [
        Line2D([], [], color=INTRINSIC_COLOR, linewidth=1.2, linestyle="--", label=LABELS[0]),
        Line2D([], [], color=TRUTH_COLOR, linewidth=1.2, label=LABELS[1]),
        Line2D([], [], color="0.4", marker="o", linestyle="", label=LABELS[2]),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncols=3, frameon=False)


def comparison_parameter_figure(table: pd.DataFrame, raw: pd.DataFrame | None, column: str,
                                config: PlotConfig, title: str) -> Figure:  # fmt: skip
    """``comparison/by_parameter``: one parameter, one panel per filter (a row per system), the
    injected truth and the recovered values on the same axis."""
    styles = config.styles()
    _check_truth([column], table, styles)
    layout = panel_layout(sorted(set(table["filter"])), config.max_columns)
    fig, grid = _new_figure(max(r for _, r, _ in layout) + 1, max(c for _, _, c in layout) + 1,
                            _comparison_height(config))  # fmt: skip
    z_ticks = _z_ticks(table, config.ticks)
    for name, row, col in layout:
        _comparison_panel(fig, grid[row, col], table, raw, name, column, styles[column], config,
                          z_ticks, _wavelength(table, name), _label(name))  # fmt: skip
    fig.suptitle(title, fontweight="bold", fontsize="x-large")
    _legend(fig)
    return fig


def comparison_system_figure(table: pd.DataFrame, raw: pd.DataFrame | None,
                             filters: Sequence[str], config: PlotConfig,
                             title: str) -> Figure:  # fmt: skip
    """``comparison/by_system``: the filters of one system as columns, every parameter of
    ``config.comparison`` as its own row(s)."""
    styles = config.styles()
    _check_truth(config.comparison, table, styles)
    fig, grid = _new_figure(*_system_grid(filters, len(config.comparison), config.max_columns),
                            _comparison_height(config))  # fmt: skip
    z_ticks = _z_ticks(table, config.ticks)
    for group, column in enumerate(config.comparison):
        for index, name in enumerate(filters):
            row, col = _position(group, index, len(filters), config.max_columns)
            _comparison_panel(fig, grid[row, col], table, raw, name, column, styles[column],
                              config, z_ticks, _wavelength(table, name), _label(name))  # fmt: skip
    fig.suptitle(title, fontweight="bold", fontsize="x-large")
    _legend(fig)
    return fig


def _systems_title(filters: Sequence[str]) -> str:
    known = catalogs.filters()
    systems = catalogs.systems()
    titles: list[str] = []
    for name in filters:
        if name in known:
            title = systems[known[name].system].title
            if title not in titles:
                titles.append(title)
    return titles[0] if len(titles) == 1 else ", ".join(titles[:-1]) + " and " + titles[-1]


def _select(table: pd.DataFrame, key: str, wanted: Sequence[str] | Literal["all"],
            where: Path) -> pd.DataFrame:  # fmt: skip
    if wanted == "all":
        return table
    missing = sorted(set(wanted) - set(table[key]))
    if missing:
        raise ConfigError(f"no {key} {missing} in {where}")
    return table[table[key].isin(wanted)]


KEYS = ["galaxy", "filter", "program", "z"]


def median_over_realizations(table: pd.DataFrame) -> pd.DataFrame:
    """Stage C: the median of the realizations that converged at every z (a z where none did
    stays as failed); a table with one realization (or stage A) is returned as it is."""
    if "realization" not in table.columns or table["realization"].nunique() <= 1:
        return table
    ok = table[table["status"] == "ok"]
    median = ok.groupby(KEYS, sort=True).median(numeric_only=True).reset_index()
    every = table[KEYS].drop_duplicates()
    failed = every.merge(median[KEYS], how="left", indicator=True)
    failed = failed[failed["_merge"] == "left_only"].drop(columns="_merge")
    return pd.concat([median.assign(status="ok"), failed.assign(status="failed")],
                     ignore_index=True)  # fmt: skip


def plot_stage(run_dir: Path, stage: Stage, config: PlotConfig) -> list[Path]:
    """Write the figures of the results of ``stage`` in ``run_dir``; their paths.

    Raises:
        ConfigError: if the run has no results of the stage or the selection is not in them.
    """
    if stage == "B":
        raise ConfigError("stage B has no fitted parameters to draw (plot stage A or C)")
    stage_dir = input_dir(run_dir, stage)
    tables = sorted((stage_dir / "results").glob("*.parquet"))
    if not tables:
        raise ConfigError(f"{stage_dir / 'results'} has no results tables")
    galaxies = {path.stem: path for path in tables}
    if config.galaxies != "all":
        missing = sorted(set(config.galaxies) - set(galaxies))
        if missing:
            raise ConfigError(f"no results of {missing} in {stage_dir / 'results'}")
        galaxies = {g: galaxies[g] for g in config.galaxies}
    out_dir = stage_dir / FIGURES
    written: list[Path] = []
    from matplotlib import rc_context

    with rc_context({"text.usetex": config.latex,
                     "font.family": "serif" if config.latex else "sans-serif"}):  # fmt: skip
        for galaxy, path in galaxies.items():
            table = pd.read_parquet(path)
            table = _select(table, "filter", config.filters, path)
            table = _select(table, "program", config.programs, path)
            n_real = table["realization"].nunique() if "realization" in table.columns else 1
            what = f"stage {stage}" + (f", median of {n_real} realizations" if n_real > 1 else "")
            raw = table
            table = median_over_realizations(table)
            for program, rows in table.groupby("program", sort=True):
                raw_rows = raw[raw["program"] == program] if stage == "C" else None
                for layout, name, fig in _figures(galaxy, str(program), rows, config, what,
                                                  raw_rows):  # fmt: skip
                    target = out_dir / layout / f"{name}.{config.format}"
                    target.parent.mkdir(parents=True, exist_ok=True)
                    fig.savefig(target, dpi=config.dpi)
                    written.append(target)
                    logger.info("%s", target)
    return written


def _figures(galaxy: str, program: str, table: pd.DataFrame, config: PlotConfig, what: str,
             raw: pd.DataFrame | None = None) -> list[tuple[str, str, Figure]]:  # fmt: skip
    """(layout folder, file name, figure) of one galaxy and program. ``raw``: the stage-C rows
    of every realization (the ``comparison`` figures need it; none for stage A)."""
    figures: list[tuple[str, str, Figure]] = []
    filters = [name for name, _, _ in panel_layout(sorted(set(table["filter"])), 10**6)]
    by_system: dict[str, list[str]] = {}
    for name in filters:
        by_system.setdefault(system_of(name), []).append(name)
    titles = {s: info.title for s, info in catalogs.systems().items()}
    if "by_pair" in config.layouts:
        title = f"{galaxy} with {_systems_title(filters)} filters, {program}, {what}"
        for pair in config.pairs:
            figures.append(("by_pair", f"{galaxy}_{program}_{pair[0]}_{pair[1]}",
                            parameter_figure(table, pair, config, title)))  # fmt: skip
    for system, names in by_system.items():
        system_title = titles.get(system, system)
        rows = table[table["filter"].isin(names)]
        if "by_system" in config.layouts:
            title = f"{galaxy} with {system_title} filters, {program}, {what}"
            figures.append(("by_system", f"{galaxy}_{program}_{system}",
                            system_figure(rows, names, config, title)))  # fmt: skip
        if "ratios" in config.layouts:
            title = f"{galaxy} ratios with {system_title} filters, {program}, {what}"
            figures.append(("ratios", f"{galaxy}_{program}_{system}",
                            ratio_figure(rows, names, config, title)))  # fmt: skip
    if "comparison" in config.layouts and raw is not None:
        what = what.replace("stage C", "stage C against the injected truth")
        title = f"{galaxy} with {_systems_title(filters)} filters, {program}, {what}"
        for column in config.comparison:
            figure = comparison_parameter_figure(table, raw, column, config, title)
            figures.append(("comparison/by_parameter", f"{galaxy}_{program}_{column}", figure))
        for system, names in by_system.items():
            title = f"{galaxy} with {titles.get(system, system)} filters, {program}, {what}"
            rows = table[table["filter"].isin(names)]
            figures.append(("comparison/by_system", f"{galaxy}_{program}_{system}",
                            comparison_system_figure(rows, raw, names, config, title)))  # fmt: skip
    return figures
