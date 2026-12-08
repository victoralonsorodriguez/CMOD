"""Figure of an injection run: intrinsic, injected and recovered parameters against z.

One figure per (galaxy, filter, program), saved next to the results::

    uv run --extra plot python scripts/plot_injection.py runs/<run>   # into <run>/C/figures

Panels: R_e (kpc), R_e (arcsec, log scale), n, q, PA and total magnitude. In kpc the intrinsic
and injected curves are the same by construction (the galaxy keeps its physical size); in
arcsec they differ: the stage-A cube is always at the galaxy's local distance, the injected
galaxy at z (angular-diameter distance). Intrinsic: stage A (the CMOD effect alone).
Injected: the truth of stage B (R_e and the shape equal the intrinsic ones by construction;
the magnitude has the cosmological dimming). Recovered: stage C, median of the realizations
with their scatter (or the fit error with a single realization). Truncated planes are marked
and failed recoveries are shown as ticks at the top of each panel. The y range follows the
curves and the recovered values, not the error bars (degenerate fits have huge errors), and the
lines break where planes are missing.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PANELS = (
    ("r_e_kpc", "intrinsic_r_e_kpc", "true_r_e_kpc", r"$R_e$ [kpc]"),
    ("r_e_arcsec", "intrinsic_r_e_arcsec", "true_r_e_arcsec", r"$R_e$ [arcsec]"),
    ("n", "intrinsic_n", "true_n", r"$n$"),
    ("axis_ratio", "intrinsic_axis_ratio", "true_axis_ratio", r"$q = b/a$"),
    ("pa_deg", "intrinsic_pa_deg", "true_pa_deg", "PA [deg]"),
    ("magnitude", "intrinsic_magnitude", "true_magnitude", "magnitude"),
)


def _recovered(group: pd.DataFrame, column: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ok = group[group["status"] == "ok"]
    by_z = ok.groupby("z")[column]
    median = by_z.median()
    if ok["realization"].nunique() > 1:
        spread = by_z.std().fillna(0.0)
    else:
        derived = column in ("r_e_kpc", "r_e_arcsec")
        error = "r_e_err" if derived else f"{column}_err"
        spread = ok.groupby("z")[error].median().fillna(0.0)
        if derived:
            scale = ok.groupby("z").apply(lambda g: (g[column] / g["r_e"]).median())
            spread = spread * scale
    return median.index.to_numpy(), median.to_numpy(), spread.to_numpy()


def _with_gaps(z: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Insert NaN where consecutive z are further apart than the usual step (missing planes)."""
    if z.size < 3:
        return z, y
    step = np.median(np.diff(z))
    cut = np.flatnonzero(np.diff(z) > 1.5 * step) + 1
    return np.insert(z.astype(float), cut, np.nan), np.insert(y.astype(float), cut, np.nan)


def _limits(*arrays: np.ndarray) -> tuple[float, float] | None:
    values = np.concatenate([np.asarray(a, dtype=float).ravel() for a in arrays])
    values = values[np.isfinite(values)]
    if values.size == 0:
        return None
    low, high = float(values.min()), float(values.max())
    pad = 0.08 * (high - low) if high > low else max(abs(high) * 0.1, 0.1)
    return low - pad, high + pad


def _with_intrinsic_arcsec(truth: pd.DataFrame) -> pd.DataFrame:
    """Add ``intrinsic_r_e_arcsec`` to tables written before it existed (from the z=0 plane)."""
    if "intrinsic_r_e_arcsec" in truth or not (truth["z"] == 0).any():
        return truth
    local_scale = float(truth.loc[truth["z"] == 0, "kpc_per_arcsec"].iloc[0])
    return truth.assign(intrinsic_r_e_arcsec=truth["intrinsic_r_e_kpc"] / local_scale)


def plot_group(group: pd.DataFrame, title: str, path: Path) -> None:
    truth = _with_intrinsic_arcsec(group.drop_duplicates("z").sort_values("z"))
    fig, axes = plt.subplots(len(PANELS), 1, figsize=(7, 2.2 * len(PANELS)), sharex=True)
    for ax, (column, intrinsic_column, true, label) in zip(axes, PANELS, strict=True):
        z_truth = truth["z"].to_numpy()
        intrinsic = intrinsic_column if intrinsic_column in truth else None
        if intrinsic is not None:
            ax.plot(*_with_gaps(z_truth, truth[intrinsic].to_numpy()), "-", color="0.6",
                    label="intrinsic (stage A)")  # fmt: skip
        ax.plot(*_with_gaps(z_truth, truth[true].to_numpy()), "--", color="C0",
                label="injected (stage B)")  # fmt: skip
        z, median, spread = _recovered(group, column)
        ax.errorbar(z, median, yerr=spread, fmt="o", ms=3, color="C3", capsize=2,
                    label="recovered (stage C)")  # fmt: skip
        truncated = truth[truth["truncated"]]
        if not truncated.empty:
            ax.plot(truncated["z"], truncated[true], "x", color="k", label="truncated plane")
        failed = np.setdiff1d(z_truth, z)
        if failed.size:
            ax.plot(failed, np.ones_like(failed), "|", color="C3", ms=8, alpha=0.7,
                    transform=ax.get_xaxis_transform(), label="recovery failed")  # fmt: skip
        curves = [truth[true], median] + ([truth[intrinsic]] if intrinsic is not None else [])
        if column == "r_e_arcsec":
            ax.set_yscale("log")
            values = np.concatenate([np.asarray(c, dtype=float) for c in curves])
            values = values[np.isfinite(values) & (values > 0)]
            if values.size:
                ax.set_ylim(values.min() / 1.3, values.max() * 1.3)
        else:
            limits = _limits(*curves)
            if limits is not None:
                ax.set_ylim(*limits)
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    axes[-1].invert_yaxis()  # magnitudes: brighter up
    axes[-1].set_xlabel("z")
    axes[0].legend(fontsize=7, loc="best")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "run", type=Path, help="run directory with stage C (or an older injection run)"
    )
    args = parser.parse_args()
    # a run with the A/B/C layout (figures go to C/figures) or an older injection run
    stage_c = args.run / "C" if (args.run / "C" / "results").is_dir() else args.run
    figures = stage_c / "figures"
    figures.mkdir(exist_ok=True)
    for table in sorted((stage_c / "results").glob("*.parquet")):
        df = pd.read_parquet(table)
        for (galaxy, filter_name, program), group in df.groupby(["galaxy", "filter", "program"]):
            n_real = group["realization"].nunique()
            title = f"{galaxy} {filter_name} {program} ({n_real} realization(s))"
            path = figures / f"{galaxy}_{filter_name}_{program}.png"
            plot_group(group, title, path)
            print(path)  # noqa: T201


if __name__ == "__main__":
    main()
