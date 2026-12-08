"""Starts of the stage-C refit.

Only ``perturbed_truth`` so far (milestone 3); ``moments``, ``isophotes`` and ``inout`` come
with milestone 4 (``docs/injection.md``).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from cmod.fitting.base import SersicModel
from cmod.synthetic.truth import sersic_i_e, sersic_total_flux

__all__ = ["Perturbation", "complete", "perturbed_truth"]


@dataclass(frozen=True)
class Perturbation:
    """Largest change of each parameter in :func:`perturbed_truth` (uniform in ±value).

    ``r_e`` and ``n`` are relative; the others absolute (magnitudes, degrees, pixels).
    """

    r_e: float = 0.2
    n: float = 0.3
    magnitude: float = 0.3
    axis_ratio: float = 0.1
    pa_deg: float = 10.0
    centre: float = 0.5

    def __post_init__(self) -> None:
        values = (self.r_e, self.n, self.magnitude, self.axis_ratio, self.pa_deg, self.centre)
        if any(v < 0 for v in values):
            raise ValueError("perturbations must be >= 0")
        if self.r_e >= 1 or self.n >= 1:
            raise ValueError("relative perturbations of r_e and n must be < 1")


def complete(model: SersicModel, zeropoint: float) -> SersicModel:
    """Model with both parametrisations (GALFIT magnitude and q, IMFIT I_e and ellipticity).

    Raises:
        ValueError: if neither the magnitude nor I_e, or neither q nor the ellipticity, is set.
    """
    q = model.axis_ratio
    if q is None:
        if model.ellipticity is None:
            raise ValueError("the model needs the axis ratio or the ellipticity")
        q = 1 - model.ellipticity
    magnitude, i_e = model.magnitude, model.i_e
    if magnitude is None and i_e is None:
        raise ValueError("the model needs the magnitude or I_e")
    if i_e is None:
        assert magnitude is not None
        i_e = sersic_i_e(10 ** (-0.4 * (magnitude - zeropoint)), model.r_e, model.n, q)
    if magnitude is None:
        magnitude = zeropoint - 2.5 * math.log10(sersic_total_flux(i_e, model.r_e, model.n, q))
    return SersicModel(
        x=model.x,
        y=model.y,
        r_e=model.r_e,
        n=model.n,
        pa_deg=model.pa_deg,
        magnitude=magnitude,
        axis_ratio=q,
        i_e=i_e,
        ellipticity=1 - q,
    )


def perturbed_truth(
    truth: SersicModel,
    rng: np.random.Generator,
    zeropoint: float,
    perturbation: Perturbation | None = None,
) -> SersicModel:
    """The injected model with every parameter moved at random (uniform within ±limits).

    The axis ratio stays within [0.05, 1]; both parametrisations are filled.
    """
    p = perturbation or Perturbation()
    u = rng.uniform(-1.0, 1.0, size=7)
    truth = complete(truth, zeropoint)
    assert truth.magnitude is not None and truth.axis_ratio is not None
    q = min(max(truth.axis_ratio + p.axis_ratio * u[3], 0.05), 1.0)
    moved = SersicModel(
        x=truth.x + p.centre * u[5],
        y=truth.y + p.centre * u[6],
        r_e=truth.r_e * (1 + p.r_e * u[0]),
        n=truth.n * (1 + p.n * u[1]),
        pa_deg=truth.pa_deg + p.pa_deg * u[4],
        magnitude=truth.magnitude + p.magnitude * u[2],
        axis_ratio=q,
    )
    return complete(moved, zeropoint)
