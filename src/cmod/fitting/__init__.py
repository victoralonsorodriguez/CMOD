"""Sérsic fitting backends (GALFIT, IMFIT) behind a common model and result type."""

from __future__ import annotations

from cmod.fitting.base import FitError, FitResult, SersicModel

__all__ = ["FitError", "FitResult", "SersicModel"]
