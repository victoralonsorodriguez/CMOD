"""Sérsic fitting backends (GALFIT, IMFIT) behind a common model and result type."""

from __future__ import annotations

from cmod.fitting.base import FitBackend, FitError, FitResult, SersicModel

__all__ = ["FitBackend", "FitError", "FitResult", "SersicModel"]
