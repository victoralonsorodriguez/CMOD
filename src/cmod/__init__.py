"""CMOD: morphological analysis of chromatic surface-brightness modulation."""

from __future__ import annotations

import logging

try:
    from cmod._version import __version__
except ImportError:  # pragma: no cover - only when not installed
    __version__ = "0.0.0+unknown"

logging.getLogger(__name__).addHandler(logging.NullHandler())

__all__ = ["__version__"]
