"""Shared helpers for the rRDB7 barrier-height figures.

The six ``scripts/fig*.py`` entry points all draw on this package so that the
reference values that define the published numbers -- the 5.35 kcal/mol NN-SD
confidence threshold, the 1.4826 MAD scale factor, the barrier-height bins and
the ``AIQM1 - ODM2*`` definition of the NN contribution -- live in exactly one
place.
"""

from .config import (
    BARRIER_RANGES,
    DENSITY_METHOD_COLORS,
    MAD_SCALE,
    METHOD_COLORS,
    METHODS_FULL,
    ROOT_DIR,
    UQ_THRESHOLD,
)
from .datasets import DATASETS, DatasetSpec, resolve, read_csv_or_none, strip_direction
from .stats import gaussian_kde_1d, mae, median_and_mad

__all__ = [
    "BARRIER_RANGES",
    "DATASETS",
    "DENSITY_METHOD_COLORS",
    "DatasetSpec",
    "MAD_SCALE",
    "METHODS_FULL",
    "METHOD_COLORS",
    "ROOT_DIR",
    "UQ_THRESHOLD",
    "gaussian_kde_1d",
    "mae",
    "median_and_mad",
    "read_csv_or_none",
    "resolve",
    "strip_direction",
]
