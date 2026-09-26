# -*- coding: utf-8 -*-
"""Statistics shared by the figure scripts."""

import numpy as np
import pandas as pd

from .config import MAD_SCALE


def mae(series: pd.Series) -> float:
    """Mean absolute error.

    The method columns of the ``*-reaction.csv`` files are already signed
    errors in kcal/mol, so no reference subtraction happens here.
    """
    return series.abs().mean()


def median_and_mad(std_series) -> tuple:
    """Return ``(median, MAD)`` of a set of NN standard deviations."""
    arr = np.asarray(std_series, dtype=float)
    median = np.median(arr)
    return median, MAD_SCALE * np.median(np.abs(arr - median))


def gaussian_kde_1d(data, grid):
    """Gaussian KDE with a Silverman (Gaussian-reference) bandwidth.

    ``bw = 1.06 * sigma * n**(-1/5)``.  Figure 4 deliberately uses
    ``scipy.stats.gaussian_kde`` with Scott's rule instead; the two estimators
    differ and both are kept so that the published figures stay reproducible.
    """
    data = np.asarray(data, dtype=float)
    if len(data) == 0:
        return np.zeros_like(grid)

    std = np.std(data)
    n = len(data)
    bw = 1.0 if (std == 0 or n < 2) else 1.06 * std * n ** (-1.0 / 5.0)

    diff = (grid[None, :] - data[:, None]) / bw
    kernel = np.exp(-0.5 * diff ** 2) / np.sqrt(2.0 * np.pi)
    return kernel.sum(axis=0) / (n * bw)
