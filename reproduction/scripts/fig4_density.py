#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4: error density per reference-barrier-height range.

Six panels covering |ref| in 0-1, 1-20, 20-50, 50-70, 70-100 and
100-203 kcal/mol; within each, a Gaussian KDE (scipy, Scott's rule) of the
signed error of AIQM1, ODM2*, GFN2-xTB and ANI-1ccx.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.stats import gaussian_kde

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rdb7plots import cli  # noqa: E402
from rdb7plots.config import (  # noqa: E402
    BARRIER_RANGES,
    DENSITY_METHOD_COLORS,
    DENSITY_METHODS,
)
from rdb7plots.datasets import read_csv  # noqa: E402
from rdb7plots.plotting import plt, save  # noqa: E402


def main():
    spec = cli.parse(__doc__)
    green = read_csv(spec.path(spec.reaction))

    if "ref" not in green.columns:
        raise SystemExit(f"{spec.path(spec.reaction)} has no 'ref' column")

    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    axes = axes.flatten()

    for ax, (low, high, title) in zip(axes, BARRIER_RANGES):
        # binned on |ref| so the negative backward barriers land in the low bins
        mask = (green["ref"].abs() >= low) & (green["ref"].abs() < high)
        subset = green[mask]

        for method in DENSITY_METHODS:
            if method not in subset.columns:
                continue
            errors = subset[method].dropna().values
            if len(errors) < 2:
                continue
            try:
                kde = gaussian_kde(errors, bw_method="scott")
            except Exception as exc:  # singular covariance on degenerate bins
                print(f"KDE failed for {method} in {title}: {exc}")
                continue

            x_min, x_max = errors.min(), errors.max()
            pad = 0.2 * (x_max - x_min)
            x = np.linspace(x_min - pad, x_max + pad, 500)
            ax.plot(x, kde(x), label=method,
                    color=DENSITY_METHOD_COLORS[method], linewidth=2, alpha=0.8)

        ax.axvline(x=0, color="black", linestyle="--", linewidth=1.5, alpha=0.7)
        # the tiered panels report N; --dataset full keeps the published title
        panel_title = title if spec.is_full else f"{title} (N={len(subset)})"
        ax.set_title(panel_title, fontsize=11, fontweight="bold")
        ax.set_xlabel("Error (kcal/mol)", fontsize=10)
        ax.set_ylabel("Density", fontsize=10)
        ax.legend(fontsize=9, loc="upper right")
        ax.grid(axis="both", alpha=0.3, linestyle="--")
        ax.tick_params(axis="both", labelsize=9)

    name = "Figure4_density.png" if spec.is_full else "Figure4_Green_density.png"
    if not spec.is_full:
        fig.suptitle(f"{spec.label} error density by barrier height",
                     fontsize=14, fontweight="bold")
    save(fig, spec.out_dir / name)


if __name__ == "__main__":
    main()
