#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 3: signed-error box plots, one box per method.

``--dataset full`` draws one panel per benchmark (the six GMTKN55 subsets,
BH9 and Green24k).  ``--dataset easy`` / ``intermediate`` draw three panels
for one difficulty tier: all reactions, forward only, backward only.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rdb7plots import cli  # noqa: E402
from rdb7plots.config import (  # noqa: E402
    GMTKN55_SUBSETS,
    METHODS_BH9,
    METHODS_GMTKN55,
    METHODS_GREEN,
)
from rdb7plots.datasets import read_csv  # noqa: E402
from rdb7plots.plotting import error_boxplot, plt, save  # noqa: E402


def plot_full(spec):
    gmt = read_csv(spec.path("GMTKN55-reaction.csv"))
    green = read_csv(spec.path(spec.reaction))
    bh9 = read_csv(spec.path("BH9-reaction.csv"))

    fig, axes = plt.subplots(2, 4, figsize=(16, 8))
    axes = axes.flatten()

    for idx, ds in enumerate(GMTKN55_SUBSETS):
        sub = gmt[gmt["dataset"] == ds]
        error_boxplot(axes[idx], sub, METHODS_GMTKN55, f"{ds}({len(sub)})")

    error_boxplot(axes[6], bh9, METHODS_BH9, f"BH9({len(bh9)})")
    error_boxplot(axes[7], green, METHODS_GREEN, f"Green24k({len(green)})")

    save(fig, spec.out_dir / "Figure3_boxplot.png")


def plot_tier(spec):
    panels = [
        (read_csv(spec.path(spec.reaction)), f"{spec.label} (All)"),
        (read_csv(spec.path(spec.reaction_f)), f"{spec.label} (Forward)"),
        (read_csv(spec.path(spec.reaction_b)), f"{spec.label} (Backward)"),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    for ax, (sub, title) in zip(axes, panels):
        # shared y range so the three panels stay visually comparable
        error_boxplot(ax, sub, METHODS_GREEN, f"{title} (N={len(sub)})",
                      ylim=(-100, 100), flier_size=2, flier_alpha=0.3)

    save(fig, spec.out_dir / "Figure3_Green_boxplot.png")


def main():
    spec = cli.parse(__doc__)
    (plot_full if spec.is_full else plot_tier)(spec)


if __name__ == "__main__":
    main()
