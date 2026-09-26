#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 5(a): distribution of the AIQM1 NN-ensemble standard deviation.

``--dataset full`` reads the molecule-level file and overlays TS, reactant
and product curves -- the point being that transition states carry a
systematically larger NN uncertainty than minima.  The tiered files are
TS-only, so ``--dataset easy`` / ``intermediate`` draw the TS curve alone,
marked with the 5.35 kcal/mol confidence threshold and the median.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rdb7plots import cli  # noqa: E402
from rdb7plots.config import UQ_THRESHOLD  # noqa: E402
from rdb7plots.datasets import read_csv_or_none  # noqa: E402
from rdb7plots.plotting import plt, save  # noqa: E402
from rdb7plots.stats import gaussian_kde_1d  # noqa: E402


def main():
    spec = cli.parse(__doc__)
    path = spec.path(spec.mol)
    df = read_csv_or_none(path)
    if df is None:
        # Skip rather than fail, so a batch run of all six figures still
        # completes if a molecule-level file is ever missing or truncated.
        print(f"SKIP: {path} is missing or empty, so Figure 5(a) cannot be "
              "drawn. See the 'Known gaps' section of README.md.")
        return
    if "std" not in df.columns:
        raise SystemExit(f"{path} has no 'std' column")

    nn_sd = df["std"].astype(float)
    xmax = max(nn_sd.max(), 22)
    x = np.linspace(-1.5, xmax, 600)

    if spec.is_full:
        if "type" not in df.columns:
            raise SystemExit(f"{path} has no 'type' column")
        series = [
            ("TS", "#1f77b4"),
            ("Reactant", "#ff7f0e"),
            ("Product", "#2ca02c"),
        ]
        by_type = {"TS": "TS", "Reactant": "R", "Product": "P"}

        fig, ax = plt.subplots(figsize=(5, 4), dpi=300)
        for label, color in series:
            values = df[df["type"] == by_type[label]]["std"].dropna().values
            print(f"{label}: {len(values)}")
            ax.plot(x, gaussian_kde_1d(values, x), label=label, color=color)
        ax.legend()
        name = "Figure5a_NN_SD_Green24k.png"
    else:
        values = nn_sd.dropna().values
        median = np.median(values)
        print(f"TS: {len(values)}; NN SD range [{values.min():.2f}, "
              f"{values.max():.2f}], median {median:.2f} kcal/mol")

        fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
        density = gaussian_kde_1d(values, x)
        ax.plot(x, density, label="TS", color="#1f77b4", linewidth=2.5)
        ax.fill_between(x, density, alpha=0.3, color="#1f77b4")
        ax.axvline(x=UQ_THRESHOLD, color="red", linestyle="--", linewidth=2,
                   alpha=0.7, label=f"Threshold ({UQ_THRESHOLD} kcal/mol)")
        ax.axvline(x=median, color="green", linestyle=":", linewidth=2,
                   alpha=0.7, label=f"Median ({median:.2f} kcal/mol)")
        ax.set_title(f"{spec.label} TS NN standard deviation",
                     fontsize=14, fontweight="bold")
        ax.legend(fontsize=11)
        ax.grid(axis="both", alpha=0.3, linestyle="--")
        name = "Figure5a_NN_SD_Green24k.png"

    ax.set_xlabel("Standard deviation of NNs (kcal/mol)", fontsize=12)
    ax.set_ylabel("Density", fontsize=12)
    ax.set_xlim(-1.5, xmax)
    ax.set_ylim(bottom=0)
    save(fig, spec.out_dir / name, tight_bbox=False)


if __name__ == "__main__":
    main()
