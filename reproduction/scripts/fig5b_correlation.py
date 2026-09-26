#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 5(b): NN contribution against ODM2* error.

Both axes are signed errors in kcal/mol, so their difference
``AIQM1 - ODM2*`` is exactly the neural-network correction term.  The
anti-correlation is the point of the figure: the NN term absorbs the
semiempirical error.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rdb7plots import cli  # noqa: E402
from rdb7plots.datasets import read_csv  # noqa: E402
from rdb7plots.plotting import plt, save  # noqa: E402


def nn_contribution(df):
    for col in ("NN_contribution", "NN contribution"):
        if col in df.columns:
            print(f"using the {col} column")
            return df[col].values
    if "AIQM1" not in df.columns or "ODM2*" not in df.columns:
        raise SystemExit("need either an NN contribution column or AIQM1 and ODM2*")
    print("computing NN contribution as AIQM1 - ODM2*")
    return df["AIQM1"].values - df["ODM2*"].values


def main():
    spec = cli.parse(__doc__)
    df = read_csv(spec.path(spec.reaction))
    print(f"{len(df)} reactions")

    nn = nn_contribution(df)
    odm2 = df["ODM2*"].values

    keep = ~(np.isnan(nn) | np.isnan(odm2))
    nn, odm2 = nn[keep], odm2[keep]
    print(f"{len(nn)} valid points")

    slope, intercept = np.polyfit(odm2, nn, 1)
    r = np.corrcoef(odm2, nn)[0, 1]
    print(f"y = {slope:.3f}x + {intercept:.3f}; R = {r:.3f}; R^2 = {r ** 2:.3f}")

    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(odm2, nn, s=5, alpha=0.4, color="#4A90E2",
               edgecolors="none", rasterized=True)

    x_line = np.array([odm2.min(), odm2.max()])
    ax.plot(x_line, slope * x_line + intercept, color="#FF8C00",
            linewidth=2.5, alpha=0.8, zorder=10, label="Linear fit")

    ax.text(
        0.05, 0.95,
        f"$y = {slope:.2f}x + {intercept:.2f}$\n$R = {r:.2f}$",
        transform=ax.transAxes, fontsize=13, verticalalignment="top",
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.8,
                  edgecolor="gray"),
    )

    ax.set_xlabel("Error of ODM2* (kcal/mol)", fontsize=12)
    ax.set_ylabel("NN contribution (kcal/mol)", fontsize=12)
    ax.set_title("(b)" if spec.is_full else f"{spec.label}: NN contribution "
                 "vs ODM2* error", fontsize=14, fontweight="bold",
                 loc="left" if spec.is_full else "center")
    # --dataset full keeps the published asymmetric x range
    ax.set_xlim(-75, 75) if spec.is_full else ax.set_xlim(-80, 80)
    ax.set_ylim(-80, 80)
    ax.grid(axis="both", alpha=0.3, linestyle="--", linewidth=0.5)
    ax.tick_params(axis="both", labelsize=11)
    ax.axhline(y=0, color="gray", linestyle="-", linewidth=0.8, alpha=0.5)
    ax.axvline(x=0, color="gray", linestyle="-", linewidth=0.8, alpha=0.5)
    ax.legend(fontsize=11, loc="lower right")

    save(fig, spec.out_dir / "Figure5b_NN_vs_ODM2_correlation.png")


if __name__ == "__main__":
    main()
