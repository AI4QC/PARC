#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 5(c): per-reaction NN spread and AIQM1 error across BHPERI.

Left axis: box plots of the eight NN-ensemble contributions for the
transition state and up to two reactants of each BHPERI reaction.
Right axis: the AIQM1 barrier-height error as pale bars.  The two axes are
rescaled so that their zeros line up.

BHPERI is a GMTKN55 subset, so this figure exists only for --dataset full.
"""

import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rdb7plots import cli  # noqa: E402
from rdb7plots.datasets import read_csv  # noqa: E402
from rdb7plots.plotting import plt, save  # noqa: E402

DX = 0.22  # horizontal offset between the TS and reactant boxes


def load_molecules(path):
    mol = read_csv(path)
    subset_col = "subset" if "subset" in mol.columns else "dataset"
    mol = mol[mol[subset_col] == "BHPERI"].copy()
    nn_cols = sorted(
        (c for c in mol.columns if c.startswith("NN_")),
        key=lambda x: int(x.split("_")[1]),
    )
    return mol, nn_cols


def load_reactions(path):
    reac = read_csv(path)
    dataset_col = "dataset" if "dataset" in reac.columns else "subset"
    bhp = reac[reac[dataset_col] == "BHPERI"].copy().reset_index(drop=True)
    bhp["idx"] = np.arange(1, len(bhp) + 1)
    return bhp


def aligned_error_limits(nn_min, nn_max, err_min, err_max):
    """Right-axis limits whose zero sits at the same height as the left one."""
    span = nn_max - nn_min
    if span == 0:
        return err_min, err_max
    rel0 = (0.0 - nn_min) / span
    if rel0 <= 0 or rel0 >= 1:
        # the left axis does not straddle zero, so there is nothing to align
        return err_min, err_max

    top = err_max
    bottom = rel0 * top / (rel0 - 1.0)
    if bottom > err_min:
        bottom = err_min
        top = ((rel0 - 1.0) / rel0) * bottom
    return bottom, top


def plot(mol, nn_cols, reac, out_png):
    name_to_idx = dict(zip(reac["reaction"], reac["idx"]))
    mol = mol[mol["reaction"].isin(name_to_idx)].copy()
    mol["rxn_idx"] = mol["reaction"].map(name_to_idx)

    ts_rows = mol[mol["type"] == "TS"]
    r_rows = mol[mol["type"] == "R"]

    max_idx = reac["idx"].max()
    ts_data, ts_pos = [], []
    r0_data, r0_pos = [], []
    r1_data, r1_pos = [], []

    for rxn_idx in range(1, max_idx + 1):
        ts = ts_rows[ts_rows["rxn_idx"] == rxn_idx]
        if not ts.empty:
            ts_data.append(ts.iloc[0][nn_cols].to_numpy())
            ts_pos.append(rxn_idx - DX)

        # alphabetical, so reactant_0/reactant_1 is a lexical not chemical order
        r = r_rows[r_rows["rxn_idx"] == rxn_idx].sort_values("Mol")
        if len(r) >= 1:
            r0_data.append(r.iloc[0][nn_cols].to_numpy())
            r0_pos.append(rxn_idx)
        if len(r) >= 2:
            r1_data.append(r.iloc[1][nn_cols].to_numpy())
            r1_pos.append(rxn_idx + DX)

    fig, ax1 = plt.subplots(figsize=(10, 4))
    ax2 = ax1.twinx()

    ax2.bar(reac["idx"], reac["AIQM1"], width=0.8, color="lightblue",
            alpha=0.3, edgecolor="none", zorder=0)
    ax1.axhline(0.0, color="gray", linestyle="--", linewidth=1)

    flier = dict(marker="x", markersize=4, markeredgewidth=0.7)
    groups = [
        (ts_data, ts_pos, "#1f77b4"),
        (r0_data, r0_pos, "#ff7f0e"),
        (r1_data, r1_pos, "#2ca02c"),
    ]
    for data, pos, color in groups:
        if not data:
            continue
        bp = ax1.boxplot(data, positions=pos, widths=0.18, vert=True,
                         patch_artist=True, showfliers=True,
                         flierprops=flier, zorder=2)
        for patch in bp["boxes"]:
            patch.set_facecolor(color)
        for elem in ("boxes", "whiskers", "caps", "medians"):
            for line in bp[elem]:
                line.set_linewidth(1)

    ax1.set_xlim(0.5, max_idx + 0.5)
    ax1.set_xticks(reac["idx"])
    ax1.set_xticklabels(reac["idx"])
    ax1.set_xlabel("reaction")
    ax1.set_ylabel("NN contribution (kcal/mol)")
    ax1.set_title("BHPERI")

    nn_min, nn_max = ax1.get_ylim()
    ax2.set_ylim(*aligned_error_limits(nn_min, nn_max,
                                       reac["AIQM1"].min(), reac["AIQM1"].max()))
    ax2.set_ylabel("Error (kcal/mol)")

    ax2.legend(
        handles=[
            Patch(facecolor="#1f77b4", label="TS"),
            Patch(facecolor="#ff7f0e", label="reactant_0"),
            Patch(facecolor="#2ca02c", label="reactant_1"),
            Patch(facecolor="lightblue", alpha=0.3, label="Error"),
        ],
        loc="upper right", frameon=False,
    )

    save(fig, out_png, tight_bbox=False)


def main():
    spec = cli.parse(__doc__, choices=["full"])
    mol, nn_cols = load_molecules(spec.path("GMTKN55-mol.csv"))
    reac = load_reactions(spec.path("GMTKN55-reaction.csv"))
    plot(mol, nn_cols, reac, spec.out_dir / "Figure5c_BHPERI_aligned.png")


if __name__ == "__main__":
    main()
