#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 2: barrier-height MAE + uncertainty-quantification table heat map.

``--dataset full`` reproduces the whole table (the six GMTKN55 barrier-height
subsets, WCPT18*, Green24k and BH9).  ``--dataset easy`` / ``intermediate``
reproduce the Green-only table for one difficulty tier.

Per row: N reactions, per-method MAE, the MAE over the AIQM1-confident subset,
and the Median / MAD of the transition-state NN standard deviations.
"WCPT18*" drops, for each method, that method's single largest outlier; its UQ
columns drop the largest AIQM1 outlier instead.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rdb7plots import cli  # noqa: E402
from rdb7plots.config import (  # noqa: E402
    GMTKN55_SUBSETS,
    METHODS_BH9,
    METHODS_FULL,
    METHODS_GREEN,
    UQ_THRESHOLD,
)
from rdb7plots.datasets import (  # noqa: E402
    read_csv,
    read_csv_or_none,
    strip_direction,
    ts_rows,
)
from rdb7plots.plotting import plt  # noqa: E402
from rdb7plots.stats import mae, median_and_mad  # noqa: E402

TABLE_COLS = ["N"] + METHODS_FULL + [
    "AIQM1 (confident)",
    "MAD",
    "Median",
    "% confident",
]


def _uq_by_reaction(reac, ts, table, row, join_on_base):
    """Fill the UQ columns of one row from the TS NN standard deviations."""
    median, mad = median_and_mad(ts["std"])
    table.loc[row, "MAD"] = mad
    table.loc[row, "Median"] = median

    if join_on_base:
        left = reac.copy()
        left["base"] = strip_direction(left["reaction"])
        right = ts[["reaction", "std"]].rename(columns={"reaction": "base"})
        merged = left.merge(right, on="base", how="left")
    else:
        merged = reac.merge(ts[["reaction", "std"]], on="reaction", how="left")

    confident = merged["std"] <= UQ_THRESHOLD
    table.loc[row, "% confident"] = confident.mean() * 100.0
    table.loc[row, "AIQM1 (confident)"] = mae(merged.loc[confident, "AIQM1"])


def build_full_table(spec):
    """The nine-row table over GMTKN55, WCPT18*, Green24k and BH9."""
    rows = GMTKN55_SUBSETS + ["WCPT18*", "Green24k", "BH9"]
    table = pd.DataFrame(index=rows, columns=TABLE_COLS, dtype=float)

    gmt_reac = read_csv(spec.path("GMTKN55-reaction.csv"))
    gmt_mol = read_csv(spec.path("GMTKN55-mol.csv"))
    green_reac = read_csv(spec.path(spec.reaction))
    green_mol = read_csv_or_none(spec.path(spec.mol))
    bh9_reac = read_csv(spec.path("BH9-reaction.csv"))
    bh9_mol = read_csv(spec.path("BH9-mol.csv"))

    ts_frames = [ts_rows(gmt_mol)["std"], ts_rows(bh9_mol)["std"]]
    if green_mol is not None:
        ts_frames.insert(1, ts_rows(green_mol)["std"])
    global_med, global_mad = median_and_mad(pd.concat(ts_frames, ignore_index=True))
    print(f"Global NN SD Median = {global_med:.3f}, MAD = {global_mad:.3f}")
    print(f"Confident when NN SD <= {UQ_THRESHOLD:.2f} kcal/mol")

    # --- the six GMTKN55 subsets ---
    for ds in GMTKN55_SUBSETS:
        sub = gmt_reac[gmt_reac["dataset"] == ds].copy()
        table.loc[ds, "N"] = len(sub)
        for m in METHODS_FULL:
            if m in sub.columns:
                table.loc[ds, m] = mae(sub[m])
        ts = gmt_mol[(gmt_mol["subset"] == ds) & (gmt_mol["type"] == "TS")]
        _uq_by_reaction(sub, ts, table, ds, join_on_base=False)

    # --- WCPT18*: outliers removed ---
    sub_wc = gmt_reac[gmt_reac["dataset"] == "WCPT18"].copy()
    ts_wc = gmt_mol[(gmt_mol["subset"] == "WCPT18") & (gmt_mol["type"] == "TS")].copy()

    idx_drop = sub_wc["AIQM1"].abs().idxmax()
    dropped = sub_wc.loc[idx_drop, "reaction"]
    sub_wc_star = sub_wc.drop(index=idx_drop)
    ts_wc_star = ts_wc[ts_wc["reaction"] != dropped]

    table.loc["WCPT18*", "N"] = len(sub_wc_star)
    for m in METHODS_FULL:
        if m not in sub_wc.columns:
            continue
        # each method loses its own largest outlier, not AIQM1's
        table.loc["WCPT18*", m] = mae(sub_wc.drop(index=sub_wc[m].abs().idxmax())[m])
    _uq_by_reaction(sub_wc_star, ts_wc_star, table, "WCPT18*", join_on_base=False)

    # --- Green24k ---
    table.loc["Green24k", "N"] = len(green_reac)
    for m in METHODS_GREEN:
        if m in green_reac.columns:
            table.loc["Green24k", m] = mae(green_reac[m])
    if green_mol is not None:
        _uq_by_reaction(green_reac, ts_rows(green_mol), table, "Green24k",
                        join_on_base=True)

    # --- BH9 ---
    table.loc["BH9", "N"] = len(bh9_reac)
    for m in METHODS_BH9:
        if m in bh9_reac.columns:
            table.loc["BH9", m] = mae(bh9_reac[m])
    _uq_by_reaction(bh9_reac, ts_rows(bh9_mol), table, "BH9", join_on_base=True)

    # Where a dataset has no separate ODM2* number, fall back to ODM2.
    # Green24k is excluded: it really does have both.
    missing = table["ODM2*"].isna()
    missing.loc["Green24k"] = False
    table.loc[missing, "ODM2*"] = table.loc[missing, "ODM2"]

    return _append_total(table)


def build_green_table(spec):
    """The single-row table for one difficulty tier of the Green dataset."""
    table = pd.DataFrame(index=[spec.label], columns=TABLE_COLS, dtype=float)

    reac = read_csv(spec.path(spec.reaction))
    mol = read_csv_or_none(spec.path(spec.mol))

    print(f"Confident when NN SD <= {UQ_THRESHOLD:.2f} kcal/mol")

    table.loc[spec.label, "N"] = len(reac)
    for m in METHODS_GREEN:
        if m in reac.columns:
            table.loc[spec.label, m] = mae(reac[m])

    if mol is None or "std" not in mol.columns:
        print(f"WARNING: no 'std' column available -- UQ columns left blank.")
    else:
        _uq_by_reaction(reac, ts_rows(mol), table, spec.label, join_on_base=True)

    return _append_total(table)


def _append_total(table):
    total = pd.Series(index=table.columns, dtype=float)
    total["N"] = table["N"].sum()
    return pd.concat([table, pd.DataFrame([total], index=["Total"])])


def plot_table(full_table, methods, out_png, title, figsize):
    cols = ["N"] + methods + ["AIQM1 (confident)", "MAD", "Median", "% confident"]
    rows = list(full_table.index)
    colored = set(methods) | {"AIQM1 (confident)"}

    color = np.full((len(rows), len(cols)), np.nan)
    for i, r in enumerate(rows):
        if r == "Total":
            continue
        for j, c in enumerate(cols):
            val = full_table.loc[r, c]
            if c in colored and pd.notna(val):
                color[i, j] = val

    fig, ax = plt.subplots(figsize=figsize)
    im = ax.imshow(
        np.ma.array(color, mask=np.isnan(color)),
        cmap=plt.get_cmap("RdYlGn_r"),
        vmin=np.nanmin(color),
        vmax=np.nanmax(color),
        aspect="auto",
    )

    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels(cols, rotation=60, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels(rows, fontsize=9)

    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            val = full_table.loc[r, c]
            if pd.isna(val):
                continue
            if c == "N":
                text = f"{int(val)}"
            elif c == "% confident":
                text = f"{int(round(val))}%"
            else:
                text = f"{val:.2f}"
            ax.text(j, i, text, ha="center", va="center", fontsize=6)

    fig.colorbar(im, ax=ax).set_label("MAE (kcal/mol)")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print("saved:", out_png)


def main():
    spec = cli.parse(__doc__)

    if spec.is_full:
        table = build_full_table(spec)
        methods, figsize = METHODS_FULL, (12, 4.5)
        png = spec.out_dir / "Figure2_full_table.png"
        csv = spec.out_dir / "Barrier_height_MAE_with_UQ.csv"
        title = "Barrier height MAE + UQ (Figure 2 style)"
    else:
        table = build_green_table(spec)
        methods, figsize = METHODS_GREEN, (10, 3)
        png = spec.out_dir / "Figure2_Green_table.png"
        csv = spec.out_dir / "Barrier_height_MAE_with_UQ_Green.csv"
        title = f"{spec.label} barrier height MAE + UQ"

    rounded = table.copy()
    for col in rounded.columns:
        if col != "N":
            rounded[col] = rounded[col].round(2)
    rounded.to_csv(csv)
    print("saved:", csv)
    print(rounded)

    plot_table(table, methods, png, title, figsize)


if __name__ == "__main__":
    main()
