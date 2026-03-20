from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# 路径
ROOT_DIR = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT_DIR / "results"
RESULTS_DIR.mkdir(exist_ok=True)
MOL_FILE = ROOT_DIR / "dataset" / "GMTKN55-mol.csv"
REACTION_FILE = ROOT_DIR / "dataset" / "GMTKN55-reaction.csv"
# ======================================

def load_bhperi_molecules(mol_file):
    mol = pd.read_csv(mol_file)
    subset_col = "subset" if "subset" in mol.columns else "dataset"
    mol = mol[mol[subset_col] == "BHPERI"].copy()

    nn_cols = [c for c in mol.columns if c.startswith("NN_")]
    nn_cols = sorted(nn_cols, key=lambda x: int(x.split("_")[1]))
    return mol, nn_cols

def load_bhperi_reactions(reac_file):
    reac = pd.read_csv(reac_file)
    dataset_col = "dataset" if "dataset" in reac.columns else "subset"
    bhp = reac[reac[dataset_col] == "BHPERI"].copy()
    bhp.reset_index(drop=True, inplace=True)
    bhp["idx"] = np.arange(1, len(bhp) + 1)
    return bhp

def plot_bhperi_figure(mol, nn_cols, reac):
    name_to_idx = dict(zip(reac["reaction"], reac["idx"]))
    mol = mol[mol["reaction"].isin(name_to_idx)].copy()
    mol["rxn_idx"] = mol["reaction"].map(name_to_idx)

    type_col = "type"
    ts_rows = mol[mol[type_col] == "TS"].copy()
    r_rows  = mol[mol[type_col] == "R"].copy()

    max_idx = reac["idx"].max()
    ts_data, ts_pos = [], []
    r0_data, r0_pos = [], []
    r1_data, r1_pos = [], []
    dx = 0.22

    for rxn_idx in range(1, max_idx + 1):
        ts = ts_rows[ts_rows["rxn_idx"] == rxn_idx]
        if not ts.empty:
            ts_data.append(ts.iloc[0][nn_cols].to_numpy())
            ts_pos.append(rxn_idx - dx)

        r = r_rows[r_rows["rxn_idx"] == rxn_idx].sort_values("Mol")
        if len(r) >= 1:
            r0_data.append(r.iloc[0][nn_cols].to_numpy())
            r0_pos.append(rxn_idx)
        if len(r) >= 2:
            r1_data.append(r.iloc[1][nn_cols].to_numpy())
            r1_pos.append(rxn_idx + dx)

    fig, ax1 = plt.subplots(figsize=(10, 4))
    ax2 = ax1.twinx()

    # 右轴柱子：Error（AIQM1 barrier error）
    ax2.bar(
        reac["idx"],
        reac["AIQM1"],
        width=0.8,
        color="lightblue",
        alpha=0.3,
        edgecolor="none",
        zorder=0,
    )

    # NN=0 的虚线（按左轴）
    ax1.axhline(0.0, color="gray", linestyle="--", linewidth=1)

    flier = dict(marker="x", markersize=4, markeredgewidth=0.7)

    bp_ts = ax1.boxplot(
        ts_data, positions=ts_pos, widths=0.18,
        vert=True, patch_artist=True,
        showfliers=True, flierprops=flier, zorder=2,
    )
    bp_r0 = ax1.boxplot(
        r0_data, positions=r0_pos, widths=0.18,
        vert=True, patch_artist=True,
        showfliers=True, flierprops=flier, zorder=2,
    )
    bp_r1 = ax1.boxplot(
        r1_data, positions=r1_pos, widths=0.18,
        vert=True, patch_artist=True,
        showfliers=True, flierprops=flier, zorder=2,
    )

    for patch in bp_ts["boxes"]:
        patch.set_facecolor("#1f77b4")
    for patch in bp_r0["boxes"]:
        patch.set_facecolor("#ff7f0e")
    for patch in bp_r1["boxes"]:
        patch.set_facecolor("#2ca02c")

    for bp in (bp_ts, bp_r0, bp_r1):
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

    rel0 = (0.0 - nn_min) / (nn_max - nn_min)

    err_data_min = reac["AIQM1"].min()
    err_data_max = reac["AIQM1"].max()

    # 先固定上界为数据最大值，反推下界
    err_max = err_data_max
    err_min = rel0 * err_max / (rel0 - 1.0)   

    if err_min > err_data_min:
        err_min = err_data_min
        err_max = ((rel0 - 1.0) / rel0) * err_min

    ax2.set_ylim(err_min, err_max)

    # 右轴标签
    ax2.set_ylabel("Error (kcal/mol)")

    # 图例
    handles = [
        Patch(facecolor="#1f77b4", label="TS"),
        Patch(facecolor="#ff7f0e", label="reactant_0"),
        Patch(facecolor="#2ca02c", label="reactant_1"),
        Patch(facecolor="lightblue", alpha=0.3, label="Error"),
    ]
    ax2.legend(handles=handles, loc="upper right", frameon=False)

    fig.tight_layout()
    out_path = RESULTS_DIR / "Figure5c_BHPERI_aligned.png"
    plt.savefig(out_path, dpi=300)
    plt.show()
    print("图像已保存:", out_path)

def main():
    mol, nn_cols = load_bhperi_molecules(MOL_FILE)
    reac = load_bhperi_reactions(REACTION_FILE)
    plot_bhperi_figure(mol, nn_cols, reac)

if __name__ == "__main__":
    main()
