#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reproduce Table / Figure 2-style barrier height MAE + UQ table.

功能：
1. 从 dataset/ 读所有 csv
2. 计算各数据集 (BHPERI, BHDIV10, INV24, BHROT27, PX13, WCPT18, WCPT18*, Green24k, BH9)
   的：
   - N（反应数）
   - 各方法 MAE：AIQM1, ANI-1ccx, GFN2-xTB, ODM2, ODM2*, M08HX-D3/def2-QZVP,
     B3LYP-D3/def2-QZVP, B3LYP/6-31G*（有些数据集缺 DFT 就是 NaN）
   - UQ 相关：Median(NN SD), MAD(NN SD), AIQM1(confident) 的 MAE, % confident
3. WCPT18*：按论文描述，删除 WCPT18 里每个方法的最大 outlier 后再算 MAE；
   对 UQ 则删除 AIQM1 最大 outlier。
4. 用固定的 NN SD 阈值 5.35 kcal/mol 定义 "confident"：
   NN SD <= 5.35 → confident。
   这个值是用你给的原始数据扫出来，能很好复现论文表 1 里的 % confident。
5. 把完整表保存为 Barrier_height_MAE_with_UQ.csv
6. 画出一张接近论文 Figure 2 的整张热力图 (只给 MAE 部分上色)。

"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


ROOT_DIR = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT_DIR / "results"
RESULTS_DIR.mkdir(exist_ok=True)


# ---------- 工具函数 ----------

def median_and_mad(std_series: pd.Series):
    """给定一组 NN SD，返回 (Median, MAD)。"""
    arr = np.asarray(std_series, dtype=float)
    M = np.median(arr)
    MAD = 1.4826 * np.median(np.abs(arr - M))
    return M, MAD


# ---------- 构建整张表 ----------

def build_full_table(base_path=ROOT_DIR):
    """
    base_path: aiqm1_barrier 根目录（里面有 dataset/ 子目录）
    返回：包含所有行和所有指标的 DataFrame
    """
    base_path = Path(base_path)
    data_dir = base_path / "dataset"

    datasets = [
        "BHPERI",
        "BHDIV10",
        "INV24",
        "BHROT27",
        "PX13",
        "WCPT18",
        "WCPT18*",
        "Green24k",
        "BH9",
    ]

    methods = [
        "AIQM1",
        "ANI-1ccx",
        "GFN2-xTB",
        "ODM2",
        "ODM2*",
        "M08HX-D3/def2-QZVP",
        "B3LYP-D3/def2-QZVP",
        "B3LYP/6-31G*",
    ]

    # 列顺序：N | methods | AIQM1(confident) | MAD | Median | % confident
    cols = ["N"] + methods + ["AIQM1 (confident)", "MAD", "Median", "% confident"]
    table = pd.DataFrame(index=datasets, columns=cols, dtype=float)

    # 读取数据文件
    gmt_reac = pd.read_csv(data_dir / "GMTKN55-reaction.csv")
    gmt_mol = pd.read_csv(data_dir / "GMTKN55-mol.csv")

    green_reac = pd.read_csv(data_dir / "Green-reaction.csv")
    green_mol = pd.read_csv(data_dir / "Green-mol.csv")

    bh9_reac = pd.read_csv(data_dir / "BH9-reaction.csv")
    bh9_mol = pd.read_csv(data_dir / "BH9-mol.csv")

    #  全体 TS 的 Median / MAD
    all_ts_std = pd.concat(
        [
            gmt_mol[gmt_mol["type"] == "TS"]["std"],
            green_mol[green_mol["type"] == "TS"]["std"],
            bh9_mol[bh9_mol["type"] == "TS"]["std"],
        ],
        ignore_index=True,
    )
    global_med, global_mad = median_and_mad(all_ts_std)
    print(f"Global NN SD Median = {global_med:.3f}, MAD = {global_mad:.3f}")

    # 固定 UQ 阈值，
    UQ_THRESHOLD = 5.35  # kcal/mol
    print(
        f"Use fixed NN SD threshold = {UQ_THRESHOLD:.2f} kcal/mol for 'confident' AIQM1"
    )

    # GMTKN55 的 6 个数据集 

    def handle_gmt_subset(ds_name: str):
        # 反应级数据
        sub_reac = gmt_reac[gmt_reac["dataset"] == ds_name].copy()
        table.loc[ds_name, "N"] = len(sub_reac)

        # 各方法 MAE
        for m in methods:
            if m in sub_reac.columns:
                table.loc[ds_name, m] = sub_reac[m].abs().mean()

        # TS 的 NN SD → Median / MAD）
        ts = gmt_mol[(gmt_mol["subset"] == ds_name) & (gmt_mol["type"] == "TS")]
        M_ds, MAD_ds = median_and_mad(ts["std"])
        # 先给 MAD 列赋 MAD 值，再给 Median 列赋 Median 值
        table.loc[ds_name, "MAD"] = MAD_ds
        table.loc[ds_name, "Median"] = M_ds

        # 反应级并上 std，判断 confident
        merged = sub_reac.merge(ts[["reaction", "std"]], on="reaction", how="left")
        conf_mask = merged["std"] <= UQ_THRESHOLD
        pct_conf = conf_mask.mean() * 100.0
        mae_conf = merged.loc[conf_mask, "AIQM1"].abs().mean()

        table.loc[ds_name, "AIQM1 (confident)"] = mae_conf
        table.loc[ds_name, "% confident"] = pct_conf

    for ds in ["BHPERI", "BHDIV10", "INV24", "BHROT27", "PX13", "WCPT18"]:
        handle_gmt_subset(ds)

    # WCPT18
    # 从 WCPT18 中删掉 AIQM1 误差最大的那个反应，得到 WCPT18* 用于 AIQM1/UQ
    sub_wc = gmt_reac[gmt_reac["dataset"] == "WCPT18"].copy()
    ts_wc = gmt_mol[(gmt_mol["subset"] == "WCPT18") & (gmt_mol["type"] == "TS")].copy()

    idx_max_aiqm1 = sub_wc["AIQM1"].abs().idxmax()
    reac_drop_aiqm1 = sub_wc.loc[idx_max_aiqm1, "reaction"]

    sub_wc_star = sub_wc.drop(index=idx_max_aiqm1)
    ts_wc_star = ts_wc[ts_wc["reaction"] != reac_drop_aiqm1]

    table.loc["WCPT18*", "N"] = len(sub_wc_star)

    # 各方法 MAE：每个方法删掉自己的最大 outlier
    for m in methods:
        if m not in sub_wc.columns:
            continue
        idx_max_err = sub_wc[m].abs().idxmax()
        sub_star_m = sub_wc.drop(index=idx_max_err)
        table.loc["WCPT18*", m] = sub_star_m[m].abs().mean()

    # UQ：在删掉 AIQM1 最大 outlier 后的 TS 集合上算 Median / MAD
    M_star, MAD_star = median_and_mad(ts_wc_star["std"])
    table.loc["WCPT18*", "MAD"] = MAD_star
    table.loc["WCPT18*", "Median"] = M_star

    merged_wc_star = sub_wc_star.merge(
        ts_wc_star[["reaction", "std"]], on="reaction", how="left"
    )
    conf_mask_star = merged_wc_star["std"] <= UQ_THRESHOLD
    pct_conf_star = conf_mask_star.mean() * 100.0
    mae_conf_star = merged_wc_star.loc[conf_mask_star, "AIQM1"].abs().mean()

    table.loc["WCPT18*", "AIQM1 (confident)"] = mae_conf_star
    table.loc["WCPT18*", "% confident"] = pct_conf_star

    # Green24k 
    sub_g = green_reac.copy()
    table.loc["Green24k", "N"] = len(sub_g)

    for m in ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "ODM2*"]:
        if m in sub_g.columns:
            table.loc["Green24k", m] = sub_g[m].abs().mean()

    ts_g = green_mol[green_mol["type"] == "TS"].copy()
    M_g, MAD_g = median_and_mad(ts_g["std"])
    table.loc["Green24k", "MAD"] = MAD_g
    table.loc["Green24k", "Median"] = M_g

    # Green24k 的 reaction
    reac2 = sub_g.copy()
    reac2["base"] = (
        reac2["reaction"]
        .str.replace("_f", "", regex=False)
        .str.replace("_b", "", regex=False)
    )
    ts2 = ts_g[["reaction", "std"]].rename(columns={"reaction": "base"})
    merged_g = reac2.merge(ts2, on="base", how="left")

    conf_mask_g = merged_g["std"] <= UQ_THRESHOLD
    pct_conf_g = conf_mask_g.mean() * 100.0
    mae_conf_g = merged_g.loc[conf_mask_g, "AIQM1"].abs().mean()

    table.loc["Green24k", "AIQM1 (confident)"] = mae_conf_g
    table.loc["Green24k", "% confident"] = pct_conf_g

    # BH9
    sub_b = bh9_reac.copy()
    table.loc["BH9", "N"] = len(sub_b)

    for m in ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*"]:
        if m in sub_b.columns:
            table.loc["BH9", m] = sub_b[m].abs().mean()

    ts_b = bh9_mol[bh9_mol["type"] == "TS"].copy()
    M_b, MAD_b = median_and_mad(ts_b["std"])
    table.loc["BH9", "MAD"] = MAD_b
    table.loc["BH9", "Median"] = M_b

    reac2b = sub_b.copy()
    reac2b["base"] = (
        reac2b["reaction"]
        .str.replace("_f", "", regex=False)
        .str.replace("_b", "", regex=False)
    )
    ts2b = ts_b[["reaction", "std"]].rename(columns={"reaction": "base"})
    merged_b = reac2b.merge(ts2b, on="base", how="left")

    conf_mask_b = merged_b["std"] <= UQ_THRESHOLD
    pct_conf_b = conf_mask_b.mean() * 100.0
    mae_conf_b = merged_b.loc[conf_mask_b, "AIQM1"].abs().mean()

    table.loc["BH9", "AIQM1 (confident)"] = mae_conf_b
    table.loc["BH9", "% confident"] = pct_conf_b

    #  ODM2* 
    mask = table["ODM2*"].isna()
    if "Green24k" in mask.index:
        mask.loc["Green24k"] = False
    table.loc[mask, "ODM2*"] = table.loc[mask, "ODM2"]

    # Total 行
    total = pd.Series(index=table.columns, dtype=float)
    total["N"] = table["N"].sum()
    full_table = pd.concat([table, pd.DataFrame([total], index=["Total"])])

    return full_table


# 热力图 

def plot_full_table(full_table: pd.DataFrame, out_png=RESULTS_DIR / "Figure2_full_table.png"):
    methods = [
        "AIQM1",
        "ANI-1ccx",
        "GFN2-xTB",
        "ODM2",
        "ODM2*",
        "M08HX-D3/def2-QZVP",
        "B3LYP-D3/def2-QZVP",
        "B3LYP/6-31G*",
    ]
    cols = ["N"] + methods + ["AIQM1 (confident)", "MAD", "Median", "% confident"]
    rows = [
        "BHPERI",
        "BHDIV10",
        "INV24",
        "BHROT27",
        "PX13",
        "WCPT18",
        "WCPT18*",
        "Green24k",
        "BH9",
        "Total",
    ]

    # 彩色矩阵：只对 methods + AIQM1(confident) 着色
    color = np.full((len(rows), len(cols)), np.nan)
    for i, r in enumerate(rows):
        if r == "Total":
            continue  # Total 行不着色
        for j, c in enumerate(cols):
            if c in methods + ["AIQM1 (confident)"]:
                val = full_table.loc[r, c]
                if pd.notna(val):
                    color[i, j] = val

    vmin = np.nanmin(color)
    vmax = np.nanmax(color)

    fig, ax = plt.subplots(figsize=(12, 4.5))
    cmap = plt.get_cmap("RdYlGn_r")
    im = ax.imshow(
        np.ma.array(color, mask=np.isnan(color)),
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        aspect="auto",
    )

    # 轴标签
    ax.set_xticks(np.arange(len(cols)))
    ax.set_xticklabels(cols, rotation=60, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels(rows, fontsize=9)

    # 在每个格子里写数字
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

    # 颜色条
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("MAE (kcal/mol)")

    ax.set_title("Barrier height MAE + UQ (Figure 2 style)")
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print("保存整张图像:", out_png)


# main 
if __name__ == "__main__":
    full_table = build_full_table(ROOT_DIR)

    # 保存 CSV
    out_csv = RESULTS_DIR / "Barrier_height_MAE_with_UQ.csv"
    full_round = full_table.copy()
    for col in full_round.columns:
        if col == "N":
            continue
        full_round[col] = full_round[col].round(2)
    full_round.to_csv(out_csv)
    print("保存表格:", out_csv)
    print(full_round)

    plot_full_table(full_table, out_png=RESULTS_DIR / "Figure2_full_table.png")
