#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
修改版：适配新的Green数据集
只处理Green24k数据集的barrier height MAE + UQ表格

数据文件路径：intermediate/ 目录下
- Green-reaction-intermediate.csv (正反向合并)
- Green-mol-intermediate-ts.csv (只有TS)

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

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ---------- 工具函数 ----------

def median_and_mad(std_series: pd.Series):
    """给定一组 NN SD，返回 (Median, MAD)。"""
    arr = np.asarray(std_series, dtype=float)
    M = np.median(arr)
    MAD = 1.4826 * np.median(np.abs(arr - M))
    return M, MAD


# ---------- 构建整张表 ----------

def build_green_table(base_path="../intermediate"):
    """
    只处理Green24k数据集
    data_dir: 数据文件所在目录（默认为 'intermediate'）
    返回：包含Green24k行和所有指标的 DataFrame
    """
    datasets = ["Green24k"]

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
    print(f"从 {data_dir}/ 目录读取数据...")
    green_reac = pd.read_csv(os.path.join(data_dir, "Green-reaction-intermediate.csv"))
    green_mol = pd.read_csv(os.path.join(data_dir, "Green-mol-intermediate-ts.csv"))

    # 固定 UQ 阈值，
    UQ_THRESHOLD = 5.35  # kcal/mol
    print(f"使用固定 NN SD 阈值 = {UQ_THRESHOLD:.2f} kcal/mol 定义 'confident' AIQM1")

    # Green24k 
    sub_g = green_reac.copy()
    table.loc["Green24k", "N"] = len(sub_g)

    # 各方法 MAE
    for m in methods:
        if m in sub_g.columns:
            table.loc["Green24k", m] = sub_g[m].abs().mean()
    
    # TS 的 NN SD → Median / MAD
    ts_g = green_mol.copy()
    if "std" in ts_g.columns:
        M_g, MAD_g = median_and_mad(ts_g["std"])
        table.loc["Green24k", "MAD"] = MAD_g
        table.loc["Green24k", "Median"] = M_g

        # 计算 confident 反应的比例和MAE
        # 需要将反应与TS的std匹配
        # reaction命名规则：rxn000003_f, rxn000003_b 对应 ts000003
        reac2 = sub_g.copy()
        # 提取base reaction name (去掉_f和_b)
        reac2["base"] = (
            reac2["reaction"]
            .str.replace("_f", "", regex=False)
            .str.replace("_b", "", regex=False)
        )
        ts2 = ts_g[["reaction", "std"]].rename(columns={"reaction": "base"})
        # 去掉ts前缀，只保留数字部分以匹配
        ts2["base"] = ts2["base"].str.replace("ts", "rxn", regex=False)
        
        merged_g = reac2.merge(ts2, on="base", how="left")
        
        conf_mask_g = merged_g["std"] <= UQ_THRESHOLD
        pct_conf_g = conf_mask_g.mean() * 100.0
        mae_conf_g = merged_g.loc[conf_mask_g, "AIQM1"].abs().mean()
        
        table.loc["Green24k", "AIQM1 (confident)"] = mae_conf_g
        table.loc["Green24k", "% confident"] = pct_conf_g
    else:
        print("警告: Green-mol-intermediate-ts.csv 中没有 'std' 列")

    # Total 行
    total = pd.Series(index=table.columns, dtype=float)
    total["N"] = table["N"].sum()
    full_table = pd.concat([table, pd.DataFrame([total], index=["Total"])])

    return full_table


# 热力图 

def plot_green_table(full_table: pd.DataFrame, out_png="Figure2_Green_table.png"):
    methods = [
        "AIQM1",
        "ANI-1ccx",
        "GFN2-xTB",
        "ODM2",
        "ODM2*",
    ]
    cols = ["N"] + methods + ["AIQM1 (confident)", "MAD", "Median", "% confident"]
    rows = ["Green24k", "Total"]
    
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
    
    fig, ax = plt.subplots(figsize=(10, 3))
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
    ax.set_xticklabels(cols, rotation=60, ha="right", fontsize=9)
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels(rows, fontsize=10)
    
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
            ax.text(j, i, text, ha="center", va="center", fontsize=8)
    
    # 颜色条
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("MAE (kcal/mol)", fontsize=10)
    
    ax.set_title("Green24k Barrier height MAE + UQ", fontsize=12, fontweight='bold')
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"✅ 保存图像: {out_png}")


# main
if __name__ == "__main__":
    # 检查数据目录
    data_dir = "intermediate"
    if not os.path.exists(data_dir):
        print(f"错误: 找不到数据目录 '{data_dir}'")
        print("请确保在包含 'intermediate' 目录的路径下运行此脚本")
        exit(1)
    
    full_table = build_green_table(data_dir)
    
    # 保存 CSV
    out_csv = "Barrier_height_MAE_with_UQ_Green.csv"
    full_round = full_table.copy()
    for col in full_round.columns:
        if col == "N":
            continue
        full_round[col] = full_round[col].round(2)
    full_round.to_csv(out_csv)
    print(f"✅ 保存表格: {out_csv}")
    print("\n" + "="*80)
    print(full_round)
    print("="*80)
    
    plot_green_table(full_table, out_png="Figure2_Green_table.png")