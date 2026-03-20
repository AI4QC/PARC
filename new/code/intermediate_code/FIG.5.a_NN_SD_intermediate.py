#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
修改版：复现 Figure 5(a) - Green24k TS 的 NN 标准差分布
数据路径：intermediate/ 目录
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def gaussian_kde_1d(data, grid):
    """简单的高斯核密度估计"""
    data = np.asarray(data, dtype=float)
    if len(data) == 0:
        return np.zeros_like(grid)
    
    std = np.std(data)
    n = len(data)
    
    if std == 0 or n < 2:
        bw = 1.0
    else:
        # Scott's rule
        bw = 1.06 * std * n ** (-1.0 / 5.0)
    
    diff = (grid[None, :] - data[:, None]) / bw
    kernel = np.exp(-0.5 * diff ** 2) / np.sqrt(2.0 * np.pi)
    return kernel.sum(axis=0) / (n * bw)


def main():
    data_dir = "intermediate"
    
    # 检查数据目录
    if not os.path.exists(data_dir):
        print(f"错误: 找不到数据目录 '{data_dir}'")
        exit(1)
    
    # 读取TS分子数据
    print(f"从 {data_dir}/ 目录读取数据...")
    df = pd.read_csv(os.path.join(data_dir, "Green-mol-intermediate-ts.csv"))
    
    # 检查 std 列
    if "std" not in df.columns:
        raise KeyError("Green-mol-intermediate-ts.csv 中没有 'std' 列")
    
    df["NN_SD"] = df["std"].astype(float)
    
    # 获取TS的NN标准差
    ts = df["NN_SD"].dropna().values
    
    print(f"TS 数量: {len(ts)}")
    print(f"NN SD 范围: [{ts.min():.2f}, {ts.max():.2f}] kcal/mol")
    print(f"NN SD 中位数: {np.median(ts):.2f} kcal/mol")
    print(f"NN SD 平均值: {np.mean(ts):.2f} kcal/mol")
    
    # x 轴范围
    xmin = -1.5
    xmax = max(ts.max(), 22)
    x = np.linspace(xmin, xmax, 600)
    
    # KDE 曲线
    ts_kde = gaussian_kde_1d(ts, x)
    
    # 画图
    plt.figure(figsize=(7, 5), dpi=300)
    
    plt.plot(x, ts_kde, label="TS", color="#1f77b4", linewidth=2.5)
    plt.fill_between(x, ts_kde, alpha=0.3, color="#1f77b4")
    
    # 添加阈值线 (5.35 kcal/mol)
    threshold = 5.35
    plt.axvline(x=threshold, color='red', linestyle='--', 
                linewidth=2, alpha=0.7, label=f'Threshold ({threshold} kcal/mol)')
    
    # 标注统计信息
    median_val = np.median(ts)
    plt.axvline(x=median_val, color='green', linestyle=':', 
                linewidth=2, alpha=0.7, label=f'Median ({median_val:.2f} kcal/mol)')
    
    plt.xlabel("Standard deviation of NNs (kcal/mol)", fontsize=13)
    plt.ylabel("Density", fontsize=13)
    plt.xlim(-1.5, xmax)
    plt.ylim(bottom=0)
    
    plt.title("Green24k TS NN Standard Deviation Distribution", 
              fontsize=14, fontweight='bold')
    plt.legend(fontsize=11)
    plt.grid(axis='both', alpha=0.3, linestyle='--')
    plt.tight_layout()
    plt.savefig("Figure5a_NN_SD_Green24k.png", dpi=300)
    
    print("\n✅ 图已保存: Figure5a_NN_SD_Green24k.png")


if __name__ == "__main__":
    main()