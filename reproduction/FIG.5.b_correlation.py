#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
复现论文 Figure 5(b): NN contribution 与 ODM2* 误差的相关性散点图

数据来源: Green-reaction.csv
需要的列:
    - ODM2*: ODM2* 方法的误差 (kcal/mol)
    - NN_contribution: 神经网络修正值 (kcal/mol)
    或者通过 AIQM1 - ODM2* 计算得到

"""

from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


ROOT_DIR = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT_DIR / "results"
RESULTS_DIR.mkdir(exist_ok=True)


def main():
    # 读取数据 
    data_path = ROOT_DIR / "dataset" / "Green-reaction.csv"
    df = pd.read_csv(data_path)
    
    print(f"数据总数: {len(df)} 个反应")
    print(f"列名: {df.columns.tolist()}")
    
    # 2. 计算 NN contribution
    if "NN_contribution" in df.columns or "NN contribution" in df.columns:
        nn_col = "NN_contribution" if "NN_contribution" in df.columns else "NN contribution"
        nn_contrib = df[nn_col].values
        print(f"\n使用数据中的 {nn_col} 列")
    else:
        # 通过 AIQM1 - ODM2* 近似计算
        if "AIQM1" in df.columns and "ODM2*" in df.columns:
            nn_contrib = df["AIQM1"].values - df["ODM2*"].values
            print("\n通过 AIQM1 - ODM2* 计算 NN contribution")
        else:
            print("\n错误: 无法找到 NN contribution 或计算所需的列")
            return
    
    # 获取 ODM2* 误差
    if "ODM2*" not in df.columns:
        print("错误: 数据中没有 ODM2* 列")
        return
    
    odm2_error = df["ODM2*"].values
    

    mask = ~(np.isnan(nn_contrib) | np.isnan(odm2_error))
    nn_contrib = nn_contrib[mask]
    odm2_error = odm2_error[mask]
    
    print(f"\n有效数据点: {len(nn_contrib)}")
    print(f"NN contribution 范围: [{nn_contrib.min():.2f}, {nn_contrib.max():.2f}]")
    print(f"ODM2* error 范围: [{odm2_error.min():.2f}, {odm2_error.max():.2f}]")
    
    # 线性回归
    coeffs = np.polyfit(odm2_error, nn_contrib, 1)
    slope, intercept = coeffs[0], coeffs[1]
    
    # 计算相关系数
    correlation = np.corrcoef(odm2_error, nn_contrib)[0, 1]
    
    print(f"\n线性回归: y = {slope:.2f}x + {intercept:.2f}")
    print(f"相关系数 R = {correlation:.2f}")
    
    # 绘制散点图 
    fig, ax = plt.subplots(figsize=(7, 6))
    
    # 散点图
    ax.scatter(odm2_error, nn_contrib, 
              s=5,                    # 点的大小
              alpha=0.4,              # 透明度
              color='#4A90E2',        # 蓝色
              edgecolors='none',      # 无边框
              rasterized=True)        # 栅格化以减小文件大小
    
    # 绘制拟合直线
    x_line = np.array([odm2_error.min(), odm2_error.max()])
    y_line = slope * x_line + intercept
    ax.plot(x_line, y_line, 
           color='#FF8C00',           # 橙色
           linewidth=2.5,
           linestyle='-',
           alpha=0.8,
           zorder=10)
    
    # 添加回归方程和相关系数
    equation_text = f"$y = {slope:.2f}x + {intercept:.2f}$\n$R = {correlation:.2f}$"
    ax.text(0.05, 0.95, equation_text,
           transform=ax.transAxes,
           fontsize=13,
           verticalalignment='top',
           bbox=dict(boxstyle='round', facecolor='white', 
                    alpha=0.8, edgecolor='gray'))
    
    # 设置坐标轴和标签
    ax.set_xlabel("Error of ODM2* (kcal/mol)", fontsize=12)
    ax.set_ylabel("NN contribution (kcal/mol)", fontsize=12)
    ax.set_title("(b)", fontsize=14, fontweight='bold', loc='left')
    
    # 设置范围
    ax.set_xlim(-75, 75)
    ax.set_ylim(-80, 80)
    
    # 网格
    ax.grid(axis='both', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # 刻度
    ax.tick_params(axis='both', labelsize=11)
    
    # 添加零线
    ax.axhline(y=0, color='gray', linestyle='-', linewidth=0.8, alpha=0.5)
    ax.axvline(x=0, color='gray', linestyle='-', linewidth=0.8, alpha=0.5)
    
    fig.tight_layout()
    out_path = RESULTS_DIR / "Figure5b_NN_vs_ODM2_correlation.png"
    fig.savefig(out_path, dpi=300, bbox_inches='tight')
    print("\n 图像已保存:", out_path)


if __name__ == "__main__":
    main()
