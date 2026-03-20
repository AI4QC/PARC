#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
修改版：复现 Figure 5(b) - NN contribution 与 ODM2* 误差的相关性散点图
数据路径：intermediate/ 目录
"""

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def main():
    data_dir = "intermediate"
    
    # 检查数据目录
    if not os.path.exists(data_dir):
        print(f"错误: 找不到数据目录 '{data_dir}'")
        exit(1)
    
    # 读取数据
    print(f"从 {data_dir}/ 目录读取数据...")
    df = pd.read_csv(os.path.join(data_dir, "Green-reaction-intermediate.csv"))
    
    print(f"数据总数: {len(df)} 个反应")
    print(f"列名: {df.columns.tolist()}")
    
    # 计算 NN contribution
    if "NN_contribution" in df.columns or "NN contribution" in df.columns:
        nn_col = "NN_contribution" if "NN_contribution" in df.columns else "NN contribution"
        nn_contrib = df[nn_col].values
        print(f"\n使用数据中的 {nn_col} 列")
    else:
        # 通过 AIQM1 - ODM2* 计算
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
    
    # 去除 NaN 值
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
    
    print(f"\n线性回归: y = {slope:.3f}x + {intercept:.3f}")
    print(f"相关系数 R = {correlation:.3f}")
    print(f"决定系数 R² = {correlation**2:.3f}")
    
    # 绘制散点图
    fig, ax = plt.subplots(figsize=(7, 6))
    
    # 散点图
    ax.scatter(odm2_error, nn_contrib, 
              s=5,
              alpha=0.4,
              color='#4A90E2',
              edgecolors='none',
              rasterized=True)
    
    # 绘制拟合直线
    x_line = np.array([odm2_error.min(), odm2_error.max()])
    y_line = slope * x_line + intercept
    ax.plot(x_line, y_line, 
           color='#FF8C00',
           linewidth=2.5,
           linestyle='-',
           alpha=0.8,
           label=f'Linear fit',
           zorder=10)
    
    # 添加回归方程和相关系数
    equation_text = f"$y = {slope:.3f}x + {intercept:.3f}$\n$R = {correlation:.3f}$\n$R^2 = {correlation**2:.3f}$"
    ax.text(0.05, 0.95, equation_text,
           transform=ax.transAxes,
           fontsize=12,
           verticalalignment='top',
           bbox=dict(boxstyle='round', facecolor='white', 
                    alpha=0.9, edgecolor='gray', linewidth=1.5))
    
    # 设置坐标轴和标签
    ax.set_xlabel("Error of ODM2* (kcal/mol)", fontsize=13)
    ax.set_ylabel("NN contribution (kcal/mol)", fontsize=13)
    ax.set_title("NN Contribution vs ODM2* Error Correlation", 
                fontsize=14, fontweight='bold')
    
    # 设置范围
    ax.set_xlim(-80, 80)
    ax.set_ylim(-80, 80)
    
    # 网格
    ax.grid(axis='both', alpha=0.3, linestyle='--', linewidth=0.5)
    
    # 刻度
    ax.tick_params(axis='both', labelsize=11)
    
    # 添加零线
    ax.axhline(y=0, color='gray', linestyle='-', linewidth=0.8, alpha=0.5)
    ax.axvline(x=0, color='gray', linestyle='-', linewidth=0.8, alpha=0.5)
    
    # 添加图例
    ax.legend(fontsize=11, loc='lower right')
    
    fig.tight_layout()
    fig.savefig("Figure5b_NN_vs_ODM2_correlation.png", 
               dpi=300, bbox_inches='tight')
    
    print("\n✅ 图像已保存: Figure5b_NN_vs_ODM2_correlation.png")


if __name__ == "__main__":
    main()