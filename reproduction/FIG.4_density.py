#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
复现论文 Figure 4: Green24k 数据集不同势垒高度范围的误差密度分布

功能：
将 Green24k 数据集按照参考势垒高度分成 6 个区间：
- 0~1 kcal/mol
- 1~20 kcal/mol
- 20~50 kcal/mol
- 50~70 kcal/mol
- 70~100 kcal/mol
- 100~203 kcal/mol

对每个区间，画出 AIQM1, ODM2*, GFN2-xTB, ANI-1ccx 的误差密度曲线。

"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde


ROOT_DIR = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT_DIR / "results"
RESULTS_DIR.mkdir(exist_ok=True)


def plot_figure4(base_path=ROOT_DIR, output_file=RESULTS_DIR / "Figure4_density.png"):
    """
    绘制类似论文 Figure 4 的误差密度分布图
    """
    base_path = Path(base_path)
    data_dir = base_path / "dataset"
    
    # 读取 Green24k 数据
    green_reac = pd.read_csv(data_dir / "Green-reaction.csv")
    
    # 定义势垒高度区间
    barrier_ranges = [
        (0, 1, "0 ~ 1 (kcal/mol)"),
        (1, 20, "1 ~ 20 (kcal/mol)"),
        (20, 50, "20 ~ 50 (kcal/mol)"),
        (50, 70, "50 ~ 70 (kcal/mol)"),
        (70, 100, "70 ~ 100 (kcal/mol)"),
        (100, 203, "100 ~ 203 (kcal/mol)"),
    ]
    
    # 方法列表
    methods = ["AIQM1", "ODM2*", "GFN2-xTB", "ANI-1ccx"]
    
    # 颜色映射
    method_colors = {
        "AIQM1": "#5785C1",      # 蓝色
        "ODM2*": "#D97636",      # 橙色
        "GFN2-xTB": "#5FA05F",   # 绿色
        "ANI-1ccx": "#C14545",   # 红色
    }
    
    # 创建 2x3 子图布局
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    axes = axes.flatten()
    
    # 对每个势垒范围绘图
    for idx, (low, high, title) in enumerate(barrier_ranges):
        ax = axes[idx]
        
        # 筛选该范围内的反应（使用参考值 ref）
        if "ref" in green_reac.columns:
            # 使用绝对值判断范围
            mask = (green_reac["ref"].abs() >= low) & (green_reac["ref"].abs() < high)
            subset = green_reac[mask].copy()
        else:
            print(f"警告: 数据中没有 'ref' 列，无法按势垒范围筛选")
            continue
        
        n_reactions = len(subset)
        
        # 对每个方法绘制密度曲线
        for method in methods:
            if method not in subset.columns:
                continue
            
            # 获取误差数据
            errors = subset[method].dropna().values
            
            if len(errors) < 2:
                continue
            
            # 使用核密度估计
            try:
                kde = gaussian_kde(errors, bw_method='scott')
                
                # 生成x轴数据点
                x_min, x_max = errors.min(), errors.max()
                x_range = x_max - x_min
                x_min -= 0.2 * x_range
                x_max += 0.2 * x_range
                x = np.linspace(x_min, x_max, 500)
                
                # 计算密度
                density = kde(x)
                
                # 绘制密度曲线
                ax.plot(x, density, 
                       label=method, 
                       color=method_colors[method],
                       linewidth=2,
                       alpha=0.8)
                
            except Exception as e:
                print(f"方法 {method} 在范围 {title} 的 KDE 计算失败: {e}")
                continue
        
        # 添加零线
        ax.axvline(x=0, color='black', linestyle='--', linewidth=1.5, alpha=0.7)
        
        # 设置标题和标签
        ax.set_title(title, fontsize=11, fontweight='bold')
        ax.set_xlabel("Error (kcal/mol)", fontsize=10)
        ax.set_ylabel("Density", fontsize=10)
        
        # 添加图例
        ax.legend(fontsize=9, loc='upper right')
        
        # 设置网格
        ax.grid(axis='both', alpha=0.3, linestyle='--')
        
        # 设置刻度
        ax.tick_params(axis='both', labelsize=9)
    
    # 整体布局调整
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"Figure 4 密度分布图已保存: {output_file}")


if __name__ == "__main__":
    plot_figure4(ROOT_DIR, output_file=RESULTS_DIR / "Figure4_density.png")
