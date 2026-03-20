#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
复现论文 Figure 3: 各数据集上不同方法的误差分布箱线图

功能：
对每个数据集（BHPERI, BHDIV10, INV24, BHROT27, PX13, WCPT18, BH9, Green24k）
画出各个方法的误差分布箱线图，类似论文 Figure 3。

"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches


ROOT_DIR = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT_DIR / "results"
RESULTS_DIR.mkdir(exist_ok=True)


def plot_figure3(base_path=ROOT_DIR, output_file=RESULTS_DIR / "Figure3_boxplot.png"):
    """
    绘制误差分布箱线图
    """
    base_path = Path(base_path)
    data_dir = base_path / "dataset"
    
    # 读取数据
    gmt_reac = pd.read_csv(data_dir / "GMTKN55-reaction.csv")
    green_reac = pd.read_csv(data_dir / "Green-reaction.csv")
    bh9_reac = pd.read_csv(data_dir / "BH9-reaction.csv")
    
    # 定义数据集和对应的方法
    # GMTKN55 的 6 个数据集有完整的方法
    gmtkn_datasets = {
        "BHPERI": ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*", 
                   "B3LYP-D3/def2-QZVP", "M08HX-D3/def2-QZVP"],
        "BHDIV10": ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*", 
                    "B3LYP-D3/def2-QZVP", "M08HX-D3/def2-QZVP"],
        "INV24": ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*", 
                  "B3LYP-D3/def2-QZVP", "M08HX-D3/def2-QZVP"],
        "BHROT27": ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*", 
                    "B3LYP-D3/def2-QZVP", "M08HX-D3/def2-QZVP"],
        "PX13": ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*", 
                 "B3LYP-D3/def2-QZVP", "M08HX-D3/def2-QZVP"],
        "WCPT18": ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*", 
                   "B3LYP-D3/def2-QZVP", "M08HX-D3/def2-QZVP"],
    }
    
    other_datasets = {
        "BH9": ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*"],
        "Green24k": ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "ODM2*"],
    }
    
    method_colors = {
        "AIQM1": "#5785C1",              # 蓝色
        "ANI-1ccx": "#D97636",           # 橙色
        "GFN2-xTB": "#5FA05F",           # 绿色
        "ODM2": "#C14545",               # 红色
        "ODM2*": "#C14545",              # 红色（同ODM2）
        "B3LYP/6-31G*": "#9A73B5",       # 紫色
        "B3LYP-D3/def2-QZVP": "#7A7A7A", # 灰色
        "M08HX-D3/def2-QZVP": "#8B7355", # 棕色
    }
    
    # 创建 2x4 子图布局
    fig, axes = plt.subplots(2, 4, figsize=(16, 8))
    axes = axes.flatten()
    
    # 绘制 GMTKN55 的 6 个数据集
    for idx, (ds_name, methods) in enumerate(gmtkn_datasets.items()):
        ax = axes[idx]
        
        # 获取该数据集的数据
        sub_data = gmt_reac[gmt_reac["dataset"] == ds_name].copy()
        n_reactions = len(sub_data)
        
        # 准备箱线图数据
        box_data = []
        box_colors = []
        box_labels = []
        
        for method in methods:
            if method in sub_data.columns:
                errors = sub_data[method].values
                box_data.append(errors)
                box_colors.append(method_colors.get(method, "#888888"))
                box_labels.append(method)
        
        # 绘制箱线图
        bp = ax.boxplot(box_data, labels=box_labels, patch_artist=True,
                        widths=0.6, showfliers=True,
                        flierprops=dict(marker='o', markersize=3, alpha=0.5))
        
        # 设置箱体颜色
        for patch, color in zip(bp['boxes'], box_colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)
        
        # 设置中位线为黑色
        for median in bp['medians']:
            median.set_color('black')
            median.set_linewidth(1.5)
        
        # 添加零线
        ax.axhline(y=0, color='gray', linestyle='--', linewidth=1, alpha=0.5)
        
        # 设置标题和标签
        ax.set_title(f"{ds_name}({n_reactions})", fontsize=12, fontweight='bold')
        ax.set_ylabel("Error (kcal/mol)", fontsize=10)
        ax.tick_params(axis='x', rotation=45, labelsize=8)
        ax.tick_params(axis='y', labelsize=9)
        ax.grid(axis='y', alpha=0.3)
    
    # 绘制 BH9
    ax = axes[6]
    sub_data = bh9_reac.copy()
    n_reactions = len(sub_data)
    
    box_data = []
    box_colors = []
    box_labels = []
    
    for method in other_datasets["BH9"]:
        if method in sub_data.columns:
            errors = sub_data[method].values
            box_data.append(errors)
            box_colors.append(method_colors.get(method, "#888888"))
            box_labels.append(method)
    
    bp = ax.boxplot(box_data, labels=box_labels, patch_artist=True,
                    widths=0.6, showfliers=True,
                    flierprops=dict(marker='o', markersize=3, alpha=0.5))
    
    for patch, color in zip(bp['boxes'], box_colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.7)
    
    for median in bp['medians']:
        median.set_color('black')
        median.set_linewidth(1.5)
    
    ax.axhline(y=0, color='gray', linestyle='--', linewidth=1, alpha=0.5)
    ax.set_title(f"BH9({n_reactions})", fontsize=12, fontweight='bold')
    ax.set_ylabel("Error (kcal/mol)", fontsize=10)
    ax.tick_params(axis='x', rotation=45, labelsize=8)
    ax.tick_params(axis='y', labelsize=9)
    ax.grid(axis='y', alpha=0.3)
    
    # 绘制 Green24k
    ax = axes[7]
    sub_data = green_reac.copy()
    n_reactions = len(sub_data)
    
    box_data = []
    box_colors = []
    box_labels = []
    
    for method in other_datasets["Green24k"]:
        if method in sub_data.columns:
            errors = sub_data[method].values
            box_data.append(errors)
            box_colors.append(method_colors.get(method, "#888888"))
            box_labels.append(method)
    
    bp = ax.boxplot(box_data, labels=box_labels, patch_artist=True,
                    widths=0.6, showfliers=True,
                    flierprops=dict(marker='o', markersize=3, alpha=0.5))
    
    for patch, color in zip(bp['boxes'], box_colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.7)
    
    for median in bp['medians']:
        median.set_color('black')
        median.set_linewidth(1.5)
    
    ax.axhline(y=0, color='gray', linestyle='--', linewidth=1, alpha=0.5)
    ax.set_title(f"Green24k({n_reactions})", fontsize=12, fontweight='bold')
    ax.set_ylabel("Error (kcal/mol)", fontsize=10)
    ax.tick_params(axis='x', rotation=45, labelsize=8)
    ax.tick_params(axis='y', labelsize=9)
    ax.grid(axis='y', alpha=0.3)
    
    # 整体布局调整
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"✅ Figure 3 箱线图已保存: {output_file}")


# main

if __name__ == "__main__":
    plot_figure3(ROOT_DIR, output_file=RESULTS_DIR / "Figure3_boxplot.png")
