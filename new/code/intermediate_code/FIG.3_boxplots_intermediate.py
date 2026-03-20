#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
修改版：复现 Figure 3 - Green24k 数据集误差分布箱线图
数据路径：intermediate/ 目录
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def plot_figure3_green(data_dir="intermediate", output_file="Figure3_Green_boxplot.png"):
    """
    绘制Green24k的误差分布箱线图
    """
    
    # 读取数据
    print(f"从 {data_dir}/ 目录读取数据...")
    green_all = pd.read_csv(os.path.join(data_dir, "Green-reaction-intermediate.csv"))
    green_f = pd.read_csv(os.path.join(data_dir, "Green-reaction-intermediate-f.csv"))
    green_b = pd.read_csv(os.path.join(data_dir, "Green-reaction-intermediate-b.csv"))
    
    # 方法列表
    methods = ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "ODM2*"]
    
    method_colors = {
        "AIQM1": "#5785C1",
        "ANI-1ccx": "#D97636",
        "GFN2-xTB": "#5FA05F",
        "ODM2": "#C14545",
        "ODM2*": "#8B4545",
    }
    
    # 创建 1x3 子图布局
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    
    datasets = [
        (green_all, "Green24k (All)", 0),
        (green_f, "Green24k (Forward)", 1),
        (green_b, "Green24k (Backward)", 2)
    ]
    
    for sub_data, title, idx in datasets:
        ax = axes[idx]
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
        bp = ax.boxplot(box_data, tick_labels=box_labels, patch_artist=True,
                        widths=0.6, showfliers=True,
                        flierprops=dict(marker='o', markersize=2, alpha=0.3))
        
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
        ax.set_title(f"{title} (N={n_reactions})", fontsize=12, fontweight='bold')
        ax.set_ylabel("Error (kcal/mol)", fontsize=11)
        ax.tick_params(axis='x', rotation=45, labelsize=9)
        ax.tick_params(axis='y', labelsize=10)
        ax.grid(axis='y', alpha=0.3)
        
        # 设置y轴范围一致
        ax.set_ylim(-100, 100)
    
    # 整体布局调整
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    print(f"✅ Figure 3 箱线图已保存: {output_file}")


# main
if __name__ == "__main__":
    data_dir = "intermediate"
    if not os.path.exists(data_dir):
        print(f"错误: 找不到数据目录 '{data_dir}'")
        exit(1)
    
    plot_figure3_green(data_dir, output_file="Figure3_Green_boxplot.png")