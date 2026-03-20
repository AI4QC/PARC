#!/usr/bin/env python
# -*- coding: utf-8 -*-

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


ROOT_DIR = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT_DIR / "results"
RESULTS_DIR.mkdir(exist_ok=True)


def gaussian_kde_1d(data, grid):
    data = np.asarray(data, dtype=float)
    if len(data) == 0:
        return np.zeros_like(grid)

    std = np.std(data)
    n = len(data)

    if std == 0 or n < 2:
        bw = 1.0
    else:
        bw = 1.06 * std * n ** (-1.0 / 5.0)

    diff = (grid[None, :] - data[:, None]) / bw
    kernel = np.exp(-0.5 * diff ** 2) / np.sqrt(2.0 * np.pi)
    return kernel.sum(axis=0) / (n * bw)


def main():
    df = pd.read_csv(ROOT_DIR / "dataset" / "Green-mol.csv")

    # 固定使用 CSV 中已有的 NN 标准差列 “std”
    if "std" not in df.columns:
        raise KeyError("你的 Green-mol.csv 中没有 'std' 列，请检查文件。")
    df["NN_SD"] = df["std"].astype(float)

    # 类型列名是 “type”
    if "type" not in df.columns:
        raise KeyError("Green-mol.csv 中没有 'type' 列，请检查文件。")

    ts = df[df["type"] == "TS"]["NN_SD"].dropna().values
    react = df[df["type"] == "R"]["NN_SD"].dropna().values
    prod = df[df["type"] == "P"]["NN_SD"].dropna().values

    print("TS 数量:", len(ts), "Reactant 数量:", len(react), "Product 数量:", len(prod))

    # x 轴范围
    xmin = -1.5
    xmax = max(df["NN_SD"].max(), 22)
    x = np.linspace(xmin, xmax, 600)

    # KDE 曲线
    ts_kde = gaussian_kde_1d(ts, x)
    react_kde = gaussian_kde_1d(react, x)
    prod_kde = gaussian_kde_1d(prod, x)

    # 画图
    plt.figure(figsize=(5, 4), dpi=300)

    plt.plot(x, ts_kde, label="TS", color="#1f77b4")
    plt.plot(x, react_kde, label="Reactant", color="#ff7f0e")
    plt.plot(x, prod_kde, label="Product", color="#2ca02c")

    plt.xlabel("Standard deviation of NNs (kcal/mol)", fontsize=12)
    plt.ylabel("Density", fontsize=12)
    plt.xlim(-1.5, xmax)
    plt.ylim(bottom=0)

    plt.legend()
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "Figure5a_NN_SD_Green24k.png", dpi=300)

    print(" 图已保存：", RESULTS_DIR / "Figure5a_NN_SD_Green24k.png")


if __name__ == "__main__":
    main()
