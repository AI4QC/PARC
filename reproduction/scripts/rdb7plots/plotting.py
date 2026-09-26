# -*- coding: utf-8 -*-
"""Shared matplotlib styling."""

import matplotlib

matplotlib.use("Agg")  # never block on an interactive backend

import matplotlib.pyplot as plt  # noqa: E402

from .config import METHOD_COLORS  # noqa: E402


def error_boxplot(ax, data_frame, methods, title, ylim=None, flier_size=3,
                  flier_alpha=0.5):
    """Draw one panel of signed-error box plots, one box per method."""
    box_data, box_colors, box_labels = [], [], []
    for method in methods:
        if method in data_frame.columns:
            box_data.append(data_frame[method].values)
            box_colors.append(METHOD_COLORS.get(method, "#888888"))
            box_labels.append(method)

    bp = ax.boxplot(
        box_data,
        tick_labels=box_labels,
        patch_artist=True,
        widths=0.6,
        showfliers=True,
        flierprops=dict(marker="o", markersize=flier_size, alpha=flier_alpha),
    )

    for patch, color in zip(bp["boxes"], box_colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.7)
    for median in bp["medians"]:
        median.set_color("black")
        median.set_linewidth(1.5)

    ax.axhline(y=0, color="gray", linestyle="--", linewidth=1, alpha=0.5)
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.set_ylabel("Error (kcal/mol)", fontsize=10)
    ax.tick_params(axis="x", rotation=45, labelsize=8)
    ax.tick_params(axis="y", labelsize=9)
    ax.grid(axis="y", alpha=0.3)
    if ylim is not None:
        ax.set_ylim(*ylim)
    return bp


def save(fig, path, tight_bbox=True):
    fig.tight_layout()
    fig.savefig(path, dpi=300, **({"bbox_inches": "tight"} if tight_bbox else {}))
    plt.close(fig)
    print("saved:", path)
