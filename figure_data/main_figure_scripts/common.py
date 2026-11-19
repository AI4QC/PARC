"""Shared style, palette and helpers for the rRDB7 manuscript figures."""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as fm

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE / "data" #          # repository root
TABLES = ROOT / "paper/analysis/tables"
FIGDIR = BASE / "figures"
SRC = BASE / "source_data"
SRC.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
WIDTH = 7.0                                         # ACS double-column width in inches (178 mm)
MINFONT = 6                                         # smallest type at final size

mpl.rcParams.update({
    "font.family": "Arial",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.sf": "Arial",
    "mathtext.cal": "Arial",
    "mathtext.tt": "Arial",
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 7,
    "axes.labelsize": 7,
    "axes.titlesize": 7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    "axes.spines.right": False,
    "axes.spines.top": False,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.minor.width": 0.4,
    "ytick.minor.width": 0.4,
    "xtick.minor.size": 1.5,
    "ytick.minor.size": 1.5,
    "lines.linewidth": 1.0,
    "legend.frameon": False,
    "legend.handlelength": 1.4,
    "legend.handletextpad": 0.5,
    "legend.borderaxespad": 0.2,
    "savefig.dpi": 300,
    "figure.dpi": 150,
})
assert "arial" in Path(fm.findfont("Arial")).name.lower(), "Arial not found"

# fixed method colours, used in every figure
C = {
    "UMA-FT": "#C8372D",        # single strong accent
    "UMA-pre": "#E9A29B",       # lighter shade of the accent
    "UMA-Eonly": "#9C7B78",
    "UniMol2": "#5B7FA6",
    "AIQM1": "#6FA08A",
    "GFN2-xTB": "#B59A4C",
    "ODM2": "#8E7CB0",
    "ANI-1ccx": "#8A8F98",
    "DFT": "#4D4D4D",
    "CC": "#1A1A1A",
}
LABEL = {
    "UMA-FT": "PARC", "UMA-pre": "Pretrained UMA", "UMA-Eonly": "UMA first fine-tuning run",
    "UniMol2": "Uni-Mol2", "AIQM1": "AIQM1", "GFN2-xTB": "GFN2-xTB", "ODM2": "ODM2",
    "ANI-1ccx": "ANI-1ccx", "DFT": "DFT",
}
# colour-blind-safe tier triple (Okabe-Ito)
TIER = {"easy": "#0072B2", "intermediate": "#E69F00", "difficult": "#CC79A7"}
TIERS = ["easy", "intermediate", "difficult"]


def panel_label(ax, letter, x=-0.16, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")


def fig_label(fig, letter, x, y):
    fig.text(x, y, f"({letter})", fontsize=8, fontweight="bold", va="top", ha="left")



def save(fig, name, tiff=False):
    for ext in ("pdf", "svg", "png"):
        fig.savefig(FIGDIR / f"{name}.{ext}", dpi=300)
    if tiff:                                        # ACS accepts TIFF/EPS/PDF; 600 dpi, LZW-compressed
        fig.savefig(FIGDIR / f"{name}.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def dump(name, df, status):
    df = df.copy()
    df["data_status"] = status
    df.to_csv(SRC / f"{name}.csv", index=False)


def merged():
    return pd.read_csv(TABLES / "test_set_merged_errors.csv")


def fullkey():
    return pd.read_csv(TABLES / "fullset_forward_with_reactant_key.csv")


def corner_labels(fig, axes, letters, size=8, gap_pt=3):
    """Panel labels at the top-left corner of each panel, top flush with its top edge.

    The top edge is the top of the panel title when there is one, otherwise the top
    of the axes. The label starts at the left edge of the panel; if that position
    touches the y-axis title or a tick label, the label moves to their left.
    """
    fig.draw_without_rendering()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    gap = gap_pt * fig.dpi / 72
    out = []
    for ax, letter in zip(axes, letters):
        titles = [t for t in (ax.title, ax._left_title, ax._right_title) if t.get_text()]
        top = max([t.get_window_extent(r).y1 for t in titles], default=ax.get_window_extent(r).y1)
        x0 = ax.get_tightbbox(r).x0
        t = fig.text(*inv.transform((x0, top)), f"({letter})", fontsize=size, fontweight="bold", va="top", ha="left")
        t.set_in_layout(False)
        tb = t.get_window_extent(r)
        others = [ax.yaxis.label] + list(ax.get_yticklabels())
        boxes = [o.get_window_extent(r) for o in others if o.get_text() and o.get_visible()]
        hit = [b for b in boxes if b.y1 > tb.y0 - 1 and b.y0 < tb.y1 + 1 and b.x0 < tb.x1 + gap]
        if hit:
            t.set_position(inv.transform((min(b.x0 for b in hit) - tb.width - gap, top)))
        if t.get_window_extent(r).x0 < 0:
            print(f"WARNING label ({letter}) outside figure: x0={t.get_window_extent(r).x0:.1f}px")
        out.append(t)
    return out
