"""Matplotlib style used by plot_figure5.py.

Arial at 8.5 pt, left and bottom spines only, layout in centimetres, panel letters
aligned to what is drawn, and export to PDF (TrueType), SVG and 400 dpi PNG.
Requires Python 3.9+, matplotlib >= 3.7 and numpy.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Sequence

import matplotlib.pyplot as plt
from cycler import cycler
from matplotlib import font_manager
from matplotlib.text import Text

CM = 1 / 2.54  # inches per centimetre

FONT = {"base": 8.5, "label": 9.0, "tick": 8.0, "legend": 8.0, "panel": 10.0}
LINE = {"axes": 0.6, "tick_width": 0.6, "tick_length": 2.5, "data": 1.20}
MARKER = {"size": 5.3, "edge_width": 0.85}
EXPORT = {"png_dpi": 400, "pad_inches": 0.02}

INK = "#1F2022"
COLOR_CYCLE = ("#005B93", "#0A5A3C", "#9861B0", "#35A7D8", "#D6564C", "#E88A8E")
FALLBACK_FONTS = ("Liberation Sans", "Arimo")  # metric-compatible with Arial

_active_fallback: str | None = None


def _font_names() -> set[str]:
    return {f.name for f in font_manager.fontManager.ttflist}


def rc_params(font: str = "Arial") -> dict:
    return {
        "font.family": font,
        "font.sans-serif": [font] + [f for f in ("Arial",) + FALLBACK_FONTS if f != font],
        "font.size": FONT["base"],
        "axes.labelsize": FONT["label"],
        "axes.titlesize": FONT["label"],
        "xtick.labelsize": FONT["tick"],
        "ytick.labelsize": FONT["tick"],
        "legend.fontsize": FONT["legend"],
        "font.weight": "normal",
        "axes.labelweight": "normal",
        "axes.titleweight": "normal",
        "mathtext.fontset": "custom",
        "mathtext.rm": font,
        "mathtext.it": f"{font}:italic",
        "mathtext.bf": f"{font}:bold",
        "mathtext.cal": font,
        "mathtext.default": "regular",
        "axes.linewidth": LINE["axes"],
        "axes.prop_cycle": cycler(color=list(COLOR_CYCLE)),
        "xtick.major.width": LINE["tick_width"],
        "ytick.major.width": LINE["tick_width"],
        "xtick.major.size": LINE["tick_length"],
        "ytick.major.size": LINE["tick_length"],
        "xtick.minor.visible": False,
        "ytick.minor.visible": False,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
        "axes.facecolor": "white",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "legend.frameon": False,
        "legend.handlelength": 1.6,
        "legend.labelspacing": 0.3,
        "legend.borderaxespad": 0.3,
        "lines.linewidth": LINE["data"],
        "lines.markersize": MARKER["size"],
        "lines.markeredgewidth": MARKER["edge_width"],
        "patch.linewidth": 0.85,
        "figure.dpi": 150,
        "savefig.dpi": EXPORT["png_dpi"],
        "savefig.bbox": "tight",
        "savefig.pad_inches": EXPORT["pad_inches"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }


def apply_style(*, strict: bool = False) -> str:
    """Apply the rcParams and return the font in use.

    Without Arial, ``strict=True`` stops; otherwise a metric-compatible fallback is
    used with a warning.
    """
    global _active_fallback
    font = "Arial"
    if "Arial" not in _font_names():
        if strict:
            raise SystemExit("[fig_style] Arial is not available to matplotlib.")
        font = next((f for f in FALLBACK_FONTS if f in _font_names()), None)
        if font is None:
            raise SystemExit("[fig_style] neither Arial nor Liberation Sans is available.")
        print(f"[fig_style] WARNING: Arial not found; using {font}.", file=sys.stderr)
    _active_fallback = None if font == "Arial" else font
    plt.rcParams.update(rc_params(font))
    return font


def new_figure(width_cm: float, height_cm: float) -> plt.Figure:
    """White figure of an explicit size in centimetres."""
    return plt.figure(figsize=(width_cm * CM, height_cm * CM), facecolor="white")


def add_axes_cm(fig: plt.Figure, x0: float, ytop: float, w: float, h: float,
                **kwargs) -> plt.Axes:
    """Axes placed by a centimetre rectangle measured from the top-left corner."""
    W, H = (v / CM for v in fig.get_size_inches())
    ax = fig.add_axes([x0 / W, (H - ytop - h) / H, w / W, h / H], **kwargs)
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(LINE["axes"])
    return ax


LABEL_STYLES = {"lower": "{}", "upper": "{}", "paren": "({})"}


def panel_labels(fig: plt.Figure, items, *, style: str = "lower", size: float | None = None,
                 weight: str = "bold", pad_x_cm: float = 0.24, pad_y_cm: float = 0.14) -> list[Text]:
    """Panel letters aligned by column and row, measured from the drawn tick labels.

    items: [(ax, "a"), ...] or [(ax, "a", (dx_cm, dy_cm)), ...].
    style: "lower" ("a"), "upper" ("A") or "paren" ("(a)").
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    W, H = (v / CM for v in fig.get_size_inches())
    cols: dict[float, list[float]] = {}
    rows: dict[float, list[float]] = {}
    recs = []
    for it in items:
        ax, letter = it[0], it[1]
        dx, dy = it[2] if len(it) > 2 else (0.0, 0.0)
        bb = ax.get_position()
        left = [bb.x0]
        for t in ax.get_yticklabels():
            if t.get_visible() and t.get_text():
                left.append(inv.transform_bbox(t.get_window_extent(renderer)).x0)
        if ax.yaxis.label.get_text():
            left.append(inv.transform_bbox(ax.yaxis.label.get_window_extent(renderer)).x0)
        ck, rk = round(bb.x0, 3), round(bb.y1, 3)
        cols.setdefault(ck, []).append(min(left))
        rows.setdefault(rk, []).append(bb.y1)
        recs.append((letter, ck, rk, dx, dy))
    out = []
    for letter, ck, rk, dx, dy in recs:
        text = LABEL_STYLES[style].format(letter.upper() if style == "upper" else letter)
        x = min(cols[ck]) - pad_x_cm / W + dx / W
        y = max(rows[rk]) + pad_y_cm / H + dy / H
        out.append(fig.text(x, y, text, fontsize=size or FONT["panel"], fontweight=weight,
                            va="bottom", ha="left", color=INK))
    return out


def save_figure(fig: plt.Figure, stem, *, formats: Sequence[str] = ("pdf", "svg", "png"),
                title: str | None = None) -> list[Path]:
    """Write PDF, SVG and 400 dpi PNG with a white background and tight bounding box."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    if _active_fallback:
        print(f"[fig_style] WARNING: {stem.name} is set in {_active_fallback}, not Arial.",
              file=sys.stderr)
    common = dict(facecolor="white", bbox_inches="tight", pad_inches=EXPORT["pad_inches"])
    written = []
    for ext in formats:
        path = stem.with_suffix(f".{ext}")
        kw = dict(common)
        if ext == "png":
            kw["dpi"] = EXPORT["png_dpi"]
        if ext == "pdf" and title:
            kw["metadata"] = {"Title": title}
        fig.savefig(path, **kw)
        written.append(path)
    return written
