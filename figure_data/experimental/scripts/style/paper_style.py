#!/usr/bin/env python3
"""Figure style for the manuscripts covered by the paper-figures skill.

Parameters follow ``references/spec.md`` and colours follow ``references/color.md``;
the numbers in brackets are evidence IDs of the paper-writing evidence library
(``catalog/02-figure-requirements.md`` in the repository, not installed with the skill).

Requirements: Python 3.9+, matplotlib >= 3.7 (tested with 3.8) and numpy.
Install:      python3 -m pip install matplotlib numpy

Typical use::

    import paper_style as ps
    ps.apply_style()                                   # Arial; warns and falls back if missing
    # ps.apply_style(strict=True)                      # submission: stop when Arial is missing
    fig = ps.new_figure(ps.W2_CM, 12.0)                # 18.3 cm double column
    ax = ps.add_axes_cm(fig, x0=1.2, ytop=0.6, w=4.6, h=4.0)
    ax.plot(x, y, **ps.line_style(ps.METHOD))
    ps.panel_labels(fig, [(ax, "a"), ...])             # grid-aligned letters
    ps.report_text_problems(fig)                       # overlaps, small type
    ps.check_alignment(fig, row_groups=..., column_groups=...)   # 1.5 pt gate
    ps.save_figure(fig, "out/fig2_benchmark")          # PDF + SVG + PNG 400 dpi
    ps.audit_exported("out/fig2_benchmark.pdf", min_pt=6)       # glyph floor + collisions

When a project already has an approved style module (for example CatDT's
``si_style.py`` or PRIS's ``paper_figs.py``), use that module instead and copy its
parameters; this file is the default for new figures (F-13-39, F-13-40).
"""
from __future__ import annotations

import itertools
import math
import sys
from pathlib import Path
from typing import Iterable, Sequence

try:
    import matplotlib
    import matplotlib.axes
    import matplotlib.pyplot as plt
    import numpy as np
    from cycler import cycler
    from matplotlib import font_manager, patheffects
    from matplotlib.colors import LinearSegmentedColormap, to_hex, to_rgb, to_rgba
    from matplotlib.text import Text
except ImportError as exc:  # pragma: no cover - depends on the environment
    raise SystemExit(
        f"[paper_style] missing dependency: {exc.name or exc}. "
        "Install with: python3 -m pip install matplotlib numpy"
    ) from exc

# ------------------------------------------------------------------ sizes (F-13-30)
CM = 1 / 2.54                      # inches per centimetre
W1_CM, W2_CM = 8.9, 18.3           # Nature family single / double column
ACS_DOUBLE_IN = 7.0                # ACS double column (178 mm)
SA_WIDTHS_CM = (9.0, 14.4, 18.4)   # Science Advances: single, intermediate (max), double
# Deprecated: widths of the old SA guideline; 7.3 in = 18.54 cm is wider than the
# current double column (18.4 cm).  Kept only so old scripts still import.
SA_WIDTHS_IN = (3.5, 5.0, 7.3)

# ------------------------------------------------------- type sizes, pt (F-13-43)
# Values are for an 18.3 cm canvas; PRIS scaled it to about 0.83 in print.
FONT = {
    "base": 8.5,
    "label": 9.0,          # axis and colour-bar titles
    "tick": 8.0,
    "legend": 8.0,
    "legend_dense": 7.5,   # very dense multi-panel figures
    "annotation": 7.5,     # point labels, row labels, values on bars
    "floor": 7.0,          # no in-figure annotation below this on the canvas
    "inset_label": 7.0,
    "inset_tick": 6.5,
    "panel": 10.0,         # panel letters, bold
}

# ---------------------------------------------- lines, markers, bars (F-13-49/61/62/64)
LINE = {
    "axes": 0.6, "tick_width": 0.6, "tick_length": 2.5,
    "data": 1.20, "data_alpha": 0.82,
    "guide": 0.65, "guide_alpha": 0.58, "band_alpha": 0.10,
    "reference": 0.65, "inset_frame": 0.45,
    "lattice": 0.26,       # unit-cell lines in structure thumbnails (domain-plots.md §2)
}
JOURNAL_MIN_LINE = {"sa": 0.5}     # Science Advances: every line >= 0.5 pt (F-X-24)
MARKER = {
    "size": 5.3,                 # pt (line markers); scatter area = size**2
    "line_face_alpha": 0.62,     # markers sitting on a data line
    "scatter_face_alpha": 0.28,  # free scatter points (<= 0.30)
    "edge_alpha": 0.88,          # >= 0.85
    "edge_width": 0.85,          # >= 0.80
    "star_area_scale": 2.0,      # concave markers get twice the area
    "deep_factor": 0.72,         # edge colour = series colour x 0.72
}
BAR = {
    "edge_width": 0.85, "face_alpha": 0.38, "opaque_weight": 0.55,
    "area_alpha_cap": 0.82, "group_width": 0.74,
}
EXPORT = {"png_dpi": 400, "tiff_dpi": 600, "response_dpi": 300, "pad_inches": 0.02}

# --------------------------------------------------------------- colours (color.md)
# Okabe-Ito adapted identity colours (PRIS, chosen by the author on 2026-08-27).
BLUE = "#005B93"        # PRIS Set 1
SKY = "#35A7D8"         # PRIS Set 1'
VIOLET = "#9861B0"      # PRIS Set 2
RED = "#D6564C"         # PRIS Set 3, coral red
GREEN = "#0A5A3C"       # PRIS Set 4, deep bluish green
LIGHT_RED = "#E88A8E"   # PRIS PSS (continuous score)
IDENTITY = (BLUE, SKY, VIOLET, RED, GREEN, LIGHT_RED)
# Order for categories and for the default colour cycle (color.md §4): BLUE and SKY
# are not adjacent, and the red family of the default method colour comes last.
CATEGORY_ORDER = (BLUE, GREEN, VIOLET, SKY, RED, LIGHT_RED)

STEEL = "#6C7B92"       # DFT / E_hull baseline: a cool steel, not a second blue
STEEL_DARK = "#5C6B7A"
GREY = "#8A8C8E"        # controls and baseline bars
GREY_LIGHT = "#989A9D"
GREY_DARK = "#585A5C"
INK = "#1F2022"         # main text
INK_2 = "#212224"
RULE = "#323335"        # table rules
TEXT_2 = "#535557"      # secondary text
TEXT_3 = "#757779"
SLATE = "#29445C"
REF = "#B9BBBE"         # reference and guide lines
LEGEND_FRAME = "#B6B8BB"
LATTICE = "#989A9D"     # unit-cell lines in structure thumbnails
RING = "#3F007D"        # ring marking exchanged atoms
ZEBRA = ("#EEF2F5", "#F2F6F9")
MEDIAN_EDGE = "#D2D5D8"

# Role defaults for a new project; fix them once and keep them for the whole paper.
# METHOD hue is an assistant default (CatDT coral, rRDB7 red); the author did not
# name it, so a project may change it.  One accent colour only (F-13-57).
METHOD = RED            # this work
EXPERIMENT = INK        # experiment: black or dark grey
REFERENCE = BLUE        # DFT or literature values the method is compared against
BASELINE = GREY         # other methods and controls
DFT_BASELINE = STEEL    # DFT used as a competing baseline

# Colours the author has rejected (F-13-55); kept here so checks can refuse them.
REJECTED = {
    "#E08214": "amber (old PSS)", "#B08968": "brown bar", "#B39000": "mustard",
    "#CB7517": "ochre", "#97233F": "wine", "#96222F": "dark wine",
    "#8E2433": "dark wine",
    # matplotlib tab10 defaults that fall in the rejected families (F-13-55)
    "#FF7F0E": "orange/amber (matplotlib tab10)", "#8C564B": "brown (matplotlib tab10)",
    "#E377C2": "pink-magenta (matplotlib tab10)", "#BCBD22": "olive (matplotlib tab10)",
}
REJECTED_CMAPS = ("jet", "rainbow", "RdYlBu_r", "RdYlBu", "Spectral", "turbo")


# ================================================================= style setup
FALLBACK_FONTS = ("Liberation Sans", "Arimo")   # metric-compatible with Arial
_active_fallback: str | None = None             # set when apply_style fell back


def _font_names() -> set[str]:
    return {f.name for f in font_manager.fontManager.ttflist}


def arial_available() -> bool:
    return "Arial" in _font_names()


def rc_params(*, dense: bool = False, font: str = "Arial") -> dict:
    """rcParams of the house style (same values as ``paper.mplstyle``).

    ``font`` is Arial; ``apply_style`` passes a metric-compatible fallback only
    for drafts drawn where Arial is missing.
    """
    return {
        "font.family": font,
        "font.sans-serif": [font] + [f for f in ("Arial",) + FALLBACK_FONTS if f != font],
        "font.size": FONT["base"],
        "axes.labelsize": FONT["label"],
        "axes.titlesize": FONT["label"],
        "xtick.labelsize": FONT["tick"],
        "ytick.labelsize": FONT["tick"],
        "legend.fontsize": FONT["legend_dense"] if dense else FONT["legend"],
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
        "axes.prop_cycle": cycler(color=list(CATEGORY_ORDER)),   # never tab10 (F-13-55)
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
        "patch.linewidth": BAR["edge_width"],
        "figure.dpi": 150,
        "savefig.dpi": EXPORT["png_dpi"],
        "savefig.bbox": "tight",
        "savefig.pad_inches": EXPORT["pad_inches"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }


_FONT_HELP = (
    "Install Arial (Windows and macOS ship it; on Debian/Ubuntu: "
    "sudo apt install ttf-mscorefonts-installer, or fonts-liberation for the "
    "Liberation Sans fallback), then delete the matplotlib font cache "
    "(the directory printed by: python3 -c \"import matplotlib; print(matplotlib.get_cachedir())\")."
)


def apply_style(*, dense: bool = False, strict: bool = False, journal: str | None = None,
                require_arial: bool | None = None) -> str:
    """Apply the house rcParams and return the font family in use (F-13-41).

    Arial available: Arial everywhere, maths included.
    Arial missing, default: print a warning to stderr and fall back to Liberation
    Sans (same glyph widths as Arial).  Such figures are drafts: redraw them where
    Arial is installed before delivery; ``non_arial`` and ``report_text_problems``
    keep listing the text.  Never a silent fall back to DejaVu.
    Arial missing, ``strict=True`` (submission figures): stop.  The older
    ``require_arial=True`` means the same as ``strict=True``.
    ``journal="sa"`` raises every line width in ``LINE`` that is below 0.5 pt
    (inset frame, lattice lines) to 0.5 pt for Science Advances (spec.md §3); the
    change holds for the rest of the process.
    """
    global _active_fallback
    strict = bool(strict or require_arial)
    font = "Arial"
    if not arial_available():
        if strict:
            raise SystemExit("[paper_style] Arial is not available to matplotlib; submission "
                             "figures must use Arial (F-13-41). " + _FONT_HELP)
        names = _font_names()
        font = next((f for f in FALLBACK_FONTS if f in names), None)
        if font is None:
            raise SystemExit("[paper_style] neither Arial nor Liberation Sans is available to "
                             "matplotlib, so the text would fall back to DejaVu (F-13-41). "
                             + _FONT_HELP)
        print(f"[paper_style] WARNING: Arial not found; falling back to {font} (same glyph "
              "widths as Arial). These figures are drafts only: redraw them where Arial is "
              "installed and confirm with pdffonts that ArialMT is embedded before submission.",
              file=sys.stderr)
    _active_fallback = None if font == "Arial" else font
    if journal is not None:
        floor = JOURNAL_MIN_LINE.get(journal.lower())
        if floor is None:
            raise ValueError(f"unknown journal {journal!r}; known: {sorted(JOURNAL_MIN_LINE)}")
        for key, value in LINE.items():
            if key.endswith("alpha") or key == "tick_length":
                continue
            if value < floor:
                LINE[key] = floor
    plt.rcParams.update(rc_params(dense=dense, font=font))
    return font


# ============================================================= canvas and axes
def new_figure(width_cm: float, height_cm: float) -> plt.Figure:
    """A white figure of an explicit size in centimetres (F-13-30)."""
    return plt.figure(figsize=(width_cm * CM, height_cm * CM), facecolor="white")


def add_axes_cm(fig: plt.Figure, x0: float, ytop: float, w: float, h: float,
                **kwargs) -> plt.Axes:
    """Axes placed by a centimetre rectangle measured from the top-left corner.

    Layout is written out explicitly instead of relying on tight_layout, so a
    change in one panel never moves another one (F-13-30, F-13-37).
    """
    W, H = (v / CM for v in fig.get_size_inches())
    ax = fig.add_axes([x0 / W, (H - ytop - h) / H, w / W, h / H], **kwargs)
    clean_axes(ax)
    return ax


def clean_axes(ax: plt.Axes, *, xbounds: Sequence[float] | None = None,
               ybounds: Sequence[float] | None = None) -> plt.Axes:
    """Left and bottom spines only, no grid; optionally stop spines at the data range."""
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(LINE["axes"])
    if xbounds is not None:
        ax.spines["bottom"].set_bounds(*xbounds)
    if ybounds is not None:
        ax.spines["left"].set_bounds(*ybounds)
    return ax


def style_inset(ax: plt.Axes) -> plt.Axes:
    """Insets read as subordinate: thinner frame, grey ticks, one size smaller (F-13-82).

    The axes is marked as an inset, so ``small_text`` applies the inset floor
    (``FONT["inset_tick"]``) to its text instead of the 7 pt annotation floor.
    """
    ax._paper_inset = True
    clean_axes(ax)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(LINE["inset_frame"])
        ax.spines[side].set_color(TEXT_3)
    ax.tick_params(labelsize=FONT["inset_tick"], colors=TEXT_2, width=LINE["inset_frame"],
                   length=2.0)
    ax.xaxis.label.set_size(FONT["inset_label"])
    ax.yaxis.label.set_size(FONT["inset_label"])
    ax.xaxis.label.set_color(TEXT_2)
    ax.yaxis.label.set_color(TEXT_2)
    return ax


# ==================================================================== colours
def deep(color, factor: float = MARKER["deep_factor"]) -> tuple:
    """Opaque, darker edge colour of the same hue (never a white outline) (F-13-61)."""
    r, g, b = (np.asarray(to_rgb(color)) * factor).tolist()
    return (r, g, b, 1.0)


def light(color, weight: float = BAR["opaque_weight"]) -> tuple:
    """Opaque pale fill: weight x colour + (1 - weight) x white (F-13-64)."""
    rgb = weight * np.asarray(to_rgb(color)) + (1.0 - weight)
    return (*rgb.tolist(), 1.0)


def category_colors(n: int, *, roles: Iterable = ()) -> list[str]:
    """Colours for n categories that avoid the role colours already used in the figure.

    ``roles`` are the colours given to this work, references and so on (for the
    defaults: ``(METHOD, REFERENCE)``).  The red family (RED, LIGHT_RED) is dropped
    together, so a category never looks like this work or its earlier version.
    With the default roles the categories get GREEN, VIOLET, SKY; beyond that,
    distinguish categories by marker shape instead (color.md §4, F-13-57, F-13-66).
    """
    used = {to_hex(c).upper() for c in roles}
    red_family = {RED.upper(), LIGHT_RED.upper()}
    if used & red_family:
        used |= red_family
    free = [c for c in CATEGORY_ORDER if c.upper() not in used]
    if n > len(free):
        raise ValueError(f"{n} categories but only {len(free)} free identity colours "
                         f"({', '.join(free)}); use marker shapes for the rest (color.md §4)")
    return free[:n]


def _lin(c: float) -> float:
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def _gam(c: float) -> float:
    return 12.92 * c if c <= 0.0031308 else 1.055 * (c ** (1 / 2.4)) - 0.055


def _oklab_from_linear(r: float, g: float, b: float) -> tuple[float, float, float]:
    l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b) ** (1 / 3)
    m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b) ** (1 / 3)
    s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b) ** (1 / 3)
    return (0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
            1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
            0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s)


def to_oklch(color) -> tuple[float, float, float]:
    L, a, b = _oklab_from_linear(*(_lin(c) for c in to_rgb(color)))
    return L, math.hypot(a, b), math.atan2(b, a)


def from_oklch(L: float, C: float, H: float) -> str:
    a, b = C * math.cos(H), C * math.sin(H)
    l = (L + 0.3963377774 * a + 0.2158037573 * b) ** 3
    m = (L - 0.1055613458 * a - 0.0638541728 * b) ** 3
    s = (L - 0.0894841775 * a - 1.2914855480 * b) ** 3
    rgb = (+4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s,
           -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s,
           -0.0041960863 * l - 0.7034186147 * m + 1.7076147010 * s)
    return "#%02X%02X%02X" % tuple(
        max(0, min(255, round(_gam(max(0.0, min(1.0, v))) * 255))) for v in rgb)


def ramp(color=BLUE, n: int = 256, name: str | None = None) -> LinearSegmentedColormap:
    """One hue, lightness monotone from near white to dark (F-13-59).

    Same construction as PRIS ``figure_palette.ramp``: magnitude never reads as a
    rainbow, cells can be ordered by eye and in greyscale.
    """
    L1, C1, H = to_oklch(color)
    colours = []
    for i in range(n):
        t = i / (n - 1)
        L = 0.985 - t * (0.985 - max(0.34, L1 - 0.16))
        C = 0.012 + t * (max(C1, 0.11) - 0.012)
        colours.append(from_oklch(L, C, H))
    return LinearSegmentedColormap.from_list(name or f"ramp_{str(color).lstrip('#')}", colours)


def cell_text_color(norm_value: float) -> str:
    """Heat-map cell text: white on dark cells (> 0.55), ink otherwise (F-13-59)."""
    return "white" if norm_value > 0.55 else INK_2


# Machado et al. (2009) dichromat simulation matrices, severity 1, linear RGB.
_CVD = {
    "protan": np.array([[0.152286, 1.052583, -0.204868],
                        [0.114503, 0.786281, 0.099216],
                        [-0.003882, -0.048116, 1.051998]]),
    "deutan": np.array([[0.367322, 0.860646, -0.227968],
                        [0.280085, 0.672501, 0.047413],
                        [-0.011820, 0.042940, 0.968881]]),
}


def _oklab(color, vision: str = "normal") -> np.ndarray:
    lin = np.array([_lin(c) for c in to_rgb(color)])
    if vision != "normal":
        lin = np.clip(_CVD[vision] @ lin, 0.0, 1.0)
    return np.array(_oklab_from_linear(*lin))


def delta_e(c1, c2, vision: str = "normal") -> float:
    """OKLab distance x 100 under normal, protan or deutan vision."""
    return float(100 * np.linalg.norm(_oklab(c1, vision) - _oklab(c2, vision)))


def check_panel_colors(colors: dict[str, str] | Sequence[str], *,
                       normal_floor: float = 9.0, cvd_floor: float = 3.5,
                       target_normal: float = 15.0, target_cvd: float = 6.5) -> list[dict]:
    """Pairwise separation of the colours a reader must tell apart in ONE panel (F-13-56).

    Returns one row per pair; ``flag`` is True below the floors (9.0 / 3.5) and
    ``below_target`` below the stricter targets (15 / 6.5).  The author's rule is
    "好看有质感 大致能区分就行", so a pair under the target but above the floor is
    reported, not forced.  Also flags colours on the rejected list (F-13-55).
    """
    items = list(colors.items()) if isinstance(colors, dict) else [(c, c) for c in colors]
    rows = []
    for (na, ca), (nb, cb) in itertools.combinations(items, 2):
        n, p, d = (delta_e(ca, cb, v) for v in ("normal", "protan", "deutan"))
        rows.append({
            "pair": (na, nb), "normal": round(n, 1), "protan": round(p, 1),
            "deutan": round(d, 1),
            "flag": n < normal_floor or min(p, d) < cvd_floor,
            "below_target": n < target_normal or min(p, d) < target_cvd,
        })
    for name, c in items:
        key = matplotlib.colors.to_hex(c).upper()
        if key in REJECTED:
            rows.append({"pair": (name, name), "rejected": REJECTED[key], "flag": True})
    return rows


# ============================================================ artist styles
def line_style(color, *, marker: str | None = "o", secondary: bool = False,
               mix: float = 0.55) -> dict:
    """kwargs for ``ax.plot``: alpha set on line, face and edge separately (F-13-61/62).

    ``secondary=True`` draws a quieter series (training curve, raw traces): a paler
    colour of the same hue and a thinner line, still distinguishable (F-13-60).
    """
    base = light(color, mix) if secondary else to_rgba(color)
    kw = {
        "color": to_rgba(base, 1.0 if secondary else LINE["data_alpha"]),
        "lw": LINE["data"] * (0.7 if secondary else 1.0),
        "solid_capstyle": "round",
    }
    if marker:
        kw.update(marker=marker, ms=MARKER["size"] * (math.sqrt(MARKER["star_area_scale"])
                                                     if marker == "*" else 1.0),
                  mfc=to_rgba(color, MARKER["line_face_alpha"]),
                  mec=deep(color), mew=MARKER["edge_width"])
    return kw


def scatter_style(color, *, marker: str = "o", size_pt: float | None = None,
                  face_alpha: float = MARKER["scatter_face_alpha"]) -> dict:
    """kwargs for ``ax.scatter``: translucent face, darker same-hue edge (F-13-61).

    Star markers get twice the area of a circle (F-13-62).  Points are never
    rasterised (F-13-68); pass ``clip_on=False`` when points sit on the axis ends
    (F-13-36).
    """
    size = size_pt or MARKER["size"]
    area = size ** 2 * (MARKER["star_area_scale"] if marker == "*" else 1.0)
    return {
        "s": area, "marker": marker,
        "facecolors": [to_rgba(color, face_alpha)],
        "edgecolors": [to_rgba(deep(color), MARKER["edge_alpha"])],
        "linewidths": MARKER["edge_width"],
        "rasterized": False,
    }


def solid_style(color, *, marker: str = "o", size_pt: float | None = None) -> dict:
    """Solid, fully opaque markers for this work when it is set against experiment (F-13-22)."""
    size = size_pt or MARKER["size"]
    area = size ** 2 * (MARKER["star_area_scale"] if marker == "*" else 1.0)
    return {"s": area, "marker": marker, "facecolors": [to_rgba(color, 1.0)],
            "edgecolors": [deep(color)], "linewidths": MARKER["edge_width"],
            "rasterized": False}


def style_bars(bars, colors, *, opaque: bool = False, solid: bool = False,
               face_alpha: float = BAR["face_alpha"], weight: float = BAR["opaque_weight"]):
    """Same-hue opaque outline plus pale fill (F-13-64); ``solid`` for K-04 exceptions.

    opaque=False : translucent fill, alpha 0.38 (<= 0.40)
    opaque=True  : pale opaque fill, 0.55 x edge + 0.45 x white (use for overlapping bars)
    solid=True   : solid colour bar for this work against experiment (F-13-22, F-13-65);
                   fill opacity capped at 0.82 like every large colour area (F-13-64),
                   still solid, never hatched or hollow
    """
    if isinstance(colors, str) or (isinstance(colors, tuple)
                                   and all(isinstance(v, (int, float)) for v in colors)):
        colors = [colors] * len(bars)
    if len(colors) != len(bars):
        raise ValueError("one bar colour is required for every patch")
    for bar, colour in zip(bars, colors):
        bar.set_alpha(None)
        if solid:
            face = to_rgba(colour, BAR["area_alpha_cap"])
        elif opaque:
            face = light(colour, weight)
        else:
            face = to_rgba(colour, face_alpha)
        bar.set_facecolor(face)
        bar.set_edgecolor(deep(colour) if solid else to_rgba(colour, 1.0))
        bar.set_linewidth(BAR["edge_width"])
    return bars


def overlap_offsets(n: int, width: float, group_width: float = BAR["group_width"]):
    """Centres for n overlapping bars in one category: spacing < width, total <= 0.74.

    Draw with decreasing zorder so the left bar covers the right one (F-13-64).
    """
    if n == 1:
        return np.zeros(1)
    step = (group_width - width) / (n - 1)
    if step >= width:
        raise ValueError("bars would not overlap; increase width or reduce group_width")
    return np.arange(n) * step - (group_width - width) / 2


def value_labels(ax: plt.Axes, bars, texts: Sequence[str], colors, *, horizontal: bool = False,
                 offset_pt: float = 2.0, size: float | None = None) -> list[Text]:
    """Numbers at the bar end, in the bar's colour family (F-13-64, F-13-73)."""
    if isinstance(colors, str):
        colors = [colors] * len(bars)
    out = []
    for bar, text, colour in zip(bars, texts, colors):
        if horizontal:
            xy = (bar.get_x() + bar.get_width(), bar.get_y() + bar.get_height() / 2)
            kw = dict(xytext=(offset_pt, 0), ha="left", va="center")
        else:
            xy = (bar.get_x() + bar.get_width() / 2, bar.get_y() + bar.get_height())
            kw = dict(xytext=(0, offset_pt), ha="center", va="bottom")
        out.append(ax.annotate(text, xy, textcoords="offset points", color=colour,
                               fontsize=size or FONT["annotation"], **kw))
    return out


def ref_style(*, dotted: bool = False) -> dict:
    """Pale grey thin reference line (F-13-67)."""
    return {"color": REF, "lw": LINE["reference"],
            "ls": (0, (1.0, 1.6)) if dotted else (0, (2.5, 1.8)), "zorder": 1}


def dash_for_length(length_pt: float, dash: float = 2.5, gap: float = 1.8) -> tuple:
    """Stretch the gap so a dashed segment ends on a whole dash, no stub (F-13-67)."""
    k = max(1, round((length_pt - dash) / (dash + gap)))
    gap = (length_pt - dash * (k + 1)) / k
    return (0, (dash, max(gap, 0.5)))


def median_tick(ax: plt.Axes, x: float, y: float, half: float, *, vertical: bool = True):
    """White median segment with a very pale grey outline, drawn on top (F-13-67)."""
    xs, ys = ([x, x], [y - half, y + half]) if vertical else ([x - half, x + half], [y, y])
    (line,) = ax.plot(xs, ys, color="white", lw=2.0, zorder=6, solid_capstyle="butt",
                      path_effects=[patheffects.Stroke(linewidth=3.2,
                                                       foreground=to_rgba(MEDIAN_EDGE, 0.70)),
                                    patheffects.Normal()])
    return line


def direct_label(ax: plt.Axes, xy, text: str, xytext, *, color=INK, ha: str = "left",
                 va: str = "center", coords: str = "data", size: float | None = None,
                 leader: bool = True) -> Text:
    """Label a point directly, with a thin leader line back to it (F-13-72).

    The leader starts at the text edge that faces the point (left edge for
    ``ha="left"``, right edge for ``ha="right"``), so leaders of a stacked label
    column never run across the neighbouring labels.
    """
    relpos = {"left": (0.0, 0.5), "right": (1.0, 0.5)}.get(ha, (0.5, 0.5))
    arrow = (dict(arrowstyle="-", lw=0.5, color=GREY, shrinkA=1.5, shrinkB=2.5, relpos=relpos)
             if leader else None)
    return ax.annotate(text, xy, xytext=xytext, textcoords=coords, color=color, ha=ha, va=va,
                       fontsize=size or FONT["annotation"], arrowprops=arrow)


def legend(ax: plt.Axes, *args, framed: bool = False, **kwargs):
    """Frameless legend in an empty corner; light grey frame only when needed (F-13-70/71)."""
    kwargs.setdefault("loc", "upper left")
    kwargs.setdefault("fontsize", plt.rcParams["legend.fontsize"])
    leg = ax.legend(*args, frameon=framed, **kwargs)
    if framed:
        frame = leg.get_frame()
        frame.set_edgecolor(LEGEND_FRAME)
        frame.set_linewidth(0.5)
        frame.set_facecolor("white")
        frame.set_alpha(1.0)
        frame.set_boxstyle("square", pad=0.3)
    return leg


# ================================================================ panel letters
LABEL_STYLES = {"lower": "{}", "upper": "{}", "paren": "({})"}


def panel_labels(fig: plt.Figure, items, *, style: str = "lower", size: float | None = None,
                 weight: str = "bold", pad_x_cm: float = 0.24, pad_y_cm: float = 0.14) -> list[Text]:
    """Grid-aligned panel letters, measured from what is drawn (F-13-32, F-13-33).

    items: [(ax, "a"), ...] or [(ax, "a", (dx_cm, dy_cm)), ...].
    Axes whose left edges coincide share one x: the left-most y-axis decoration in
    that column minus ``pad_x_cm``.  Axes whose top edges coincide share one y: the
    row top plus ``pad_y_cm``.  Letters therefore stay aligned when type sizes change.
    style: "lower" (Nature family, default), "upper" (Science Advances guideline),
    "paren" (ACS "(a)").  Follow the target journal skill.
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


ILLUSTRATIVE_GID = "illustrative-mark"


def illustrative_mark(target, tag: str = "Dn", *, x: float = 0.995,
                      y: float = 0.004) -> Text:
    """Conspicuous mark for placeholder or example data (F-13-18). Remove only with the data.

    ``target`` is an Axes: a diagonal watermark across that panel, larger than the
    axis titles; mark every panel that uses example data once, with the data item
    it waits for as ``tag`` (for example "D3").
    ``target`` is a Figure: one line in the canvas corner at axis-title size, for a
    preview in which every panel is illustrative.
    The mark is excluded from the text-overlap check; it is meant to sit on data.
    """
    text = f"Illustrative data – to be replaced ({tag})"
    if isinstance(target, matplotlib.axes.Axes):
        return target.text(0.5, 0.5, text.replace(" – ", " –\n", 1), transform=target.transAxes,
                           ha="center", va="center", multialignment="center",
                           rotation=28, rotation_mode="anchor",
                           fontsize=FONT["label"] + 1, color=to_rgba(TEXT_3, 0.55),
                           zorder=20, gid=ILLUSTRATIVE_GID, clip_on=False)
    return target.text(x, y, text, ha="right", va="bottom", fontsize=FONT["label"],
                       color=TEXT_2, style="italic", gid=ILLUSTRATIVE_GID)


# ================================================================ domain helper
def free_energy_profile(ax: plt.Axes, dG: Sequence[float], Ea: Sequence[float | None], *,
                        color, g0: float = 0.0, plateau: float = 0.56, label: str | None = None,
                        lw: float | None = None) -> np.ndarray:
    """Free-energy diagram from step free-energy changes and step barriers (F-13-88).

    One plateau per intermediate; every step with a barrier gets a smooth arc
    peaking at G_i + Ea; a step without a barrier is a dashed connector.  The chain
    is built from dG and Ea of each step, never from absolute energies.  Use the
    project's own energy-diagram module when one exists (F-13-40).
    Returns the plateau energies.
    """
    if len(Ea) != len(dG):
        raise ValueError("one barrier (or None) per step is required")
    G = np.concatenate([[g0], g0 + np.cumsum(dG)])
    lw = lw or LINE["data"] + 0.3
    half = plateau / 2
    for i, g in enumerate(G):
        ax.plot([i - half, i + half], [g, g], color=color, lw=lw, solid_capstyle="butt",
                label=label if i == 0 else None, zorder=3)
    for i, (d, ea) in enumerate(zip(dG, Ea)):
        x0, x1 = i + half, i + 1 - half
        y0, y1 = G[i], G[i + 1]
        if ea is None or ea <= max(0.0, d) + 1e-9:
            ax.plot([x0, x1], [y0, y1], color=color, lw=LINE["guide"] + 0.15,
                    ls=(0, (2.5, 1.8)), zorder=2)
            continue
        ys = y0 + ea                       # transition-state energy
        yc = ys + math.sqrt(max((ys - y0) * (ys - y1), 0.0))   # Bezier control height
        t = np.linspace(0, 1, 60)
        xc = (x0 + x1) / 2
        bx = (1 - t) ** 2 * x0 + 2 * t * (1 - t) * xc + t ** 2 * x1
        by = (1 - t) ** 2 * y0 + 2 * t * (1 - t) * yc + t ** 2 * y1
        ax.plot(bx, by, color=color, lw=LINE["guide"] + 0.25, zorder=2)
    return G


# ============================================================== quality checks
def _visible_texts(fig: plt.Figure) -> list[Text]:
    """Text that is actually drawn, including only tick labels inside the view limits."""
    fig.canvas.draw()
    all_tick_labels, drawn_tick_labels = set(), set()
    # fig.axes misses inset axes created with ax.inset_axes, so search the artist tree
    for ax in fig.findobj(matplotlib.axes.Axes):
        for axis in (ax.xaxis, ax.yaxis):
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                all_tick_labels.update({id(tick.label1), id(tick.label2)})
            for tick in axis._update_ticks():          # the ticks matplotlib will draw
                drawn_tick_labels.update({id(tick.label1), id(tick.label2)})
    out = []
    for t in fig.findobj(Text):
        if t.figure is not fig or not t.get_visible() or not t.get_text().strip():
            continue
        if t.get_alpha() == 0:
            continue
        if id(t) in all_tick_labels and id(t) not in drawn_tick_labels:
            continue
        out.append(t)
    return out


def _text_polygon(t: Text, renderer, pad: float) -> np.ndarray:
    """Corners of the (possibly rotated) text box in display units, padded by ``pad``."""
    actual = t.get_window_extent(renderer)
    rot = t.get_rotation() % 360
    if min(abs(rot - k) for k in (0, 90, 180, 270, 360)) < 1e-6:
        bb = actual.padded(pad)
        return np.array([[bb.x0, bb.y0], [bb.x1, bb.y0], [bb.x1, bb.y1], [bb.x0, bb.y1]])
    t.set_rotation(0)
    flat = t.get_window_extent(renderer)
    t.set_rotation(rot)
    w, h = flat.width + 2 * pad, flat.height + 2 * pad
    th = math.radians(rot)
    rotm = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    corners = np.array([[0, 0], [w, 0], [w, h], [0, h]]) @ rotm.T
    corners -= corners.min(axis=0)                    # place like the drawn box
    return corners + np.array([actual.x0 - pad, actual.y0 - pad])


def _polygons_overlap(p: np.ndarray, q: np.ndarray) -> bool:
    """Separating-axis test for two convex quadrilaterals."""
    for poly in (p, q):
        for i in range(len(poly)):
            edge = poly[(i + 1) % len(poly)] - poly[i]
            normal = np.array([-edge[1], edge[0]])
            a, b = p @ normal, q @ normal
            if a.max() <= b.min() or b.max() <= a.min():
                return False
    return True


def text_overlaps(fig: plt.Figure, *, clearance_pt: float = 1.0) -> list[tuple[str, str]]:
    """Pairs of text artists closer than ``clearance_pt`` (F-13-74); rotated text is exact.

    Text against lines and markers is checked on the exported PDF with
    ``audit_exported`` (``audit_figure_collisions.py`` in this folder).  The example-data
    watermark of ``illustrative_mark`` is skipped.
    """
    texts = _visible_texts(fig)
    renderer = fig.canvas.get_renderer()
    pad = clearance_pt * fig.dpi / 72 / 2
    polys = []
    for t in texts:
        if t.get_gid() == ILLUSTRATIVE_GID:          # the example-data watermark overlays data
            continue
        bb = t.get_window_extent(renderer)
        if bb.width <= 0 or bb.height <= 0:
            continue
        polys.append((t, _text_polygon(t, renderer, pad)))
    bad = []
    for (ta, a), (tb, b) in itertools.combinations(polys, 2):
        if _polygons_overlap(a, b):
            bad.append((ta.get_text(), tb.get_text()))
    return bad


def text_outside(fig: plt.Figure) -> list[str]:
    """Text that would be cut by the canvas edge (F-13-36)."""
    texts = _visible_texts(fig)
    renderer = fig.canvas.get_renderer()
    fb = fig.bbox
    out = []
    for t in texts:
        bb = t.get_window_extent(renderer)
        if not (fb.x0 - 0.5 <= bb.x0 and bb.x1 <= fb.x1 + 0.5
                and fb.y0 - 0.5 <= bb.y0 and bb.y1 <= fb.y1 + 0.5):
            out.append(t.get_text())
    return out


def _inset_text_ids(fig: plt.Figure) -> set[int]:
    """Text drawn in insets: axes styled by ``style_inset`` or created with ``ax.inset_axes``.

    Tick labels carry no ``.axes``, so the texts are collected from each inset's
    artist tree.
    """
    ids: set[int] = set()
    for ax in fig.findobj(matplotlib.axes.Axes):
        if getattr(ax, "_paper_inset", False) or ax not in fig.axes:
            ids.update(id(t) for t in ax.findobj(Text))
    return ids


def small_text(fig: plt.Figure, floor: float | None = None,
               inset_floor: float | None = None) -> list[tuple[str, float]]:
    """Text set below the floors (spec.md §2): 7 pt for annotations, 6.5 pt inside insets.

    Defaults are read from ``FONT`` at call time (``FONT["floor"]`` and
    ``FONT["inset_tick"]``), so journal overrides of ``FONT`` apply.  The inset floor
    never exceeds the general floor.  Mathtext sub/superscripts: use audit_pdf_text.py.
    """
    floor = FONT["floor"] if floor is None else floor
    inset_floor = FONT["inset_tick"] if inset_floor is None else inset_floor
    inset_floor = min(inset_floor, floor)
    texts = _visible_texts(fig)
    inset_ids = _inset_text_ids(fig)
    out = []
    for t in texts:
        limit = inset_floor if id(t) in inset_ids else floor
        if t.get_fontsize() < limit:
            out.append((t.get_text(), t.get_fontsize()))
    return out


def non_arial(fig: plt.Figure) -> list[tuple[str, str]]:
    """Text whose resolved font is not Arial (F-13-41)."""
    out = []
    for t in _visible_texts(fig):
        path = font_manager.findfont(t.get_fontproperties(), fallback_to_default=False)
        name = font_manager.get_font(path).family_name
        if name != "Arial":
            out.append((t.get_text(), name))
    return out


def bold_text(fig: plt.Figure, allowed: Iterable[str] = ()) -> list[str]:
    """Bold text other than panel letters (F-13-46)."""
    allowed = {a.lower() for a in allowed}
    out = []
    for t in _visible_texts(fig):
        w = t.get_fontweight()
        key = t.get_text().strip().strip("()").lower()     # "a", "(a)" and "A" all count
        if (w == "bold" or (isinstance(w, (int, float)) and w >= 600)) and key not in allowed:
            out.append(t.get_text())
    return out


def titles(fig: plt.Figure) -> list[str]:
    """Axes titles or a suptitle, both forbidden (F-13-47)."""
    found = [ax.get_title(loc) for ax in fig.axes for loc in ("left", "center", "right")
             if ax.get_title(loc)]
    if getattr(fig, "_suptitle", None) is not None and fig._suptitle.get_text():
        found.append(fig._suptitle.get_text())
    return found


def report_text_problems(fig: plt.Figure, *, panel_letters: Iterable[str] = (),
                         floor: float | None = None, inset_floor: float | None = None) -> dict:
    """Run the in-memory checks and print a short report; returns the findings.

    ``floor``: annotations and all other text (default ``FONT["floor"]``, 7 pt);
    ``inset_floor``: text inside insets (default ``FONT["inset_tick"]``, 6.5 pt).
    """
    found = {
        "overlaps": text_overlaps(fig),
        "outside_canvas": text_outside(fig),
        "below_floor": small_text(fig, floor, inset_floor),
        "non_arial": non_arial(fig),
        "bold_besides_letters": bold_text(fig, panel_letters),
        "titles": titles(fig),
    }
    for key, rows in found.items():
        status = "ok" if not rows else f"{len(rows)} problem(s)"
        print(f"[paper_style] {key}: {status}")
        for row in rows[:12]:
            print(f"    {row}")
    if _active_fallback:
        print(f"[paper_style] drawn in {_active_fallback} because Arial is missing: "
              "draft only, redraw with Arial before delivery (F-13-41)")
    return found


# ===================================================================== export
def _warn_if_fallback(name: str) -> None:
    if _active_fallback:
        print(f"[paper_style] WARNING: {name} is set in {_active_fallback}, not Arial; "
              "do not submit it (F-13-41).", file=sys.stderr)


def save_figure(fig: plt.Figure, stem, *, formats: Sequence[str] = ("pdf", "svg", "png"),
                png_dpi: int = EXPORT["png_dpi"], tiff: bool = False,
                title: str | None = None) -> list[Path]:
    """Single-page vector PDF (TrueType), editable SVG, PNG 400 dpi, optional TIFF 600 dpi.

    White background, bbox tight with 0.02 in padding (F-13-101).  Name the stem by
    display number, e.g. ``fig2_benchmark`` or ``figS7_ablation`` (F-13-25).
    """
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    _warn_if_fallback(stem.name)
    common = dict(facecolor="white", bbox_inches="tight", pad_inches=EXPORT["pad_inches"])
    written = []
    for ext in formats:
        path = stem.with_suffix(f".{ext}")
        kw = dict(common)
        if ext == "png":
            kw["dpi"] = png_dpi
        if ext == "pdf" and title:
            kw["metadata"] = {"Title": title}
        fig.savefig(path, **kw)
        written.append(path)
    if tiff:
        path = stem.with_suffix(".tiff")
        fig.savefig(path, dpi=EXPORT["tiff_dpi"], pil_kwargs={"compression": "tiff_lzw"}, **common)
        written.append(path)
    return written


def save_response_png(fig: plt.Figure, path, dpi: int = EXPORT["response_dpi"]) -> Path:
    """PNG for a response letter, same drawing as the SI figure (F-13-107)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    _warn_if_fallback(path.name)
    fig.savefig(path, dpi=dpi, facecolor="white", bbox_inches="tight",
                pad_inches=EXPORT["pad_inches"])
    return path


# ======================================================== gates and audits
SCRIPTS_DIR = Path(__file__).resolve().parent


def check_alignment(fig: plt.Figure, **kwargs) -> dict:
    """1.5 pt panel-alignment gate, run after the last layout change and before export.

    Wraps ``require_matplotlib_panel_alignment`` from ``audit_panel_alignment.py`` in
    this folder; keyword arguments pass through (``axes``, ``panel_ids``,
    ``row_groups``, ``column_groups``, ``exclude_axes``, ``exemptions``, ``json_out``,
    ``overlay_svg``, ``tolerance_pt``, ``require_panel_labels``, ``strict``).  Letters
    drawn by ``panel_labels`` are recognised, so ``require_panel_labels=True`` also
    checks that they share a column x and a row y.  A failing layout raises
    ``PanelAlignmentError`` (qa-checklist.md §2).
    """
    if str(SCRIPTS_DIR) not in sys.path:
        sys.path.insert(0, str(SCRIPTS_DIR))
    from audit_panel_alignment import require_matplotlib_panel_alignment
    return require_matplotlib_panel_alignment(fig, **kwargs)


def audit_exported(pdf, *, min_pt: float = 6.0, overlay: bool = True, strict: bool = False,
                   quiet: bool = False) -> dict:
    """Run the PDF glyph-size audit and the rendered collision audit on an exported PDF.

    ``min_pt`` is the print floor divided by the print scale (spec.md §2): the user
    default floor is 6 pt at final size, so 6 at 1:1; 5 at 1:1 for Nature; 6.5 for the
    23.2 cm canvas scaled to 180 mm for Nature Research journals (spec.md §13).  Writes
    ``<stem>.collision-audit.json`` (and a QA-only ``<stem>.collision-audit.pdf`` when
    ``overlay``).  Returns the exit codes: 0 pass, 1 fix before delivery, 2 not
    auditable (for example PyMuPDF missing: python3 -m pip install PyMuPDF).
    """
    import subprocess
    pdf = Path(pdf)
    collision_cmd = [sys.executable, str(SCRIPTS_DIR / "audit_figure_collisions.py"), str(pdf),
                     "--json-out", str(pdf.with_suffix(".collision-audit.json"))]
    if overlay:
        collision_cmd += ["--overlay-pdf", str(pdf.with_suffix(".collision-audit.pdf"))]
    if strict:
        collision_cmd.append("--strict")
    commands = {
        "pdf_text": [sys.executable, str(SCRIPTS_DIR / "audit_pdf_text.py"), str(pdf), "--min-pt", str(min_pt)],
        "collisions": collision_cmd,
    }
    results = {}
    for name, cmd in commands.items():
        run = subprocess.run(cmd, capture_output=True, text=True)
        results[name] = run.returncode
        if not quiet:
            lines = [line for line in (run.stdout + run.stderr).splitlines()
                     if line.startswith(("[FAIL]", "[WARN]", "verdict", "error", "  - stream", "minimum found"))]
            print(f"[paper_style] {name}: exit {run.returncode}")
            for line in lines[:20]:
                print(f"    {line}")
    return results


__all__ = [name for name in dir() if not name.startswith("_")]
