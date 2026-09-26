# -*- coding: utf-8 -*-
"""Constants shared by every figure script.

Nothing here may be changed casually: these values define the published
numbers.  See README.md ("Uncertainty quantification") for what they mean.
"""

from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parents[3]

#: NN-ensemble standard deviation at or below which an AIQM1 prediction is
#: called "confident" (kcal/mol).
UQ_THRESHOLD = 5.35

#: Consistency constant that puts the median absolute deviation on the same
#: scale as a standard deviation for normally distributed data.
MAD_SCALE = 1.4826

#: Full method list, in the column order used by the Figure 2 table.
METHODS_FULL = [
    "AIQM1",
    "ANI-1ccx",
    "GFN2-xTB",
    "ODM2",
    "ODM2*",
    "M08HX-D3/def2-QZVP",
    "B3LYP-D3/def2-QZVP",
    "B3LYP/6-31G*",
]

#: Methods available for the Green (RDB7) reaction files.
METHODS_GREEN = ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "ODM2*"]

#: Methods available for BH9.
METHODS_BH9 = ["AIQM1", "ANI-1ccx", "GFN2-xTB", "ODM2", "B3LYP/6-31G*"]

#: Methods available for the six GMTKN55 subsets.
METHODS_GMTKN55 = [
    "AIQM1",
    "ANI-1ccx",
    "GFN2-xTB",
    "ODM2",
    "B3LYP/6-31G*",
    "B3LYP-D3/def2-QZVP",
    "M08HX-D3/def2-QZVP",
]

#: The six GMTKN55 barrier-height subsets, in table order.
GMTKN55_SUBSETS = ["BHPERI", "BHDIV10", "INV24", "BHROT27", "PX13", "WCPT18"]

#: Box-plot palette (Figure 3).  ODM2 and ODM2* deliberately differ -- the
#: original reproduction/ script gave them the same red and they could not be
#: told apart in the Green panel.
METHOD_COLORS = {
    "AIQM1": "#5785C1",               # blue
    "ANI-1ccx": "#D97636",            # orange
    "GFN2-xTB": "#5FA05F",            # green
    "ODM2": "#C14545",                # red
    "ODM2*": "#8B4545",               # dark red
    "B3LYP/6-31G*": "#9A73B5",        # purple
    "B3LYP-D3/def2-QZVP": "#7A7A7A",  # grey
    "M08HX-D3/def2-QZVP": "#8B7355",  # brown
}

#: Density-curve palette (Figure 4).  Kept separate from METHOD_COLORS because
#: the published Figure 4 uses orange for ODM2* and red for ANI-1ccx.
DENSITY_METHOD_COLORS = {
    "AIQM1": "#5785C1",
    "ODM2*": "#D97636",
    "GFN2-xTB": "#5FA05F",
    "ANI-1ccx": "#C14545",
}

#: Methods shown in Figure 4, in legend order.
DENSITY_METHODS = ["AIQM1", "ODM2*", "GFN2-xTB", "ANI-1ccx"]

#: Reference-barrier-height bins for Figure 4 (kcal/mol).  Selection is on
#: |ref|, so the negative backward barriers fall in the lowest bins.
BARRIER_RANGES = [
    (0, 1, "0 ~ 1 (kcal/mol)"),
    (1, 20, "1 ~ 20 (kcal/mol)"),
    (20, 50, "20 ~ 50 (kcal/mol)"),
    (50, 70, "50 ~ 70 (kcal/mol)"),
    (70, 100, "70 ~ 100 (kcal/mol)"),
    (100, 203, "100 ~ 203 (kcal/mol)"),
]
