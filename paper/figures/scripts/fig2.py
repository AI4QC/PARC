"""Fig. 2 | Fine-tuning UMA on coupled-cluster energies gives coupled-cluster-quality barriers.

Core conclusion: the fine-tuned potential predicts barriers within 0.84 kcal/mol of CCSD(T)-F12a, uniformly across
reliability tiers, and what remains of the error sits in the transition-state energy.
Panels: a parity plots; b MAE of all methods; c MAE by reliability tier; d R/TS/P energy errors.
All panels use measured values only.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm

from common import C, LABEL, ROOT, SRC, TABLES, TIER, TIERS, WIDTH, dump, fig_label, merged, save

D = merged()
fig = plt.figure(figsize=(WIDTH, WIDTH * 0.98))
fig_label(fig, "a", 0.005, 0.992)
fig_label(fig, "b", 0.005, 0.672), fig_label(fig, "c", 0.575, 0.672)
fig_label(fig, "d", 0.005, 0.318), fig_label(fig, "e", 0.665, 0.318)

# ------------------------------------------------------------------ a: parity plots
lo, hi = 0, 200
src = {"ref_forward": D.ref_f}
for i, k in enumerate(["UniMol2", "UMA-pre", "UMA-FT"]):
    ax = fig.add_axes([0.07 + i * 0.30, 0.735, 0.235, 0.235])
    pred = D.ref_f + D[f"{k}_f"]
    src[f"pred_{k}"] = pred
    cmap = LinearSegmentedColormap.from_list("m", ["#EFEFEF", C[k] if k != "UMA-pre" else "#D9796F"])
    ax.hexbin(D.ref_f, pred, gridsize=55, extent=(lo, hi, lo, hi), cmap=cmap, norm=LogNorm(vmin=1, vmax=40),
              mincnt=1, linewidths=0, rasterized=True)
    ax.plot([lo, hi], [lo, hi], color="#333333", lw=0.5, zorder=3)
    slope, icpt = np.polyfit(D.ref_f, pred, 1)
    if k == "UniMol2":
        xs = np.array([lo, hi])
        ax.plot(xs, slope * xs + icpt, color=C[k], lw=0.9, ls=(0, (4, 2)), zorder=4)
    e = D[f"{k}_f"]
    ax.text(0.04, 0.97, f"{LABEL[k]}\nMAE {e.abs().mean():.2f}\nRMSE {np.sqrt((e ** 2).mean()):.2f}\nslope {slope:.3f}",
            transform=ax.transAxes, va="top", fontsize=6.3, linespacing=1.25)
    ax.set_xlim(lo, hi), ax.set_ylim(lo, hi), ax.set_aspect("equal")
    ax.set_xticks([0, 50, 100, 150, 200]), ax.set_yticks([0, 50, 100, 150, 200])
    ax.set_xlabel("CCSD(T)-F12a forward barrier (kcal mol$^{-1}$)")
    if i == 0:
        ax.set_ylabel("Predicted barrier (kcal mol$^{-1}$)")
        ax.text(0.97, 0.05, "n = 1,192 test reactions", transform=ax.transAxes, ha="right", fontsize=6)
    else:
        ax.set_yticklabels([])
    if i == 2:
        cax = fig.add_axes([0.925, 0.77, 0.01, 0.15])
        cmg = LinearSegmentedColormap.from_list("g", ["#EFEFEF", "#444444"])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=LogNorm(1, 40), cmap=cmg), cax=cax)
        cb.set_label("reactions per bin", fontsize=6), cb.ax.tick_params(labelsize=6, length=1.5)
        cb.outline.set_linewidth(0.4)
dump("fig2a", pd.DataFrame(src), "real")

# ------------------------------------------------------------------ b: MAE of all methods
ax = fig.add_axes([0.20, 0.405, 0.30, 0.235])
of = pd.read_csv(TABLES / "overall_forward.csv", index_col=0)
ob = pd.read_csv(TABLES / "overall_backward.csv", index_col=0)
methods = ["UMA-FT", "UMA-pre", "UMA-Eonly", "UniMol2", "GFN2-xTB", "AIQM1", "ODM2", "ANI-1ccx"]
rows = [(LABEL[k], of.loc[f"{k}_f", "MAE"], of.loc[f"{k}_f", "CI_lo"], of.loc[f"{k}_f", "CI_hi"],
         *((ob.loc[f"{k}_b", "MAE"], ob.loc[f"{k}_b", "CI_lo"], ob.loc[f"{k}_b", "CI_hi"])
           if f"{k}_b" in ob.index else (np.nan,) * 3), C[k]) for k in methods]
T = pd.DataFrame(rows, columns=["method", "fwd", "fwd_lo", "fwd_hi", "bwd", "bwd_lo", "bwd_hi", "col"]).sort_values("fwd", ascending=False)
y = np.arange(len(T))
for yi, r in zip(y, T.itertuples()):
    ax.errorbar(r.fwd, yi + 0.13, xerr=[[r.fwd - r.fwd_lo], [r.fwd_hi - r.fwd]], fmt="o", ms=3.4, color=r.col,
                elinewidth=0.7, capsize=1.3)
    if not np.isnan(r.bwd):
        ax.errorbar(r.bwd, yi - 0.13, xerr=[[r.bwd - r.bwd_lo], [r.bwd_hi - r.bwd]], fmt="o", ms=3.4, mfc="white",
                    mec=r.col, ecolor=r.col, elinewidth=0.7, capsize=1.3)
ax.axvline(1, color="#777777", lw=0.6, ls=":")
ax.text(1.06, len(T) - 0.5, "chemical accuracy", fontsize=6, color="#666666", va="bottom")
ax.set_xscale("log"), ax.set_xlim(0.5, 25)
ax.set_xticks([0.5, 1, 2, 5, 10, 20]), ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20"])
ax.set_yticks(y), ax.set_yticklabels(T.method)
ax.set_ylim(-0.7, len(T) + 0.3)
ax.set_xlabel("MAE against CCSD(T)-F12a (kcal mol$^{-1}$)")
ax.plot([], [], "o", ms=3.4, color="#555555", label="forward")
ax.plot([], [], "o", ms=3.4, mfc="white", mec="#555555", label="backward")
ax.legend(loc="upper right", fontsize=6, handletextpad=0.1, labelspacing=0.2, bbox_to_anchor=(1.02, 0.88))
T.drop(columns="col").assign(data_status="real").to_csv(SRC / "fig2b.csv", index=False)

# ------------------------------------------------------------------ c: MAE by reliability tier
ax = fig.add_axes([0.655, 0.405, 0.25, 0.235])
bc = pd.read_csv(TABLES / "by_class_forward.csv", index_col=0).loc[TIERS]
x = np.arange(3)
for k in ["ANI-1ccx", "ODM2", "AIQM1", "GFN2-xTB", "UniMol2"]:
    ax.plot(x, bc[f"{k}_f"], color=C[k], lw=0.8, marker="o", ms=2.2, alpha=0.55)
    ypos = {"ANI-1ccx": 20.5, "ODM2": 15.6, "AIQM1": 12.0, "UniMol2": 9.6, "GFN2-xTB": 7.4}[k]
    ax.text(2.08, ypos, LABEL[k], color=C[k], fontsize=6, va="center", alpha=0.9)
for k in ["UMA-pre", "UMA-FT"]:
    ax.plot(x, bc[f"{k}_f"], color=C[k], lw=1.4, marker="o", ms=3.4, zorder=5)
    for xi, v in zip(x, bc[f"{k}_f"]):
        ax.text(xi, v * (1.13 if k == "UMA-pre" else 0.87), f"{v:.2f}", ha="center",
                va="bottom" if k == "UMA-pre" else "top", fontsize=6, color=C[k] if k == "UMA-FT" else "#C2675E")
    ax.text(2.08, bc[f"{k}_f"].iloc[-1], LABEL[k], color=C[k] if k == "UMA-FT" else "#C2675E", fontsize=6,
            va="center", fontweight="bold")
ax.axhline(1, color="#777777", lw=0.6, ls=":")
ax.set_yscale("log"), ax.set_ylim(0.5, 30), ax.set_xlim(-0.25, 2.05)
ax.set_yticks([0.5, 1, 2, 5, 10, 20]), ax.set_yticklabels(["0.5", "1", "2", "5", "10", "20"])
ax.set_xticks(x), ax.set_xticklabels([f"{t}\nn = {int(bc.loc[t, 'N'])}" for t in TIERS])
for lab, t in zip(ax.get_xticklabels(), TIERS):
    lab.set_color(TIER[t])
ax.set_ylabel("Forward-barrier MAE (kcal mol$^{-1}$)")
ax.set_xlabel("Reliability tier of the reference value")
dump("fig2c", bc[[c for c in bc.columns if c != "UMA-Eonly_f"]].reset_index(), "real")

# ------------------------------------------------------------------ d (left): fine-tuning progress
ax = fig.add_axes([0.075, 0.065, 0.20, 0.215])
d5 = pd.read_csv(ROOT / "calculations/d5_d6_analysis/d5_finetuning_summary.csv")
xi = np.arange(len(d5))
ax.plot(xi, d5.forward_MAE, color=C["UMA-FT"], marker="o", ms=3.4, lw=1.2, label="forward")
ax.plot(xi, d5.backward_MAE, color=C["UMA-FT"], marker="o", ms=3.4, mfc="white", lw=1.2, ls=(0, (4, 2)), label="backward")
for x, v in zip(xi, d5.forward_MAE):
    ax.text(x, v * (0.72 if x == xi[-1] else 1.25), f"{v:.2f}", ha="center",
            va="top" if x == xi[-1] else "bottom", fontsize=6, color=C["UMA-FT"])
ax.axhline(1.896587157945418, color=C["UMA-pre"], lw=0.8, ls=":")
ax.text(-0.3, 2.05, "pretrained, 1.90", fontsize=6, color="#C2675E", va="bottom")
ax.set_yscale("log"), ax.set_ylim(0.5, 13)
ax.set_yticks([0.5, 1, 2, 5, 10]), ax.set_yticklabels(["0.5", "1", "2", "5", "10"])
ax.set_xticks(xi), ax.set_xticklabels(["4k", "8k", "12k", "final"], fontsize=6)
ax.set_xlim(-0.35, len(d5) - 0.65)
ax.set_xlabel("Training step"), ax.set_ylabel("Validation barrier\nMAE (kcal mol$^{-1}$)")
ax.set_title("fine-tuning progress", fontsize=6.5, pad=3)
ax.legend(loc="lower left", fontsize=6, labelspacing=0.2, handlelength=1.5)
dump("fig2d_left", d5, "real")

# ------------------------------------------------------------------ d (right): R / TS / P energy errors
ax = fig.add_axes([0.44, 0.065, 0.185, 0.215])
dec = pd.read_csv(TABLES / "energy_error_decomposition.csv", index_col=0).loc[["UMA-pre", "UMA-Eonly", "UMA-FT"]]
w = 0.27
ALPHA = {"R": 0.34, "TS": 1.0, "P": 0.34}
HATCH = {"R": None, "TS": None, "P": "///"}
for j, sp in enumerate(["R", "TS", "P"]):
    for i, (k, v) in enumerate(zip(dec.index, dec[f"detr_MAE_{sp}"].values)):
        ax.bar(i + (j - 1) * w, v, w * 0.9, color=C[k], alpha=ALPHA[sp], ec="white", lw=0.3, hatch=HATCH[sp])
        ax.text(i + (j - 1) * w, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=5.8, color="#333333", rotation=90)
from matplotlib.patches import Patch
handles = [Patch(facecolor="#7A7A7A", alpha=ALPHA[sp], hatch=HATCH[sp], ec="white", lw=0.3, label=sp) for sp in ["R", "TS", "P"]]
ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=6,
          handlelength=0.9, handleheight=0.8, columnspacing=0.9, handletextpad=0.35, borderaxespad=0.15)
ax.set_xticks(range(3)), ax.set_xticklabels(["pre-\ntrained", "first\nFT run", "final\nmodel"], fontsize=6)
ax.tick_params(axis="x", length=0, pad=3)
ax.set_xlim(-0.6, 2.6), ax.set_ylim(0, 2.6)
ax.set_ylabel("Energy MAE, composition-\ndetrended (kcal mol$^{-1}$)")
dump("fig2d_right", dec[["detr_MAE_R", "detr_MAE_TS", "detr_MAE_P", "corr_R_TS"]].reset_index().rename(columns={"index": "model"}), "real")

# ------------------------------------------------------------------ e: MAE against barrier range
ax = fig.add_axes([0.745, 0.105, 0.240, 0.175])
bb = pd.read_csv(TABLES / "by_barrier_bin_forward.csv")
blab = ["0–40", "40–60", "60–80", "80–100", "100–120", "120–200"]
xb = np.arange(len(bb))
for k in ["UniMol2", "UMA-pre", "UMA-FT"]:
    ax.plot(xb, bb[f"{k}_f"], color=C[k], marker="o", ms=3,
            lw=1.5 if k == "UMA-FT" else 1.0, label=LABEL[k], zorder=5 if k == "UMA-FT" else 3)
ax.axhline(1, color="#777777", lw=0.6, ls=":")
ax.annotate(f"{bb['UniMol2_f'].iloc[0]:.1f}", (0, bb["UniMol2_f"].iloc[0]), xytext=(2, 3),
            textcoords="offset points", fontsize=6, color=C["UniMol2"])
ax.annotate(f"{bb['UniMol2_f'].iloc[-1]:.1f}", (len(bb) - 1, bb["UniMol2_f"].iloc[-1]), xytext=(-2, 4),
            textcoords="offset points", fontsize=6, color=C["UniMol2"], ha="right")
ax.set_yscale("log"), ax.set_ylim(0.5, 40)
ax.set_yticks([0.5, 1, 2, 5, 10, 20]), ax.set_yticklabels(["0.5", "1", "2", "5", "10", "20"])
ax.set_xticks(xb), ax.set_xticklabels(blab, rotation=45, ha="right", fontsize=6)
ax.set_xlim(-0.35, len(bb) - 0.65)
ax.set_xlabel("Reference barrier (kcal mol$^{-1}$)", labelpad=1)
ax.set_ylabel("Forward-barrier MAE (kcal mol$^{-1}$)")
ax.legend(loc="upper center", fontsize=6, labelspacing=0.2, handlelength=1.5, bbox_to_anchor=(0.52, 1.03))
dump("fig2e", bb[["bin", "N", "UniMol2_f", "UMA-pre_f", "UMA-FT_f"]], "real")

save(fig, "Fig2")
print("Fig2 written")
