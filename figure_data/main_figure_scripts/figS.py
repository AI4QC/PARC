"""Supporting figures S1-S3 (all from measured data) and the TOC graphic."""
import itertools

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

from common import C, FIGDIR, LABEL, ROOT, TABLES, TIER, TIERS, WIDTH, dump, corner_labels, fullkey, merged, save

D, F = merged(), fullkey()

# ------------------------------------------------------------------ Figure S1: fast methods by reliability tier
fig, axes = plt.subplots(1, 4, figsize=(WIDTH, 2.3), sharey=True)
fig.subplots_adjust(left=0.10, right=0.99, bottom=0.2, top=0.9, wspace=0.08)
for ax, m in zip(axes, ["AIQM1", "ODM2", "GFN2-xTB", "ANI-1ccx"]):
    data = [F.loc[F["cat"] == t, m].values for t in TIERS]
    vp = ax.violinplot(data, positions=range(3), widths=0.8, showextrema=False)
    for b, t in zip(vp["bodies"], TIERS):
        b.set_facecolor(TIER[t]), b.set_alpha(0.35), b.set_edgecolor(TIER[t]), b.set_linewidth(0.6)
    ax.boxplot(data, positions=range(3), widths=0.16, showfliers=False, patch_artist=True, medianprops=dict(color="#222222", lw=0.8),
               boxprops=dict(fc="white", ec="#444444", lw=0.5), whiskerprops=dict(color="#444444", lw=0.5), capprops=dict(lw=0))
    for i, d in enumerate(data):
        ax.text(i, 72, f"MAE {np.abs(d).mean():.1f}", ha="center", fontsize=6, color=TIER[TIERS[i]])
    ax.axhline(0, color="#777777", lw=0.5, ls=":")
    ax.set_title(LABEL[m], fontsize=7, pad=3), ax.set_xticks(range(3)), ax.set_xticklabels(TIERS, fontsize=6), ax.set_ylim(-80, 80)
axes[0].set_ylabel("Signed error in forward barrier\n(kcal mol$^{-1}$)")
axes[0].text(0.02, 0.03, "forward barriers, n = 5,984 / 4,510 / 1,422", transform=axes[0].transAxes, fontsize=6)
dump("figS1", F[["rxn", "cat", "AIQM1", "ODM2", "GFN2-xTB", "ANI-1ccx"]], "real")
save(fig, "FigS1", tiff=False)

# ------------------------------------------------------------------ Figure S2: MAE vs barrier height and size
fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.5))
fig.subplots_adjust(left=0.105, right=0.99, bottom=0.2, top=0.84, wspace=0.24)
bb = pd.read_csv(TABLES / "by_barrier_bin_forward.csv")
hh = pd.read_csv(TABLES / "by_heavy_atoms_forward.csv")
hh = hh.copy()  # Retain every size bin; sample counts are shown.
for ax, T, xl, xt in [(axes[0], bb, "Forward barrier (kcal mol$^{-1}$)", [("≥120" if "inf" in b else b.strip("(]").replace(", ", "–")) for b in bb["bin"]]),
                      (axes[1], hh, "Number of heavy atoms", hh.heavy.astype(str).tolist())]:
    x = np.arange(len(T))
    for k in ["UniMol2", "GFN2-xTB", "AIQM1", "UMA-pre", "UMA-FT"]:
        ax.plot(x, T[f"{k}_f"], color=C[k], marker="o", ms=3, lw=1.4 if k == "UMA-FT" else 1.0, label=LABEL[k])
    ax.set_xticks(x), ax.set_xticklabels([f"{a}\nn = {n}" for a, n in zip(xt, T.N)], fontsize=6)
    ax.set_yscale("log"), ax.set_ylim(0.1, 30), ax.set_yticks([0.1, 0.5, 1, 2, 5, 10, 20]), ax.set_yticklabels(["0.1", "0.5", "1", "2", "5", "10", "20"])
    ax.axhline(1, color="#777777", lw=0.6, ls=":"), ax.set_xlabel(xl)
axes[0].set_ylabel("Forward-barrier MAE (kcal mol$^{-1}$)")
h, l = axes[1].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=5, fontsize=6, bbox_to_anchor=(0.53, 1.0), columnspacing=1.2)
corner_labels(fig, axes, "ab")
dump("figS5a", bb, "real"), dump("figS5b", hh, "real")
save(fig, "FigS5", tiff=False)

# ------------------------------------------------------------------ Figure S3: error in E(R) vs error in E(TS)
import collections  # noqa: E402
import zipfile  # noqa: E402

res = ROOT / "experiments/uma_unimol2_rawbarrier/results"
files = {"UMA-pre": "uma_pretrained_FINAL_test_barrier_predictions.csv", "UMA-Eonly": "uma_FINAL_test_barrier_predictions.csv",
         "UMA-FT": "uma_reaction_aware_FINAL_test_barrier_predictions.csv"}
residuals = pd.read_csv(__import__("common").SRC / "energy_residuals.csv")
fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.55), sharex=True, sharey=True)
fig.subplots_adjust(left=0.075, right=0.99, bottom=0.18, top=0.9, wspace=0.08)
rows = []
for ax, (k, fn) in zip(axes, files.items()):
    r = residuals[residuals.model.eq(k)]
    eR, eT = r.eps_R.values, r.eps_TS.values
    ax.scatter(eR, eT, s=2.5, color=C[k], alpha=0.5, linewidths=0, rasterized=True)
    ax.axhline(0, color="#888888", lw=0.4), ax.axvline(0, color="#888888", lw=0.4)
    ax.plot([-12, 12], [-12, 12], color="#888888", lw=0.4, ls=":")
    ax.set_title(LABEL[k], fontsize=7, pad=3)
    ax.text(0.03, 0.97, f"r = {np.corrcoef(eR, eT)[0, 1]:.2f}\ns.d. ε$_R$ {eR.std():.2f}\ns.d. ε$_{{TS}}$ {eT.std():.2f}", transform=ax.transAxes, va="top", fontsize=6)
    ax.set_xlim(-10, 10), ax.set_ylim(-18, 12), ax.set_xlabel("ε$_R$, detrended (kcal mol$^{-1}$)")
    rows.append(pd.DataFrame({"model": k, "eps_R": eR, "eps_TS": eT}))
axes[0].set_ylabel("ε$_{TS}$, detrended (kcal mol$^{-1}$)")
dump("figS4", pd.concat(rows), "real")
save(fig, "FigS4", tiff=False)

