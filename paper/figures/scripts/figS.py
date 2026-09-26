"""Supporting figures S1-S3 (all from measured data) and the TOC graphic."""
import itertools

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

from common import C, FIGDIR, LABEL, ROOT, TABLES, TIER, TIERS, WIDTH, dump, fig_label, fullkey, merged, save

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
axes[0].text(0.02, 0.03, "forward barriers, n = 5,985 / 4,511 / 1,426", transform=axes[0].transAxes, fontsize=6)
dump("figS1", F[["rxn", "cat", "AIQM1", "ODM2", "GFN2-xTB", "ANI-1ccx"]], "real")
save(fig, "FigS1", tiff=False)

# ------------------------------------------------------------------ Figure S2: MAE vs barrier height and size
fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.5))
fig.subplots_adjust(left=0.075, right=0.99, bottom=0.2, top=0.84, wspace=0.22)
bb = pd.read_csv(TABLES / "by_barrier_bin_forward.csv")
hh = pd.read_csv(TABLES / "by_heavy_atoms_forward.csv")
hh = hh[hh.N >= 10]
for ax, T, xl, xt in [(axes[0], bb, "Forward barrier (kcal mol$^{-1}$)", [b.strip("(]").replace(", ", "–") for b in bb["bin"]]),
                      (axes[1], hh, "Number of heavy atoms", hh.heavy.astype(str).tolist())]:
    x = np.arange(len(T))
    for k in ["UniMol2", "GFN2-xTB", "AIQM1", "UMA-pre", "UMA-FT"]:
        ax.plot(x, T[f"{k}_f"], color=C[k], marker="o", ms=3, lw=1.4 if k == "UMA-FT" else 1.0, label=LABEL[k])
    ax.set_xticks(x), ax.set_xticklabels([f"{a}\nn = {n}" for a, n in zip(xt, T.N)], fontsize=6)
    ax.set_yscale("log"), ax.set_ylim(0.4, 30), ax.set_yticks([0.5, 1, 2, 5, 10, 20]), ax.set_yticklabels(["0.5", "1", "2", "5", "10", "20"])
    ax.axhline(1, color="#777777", lw=0.6, ls=":"), ax.set_xlabel(xl)
axes[0].set_ylabel("Forward-barrier MAE (kcal mol$^{-1}$)")
h, l = axes[1].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=5, fontsize=6, bbox_to_anchor=(0.53, 1.0), columnspacing=1.2)
fig_label(fig, "a", 0.005, 0.92), fig_label(fig, "b", 0.515, 0.92)
dump("figS2a", bb, "real"), dump("figS2b", hh, "real")
save(fig, "FigS2", tiff=False)

# ------------------------------------------------------------------ Figure S3: error in E(R) vs error in E(TS)
import collections  # noqa: E402
import zipfile  # noqa: E402

res = ROOT / "experiments/uma_unimol2_rawbarrier/results"
files = {"UMA-pre": "uma_pretrained_FINAL_test_barrier_predictions.csv", "UMA-Eonly": "uma_FINAL_test_barrier_predictions.csv",
         "UMA-FT": "uma_reaction_aware_FINAL_test_barrier_predictions.csv"}
z = zipfile.ZipFile(ROOT / "data/geometries/RDB7_xyz.zip")
names = {n.split("/")[-1]: n for n in z.namelist() if n.endswith(".xyz") and not n.split("/")[-1].startswith("._")}
ref = pd.read_csv(res / files["UMA-FT"])
X = []
for rxn in ref.reaction:
    L = z.read(names[f"r{rxn[3:]}.xyz"]).decode().split("\n")
    c = collections.Counter(l.split()[0] for l in L[2:2 + int(L[0])])
    X.append([c.get(e, 0) for e in "CHNO"])
X = np.array(X, float)
fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.55), sharex=True, sharey=True)
fig.subplots_adjust(left=0.075, right=0.99, bottom=0.18, top=0.9, wspace=0.08)
rows = []
for ax, (k, fn) in zip(axes, files.items()):
    p = pd.read_csv(res / fn)
    eR, eT = (p.pred_R - p.ref_R).values, (p.pred_TS - p.ref_TS).values
    eR, eT = eR - X @ np.linalg.lstsq(X, eR, rcond=None)[0], eT - X @ np.linalg.lstsq(X, eT, rcond=None)[0]
    ax.scatter(eR, eT, s=2.5, color=C[k], alpha=0.5, linewidths=0, rasterized=True)
    ax.axhline(0, color="#888888", lw=0.4), ax.axvline(0, color="#888888", lw=0.4)
    ax.plot([-12, 12], [-12, 12], color="#888888", lw=0.4, ls=":")
    ax.set_title(LABEL[k], fontsize=7, pad=3)
    ax.text(0.03, 0.97, f"r = {np.corrcoef(eR, eT)[0, 1]:.2f}\ns.d. ε$_R$ {eR.std():.2f}\ns.d. ε$_{{TS}}$ {eT.std():.2f}", transform=ax.transAxes, va="top", fontsize=6)
    ax.set_xlim(-10, 10), ax.set_ylim(-12, 12), ax.set_xlabel("ε$_R$, detrended (kcal mol$^{-1}$)")
    rows.append(pd.DataFrame({"model": k, "eps_R": eR, "eps_TS": eT}))
axes[0].set_ylabel("ε$_{TS}$, detrended (kcal mol$^{-1}$)")
dump("figS3", pd.concat(rows), "real")
save(fig, "FigS3", tiff=False)

# ------------------------------------------------------------------ TOC graphic, 3.25 x 1.75 in
fig = plt.figure(figsize=(3.25, 1.75))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 13), ax.set_ylim(0, 7), ax.axis("off")
# reactant with fanning pathways
ax.add_patch(Circle((1.3, 3.5), 0.55, fc="#555555", ec="#222222", lw=0.6))
ax.text(1.3, 3.5, "R", color="white", ha="center", va="center", fontsize=7, fontweight="bold")
barr = [42.9, 47.0, 56.4, 66.2, 82.4]
for i, (b, yy) in enumerate(zip(barr, np.linspace(6.0, 1.0, 5))):
    ax.add_patch(FancyArrowPatch((1.85, 3.5), (3.95, yy), arrowstyle="-", lw=0.7, color="#999999", connectionstyle="arc3,rad=0.0"))
    ax.text(4.1, yy, f"TS$_{i + 1}$", fontsize=6.5, va="center", color="#333333")
ax.text(2.7, 6.75, "competing pathways", fontsize=6.5, ha="center", va="center", color="#444444")
# model box
ax.add_patch(FancyBboxPatch((5.35, 2.35), 2.9, 2.3, boxstyle="round,pad=0.03,rounding_size=0.15", fc="#FBECEA", ec=C["UMA-FT"], lw=0.9))
ax.text(6.8, 3.95, "fine-tuned", ha="center", va="center", fontsize=6.5)
ax.text(6.8, 3.25, "UMA", ha="center", va="center", fontsize=9, fontweight="bold", color=C["UMA-FT"])
ax.text(6.8, 2.7, "CC energies only", ha="center", va="center", fontsize=6)
ax.add_patch(FancyArrowPatch((4.75, 3.5), (5.3, 3.5), arrowstyle="-|>", mutation_scale=7, lw=0.9, color="#444444"))
ax.add_patch(FancyArrowPatch((8.3, 3.5), (8.85, 3.5), arrowstyle="-|>", mutation_scale=7, lw=0.9, color="#444444"))
# outputs
outs = [("CC-quality barriers", "MAE 0.84 kcal mol$^{-1}$", 5.75), ("pathway ranking", "97% of close pairs correct", 3.5), ("Δ flag", "unreliable references", 1.25)]
for title, sub, yy in outs:
    ax.add_patch(FancyBboxPatch((8.95, yy - 0.85), 3.95, 1.7, boxstyle="round,pad=0.03,rounding_size=0.12", fc="white", ec=C["UMA-FT"], lw=0.7))
    ax.text(10.925, yy + 0.32, title, ha="center", va="center", fontsize=6.5, fontweight="bold")
    ax.text(10.925, yy - 0.36, sub, ha="center", va="center", fontsize=6)
ax.text(6.8, 1.55, "milliseconds\nper structure", ha="center", va="center", fontsize=6, color="#555555", style="italic", linespacing=1.1)
for ext in ("png", "pdf"):
    fig.savefig(FIGDIR / f"TOC.{ext}", dpi=600 if ext == "png" else 300)
plt.close(fig)
print("SI figures and TOC written")
