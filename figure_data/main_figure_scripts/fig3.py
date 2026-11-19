"""Fig. 3 | The gap between pretrained and fine-tuned predictions flags difficult-tier reactions.

Core conclusion: Delta = barrier(pretrained UMA, wB97M-V level) - barrier(fine-tuned UMA, CCSD(T)-F12a level) needs no
reference value and separates the difficult tier from the rest (AUC recomputed from current predictions).
Panels: a definition and distributions of Delta; b ROC curves; c precision and recall against the threshold on Delta;
d mean signed forward-barrier error by reliability tier. All panels use measured values only.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy.stats import gaussian_kde
from sklearn.metrics import precision_recall_curve, roc_auc_score, roc_curve

from common import C, LABEL, TABLES, TIER, TIERS, WIDTH, dump, fig_label, merged, save

D = merged()
fig = plt.figure(figsize=(WIDTH, WIDTH * 0.74))
fig_label(fig, "a", 0.005, 0.968), fig_label(fig, "b", 0.555, 0.968)
fig_label(fig, "c", 0.005, 0.460), fig_label(fig, "d", 0.555, 0.460)

# ------------------------------------------------------------------ a: definition (schematic) + distributions
sx = fig.add_axes([0.04, 0.80, 0.47, 0.17])
sx.set_xlim(0, 10), sx.set_ylim(0, 2.6), sx.axis("off")


def sbox(x, w, title, sub, ec, fc):
    sx.add_patch(FancyBboxPatch((x, 0.75), w, 1.7, boxstyle="round,pad=0.02,rounding_size=0.1", fc=fc, ec=ec, lw=0.7))
    sx.text(x + w / 2, 1.95, title, ha="center", va="center", fontsize=6.5, fontweight="bold")
    sx.text(x + w / 2, 1.22, sub, ha="center", va="center", fontsize=6, linespacing=1.2)


sbox(0.05, 3.0, "Pretrained UMA", "ωB97M-V level\n$E^{‡}_{\\mathrm{pre}}$", C["UMA-pre"], "#FDF3F2")
sbox(3.55, 3.0, "PARC", "CCSD(T)-F12a level\n$E^{‡}_{\\mathrm{FT}}$", C["UMA-FT"], "#FBECEA")
sx.text(3.3, 1.6, "–", ha="center", va="center", fontsize=10)
sx.add_patch(FancyArrowPatch((6.6, 1.6), (7.25, 1.6), arrowstyle="-|>", mutation_scale=6, lw=0.8, color="#444444"))
sx.text(8.65, 1.85, "Δ = $E^{‡}_{\\mathrm{pre}}$ – $E^{‡}_{\\mathrm{FT}}$", ha="center", va="center", fontsize=7, fontweight="bold")
sx.text(8.65, 1.2, "two inferences,\nno reference value", ha="center", va="center", fontsize=6, color="#555555", linespacing=1.2)
sx.text(0.05, 0.28, "same reaction, same geometries", fontsize=6, color="#555555", style="italic")

ax = fig.add_axes([0.075, 0.565, 0.42, 0.23])
xs = np.linspace(-8, 14, 400)
for t in TIERS:
    v = D.loc[D.cat_f == t, "delta_pre_minus_FT"].values
    dens = gaussian_kde(v)(xs)
    ax.fill_between(xs, dens, color=TIER[t], alpha=0.18, lw=0)
    ax.plot(xs, dens, color=TIER[t], lw=1.1)
    ax.axvline(v.mean(), ymax=0.06, color=TIER[t], lw=1.2)
    j = TIERS.index(t)
    ax.text(0.99, 0.97 - 0.10 * j, f"{t}: mean {v.mean():+.2f}, n = {len(v)}".replace("-", "−"), color=TIER[t],
            fontsize=6.3, ha="right", va="top", transform=ax.transAxes)
ax.axvline(0, color="#777777", lw=0.5, ls=":")
ax.set_xlim(-8, 14), ax.set_ylim(0, None)
ax.set_xlabel("Δ (kcal mol$^{-1}$)"), ax.set_ylabel("Probability density")
dump("fig3a", D[["rxn", "cat_f", "delta_pre_minus_FT"]], "real")

# ------------------------------------------------------------------ b: ROC curves
ax = fig.add_axes([0.635, 0.565, 0.285, 0.403])
y = (D.cat_f == "difficult").astype(int).values
scores = [("Δ (no reference needed)", D.delta_pre_minus_FT.values, C["UMA-FT"], 1.5),
          ("|Pretrained UMA error|", D["UMA-pre_f"].abs().values, C["UMA-pre"], 1.0),
          ("|AIQM1 error|", D["AIQM1_f"].abs().values, C["AIQM1"], 1.0),
          ("|PARC error|", D["UMA-FT_f"].abs().values, "#8A8F98", 1.0)]
rows = []
for name, sc, col, lw in scores:
    fpr, tpr, _ = roc_curve(y, sc)
    auc = roc_auc_score(y, sc)
    ax.plot(fpr, tpr, color=col, lw=lw, label=f"{name}, AUC {auc:.2f}")
    rows.append(pd.DataFrame({"score": name, "fpr": fpr, "tpr": tpr, "auc": auc}))
ax.plot([0, 1], [0, 1], color="#999999", lw=0.5, ls=":")
ax.set_xlim(0, 1), ax.set_ylim(0, 1.005), ax.set_aspect("equal")
ax.set_xlabel("False-positive rate"), ax.set_ylabel("True-positive rate")
ax.legend(loc="lower right", fontsize=6, labelspacing=0.25, handlelength=1.6, bbox_to_anchor=(1.02, 0.0))
ax.text(0.98, 0.31, "target: difficult tier,\n147 of 1,192 test reactions", transform=ax.transAxes, va="bottom",
        ha="right", fontsize=6)
dump("fig3b", pd.concat(rows), "real")

# ------------------------------------------------------------------ c: precision and recall against the threshold on Delta
ax = fig.add_axes([0.075, 0.075, 0.37, 0.385])
prec, rec, thr = precision_recall_curve(y, D.delta_pre_minus_FT.values)
ax.plot(thr, prec[:-1] * 100, color=C["UMA-FT"], label="precision")
ax.plot(thr, rec[:-1] * 100, color="#2F4B6B", label="recall")
for t0 in (2, 3):
    i = np.searchsorted(thr, t0)
    ax.axvline(t0, color="#999999", lw=0.5, ls=":")
    ax.scatter([t0, t0], [prec[i] * 100, rec[i] * 100], s=14, color=[C["UMA-FT"], "#2F4B6B"], zorder=4)
    ax.text(t0 + 0.2, rec[i] * 100 + 2.5, f"{rec[i] * 100:.0f}%", fontsize=6, color="#2F4B6B")
    ax.text(t0 + 0.2, prec[i] * 100 - 7, f"{prec[i] * 100:.0f}%", fontsize=6, color=C["UMA-FT"])
ax.axhline(y.mean() * 100, color="#777777", lw=0.5, ls=(0, (2, 2)))
ax.text(9.8, y.mean() * 100 + 2, "base rate 12%", fontsize=6, ha="right", color="#666666")
ax.set_xlim(-4, 10), ax.set_ylim(0, 102)
ax.set_xlabel("Threshold on Δ (kcal mol$^{-1}$)"), ax.set_ylabel("Identifying the difficult tier (%)")
ax.legend(loc="center left", fontsize=7, bbox_to_anchor=(0.02, 0.45))
dump("fig3c", pd.DataFrame({"threshold": thr, "precision": prec[:-1], "recall": rec[:-1]}), "real")

# ------------------------------------------------------------------ d: mean signed error by reliability tier
ax = fig.add_axes([0.635, 0.075, 0.30, 0.385])
bias = pd.read_csv(TABLES / "bias_by_class_forward.csv", index_col=0).loc[TIERS]
xt, w = np.arange(3), 0.34
for j, k in enumerate(["UMA-pre", "UMA-FT"]):
    v = bias[f"{k}_f"].values
    ax.bar(xt + (j - 0.5) * w, v, w * 0.88, color=C[k], ec="white", lw=0.4, label=LABEL[k], zorder=3)
    for x, val in zip(xt + (j - 0.5) * w, v):
        ax.text(x, val + (0.16 if val >= 0 else -0.16), f"{val:+.2f}".replace("-", "−"), ha="center",
                va="bottom" if val >= 0 else "top", fontsize=6, color=C[k] if k == "UMA-FT" else "#C2675E")
ax.axhline(0, color="#444444", lw=0.6)
ax.set_xticks(xt), ax.set_xticklabels(TIERS)
for lab, t in zip(ax.get_xticklabels(), TIERS):
    lab.set_color(TIER[t])
ax.set_ylim(-1.3, 5.0), ax.set_xlim(-0.6, 2.6)
ax.set_ylabel("Mean signed error in forward\nbarrier (kcal mol$^{-1}$)")
ax.set_xlabel("Reliability tier of the reference value")
ax.legend(loc="upper left", fontsize=7, labelspacing=0.25, handlelength=1.2)
dump("fig3d", bias[["UMA-pre_f", "UMA-FT_f"]].reset_index(), "real")

save(fig, "Fig3")
print("Fig3 written")
