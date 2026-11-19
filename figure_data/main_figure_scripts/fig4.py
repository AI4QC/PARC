"""Fig. 4 | Consequences for kinetics and selectivity.

Core conclusion: the barrier accuracy of the fine-tuned potential is what separates a rate estimate that is
usable from one that is not, it carries over to the choice of dominant pathway, and the same model returns a
thermodynamically consistent reaction energy.
Panels: a rate error factor against temperature; b top-1 dominant-pathway accuracy; c reaction-energy parity;
d cumulative distribution of the absolute forward-barrier error.
All panels use measured values only.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import C, LABEL, ROOT, TABLES, WIDTH, dump, fig_label, merged, save

R_GAS = 1.987204e-3                                  # kcal mol^-1 K^-1
METHODS = ["UMA-FT", "UMA-pre", "UMA-Eonly", "UniMol2", "GFN2-xTB", "AIQM1", "ODM2", "ANI-1ccx"]

D = merged()
of = pd.read_csv(TABLES / "overall_forward.csv", index_col=0)

fig = plt.figure(figsize=(WIDTH, WIDTH * 0.80))
fig_label(fig, "a", 0.005, 0.975), fig_label(fig, "b", 0.545, 0.975)
fig_label(fig, "c", 0.005, 0.465), fig_label(fig, "d", 0.485, 0.465)

# ------------------------------------------------------------------ a: rate error factor against temperature
ax = fig.add_axes([0.085, 0.595, 0.37, 0.380])
T = np.linspace(298.15, 1500, 300)
rows = {"T_K": T}
order = of.loc[[f"{k}_f" for k in METHODS], "MAE"].sort_values(ascending=False).index
handles = []
for key in order:
    k = key[:-2]
    mae = of.loc[key, "MAE"]
    f = np.exp(mae / (R_GAS * T))
    rows[LABEL[k]] = f
    (h,) = ax.plot(T, f, color=C[k], lw=1.5 if k == "UMA-FT" else 1.0, label=LABEL[k],
                   zorder=5 if k == "UMA-FT" else 3)
    handles.append(h)
ax.axhline(1, color="#444444", lw=0.6)
ax.axhline(10, color="#777777", lw=0.6, ls=":")
ax.text(760, 11.5, "factor of 10", fontsize=6, color="#666666", ha="left", va="bottom")
ax.set_yscale("log")
ax.set_ylim(1, 3e10), ax.set_xlim(298.15, 1500)
ax.set_yticks([1, 1e2, 1e4, 1e6, 1e8, 1e10])
ax.set_yticklabels(["1", "$10^{2}$", "$10^{4}$", "$10^{6}$", "$10^{8}$", "$10^{10}$"])
ax.set_xticks([300, 600, 900, 1200, 1500])
ax.set_xlabel("Temperature (K)")
ax.set_ylabel("Rate error factor  exp(MAE/$RT$)")
ax.legend(handles=handles, loc="upper right", fontsize=7, labelspacing=0.22, handlelength=1.4,
          bbox_to_anchor=(1.015, 1.03))
ax.text(0.985, 0.40, "geometric-mean error factor\nfrom the electronic-barrier MAE",
        transform=ax.transAxes, fontsize=6, color="#555555", style="italic", va="top", ha="right",
        linespacing=1.15)
dump("fig4a", pd.DataFrame(rows), "real")

# ------------------------------------------------------------------ b: top-1 dominant-pathway accuracy
ax = fig.add_axes([0.615, 0.595, 0.315, 0.380])
t1f = pd.read_csv(TABLES / "competition_fullset_top1.csv", index_col=0)
t1t = pd.read_csv(TABLES / "competition_testset_top1.csv", index_col=0)
full = sorted([(c.replace("pred_", ""), t1f.loc["top1_accuracy", c] * 100) for c in t1f.columns if c != "N_reactants"],
              key=lambda r: r[1])
test = sorted([(c.replace("pred_", "").rstrip("_f"), t1t.loc["top1_accuracy", c] * 100)
               for c in t1t.columns if c != "N_reactants"], key=lambda r: r[1])
n_full, n_test = int(t1f.loc["top1_accuracy", "N_reactants"]), int(t1t.loc["top1_accuracy", "N_reactants"])

y, ticks, labels, src = 0.0, [], [], []
for name, v in full:
    ax.barh(y, v, 0.68, color=C[name], ec="white", lw=0.4, zorder=3)
    ax.text(v + 1.5, y, f"{v:.1f}", va="center", fontsize=6, color="#333333")
    ticks.append(y), labels.append(LABEL[name])
    src.append({"group": f"full data set (n = {n_full} reactants)", "method": LABEL[name], "top1_accuracy_pct": v})
    y += 1
y_sep = y - 0.5 + 0.35
y += 0.7
for name, v in test:
    ax.barh(y, v, 0.68, color=C[name], ec="white", lw=0.4, zorder=3)
    ax.text(v + 1.5, y, f"{v:.1f}", va="center", fontsize=6, color="#333333")
    ticks.append(y), labels.append(LABEL[name])
    src.append({"group": f"test set (n = {n_test} reactants)", "method": LABEL[name], "top1_accuracy_pct": v})
    y += 1
ax.axhline(y_sep + 0.35, color="#999999", lw=0.6, ls=(0, (3, 2)))
ax.text(80, (len(full) - 1) / 2, f"full dataset,\nall pathways of\neach reactant\n(n = {n_full:,})",
        fontsize=6, color="#555555", va="center", ha="left", linespacing=1.2)
ax.text(2, y - 0.15, f"test set only, 2–8 pathways per reactant (n = {n_test})",
        fontsize=6, color="#555555", va="bottom")
ax.set_yticks(ticks), ax.set_yticklabels(labels)
ax.set_ylim(-0.75, y + 0.95), ax.set_xlim(0, 118)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("Lowest-barrier pathway identified (%)")
ax.text(0.5, -0.215, "the two groups are not comparable with each other",
        transform=ax.transAxes, fontsize=6, color="#555555", style="italic", ha="center")
dump("fig4b", pd.DataFrame(src), "real")

# ------------------------------------------------------------------ c: reaction-energy parity
ax = fig.add_axes([0.085, 0.105, 0.285, 0.360])
res = ROOT / "experiments/uma_unimol2_rawbarrier/results"
files = {"UMA-pre": "uma_pretrained_FINAL_test_barrier_predictions.csv",
         "UMA-FT": "uma_reaction_aware_FINAL_test_barrier_predictions.csv"}
lo, hi = -70, 170
src = {}
for k, fn in files.items():
    p = pd.read_csv(res / fn)
    ref, pred = (p.ref_P_sum - p.ref_R).values, (p.pred_P_sum - p.pred_R).values
    src["reaction"] = p.reaction
    src["ref_reaction_energy"] = ref
    src[f"pred_{k}"] = pred
    ax.scatter(ref, pred, s=3.2, color=C[k], alpha=0.55 if k == "UMA-pre" else 0.7, linewidths=0,
               rasterized=True, label=f"{LABEL[k]}  MAE {np.abs(pred - ref).mean():.2f}",
               zorder=4 if k == "UMA-FT" else 3)
ax.plot([lo, hi], [lo, hi], color="#333333", lw=0.5, zorder=5)
ax.set_xlim(lo, hi), ax.set_ylim(lo, hi), ax.set_aspect("equal")
ax.set_xticks([-50, 0, 50, 100, 150]), ax.set_yticks([-50, 0, 50, 100, 150])
ax.set_xlabel("CCSD(T)-F12a reaction energy (kcal mol$^{-1}$)")
ax.set_ylabel("Predicted reaction energy (kcal mol$^{-1}$)")
leg = ax.legend(loc="upper left", fontsize=7, labelspacing=0.3, handletextpad=0.3, markerscale=2.2,
                borderaxespad=0.3)
for h in leg.legend_handles:
    h.set_alpha(1.0)
ax.text(0.97, 0.03, "$E$(P) – $E$(R), same model\nas the barriers, n = 1,192", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=6, linespacing=1.15)
dump("fig4c", pd.DataFrame(src), "real")

# ------------------------------------------------------------------ d: cumulative absolute error
ax = fig.add_axes([0.565, 0.105, 0.375, 0.360])
out = {}
for k in METHODS:
    a = np.sort(D[f"{k}_f"].abs().values)
    share = np.arange(1, len(a) + 1) / len(a) * 100
    out[LABEL[k]] = a
    ax.plot(a, share, color=C[k], lw=1.6 if k == "UMA-FT" else 1.0,
            zorder=5 if k == "UMA-FT" else 3)
for xv, ls in ((1, ":"), (2, (0, (2, 2)))):
    ax.axvline(xv, color="#777777", lw=0.6, ls=ls)
ax.text(1.0, 101, "1", fontsize=6, color="#666666", ha="center", va="bottom")
ax.text(2.05, 101, "2 kcal mol$^{-1}$", fontsize=6, color="#666666", ha="left", va="bottom")
for k in ("UMA-FT", "UMA-pre", "UniMol2"):
    a = np.sort(D[f"{k}_f"].abs().values)
    v = (a < 1).mean() * 100
    ax.scatter([1], [v], s=13, color=C[k], zorder=6)
    ax.text(0.80, v - 1.2, f"{v:.1f}%", fontsize=6, color=C[k], ha="right", va="top")
ax.text(0.112, 99.5, "colours as in (a)", fontsize=6, color="#555555", va="top", style="italic")
a_ft = np.sort(D["UMA-FT_f"].abs().values)
ax.scatter([2], [(a_ft < 2).mean() * 100], s=13, color=C["UMA-FT"], zorder=6)
ax.text(.97, .06, f"PARC: {(a_ft < 2).mean() * 100:.1f}% within\n2 kcal mol$^{{-1}}$",
        transform=ax.transAxes, fontsize=6, color=C["UMA-FT"], va="bottom", ha="right")
ax.set_xscale("log"), ax.set_xlim(0.1, 100), ax.set_ylim(0, 100)
ax.set_xticks([0.1, 1, 10, 100]), ax.set_xticklabels(["0.1", "1", "10", "100"])
ax.set_xlabel("Absolute error in forward barrier (kcal mol$^{-1}$)")
ax.set_ylabel("Share of test reactions below (%)")
dump("fig4d", pd.DataFrame(out), "real")

save(fig, "Fig4")
print("Fig4 written")
