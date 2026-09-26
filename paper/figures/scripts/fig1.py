"""Fig. 1 | Competing pathways and how well affordable methods rank them.

Core conclusion: judging which pathway of a reactant dominates needs barrier differences resolved to a few
kcal/mol, and semi-empirical / general-purpose ML methods do not deliver that resolution.
Panels: a workflow (schematic); b one reactant, nine pathways; c gap between the two lowest barriers;
d pairwise ranking accuracy versus barrier difference.
"""
import itertools
import zipfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

from common import C, LABEL, ROOT, TABLES, TIER, TIERS, WIDTH, dump, fig_label, fullkey, merged, save

F = fullkey()
D = merged()
fig = plt.figure(figsize=(WIDTH, WIDTH * 0.75))
fig_label(fig, "a", 0.005, 0.985), fig_label(fig, "b", 0.590, 0.985)
fig_label(fig, "c", 0.005, 0.485), fig_label(fig, "d", 0.525, 0.485)

# ------------------------------------------------------------------ a: workflow schematic
ax = fig.add_axes([0.02, 0.555, 0.56, 0.405])
ax.set_xlim(0, 12.2), ax.set_ylim(0, 5.6), ax.axis("off")


def box(x, y, w, h, title, lines, fc="#F4F4F4", ec="#555555"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc=fc, ec=ec, lw=0.7))
    nl = title.count("\n")
    ax.text(x + w / 2, y + h - 0.14, title, ha="center", va="top", fontsize=6.8, fontweight="bold", linespacing=1.1)
    ax.text(x + w / 2, y + h - 0.60 - 0.40 * nl, "\n".join(lines), ha="center", va="top", fontsize=6, linespacing=1.3)


def arrow(p, q, ls="-", col="#444444", rad=0.0):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=6, lw=0.8, color=col, linestyle=ls,
                                 connectionstyle=f"arc3,rad={rad}", shrinkA=1, shrinkB=1))


box(0.1, 2.95, 3.7, 2.5, "rRDB7", ["11,926 reactions", "R, TS and P geometries", "CCSD(T)-F12a energies", "reliability tiers"])
shares = {"easy": 43.6, "intermediate": 40.9, "difficult": 15.4}
x0 = 0.3
for t in TIERS:
    w = 3.3 * shares[t] / 100
    ax.add_patch(FancyBboxPatch((x0, 3.08), w, 0.32, boxstyle="square,pad=0", fc=TIER[t], ec="white", lw=0.5))
    ax.text(x0 + w / 2, 3.24, f"{shares[t]:.0f}%", ha="center", va="center", fontsize=6, color="white")
    x0 += w
box(0.1, 0.15, 3.7, 2.2, "Reactant–pathway\nbenchmark",
    ["1,155 reactants", "about 10 pathways each", "72,512 pathway pairs"], fc="#EEF3F8", ec="#5B7FA6")
box(4.55, 2.95, 3.4, 2.5, "Fine-tune UMA",
    ["UMA-S-1p1, pretrained", "at the ωB97M-V level", "9,534 reactions", "CC energies, no forces"], fc="#FBECEA", ec=C["UMA-FT"])
outs = ["Forward and backward\nbarriers, reaction energies", "Ranking of\ncompeting pathways",
        "Rate constants", "Δ: flag for unreliable\nreference values"]
ys = [4.95, 3.65, 2.35, 1.05]
for txt, y in zip(outs, ys):
    ax.add_patch(FancyBboxPatch((8.75, y - 0.5), 3.35, 1.0, boxstyle="round,pad=0.02,rounding_size=0.1",
                                fc="white", ec=C["UMA-FT"], lw=0.7))
    ax.text(10.425, y, txt, ha="center", va="center", fontsize=6, linespacing=1.2)
    arrow((8.33, y), (8.72, y), col=C["UMA-FT"])
ax.plot([7.97, 8.35], [4.2, 4.2], color=C["UMA-FT"], lw=0.8, solid_capstyle="butt")
ax.plot([8.35, 8.35], [ys[-1], ys[0]], color=C["UMA-FT"], lw=0.8)
arrow((1.95, 2.93), (1.95, 2.37))
arrow((3.82, 4.2), (4.52, 4.2))
arrow((3.82, 0.55), (8.2, 0.55), ls=(0, (3, 2)), col="#5B7FA6")
ax.plot([8.35, 8.35], [0.55, ys[-1]], color="#5B7FA6", lw=0.8, ls=(0, (3, 2)))
ax.text(6.05, 0.68, "outputs evaluated on the benchmark", fontsize=6, color="#5B7FA6", ha="center", va="bottom", style="italic")
ax.text(6.25, 2.2, "one model predicts total energies\nof R, TS and product fragments", fontsize=6, ha="center", va="center", color="#555555")

# ------------------------------------------------------------------ b: one reactant, nine pathways
ax = fig.add_axes([0.655, 0.605, 0.335, 0.355])
ex = F[F.reactant_key.round(3) == -201899.206].sort_values("ref").reset_index(drop=True)
ex["rank"] = np.arange(1, len(ex) + 1)
series = {"CC": ex.ref, "GFN2-xTB": ex.ref + ex["GFN2-xTB"], "AIQM1": ex.ref + ex["AIQM1"]}
for i in range(len(ex)):
    vals = [s[i] for s in series.values()]
    ax.plot([ex["rank"][i]] * 2, [min(vals), max(vals)], color="#D0D0D0", lw=0.6, zorder=1)
mk = {"CC": ("o", C["CC"], "CCSD(T)-F12a"), "GFN2-xTB": ("s", C["GFN2-xTB"], "GFN2-xTB"), "AIQM1": ("^", C["AIQM1"], "AIQM1")}
for k, s in series.items():
    m, col, lab = mk[k]
    ax.scatter(ex["rank"], s, marker=m, s=16, color=col, label=lab, zorder=3, linewidths=0)
    j = int(np.argmin(s.values))
    ax.scatter([ex["rank"][j]], [s[j]], marker="o", s=70, facecolors="none", edgecolors=col, linewidths=0.9, zorder=4)
ax.annotate("lowest barrier (CC):\npathway 1", (1, ex.ref[0]), xytext=(1.55, 86), fontsize=6, ha="left", va="center",
            arrowprops=dict(arrowstyle="-", lw=0.5, color="#555555", shrinkB=4))
ax.annotate("lowest barrier\n(xTB, AIQM1):\npathway 2", (2, series["GFN2-xTB"][1]), xytext=(2.9, 3), fontsize=6, ha="left", va="bottom",
            arrowprops=dict(arrowstyle="-", lw=0.5, color="#555555", shrinkB=4))
ax.set_xticks(ex["rank"])
ax.set_xlabel("Pathway (ordered by CC barrier)")
ax.set_ylabel("Forward barrier (kcal mol$^{-1}$)")
ax.set_ylim(0, 135)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.03), handletextpad=0.2, borderpad=0.1, labelspacing=0.25)
dump("fig1b", pd.DataFrame({"pathway_rank": ex["rank"], "rxn": ex.rxn, "tier": ex["cat"], **{f"barrier_{k}": v for k, v in series.items()}}), "real")

# ball-and-stick of the reactant
lines = zipfile.ZipFile(ROOT / "data/geometries/RDB7_xyz.zip").read("RDB7_xyz/rxn009380/r009380.xyz").decode().split("\n")
n = int(lines[0])
el = [l.split()[0] for l in lines[2:2 + n]]
xyz = np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2 + n]])
xyz -= xyz.mean(0)
_, _, vt = np.linalg.svd(xyz)
p2 = xyz @ vt[:2].T
rad = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}
col = {"H": "white", "C": "#555555", "N": "#3B5BA9", "O": "#C8372D"}
iax = ax.inset_axes([0.58, 0.02, 0.42, 0.30])
for i, j in itertools.combinations(range(n), 2):
    if np.linalg.norm(xyz[i] - xyz[j]) < 1.25 * (rad[el[i]] + rad[el[j]]):
        iax.plot(*zip(p2[i], p2[j]), color="#777777", lw=1.4, zorder=1, solid_capstyle="round")
for i in np.argsort(xyz @ vt[2]):
    iax.add_patch(Circle(p2[i], 0.2 if el[i] == "H" else 0.3, fc=col[el[i]], ec="#333333", lw=0.5, zorder=2))
iax.set_aspect("equal"), iax.axis("off")
iax.set_xlim(p2[:, 0].min() - 0.5, p2[:, 0].max() + 0.5), iax.set_ylim(p2[:, 1].min() - 0.5, p2[:, 1].max() + 0.5)
iax.text(0.5, 1.02, "reactant, C$_5$H$_3$NO", transform=iax.transAxes, ha="center", va="bottom", fontsize=6)

# ------------------------------------------------------------------ c: gap between the two lowest barriers
ax = fig.add_axes([0.065, 0.085, 0.375, 0.355])
g = F.groupby("reactant_key")
npath = g.size()
gap = g.ref.apply(lambda s: np.sort(s.values)[1] - np.sort(s.values)[0] if len(s) > 1 else np.nan).dropna()
bins = np.arange(0, 62, 2)
ax.hist(gap.clip(upper=60), bins=bins, color="#9DB3C9", ec="white", lw=0.4)
ax.set_xlabel("Gap between the two lowest CC barriers (kcal mol$^{-1}$)")
ax.set_ylabel("Number of reactants")
ax.set_xlim(0, 60)
ax2 = ax.twinx()
ax2.spines["right"].set_visible(True)
xs = np.sort(gap.values)
ax2.plot(xs, np.arange(1, len(xs) + 1) / len(xs) * 100, color="#2F4B6B", lw=1.0)
ax2.set_ylabel("Cumulative share of reactants (%)", color="#2F4B6B")
ax2.set_ylim(0, 105), ax2.tick_params(axis="y", colors="#2F4B6B")
med, p5 = gap.median(), (gap < 5).mean() * 100
ax2.plot([5, 5, 60], [0, p5, p5], color="#2F4B6B", lw=0.6, ls=(0, (2, 2)))
ax2.text(36, p5 - 3, f"{p5:.0f}% of reactants\nbelow 5 kcal mol$^{{-1}}$", fontsize=6, color="#2F4B6B", va="top")
ax.axvline(med, color="#444444", lw=0.7, ls="-")
ax.text(med + 0.8, ax.get_ylim()[1] * 0.97, f"median {med:.1f}", fontsize=6, va="top", color="#444444")
ax.text(0.985, 0.04, f"n = {len(gap):,} reactants", transform=ax.transAxes, ha="right", fontsize=6)
iax = ax.inset_axes([0.47, 0.50, 0.36, 0.34])
iax.hist(npath, bins=np.arange(0.5, 35.5, 1), color="#C9C9C9", ec="white", lw=0.2)
iax.set_xlabel("Pathways per reactant", fontsize=6, labelpad=1), iax.set_ylabel("Reactants", fontsize=6, labelpad=1)
iax.tick_params(labelsize=6, length=1.5, pad=1)
iax.text(0.97, 0.93, f"mean {npath.mean():.1f}\nmax {npath.max()}", transform=iax.transAxes, ha="right", va="top", fontsize=6)
dump("fig1c_gap", pd.DataFrame({"reactant_key": gap.index, "gap_two_lowest_barriers": gap.values}), "real")
dump("fig1c_inset", pd.DataFrame({"reactant_key": npath.index, "n_pathways": npath.values}), "real")

# ------------------------------------------------------------------ d: pairwise ranking accuracy
ax = fig.add_axes([0.585, 0.085, 0.405, 0.30])
labels = ["0–1", "1–2", "2–5", "5–10", "10–20", ">20"]
full = pd.read_csv(TABLES / "competition_fullset_pairwise.csv")
x = np.arange(len(labels))
for m in ["ANI-1ccx", "ODM2", "AIQM1", "GFN2-xTB"]:
    ax.plot(x, full[f"pred_{m}"] * 100, marker="o", ms=2.8, color=C[m], label=LABEL[m], lw=1.0)

# test-set pairs: recomputed from the per-reaction table; the two lowest bins hold only 19 and 21 pairs,
# so they are pooled into one 0–2 kcal/mol point (n = 40), as in competition_testset_pairwise.csv
rows = []
for _, d in D.groupby("reactant_key"):
    if len(d) < 2:
        continue
    for a, b in itertools.combinations(d.index, 2):
        dr = d.ref_f[a] - d.ref_f[b]
        rows.append({"dref": abs(dr), **{k: np.sign((d.ref_f[a] + d[f"{k}_f"][a]) - (d.ref_f[b] + d[f"{k}_f"][b])) == np.sign(dr)
                                         for k in ["UMA-FT", "UMA-pre", "UniMol2"]}})
P = pd.DataFrame(rows)
tlabels = ["0–2", "2–5", "5–10", "10–20", ">20"]
P["bin"] = pd.cut(P.dref, [0, 2, 5, 10, 20, 500], labels=tlabels)
gp = P.groupby("bin", observed=False)
acc, npair = gp[["UMA-FT", "UMA-pre", "UniMol2"]].mean(), gp.size()
xt = np.array([0.5, 2, 3, 4, 5])


def wilson(p, n, z=1.96):
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


for k, off in [("UniMol2", -0.09), ("UMA-pre", 0.0), ("UMA-FT", 0.09)]:
    lo, hi = wilson(acc[k].values, npair.values)
    ax.errorbar(xt + off, acc[k] * 100, yerr=[np.clip((acc[k] - lo) * 100, 0, None), np.clip((hi - acc[k]) * 100, 0, None)],
                marker="D", ms=3, color=C[k], lw=1.0, elinewidth=0.6, capsize=1.5, label=LABEL[k], zorder=5)
ax.axhline(50, color="#777777", lw=0.6, ls=":")
ax.text(5.3, 50.8, "random", fontsize=6, color="#777777", ha="right", va="bottom")
ax.set_xticks(x), ax.set_xticklabels(labels)
ax.set_xlabel("Barrier difference between two pathways, ΔΔ$E^{‡}$ (kcal mol$^{-1}$)")
ax.set_ylabel("Pairs ranked correctly (%)")
ax.set_ylim(44, 102), ax.set_xlim(-0.35, 5.35)
ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=3, fontsize=6, labelspacing=0.25, columnspacing=1.0, handlelength=1.6)
ax.text(0.015, 0.99, "circles: full set, 72,512 pairs\ndiamonds: test set, 709 pairs\n(0–1 and 1–2 pooled)\nbars: 95% Wilson interval",
        transform=ax.transAxes, va="top", ha="left", fontsize=6, linespacing=1.2)
out = pd.DataFrame({"bin": labels, "n_pairs_fullset": full.N_pairs.values, **{f"{m}_fullset": full[f"pred_{m}"].values for m in ["AIQM1", "ODM2", "GFN2-xTB", "ANI-1ccx"]}})
dump("fig1d_fullset", out, "real")
dump("fig1d_testset", pd.DataFrame({"bin": tlabels, "n_pairs": npair.values, **{k: acc[k].values for k in acc.columns}}), "real")

save(fig, "Fig1")
print(acc.round(3).assign(n=npair))
