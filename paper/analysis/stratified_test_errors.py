"""Cross-tabulate the rRDB7 test-set predictions (UMA, Uni-Mol2) with the
semi-empirical / general-purpose ML errors and the easy/intermediate/difficult
label classes shipped in the AI4QC/PARC repo.

Usage: python stratified_test_errors.py [/path/to/rRDB7_repo] [outdir]
Without arguments the repo root is taken two levels above this file (paper/analysis/).
"""
import collections
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

repo = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).parent / "tables"
out.mkdir(parents=True, exist_ok=True)
res = repo / "experiments/uma_unimol2_rawbarrier/results"

# --- label classes -----------------------------------------------------------
allr = pd.read_csv(repo / "data/benchmarks/Green-reaction.csv")
allr["rxn"] = allr.reaction.str[:-2]
allr["dir"] = allr.reaction.str[-1]
cat = {}
for cls, tag in [("easy", "easy"), ("intermediate", "intermediate")]:
    for d in "fb":
        for r in pd.read_csv(repo / f"data/tiers/Green-reaction-{tag}-{d}.csv").reaction:
            cat[r] = cls
allr["cat"] = allr.reaction.map(cat).fillna("difficult")
f = allr[allr.dir == "f"].set_index("rxn")
b = allr[allr.dir == "b"].set_index("rxn")

# --- predictions -------------------------------------------------------------
uma = {
    "UMA-FT": pd.read_csv(res / "uma_reaction_aware_FINAL_test_barrier_predictions.csv"),
    "UMA-pre": pd.read_csv(res / "uma_pretrained_FINAL_test_barrier_predictions.csv"),
    "UMA-Eonly": pd.read_csv(res / "uma_FINAL_test_barrier_predictions.csv"),
}
ft = uma["UMA-FT"]
D = pd.DataFrame({"rxn": ft.reaction, "nP": ft.n_products, "ref_f": ft.ref_forward, "ref_b": ft.ref_backward})
for k, p in uma.items():
    assert (p.reaction == ft.reaction).all()
    D[k + "_f"], D[k + "_b"] = p.forward_error, p.backward_error

# Uni-Mol2 file has no reaction id and a different row order: align on the target value.
um = pd.read_csv(res / "unimol2_rdb7_rawbarrier_test_predictions.csv")
oa, ou = np.argsort(D.ref_f.values, kind="stable"), np.argsort(um.target_kcal_mol.values, kind="stable")
err, chk = np.empty(len(D)), np.empty(len(D))
err[oa], chk[oa] = um.error_kcal_mol.values[ou], um.target_kcal_mol.values[ou]
assert np.abs(chk - D.ref_f.values).max() < 1e-3
D["UniMol2_f"] = err

for c in ["AIQM1", "GFN2-xTB", "ODM2", "ANI-1ccx"]:  # columns hold signed errors vs CCSD(T)-F12a
    D[c + "_f"], D[c + "_b"] = D.rxn.map(f[c]), D.rxn.map(b[c])
D["cat_f"], D["cat_b"] = D.rxn.map(f["cat"]), D.rxn.map(b["cat"])
assert np.abs(D.ref_f - D.rxn.map(f["ref"])).max() < 1e-3  # labels are the Green24k CC reference

new_ts = {"rxn" + Path(n).stem[2:] for n in zipfile.ZipFile(repo / "data/geometries/diff_new_TS_xyz_round1.zip").namelist() if n.endswith(".xyz")}
D["newTS"] = D.rxn.isin(new_ts)

comp = {}
with zipfile.ZipFile(repo / "data/geometries/RDB7_xyz.zip") as z:
    names = {Path(n).name: n for n in z.namelist() if n.endswith(".xyz") and not Path(n).name.startswith("._")}
    for rxn in D.rxn:
        lines = z.read(names[f"r{rxn[3:]}.xyz"]).decode().split("\n")
        cnt = collections.Counter(l.split()[0] for l in lines[2 : 2 + int(lines[0])])
        comp[rxn] = [cnt.get(e, 0) for e in "CHNO"]
X = np.array([comp[r] for r in D.rxn])
D["heavy"] = X[:, 0] + X[:, 2] + X[:, 3]

mf = [c for c in D.columns if c.endswith("_f") and c not in ("ref_f", "cat_f")]
mb = [c for c in D.columns if c.endswith("_b") and c not in ("ref_b", "cat_b")]
rng = np.random.default_rng(0)


def summary(df, cols):
    rows = {}
    for c in cols:
        a = df[c].abs().values
        boot = [a[rng.integers(0, len(a), len(a))].mean() for _ in range(2000)]
        rows[c] = dict(N=len(a), MAE=a.mean(), CI_lo=np.percentile(boot, 2.5), CI_hi=np.percentile(boot, 97.5),
                       RMSE=np.sqrt((a**2).mean()), bias=df[c].mean(), median=np.median(a), P95=np.percentile(a, 95),
                       pct_lt1=(a < 1).mean() * 100, pct_lt2=(a < 2).mean() * 100)
    return pd.DataFrame(rows).T


def mae_by(df, key, cols):
    g = df.groupby(key, observed=True)
    t = g[cols].agg(lambda s: s.abs().mean())
    t.insert(0, "N", g.size())
    return t


tables = {
    "overall_forward": summary(D, mf),
    "overall_backward": summary(D, mb),
    "easy_plus_intermediate_forward": summary(D[D.cat_f != "difficult"], mf),
    "by_class_forward": mae_by(D, "cat_f", mf),
    "by_class_backward": mae_by(D, "cat_b", mb),
    "bias_by_class_forward": D.groupby("cat_f")[mf].mean(),
    "by_barrier_bin_forward": mae_by(D.assign(bin=pd.cut(D.ref_f, [0, 40, 60, 80, 100, 120, 200])), "bin", mf),
    "by_heavy_atoms_forward": mae_by(D, "heavy", mf),
    "by_n_products_forward": mae_by(D, "nP", mf),
    "by_reoptimised_TS_forward": mae_by(D, "newTS", mf),
}

# absolute-energy error decomposition (composition-detrended, since pretrained UMA sits at another level of theory)
rows = {}
for k, p in uma.items():
    e = {"R": p.pred_R - p.ref_R, "TS": p.pred_TS - p.ref_TS, "P": p.pred_P_sum - p.ref_P_sum}
    r = {s: v.values - X @ np.linalg.lstsq(X, v.values, rcond=None)[0] for s, v in e.items()}
    rxn_e = (p.pred_P_sum - p.pred_R) - (p.ref_P_sum - p.ref_R)
    rows[k] = dict(detr_MAE_R=np.abs(r["R"]).mean(), detr_MAE_TS=np.abs(r["TS"]).mean(), detr_MAE_P=np.abs(r["P"]).mean(),
                   corr_R_TS=np.corrcoef(r["R"], r["TS"])[0, 1], corr_P_TS=np.corrcoef(r["P"], r["TS"])[0, 1],
                   std_R=r["R"].std(), std_TS=r["TS"].std(), mean_eR=e["R"].mean(), mean_eTS=e["TS"].mean(),
                   reaction_energy_MAE=rxn_e.abs().mean())
tables["energy_error_decomposition"] = pd.DataFrame(rows).T

R_KCAL = 1.987204e-3
tables["rate_error_factor"] = pd.DataFrame(
    {T: {c: np.exp(D[c].abs().mean() / (R_KCAL * T)) for c in ["UMA-FT_f", "UMA-pre_f", "UniMol2_f"]} for T in [298.15, 500, 1000, 1500]}
).T

pd.set_option("display.width", 250, "display.max_columns", 30, "display.float_format", lambda x: f"{x:.3f}")
for name, t in tables.items():
    t.to_csv(out / f"{name}.csv")
    print(f"\n== {name}\n{t}")
D.to_csv(out / "test_set_merged_errors.csv", index=False)

# ============================================================
# Reactant-grouped D1 robustness evaluation
# ============================================================

grouped = pd.read_csv(
    res / "uma_reaction_aware_FINAL_reactant_grouped_predictions.csv"
)

grouped_summary = pd.DataFrame(
    {
        "N": [len(grouped)],
        "forward_MAE": [
            grouped.forward_error.abs().mean()
        ],
        "forward_RMSE": [
            np.sqrt((grouped.forward_error ** 2).mean())
        ],
        "forward_Bias": [
            grouped.forward_error.mean()
        ],
        "backward_MAE": [
            grouped.backward_error.abs().mean()
        ],
        "backward_RMSE": [
            np.sqrt((grouped.backward_error ** 2).mean())
        ],
        "backward_Bias": [
            grouped.backward_error.mean()
        ],
    }
)

grouped_summary.to_csv(
    out / "reactant_grouped_overall.csv",
    index=False
)

print("\n== Reactant grouped D1 ==")
print(grouped_summary)


print(f"\nslope pred~ref: Uni-Mol2 {np.polyfit(D.ref_f, D.ref_f + D.UniMol2_f, 1)[0]:.3f}, UMA-FT {np.polyfit(D.ref_f, D.ref_f + D['UMA-FT_f'], 1)[0]:.3f}")
top = D.reindex(D["UMA-FT_f"].abs().sort_values(ascending=False).index).head(50)
print(f"difficult share in top-50 UMA-FT outliers: {(top.cat_f == 'difficult').mean():.2f} (base rate {(D.cat_f == 'difficult').mean():.3f})")

# --- added for the "revisited data + AI" framing ------------------------------
# (1) fast methods on the FULL Green24k set, by reliability class
M = ["AIQM1", "ODM2", "GFN2-xTB", "ANI-1ccx"]
g = allr.groupby("cat")
full = g[M].agg(lambda s: s.abs().mean())
full.insert(0, "N", g.size())
full.loc["all"] = [len(allr)] + list(allr[M].abs().mean())
full.to_csv(out / "fullset_fast_methods_by_class.csv")
(g[M].agg(lambda s: (s.abs() > 20).mean() * 100)).to_csv(out / "fullset_share_err_gt20_by_class.csv")
print(f"\n== fullset_fast_methods_by_class\n{full}")

# (2) label-free triage: gap between pretrained (DFT-level) and fine-tuned (CC-level) predictions
from sklearn.metrics import roc_auc_score  # noqa: E402

y = (D.cat_f == "difficult").astype(int)
gap = D["UMA-pre_f"] - D["UMA-FT_f"]  # = pred_pretrained - pred_finetuned; needs no reference value
tri = {
    "signed pre-FT gap (label-free)": roc_auc_score(y, gap),
    "|pre-FT gap| (label-free)": roc_auc_score(y, gap.abs()),
    "|UMA-pre error| (needs CC label)": roc_auc_score(y, D["UMA-pre_f"].abs()),
    "|UMA-FT error| (needs CC label)": roc_auc_score(y, D["UMA-FT_f"].abs()),
    "|AIQM1 error| (needs CC label)": roc_auc_score(y, D["AIQM1_f"].abs()),
}
pd.Series(tri, name="AUC_difficult_vs_rest").to_csv(out / "triage_auc.csv")
print("\n== triage AUC (difficult vs rest)\n", pd.Series(tri))
print(D.assign(gap=gap).groupby("cat_f").gap.agg(["mean", "std", "size"]))
for thr in (2, 3, 4):
    sel = gap > thr
    print(f"gap>{thr}: flagged {sel.sum()}, precision {y[sel].mean():.2f}, recall {y[sel].sum() / y.sum():.2f}")
rm = D.groupby("cat_f")[["UMA-pre_f", "UMA-FT_f"]].agg(lambda s: np.sqrt((s**2).mean()))
rm.to_csv(out / "rmse_by_class_forward.csv")
print(rm)

# --- competing pathways per reactant, and reactant leakage across splits ------
import itertools  # noqa: E402

man = pd.read_csv(repo / "experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest.csv")
Rm = man[man.type == "R"].set_index("reaction")
key = Rm.ref_kcal_mol.round(3)  # identical reactant <=> identical CC total energy
print(f"\nunique reactants: {key.nunique()} for {len(key)} reactions")
train_keys = set(key[Rm.split == "train"])
print(f"test reactions whose reactant is also in train: {key[Rm.split == 'test'].isin(train_keys).mean() * 100:.1f}%")


def competition(df, ref_col, pred_cols, bins):
    top, pairs = {c: [] for c in pred_cols}, []
    gaps = []
    for _, d in df.groupby("key"):
        if len(d) < 2:
            continue
        best = d[ref_col].idxmin()
        s = d[ref_col].sort_values()
        gaps.append(s.iloc[1] - s.iloc[0])
        for c in pred_cols:
            top[c].append(d[c].idxmin() == best)
        for a, b in itertools.combinations(d.index, 2):
            dr = d[ref_col][a] - d[ref_col][b]
            pairs.append({"dref": abs(dr), **{c: np.sign(d[c][a] - d[c][b]) == np.sign(dr) for c in pred_cols}})
    P = pd.DataFrame(pairs)
    g = P.groupby(pd.cut(P.dref, bins), observed=True)
    t = g[pred_cols].mean()
    t.insert(0, "N_pairs", g.size())
    top1 = pd.DataFrame({c: [np.mean(v)] for c, v in top.items()}, index=["top1_accuracy"])
    top1.insert(0, "N_reactants", len(gaps))
    return top1, t, np.array(gaps)


F = allr[allr.dir == "f"].set_index("rxn")
F["key"] = key.reindex(F.index)
F = F.dropna(subset=["key"])
for m in M:
    F["pred_" + m] = F.ref + F[m]
top1, rank, gaps = competition(F, "ref", ["pred_" + m for m in M], [0, 1, 2, 5, 10, 20, 500])
print(f"median gap between the two lowest CC barriers: {np.median(gaps):.1f}; share < 5 kcal/mol: {(gaps < 5).mean():.2f}")
print(top1, "\n", rank)
top1.to_csv(out / "competition_fullset_top1.csv")
rank.to_csv(out / "competition_fullset_pairwise.csv")

D["key"] = D.rxn.map(key)
cols = ["UMA-FT_f", "UMA-pre_f", "UniMol2_f", "AIQM1_f", "GFN2-xTB_f"]
for c in cols:
    D["pred_" + c] = D.ref_f + D[c]
top1t, rankt, _ = competition(D, "ref_f", ["pred_" + c for c in cols], [0, 2, 5, 10, 500])
print(top1t, "\n", rankt)
top1t.to_csv(out / "competition_testset_top1.csv")
rankt.to_csv(out / "competition_testset_pairwise.csv")

# final per-reaction table for plotting (adds reactant key and the pretrained-minus-fine-tuned gap)
D["delta_pre_minus_FT"] = gap
D.drop(columns=[c for c in D.columns if c.startswith("pred_")]).rename(columns={"key": "reactant_key"}).to_csv(
    out / "test_set_merged_errors.csv", index=False)
F.reset_index()[["rxn", "key", "cat", "ref"] + M].rename(columns={"key": "reactant_key"}).to_csv(
    out / "fullset_forward_with_reactant_key.csv", index=False)
