# Changelog

This repository was renamed from `rRDB7` to `PARC` on 2026-09-22. The data set
it carries is still called rRDB7.

Read this before comparing numbers against an older clone. The geometry set was
replaced wholesale once, two data files spent time truncated to placeholders,
and the top-level layout has been regrouped.

## 2026-12-04 — arXiv preprint

* The manuscript is on arXiv as [2612.05372](https://arxiv.org/abs/2612.05372).
  The README links it and gives the BibTeX entry under "Licence and citation".

## 2026-12-01 — external blind-test set

* Added `data/blind_test/`: 253 barriers (BH9 203; GMTKN55 BHPERI 22, WCPT18 12,
  PX13 8, BHDIV10 5, BH76 3) with neutral, closed-shell H/C/N/O species, their 439
  geometries from the public `refdata` repository (commit `2b09de29`, GPL-3.0), sizes,
  SHA256 and an RDKit overlap audit against all RDB7 reactions. The BH9 and shared
  GMTKN55 entries reproduce `data/benchmarks/` exactly. Two GMTKN55 entries that may
  overlap with RDB7 training reactions are moved to a supplementary subset.

## 2026-11-19 — data and code only

The repository now holds data and code, not the manuscript, which targets
*JACS* instead of *JACS Au*.

* The manuscript sources, PDFs and rendered figures were removed from
  `PARC_JACS_Au/`, together with three manuscript-only scripts
  (`verify_manuscript.py`, `manuscript_verification.json`,
  `generate_supplement.py`). What remained moved to `figure_data/`: the
  per-panel CSVs and plotting scripts from `figure_source_data/` at its top
  level, plus `experimental/` and `evidence/`.
* `paper/`, the superseded September draft with its figures and analysis
  tables, was removed.
* The three Chinese planning notes at the root (`FIGURE_PLAN`,
  `MISSING_CALCULATIONS`, `NEXT_STEPS`, dated 2026-09-23) were removed.

All of these remain in the Git history.

## 2026-11-15 — manuscript retitled, F12a results are the reported ones

The manuscript is now *Fast Reaction Energetics and Pathway Ranking at
Coupled-Cluster Accuracy* and lives in `PARC_JACS_Au/` (JACS Au template).
`paper/` holds the September draft and is no longer updated.

**Headline numbers changed.** PARC was retrained to 100 epochs on CCSD(T)-F12a
total energies (`experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13/`).
Forward and backward barrier MAEs on the 1 192-reaction test split are now 0.59
and 0.63 kcal/mol; the earlier model gave 0.84 and 0.88 (0.85 and 0.89 when
rescored against F12a). Reactant-grouped five-fold cross-validation over 11 916
reactions gives 0.72 and 0.73.

Added since September:

* Figure 5 and SI Section S12: comparison with experimental solution-phase rate
  constants (four reactions, 65 conditions), a Diels–Alder *endo*/*exo*
  application, and single-point timings on one GPU. Data and scripts are in
  `figure_data/experimental/` (originally `PARC_JACS_Au/figure_source_data/experimental/`). The DFT comparison covers
  B3LYP, BVP86, ωB97X-D and ωB97X-D3.
* SI Figures S1–S7, complete baseline and per-fold tables, and the six recovered
  training configurations.
* Figure 2 has six panels (d was split into d and e; the old e is f). Source
  data files were renamed to match: `fig2d.csv`, `fig2e.csv`, `fig2f.csv`.
* Plotting scripts for Figures 1–4 and the SI figures are in
  `figure_data/main_figure_scripts/`.
* SI figures are numbered in the order the main text cites them. Old → new:
  S2 → S5, S3 → S4, S4 → S7, S5 (`FigDFT.pdf`) → S6, S6 → S3, S7 → S2; S1 is
  unchanged. Figure files and source data were renamed to match
  (`figS2a/b.csv` → `figS5a/b.csv`, `figS3.csv` → `figS4.csv`).

## 2026-09-22 — top-level layout regrouped

Twelve top-level entries became seven directories. **Directories moved; no file
was renamed and nothing was deleted.**

| Was | Is now |
|---|---|
| `dataset/` | `data/benchmarks/` |
| `categorized_dataset/` | `data/tiers/` |
| `RDB7_xyz.zip`, `RDB7_xyz_old.zip`, `diff_new_TS_xyz_round1.zip` (root) | `data/geometries/` |
| `dataset/BHPERI_opt_xyz.zip`, `dataset/ethanol_dissociation.xyz` | `data/geometries/` |
| `UCCSDpT_F12_demo/` | `calculations/UCCSDpT_F12_demo/` |
| `scripts/` | `reproduction/scripts/` |
| `results/` | `reproduction/results/` |
| `new/` | `archive/v1_superseded/` (removed before the public release) |

`paper/` and `experiments/` were not touched.

`scripts/` and `results/` were grouped under `reproduction/` because `paper/`
now carries its own `figures/` and `analysis/`; a second top-level `results/`
meaning something unrelated was the main thing a newcomer tripped over.

Code impact was six path constants in `reproduction/scripts/rdb7plots/`
(`config.py:10`, `datasets.py:40–69`). Verified afterwards: all sixteen
script × dataset combinations run clean from an empty output tree and the
published mean absolute errors are unchanged — Green24k 8.76, easy 7.22,
intermediate 8.87 kcal/mol.

Also added `assets/` with the project mark, shown at the top of the README.

## 2026-09-21 — manuscript

- Added `paper/`: manuscript, figures, supporting information, and the
  analysis behind the reported numbers.

## 2026-09-21 — documentation and script consolidation

- Wrote `README.md`. It had been a single line, so nothing recorded what the
  data columns mean. Most consequential: method columns are **signed errors**
  in `*-reaction.csv` but **total energies** in `*-mol.csv`.
- **Restored `Green-mol.csv` (9.1 MB) and `Data_GMTKN55_dissociation.xlsx`
  (7.2 MB).** Both had been truncated to the same 2-byte placeholder (a bare
  CRLF, blob `d3f5a12f`) by the GitHub web "rename into `dataset/`" commits of
  2025-12, and had been empty on `main` ever since. Recovered from blobs still
  reachable in history. Without `Green-mol.csv` the Green24k uncertainty
  columns of Figure 2 and all of Figure 5(a) could not be produced.
- Replaced 16 plotting scripts (2427 lines, three near-identical copies) with
  6 entry points plus a shared `rdb7plots` package (1095 lines). Dataset choice
  became `--dataset {full,easy,intermediate}`, and each tier now writes to its
  own output directory instead of overwriting the other's figures.
- Fixed: ODM2 and ODM2\* shared one colour; `boxplot(labels=)` removed in
  matplotlib 3.9; an unused `base_path` parameter that made the Figure 2 module
  unimportable; a no-op `ts`→`rxn` replace; a blocking `plt.show()`; an
  unguarded division in the Figure 5(c) axis alignment.
- Published values unchanged throughout.

## 2026-09 — UMA and Uni-Mol2 experiments (PR #1)

- Added `experiments/uma_unimol2_rawbarrier/`: archived results of models
  trained on separate GPU infrastructure. Target `E_TS − E_R`, reaction-aware
  split 9534/1190/1192, best test MAE 0.84 kcal/mol. Checkpoints and LMDB
  databases are not in this repository.

## 2026-03-21 — revalidated transition states and CCSD(T)-F12 references

- Added `diff_new_TS_xyz_round1.zip`: **854 transition states re-optimised and
  validated at U-ωB97X-D3/def2-TZVP.** Against the corresponding structures in
  `RDB7_xyz.zip` the largest per-atom displacement has median 0.41 Å, mean
  0.58 Å and maximum 3.12 Å, and exceeds 1.0 Å for 135 of the 854.
- Added the CCSD(T)-F12/cc-pVDZ-F12 reference calculations for three
  suspected-multireference cases, with RHF / broken-symmetry UHF-singlet /
  UHF-triplet references and Q-Chem cross-checks.

## 2026-01-23 — geometry set replaced

- **`RDB7_xyz.zip` replaced every one of its 39 541 `.xyz` files.** Verified by
  CRC-32 comparison: zero entries match the previous release. The superseded
  archive is kept as `RDB7_xyz_old.zip`.

## 2025-12 — initial release

- RDB7 geometries organised by reaction index; benchmark tables for GMTKN55,
  BH9 and Green24k; difficulty tiers; the original figure scripts.
