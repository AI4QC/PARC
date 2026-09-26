<p align="center">
  <img src="assets/parc-lockup-stacked.svg"
       alt="PARC — pathway ranking at coupled-cluster accuracy"
       width="380">
</p>

# PARC

Supporting data, reference calculations and code for:

> **Ranking competing reaction pathways at coupled-cluster accuracy with a
> fine-tuned universal interatomic potential.**
> Manuscript and figures in [`paper/`](paper/). Not yet submitted.

The universal interatomic potential UMA, fine-tuned on CCSD(T)-F12a energies of
9 534 reactions from the revisited RDB7 data set with no forces, so that one
model supplies reactant, transition-state and product energies at
coupled-cluster quality. On 1 192 held-out reactions it reaches **0.84**,
**0.88** and **0.43** kcal/mol for forward barriers, backward barriers and
reaction energies, and ranks **97 %** of pathway pairs separated by
2–5 kcal/mol correctly, against about 60 % for semi-empirical and
general-purpose machine-learning methods.

Three names are used throughout and are not interchangeable: **PARC** is the
work and this repository, **rRDB7** is the data set (RDB7 as revisited by Liu
*et al.*), **UMA-FT** is the fine-tuned model.

---

## What is here

| Path | Contents |
|---|---|
| [`paper/`](paper/) | Manuscript and SI (`manuscript/`), figures with their plotting scripts and per-panel source data (`figures/`), and the stratified error analysis behind the reported numbers (`analysis/`). |
| `data/benchmarks/` | Barrier-height tables: Green24k (`Green-reaction.csv`, 23 838 rows), GMTKN55 (79 reactions), BH9 (203), plus the Supporting Information spreadsheet they derive from. |
| `data/tiers/` | Green24k split by difficulty: easy (10 411), intermediate (9 755). The remaining 3 672 reaction directions are unclassified. |
| `data/geometries/` | `RDB7_xyz.zip` (11 926 reactions, 39 541 `.xyz`), `RDB7_xyz_old.zip` (superseded), `diff_new_TS_xyz_round1.zip` (854 transition states re-optimised at U-ωB97X-D3/def2-TZVP), `BHPERI_opt_xyz.zip`, `ethanol_dissociation.xyz`. |
| `data/splits/` | Split definitions. `reactant_grouped_v1.json` keeps reactions that share a reactant together, for the test on unseen reactants. |
| [`calculations/UCCSDpT_F12_demo/`](calculations/UCCSDpT_F12_demo/) | CCSD(T)-F12 references for three suspected-multireference cases, with RHF / broken-symmetry UHF inputs and outputs. See its README. |
| [`calculations/d1_split/`](calculations/d1_split/) | Scripts that build the reactant-grouped split and summarize its results. |
| `calculations/d5_d6_analysis/` | Comparison of the fine-tuning runs, the transition-state error bottleneck, and barrier and ranking errors along the training checkpoints. |
| [`calculations/dft_supplement_2026-09-22/`](calculations/dft_supplement_2026-09-22/) | ORCA inputs and Slurm scripts for the supplementary DFT calculations on the 1,192 test reactions (3,475 unique structures). **Not yet run.** See its README. |
| [`experiments/uma_unimol2_rawbarrier/`](experiments/uma_unimol2_rawbarrier/) | Archived UMA and Uni-Mol2 predictions, configs and tables, including the reactant-grouped retraining (`d1_strict_reactant_grouped/`) and a five-fold grouped cross-validation of which fold 1 is done (`d1_reactant_grouped_cv5/`). Trained elsewhere; checkpoints are not here. See its README. |
| `reproduction/` | The earlier AIQM1 benchmark of Chen *et al.* (2023), reproduced. Not the paper's figures. |
| `archive/v1_superseded/` | Superseded duplicates, kept for provenance. |

Three working documents at the root, dated 2026-09-23 and written in Chinese, record where the supplementary results will enter the figures (`FIGURE_PLAN`), which calculations are still missing (`MISSING_CALCULATIONS`) and what comes next (`NEXT_STEPS`).

[`CHANGELOG.md`](CHANGELOG.md) records what changed between releases — including
the wholesale replacement of all 39 541 geometries and the old-to-new path map.

---

## Reading the data

Everything is in **kcal/mol**. Three conventions will otherwise trip you up.

**Method columns mean opposite things in the two file families.** In
`*-reaction.csv` they are **signed errors** (method − reference). In
`*-mol.csv` they are **total energies**, of order −10⁵ kcal/mol. A mean
absolute error is therefore `df[method].abs().mean()` on a reaction file and
nothing of the sort on a molecule file.

**`ref` is the raw electronic barrier `E_TS − E_R`, not the published `dE0`.**
The RDB7 data descriptor's target adds a zero-point correction and sits
3.933 kcal/mol lower on average. Published machine-learning results on RDB7 are
all on `dE0`; numbers computed against `ref` are a different quantity and are
not directly comparable.

**Difficulty tiers are assigned per direction, not per reaction.** The forward
and backward barriers of the same reaction can land in different tiers.

`NN_1`…`NN_8` are the AIQM1 ensemble members and `std` their standard
deviation; a prediction is called confident when `std ≤ 5.35 kcal/mol`.

---

## Provenance

The benchmark tables derive from the Supporting Information of Chen *et al.*,
*J. Chem. Phys.* **158**, 074103 (2023), included as
`data/benchmarks/Data_GMTKN55_dissociation.xlsx`. The underlying reaction set
is Spiekermann *et al.*, *Sci. Data* **9**, 417 (2022). The difficulty tiers
follow Liu *et al.*, *Phys. Chem. Chem. Phys.* **27**, 13326 (2025).

---

## Reproducing

```bash
pip install -r requirements.txt
python reproduction/scripts/fig2_table_heatmap.py --dataset full
```

Every script in `reproduction/scripts/` takes `--dataset {full,easy,intermediate}`
and an optional `--outdir`, and writes to `reproduction/results/`. Shared
constants — the 5.35 kcal/mol threshold, the 1.4826 MAD factor, the barrier
bins, the palette — are in `reproduction/scripts/rdb7plots/config.py`.

Mean absolute errors to check a fresh run against:

| Subset | N | AIQM1 | ANI-1ccx | GFN2-xTB | ODM2 | ODM2\* |
|---|---|---|---|---|---|---|
| Green24k | 23 838 | 8.76 | 13.51 | 8.84 | 10.89 | 10.96 |
| easy | 10 411 | 7.22 | 11.73 | 8.27 | 10.21 | 10.17 |
| intermediate | 9 755 | 8.87 | 13.45 | 9.12 | 10.78 | 10.87 |

The paper's own figures are built by `paper/figures/scripts/`, not by these.

---

## Data availability

Everything supporting the manuscript is in this repository. **Before
submission this repository must be deposited so that it has a persistent
identifier** — a GitHub URL is not an archival citation, and Nature-family
journals expect a DOI in the Data Availability statement. No DOI has been
minted yet.

Known gaps:

* `data/benchmarks/Green-mol.csv` and `Data_GMTKN55_dissociation.xlsx` were
  once truncated to 2-byte placeholders by a botched web rename and were
  restored from git history (`git cat-file -p 4c7c1d3` and `bf99c6c`). Both are
  intact; the scripts warn and skip rather than crash if either is empty again.
* `archive/v1_superseded/Barrier_height_MAE_with_UQ_Green.csv` labels its row
  `Green24k` but holds the **intermediate** numbers. Use
  `reproduction/results/intermediate/`.
* `calculations/UCCSDpT_F12_demo/` carries ~75 MB of regenerable ORCA `.gbw`
  and `.densities` restart files; they are gitignored but already tracked.

---

## Licence and citation

Code is under [Apache-2.0](LICENSE). **The licence for the data has not been
settled** — a CC-BY licence is the norm for research data, and the terms of the
upstream RDB7 release need checking before this repository is made public.

A citation file will be added when the manuscript has a DOI.
