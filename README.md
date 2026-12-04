<p align="center">
  <img src="assets/parc-lockup-stacked.svg"
       alt="PARC — pathway ranking at coupled-cluster accuracy"
       width="380">
</p>

# PARC

Supporting data, reference calculations and code for:

> **Fast Reaction Energetics and Pathway Ranking at Coupled-Cluster Accuracy.**
> Preprint: [arXiv:2612.05372](https://arxiv.org/abs/2612.05372) (2026).
> Prepared for *JACS*; not yet submitted. The manuscript is not in this
> repository; its figure source data are in [`figure_data/`](figure_data/).

PARC is the universal interatomic potential UMA (UMA-S-1p1) fine-tuned on
CCSD(T)-F12a total energies of 9 534 gas-phase reactions from the revisited
RDB7 dataset, with no forces. One model supplies forward barriers, backward
barriers and reaction energies from supplied geometries. All errors below are
in kcal/mol against CCSD(T)-F12a electronic energies.

| Test | Reactions | Forward MAE | Backward MAE | Reaction-energy MAE | Pairs with 2 ≤ gap < 5 ordered correctly |
|---|---:|---:|---:|---:|---:|
| Reaction-level test split | 1 192 | **0.59** | **0.63** | 0.21 | 63 / 64 |
| Reactant-grouped five-fold, out-of-fold | 11 916 | **0.72** | **0.73** | 0.26 | 6 058 / 6 224 (97.3 %) |

Pathway pairs closer than 2 kcal/mol are harder: 77.5 % are ordered correctly
in the grouped test. Combined with published thermal and solvent corrections,
PARC gives a reaction-balanced MAE of 1.92 kcal/mol in activation free energies
derived from experimental solution-phase rate constants (four reactions, 65
conditions), against 2.97–4.47 kcal/mol for four DFT functionals. Once loaded, it
evaluates the 21 reactant and transition-state records of that comparison
22.5 times faster than GPU-accelerated B3LYP on the same GPU.

**PARC** names both the fine-tuned model and this repository; **rRDB7** is the
dataset (RDB7 as revisited by Liu *et al.*). Older files call the model
**UMA-FT**, and files dated before November 2026 report an earlier model with
forward and backward MAEs of 0.84 and 0.88 kcal/mol. Those numbers are
superseded by the table above.

---

## What is here

| Path | Contents |
|---|---|
| [`figure_data/`](figure_data/) | **Figure source data.** Per-panel CSVs and plotting scripts for Figures 1–4 and the SI figures, the experimental-rate comparison, selectivity application and timing benchmarks behind Figure 5 (`experimental/`), and numerical audits with training and data-preparation code (`evidence/`). See its README. |
| [`experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13/`](experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13/) | **Results behind the current manuscript.** Predictions, metrics, bootstrap intervals, fold summaries, training histories, configurations and code for PARC and Uni-Mol2: one reaction-level split and five reactant-grouped folds each, 100 epochs. Model weights are not in Git. See its README. |
| `data/benchmarks/` | Barrier-height tables: Green24k (`Green-reaction.csv`, 23 838 rows), GMTKN55 (79 reactions), BH9 (203), plus the Supporting Information spreadsheet they derive from. |
| [`data/blind_test/`](data/blind_test/) | **External blind-test set.** 253 barriers from BH9 (DLPNO-CCSD(T)/CBS) and GMTKN55 with high-level references, filtered to neutral, closed-shell H/C/N/O species; 439 structures (3–63 atoms) with geometries, sizes, SHA256 and an overlap audit against rRDB7. The 224-barrier primary subset is for accuracy tests beyond the rRDB7 size range; the sorted structure list doubles as a timing set. No model predictions yet. See its README. |
| `data/tiers/` | Green24k split by difficulty: easy (10 411), intermediate (9 755). The remaining 3 672 reaction directions are unclassified. |
| `data/geometries/` | `RDB7_xyz.zip` (11 926 reactions, 39 541 `.xyz`), `RDB7_xyz_old.zip` (superseded), `diff_new_TS_xyz_round1.zip` (854 transition states re-optimised at U-ωB97X-D3/def2-TZVP), `BHPERI_opt_xyz.zip`, `ethanol_dissociation.xyz`. |
| `data/splits/` | Split definitions. `reactant_grouped_v1.json` keeps reactions that share a reactant together, for the test on unseen reactants. |
| [`calculations/UCCSDpT_F12_demo/`](calculations/UCCSDpT_F12_demo/) | CCSD(T)-F12 references for three suspected-multireference cases, with RHF / broken-symmetry UHF inputs and outputs. See its README. |
| [`calculations/d1_split/`](calculations/d1_split/) | Scripts that build the reactant-grouped split and summarize its results. |
| `calculations/d5_d6_analysis/` | Comparison of the fine-tuning runs, the transition-state error bottleneck, and barrier and ranking errors along the training checkpoints. |
| [`calculations/dft_supplement_2026-09-22/`](calculations/dft_supplement_2026-09-22/) | The supplementary DFT calculations on the 1,192 test reactions (3,475 unique structures): ORCA inputs as they were run, Slurm scripts, submission records, job status and the barrier tables in `results/`. The manuscript's matched DFT cohort (1,171 reactions, `figure_data/dft_matched_refreshed.csv`) is taken from `results/d2_barriers.csv` and `results/rks_barriers_failed.csv`. The raw ORCA outputs and logs (~1 GB) are not in Git. See its README. |
| [`experiments/uma_unimol2_rawbarrier/`](experiments/uma_unimol2_rawbarrier/) | Earlier UMA and Uni-Mol2 predictions, configs and tables from the September runs, including the reactant-grouped retraining (`d1_strict_reactant_grouped/`) and the first grouped cross-validation (`d1_reactant_grouped_cv5/`). Superseded by `f12a_100epoch_2026-11-13/` above. `unimol2_rdb7_de0_2026-09-11/` is the Uni-Mol2 run against which the Uni-Mol2 baselines' initialization was checked. See its README. |
| `reproduction/` | The earlier AIQM1 benchmark of Chen *et al.* (2023), reproduced. Not the paper's figures. |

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

The manuscript's figures are not built by these. Figures 1–4 and the SI
figures come from `figure_data/main_figure_scripts/`, and Figure 5 from
`figure_data/experimental/scripts/`. The Figure 1–4 scripts are kept as a
record; the analysis tables they read are not in this repository, so the
per-panel CSVs in `figure_data/` are the record of what each panel shows.

---

## Data availability

The data and code supporting the manuscript are in this repository. **Before
submission this repository must be deposited so that it has a persistent
identifier** — a GitHub URL is not an archival citation, and the Data
Availability statement should cite a DOI. No DOI has been
minted yet.

Known gaps:

* `data/benchmarks/Green-mol.csv` and `Data_GMTKN55_dissociation.xlsx` were
  once truncated to 2-byte placeholders by a botched web rename and have been
  restored. Both are intact; the scripts warn and skip rather than crash if
  either is empty again.
* `calculations/UCCSDpT_F12_demo/` holds ORCA and Q-Chem inputs and outputs
  only; the ORCA `.gbw` and `.densities` restart files are regenerable from
  them and are not included.
* `calculations/dft_supplement_2026-09-22/CHECKSUMS.sha256` records a
  non-empty `provenance/validation/shell_syntax.txt`, but the file was
  committed empty; that one entry fails `sha256sum -c`.
* Absolute paths of the machines the work ran on are replaced by placeholders
  such as `<EXPERIMENT_ROOT>`, `<WORKDIR>`, `<REPO_ROOT>` and `<CLUSTER_HOME>`.

---

## Licence and citation

Code is under [Apache-2.0](LICENSE). **The licence for the data has not been
settled** — a CC-BY licence is the norm for research data, and the terms of the
upstream RDB7 release need checking before this repository is made public.

If you use this data or code, please cite:

> X. Wu, X. Liu, M. Head-Gordon, L. Cheng, Z. Song. *Fast Reaction Energetics
> and Pathway Ranking at Coupled-Cluster Accuracy*. arXiv:2612.05372 (2026).

```bibtex
@misc{wu2026fastreactionenergeticspathway,
  title         = {Fast Reaction Energetics and Pathway Ranking at Coupled-Cluster Accuracy},
  author        = {Xinyi Wu and Xiao Liu and Martin Head-Gordon and Lixue Cheng and Zhilong Song},
  year          = {2026},
  eprint        = {2612.05372},
  archivePrefix = {arXiv},
  primaryClass  = {cond-mat.mtrl-sci},
  doi           = {10.48550/arXiv.2612.05372},
  url           = {https://arxiv.org/abs/2612.05372}
}
```
