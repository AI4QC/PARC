# Figure data and audits

Source data, plotting scripts and numerical audits behind the figures of
*Fast Reaction Energetics and Pathway Ranking at Coupled-Cluster Accuracy*
([arXiv:2612.05372](https://arxiv.org/abs/2612.05372)). The manuscript itself
is not in this repository.

## Contents

| Path | Contents |
|---|---|
| `fig*.csv`, `figS*.csv` | Per-panel source data for Figures 1–4 and the SI figures. Each file holds the numbers one panel plots. |
| other `*.csv`, `data_summary.json` | Tables behind the DFT comparison (`dft_*.csv`), learning curves and checkpoint selection (`best_epochs.csv`, `*_validation.csv`), the grouped cross-validation comparison (`cv5_comparison.csv`) and energy residuals. |
| `main_figure_scripts/` | Plotting scripts for Figures 1–4 and SI Figures S1–S7, kept as a record. They are copies of the working scripts: paths in `common.py` must be adapted, and the analysis tables they read are not in this repository. The CSVs above are the record of what each panel shows. |
| `experimental/` | Figure 5: experimental-rate comparison (four reactions, 65 conditions), the cyclopentadiene + methyl vinyl ketone selectivity application and GPU single-point timings, with inputs, scripts, results and its own README. Its `SHA256SUMS.json` records the hashes of the package's data, scripts and results. |
| `evidence/` | Numerical audits: training and data-preparation code (`train.py`, `prepare_data.py`, `build_reactant_groups.py`, `build_reactant_grouped_cv5.py`), recomputed metrics and bootstrap tables, selected checkpoints, resolved training values and `recompute_checks.py`. |

## Data basis

- Model results: `experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13/`.
- DFT comparison: `calculations/dft_supplement_2026-09-22/`. `dft_matched_refreshed.csv`
  (1,171 reactions) is taken from that bundle's `results/d2_barriers.csv` and
  `results/rks_barriers_failed.csv`.
- The experimental comparison uses four DFT functionals: B3LYP, BVP86, ωB97X-D
  and ωB97X-D3.

## Repeating the audit

The audit reads 756,839 stored prediction rows, verifies 331 overall
MAE/RMSE/bias records, recomputes 22 ranking comparisons and confirms unique
11,916-reaction out-of-fold coverage for PARC and Uni-Mol2. Confidence
intervals come from the archived bootstrap outputs; the bootstrap is not rerun.

```bash
python figure_data/evidence/recompute_checks.py \
    experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13/results/predictions.csv.gz
```

Dependencies: Python, pandas, numpy.
