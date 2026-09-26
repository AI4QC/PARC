# Figures

Every panel in every figure is plotted from measured values. No panel contains
synthetic, example or placeholder data. Each panel writes the numbers it plots
to `source_data/`, where the `data_status` column is `real` throughout.

## Regenerating

```bash
cd paper/figures/scripts
python fig1.py      # Figure 1
python fig2.py      # Figure 2
python fig3.py      # Figure 3
python fig4.py      # Figure 4
python figS.py      # Figures S1-S3 and the TOC graphic
```

Each script runs with no arguments and reads its inputs through paths relative
to the repository root. Output: `.pdf`, `.svg`, `.png` for every figure, plus a
600 dpi LZW TIFF for the main figures. Text is Arial throughout, embedded as
TrueType (`pdf.fonttype = 42`), and main figures are 7.0 in (178 mm) wide.

## Panel inventory

### Figure 1 — competing pathways and the performance of fast methods

| Panel | Content | Source data | Inputs |
|---|---|---|---|
| a | Workflow schematic | — (drawing only) | — |
| b | Forward barriers of the nine pathways of one C5H3NO reactant: CCSD(T)-F12a, GFN2-xTB, AIQM1 | `fig1b.csv` | `analysis/tables/fullset_forward_with_reactant_key.csv`, `data/geometries/RDB7_xyz.zip` |
| c | Gap between the two lowest CCSD(T)-F12a barriers per reactant, with cumulative curve; inset, pathways per reactant | `fig1c_gap.csv`, `fig1c_inset.csv` | `analysis/tables/fullset_forward_with_reactant_key.csv` |
| d | Pairwise ranking accuracy against the barrier difference. Circles, full set (72,512 pairs); diamonds, test set (709 pairs) | `fig1d_fullset.csv`, `fig1d_testset.csv` | `analysis/tables/competition_fullset_pairwise.csv`, `analysis/tables/test_set_merged_errors.csv` |

### Figure 2 — accuracy of the fine-tuned potential

| Panel | Content | Source data | Inputs |
|---|---|---|---|
| a | Parity plots for Uni-Mol2, pretrained UMA and UMA-FT on the 1,192 test reactions | `fig2a.csv` | `analysis/tables/test_set_merged_errors.csv` |
| b | Forward and backward MAE of all eight methods, 95% bootstrap intervals | `fig2b.csv` | `analysis/tables/overall_forward.csv`, `overall_backward.csv` |
| c | Forward-barrier MAE by reliability tier | `fig2c.csv` | `analysis/tables/by_class_forward.csv` |
| d, left | Validation forward and backward barrier MAE at four checkpoints of the fine-tuning run | `fig2d_left.csv` | `calculations/d5_d6_analysis/d5_finetuning_summary.csv` |
| d, right | Composition-detrended MAE of reactant, transition-state and product energies for the pretrained model, the first fine-tuning run and the final model | `fig2d_right.csv` | `analysis/tables/energy_error_decomposition.csv` |
| e | Forward-barrier MAE against the reference barrier range | `fig2e.csv` | `analysis/tables/by_barrier_bin_forward.csv` |

### Figure 3 — the diagnostic Delta

| Panel | Content | Source data | Inputs |
|---|---|---|---|
| a | Definition of Delta and its distribution over the three reliability tiers | `fig3a.csv` | `analysis/tables/test_set_merged_errors.csv` |
| b | ROC curves for identifying difficult-tier barriers with Delta and with three quantities that need the reference value | `fig3b.csv` | `analysis/tables/test_set_merged_errors.csv` |
| c | Precision and recall for the difficult tier against the threshold on Delta, with the 2 and 3 kcal/mol operating points | `fig3c.csv` | `analysis/tables/test_set_merged_errors.csv` |
| d | Mean signed forward-barrier error of the pretrained model and of UMA-FT by reliability tier | `fig3d.csv` | `analysis/tables/bias_by_class_forward.csv` |

### Figure 4 — consequences for kinetics and selectivity

| Panel | Content | Source data | Inputs |
|---|---|---|---|
| a | Rate error factor exp(MAE/RT) against temperature, 298-1500 K, for all eight methods | `fig4a.csv` | `analysis/tables/overall_forward.csv`, column `MAE` |
| b | Share of reactants whose lowest-barrier pathway is identified correctly. Upper group, test set (n = 308); lower group, full data set (n = 1,139). The two groups are not comparable | `fig4b.csv` | `analysis/tables/competition_testset_top1.csv`, `competition_fullset_top1.csv` |
| c | Predicted against reference reaction energy E(P) - E(R) for the 1,192 test reactions, pretrained UMA and UMA-FT | `fig4c.csv` | `experiments/uma_unimol2_rawbarrier/results/uma_pretrained_FINAL_test_barrier_predictions.csv`, `uma_reaction_aware_FINAL_test_barrier_predictions.csv`, columns `ref_R`, `pred_R`, `ref_P_sum`, `pred_P_sum` |
| d | Cumulative distribution of the absolute forward-barrier error for all eight methods, with the shares below 1 and 2 kcal/mol | `fig4d.csv` | `analysis/tables/test_set_merged_errors.csv`, the `*_f` signed-error columns |

Panel (a) is an upper-bound estimate obtained by transforming the measured
barrier MAE; no rate constant was computed. Panel (c) uses the same model that
produces the barriers, so the reaction energy is a difference of two predicted
total energies; for the pretrained model the level offset cancels in that
difference (mean offset -264.37 kcal/mol on reactants and -264.04 on products,
leaving a bias of +0.33).

### Supporting figures

| Figure | Content | Source data |
|---|---|---|
| S1 | Signed forward-barrier errors of AIQM1, ODM2, GFN2-xTB and ANI-1ccx by reliability tier | `figS1.csv` |
| S2 | Forward-barrier MAE against barrier height (a) and heavy-atom count (b) | `figS2a.csv`, `figS2b.csv` |
| S3 | Reactant against transition-state energy error for the three UMA models | `figS3.csv` |

The cumulative-error analysis that used to be Supporting Figure S2 is now
Figure 4(d) in the main text, and the remaining supporting figures were
renumbered: old S3 is now S2 and old S4 is now S3.

`TOC.png` / `TOC.pdf` is the table-of-contents graphic (3.25 x 1.75 in).

## What Figure 2(d, left) is and is not

It plots `calculations/d5_d6_analysis/d5_finetuning_summary.csv`, the validation
MAE at training steps 4,000, 8,000, 12,000 and at the final checkpoint of one
fine-tuning run. It is a training-progress curve. It is not a learning curve: no
model was trained on a reduced number of reactions, so it says nothing about how
accuracy depends on the amount of training data. The file only contains barrier
MAE, so no energy-MAE curve is drawn.

`calculations/d5_d6_analysis/d6_learning_curve.csv` labels its rows
`training_reactions = 4000, 8000, 9534`, but those rows come from the
`uma_polish4k`, `uma_polish8k` and final checkpoints of one run. They are
checkpoints, not data-size ablations, and that file is therefore not plotted
anywhere.
