**PARC F12a retraining: 10-epoch accuracy check and comparison with the historical model**

Date of analysis: 2026-11-11. This report evaluates only the fixed epoch-10 EMA weights; weights from the subsequent continued training are not included.

**Conclusion: the results are plausible. Overall MAE and test-set RMSE are better than for the historical model, but not every metric improves, and the results do not show convergence.** Random-split validation and test errors are similar; the reactant-grouped five-fold errors are slightly higher, as expected for a stricter generalization task. For all six models, the best checkpoint within the first 10 epochs, selected by validation total-energy MAE, is epoch 10.

Three scoring schemes are compared. Old model/F12b: the original historical report. Old model/F12a: the fixed old predictions rescored against F12a reference values. New model/F12a: this retraining on F12a labels. Below, "old → new" refers to the same reactions and the same F12a reference values. All energy differences are in kcal/mol.

**Validation MAE, compared fold by fold. The five validation folds must not be pooled as an independent test set.**

| Model | Validation reactions | Old original F12b fwd/bwd | Old rescored F12a fwd/bwd | New F12a fwd/bwd | New best-energy epoch |
| --- | --- | --- | --- | --- | --- |
| random | 1190 | 0.8353 / 0.8702 | 0.8370 / 0.8638 | 0.7810 / 0.8137 | 10 |
| fold1 | 1168 | 0.9762 / 1.0173 | 0.9720 / 1.0119 | 0.8658 / 0.9095 | 10 |
| fold2 | 1157 | 0.9334 / 0.9523 | 0.9382 / 0.9496 | 0.9357 / 0.9314 | 10 |
| fold3 | 1166 | 0.9430 / 0.9375 | 0.9202 / 0.9297 | 0.8595 / 0.8841 | 10 |
| fold4 | 1085 | 0.9356 / 1.0013 | 0.9094 / 0.9543 | 0.8730 / 0.9043 | 10 |
| fold5 | 1207 | 0.9571 / 1.0169 | 0.9680 / 1.0193 | 0.9132 / 0.9418 | 10 |

Across-fold mean ± sample standard deviation of five-fold validation MAE: forward, old 0.9416±0.0279 → new 0.8894±0.0333; backward, old 0.9729±0.0401 → new 0.9142±0.0228. This standard deviation describes variation between folds, not the uncertainty from retraining with different random seeds.

**Other validation metrics, same F12a scheme:**

| Model | Direction | RMSE old→new | R² old→new | Bias old→new | P95 absolute error old→new |
| --- | --- | --- | --- | --- | --- |
| random | forward | 1.2587 → 1.2320 | 0.996895 → 0.997026 | +0.0255 → -0.1700 | 2.5183 → 2.4833 |
| random | backward | 1.2918 → 1.2624 | 0.997879 → 0.997974 | +0.0257 → -0.1211 | 2.5785 → 2.4115 |
| fold1 | forward | 1.3982 → 1.2660 | 0.996468 → 0.997104 | -0.1665 → -0.1438 | 2.9172 → 2.8283 |
| fold1 | backward | 1.4994 → 1.3378 | 0.997145 → 0.997728 | -0.1102 → -0.0807 | 2.9702 → 2.8089 |
| fold2 | forward | 1.4647 → 1.4775 | 0.995717 → 0.995642 | +0.0027 → -0.0827 | 2.9604 → 2.6814 |
| fold2 | backward | 1.4304 → 1.4150 | 0.997299 → 0.997357 | -0.0494 → -0.0313 | 3.0130 → 2.7679 |
| fold3 | forward | 1.3955 → 1.2877 | 0.996167 → 0.996736 | -0.2926 → -0.2648 | 2.6392 → 2.5265 |
| fold3 | backward | 1.4148 → 1.3042 | 0.997124 → 0.997556 | -0.1562 → -0.1510 | 2.6863 → 2.4862 |
| fold4 | forward | 1.4708 → 1.4004 | 0.995466 → 0.995889 | -0.1725 → -0.2195 | 2.5800 → 2.6747 |
| fold4 | backward | 1.5584 → 1.4147 | 0.996989 → 0.997518 | -0.1900 → -0.1809 | 2.6150 → 2.7404 |
| fold5 | forward | 1.4130 → 1.3759 | 0.996007 → 0.996214 | +0.1281 → -0.1070 | 2.6224 → 2.7395 |
| fold5 | backward | 1.4622 → 1.4340 | 0.997311 → 0.997413 | -0.0049 → -0.0640 | 2.8611 → 2.9932 |

For fold 2, forward validation MAE falls by only about 0.0025, RMSE rises from 1.4647 to 1.4775 and R² falls slightly, so this fold does not improve on all metrics. Bias is defined as prediction − reference; negative values mean the barrier is underestimated.

**Fixed test sets:** the random test set has 1,192 reactions; the five-fold OOF set has 11,916 reactions, each in the outer test set of its model exactly once, covering 1,155 reactant-geometry groups.

| Set | Direction | Old F12b MAE | F12a MAE old→new | MAE reduction | RMSE old→new | Bias old→new | R² old→new |
| --- | --- | --- | --- | --- | --- | --- | --- |
| random | forward | 0.8396 | 0.8516 → 0.7812 | 8.26% | 1.2340 → 1.1937 | +0.0500 → -0.1338 | 0.996924 → 0.997122 |
| random | backward | 0.8845 | 0.8914 → 0.8073 | 9.43% | 1.2795 → 1.2178 | +0.0449 → -0.0755 | 0.997896 → 0.998093 |
| cv5_oof | forward | 0.9597 | 0.9524 → 0.9102 | 4.43% | 1.4156 → 1.3712 | -0.1195 → -0.1668 | 0.996016 → 0.996262 |
| cv5_oof | backward | 1.0041 | 0.9875 → 0.9294 | 5.89% | 1.4512 → 1.3967 | -0.1168 → -0.1150 | 0.997270 → 0.997471 |

Limitations: the random-test forward bias changes from +0.0500 to −0.1338 and the five-fold forward bias from −0.1195 to −0.1668, so systematic underestimation increases. A lower overall MAE does not imply a smaller bias. For the new five-fold models, about 68.9%/68.6% of forward/backward prediction errors are at most 1 kcal/mol; the P95 errors are 2.73/2.79 and the maxima 15.15/15.44. A mean MAE below 1 does not mean every reaction meets that threshold. All prediction errors are retained; no outliers were removed post hoc based on error size.

**Paired statistics:** reactant-geometry groups are the resampling unit; 10,000 bootstrap replicates with fixed random seed 20261111. The intervals refer to the paired errors of these trained models and do not cover variation from retraining or different random seeds.

| Set | Direction | Geometry groups | ΔMAE new−old | 95% paired group bootstrap CI |
| --- | --- | --- | --- | --- |
| random_val | forward | 705 | -0.0560 | [-0.0874, -0.0243] |
| random_val | backward | 705 | -0.0501 | [-0.0830, -0.0173] |
| random_test | forward | 722 | -0.0704 | [-0.1036, -0.0373] |
| random_test | backward | 722 | -0.0840 | [-0.1188, -0.0498] |
| cv5_oof | forward | 1155 | -0.0422 | [-0.0529, -0.0317] |
| cv5_oof | backward | 1155 | -0.0581 | [-0.0695, -0.0465] |

For both directions on the random test set and the five-fold OOF set, the ΔMAE intervals lie below zero, supporting a real reduction in the mean error of these fixed models. The reduction cannot be attributed entirely to the F12a labels: this environment uses fairchem-core 2.10.0, the historical code version and database order are not guaranteed to be identical, and no strict ablation retraining that changes only the labels was performed.

**Best checkpoint and convergence:**

| Model | New best epoch | step | Epoch 9 energy MAE/eV | Epoch 10 energy MAE/eV | Reduction 9→10 | Historical checkpoint evidence |
| --- | --- | --- | --- | --- | --- | --- |
| random | 10 | 19780 | 0.01665777 | 0.01652198 | 0.82% | 10 epochs FINAL; best epoch unknown |
| fold1 | 10 | 17350 | 0.01949702 | 0.01928251 | 1.10% | 10 epochs FINAL; best epoch unknown |
| fold2 | 10 | 17180 | 0.01982421 | 0.01972303 | 0.51% | 10 epochs FINAL; best epoch unknown |
| fold3 | 10 | 17300 | 0.01853271 | 0.01842314 | 0.59% | 10 epochs FINAL; best epoch unknown |
| fold4 | 10 | 17650 | 0.02077758 | 0.02067332 | 0.50% | 10 epochs FINAL; best epoch unknown |
| fold5 | 10 | 17340 | 0.01842414 | 0.01824709 | 0.96% | 10 epochs FINAL; best epoch unknown |

"Best" refers to the per-structure total-energy validation MAE in the training log, not the reaction-barrier MAE. Barriers were computed in full only for epoch 10, so the epoch with the best barrier accuracy among epochs 1–10 is unknown. From epoch 9 to 10 the energy error still falls by about 0.50%–1.10%; improvement has slowed, but there is no evidence of 20 consecutive epochs without improvement or of overfitting.

The historical archive contains final-model predictions and the 10-epoch configuration but no verifiable full per-epoch validation curve, so the old best epoch cannot be given. An additionally inspected reaction-aware step17000 archive has all forward predictions equal to zero and backward predictions near zero; the cause has not been verified, and this file cannot be used to reconstruct a valid barrier learning curve. This comparison uses the FINAL and full five-fold OOF predictions on which the historical manuscript and repository summaries are based.

Historical per-structure energy predictions and full validation logs were also not archived, so the old and new "all-structure per-structure energy MAE" cannot be strictly recomputed and compared item by item. The reconstructable errors for R, TS and summed product-fragment energies are in component_energy_mae.csv; the summed-product error must not be read as a per-fragment error. All available barrier metrics are listed in all_metrics.csv under the three schemes: old F12b, old rescored F12a and new F12a.

**Computation and verification:** the original training splits are unchanged; geometries and F12a labels come from a frozen manifest. In each validation database, the explicit Subset indices match the manifest energy labels one by one; R and TS are one structure each, and P is summed over fragments. The old and new reaction IDs for the random split and five folds are identical; no checkpoint was selected using the test set. Independent inference with all six models reproduces the official validation total-energy MAE with a maximum difference of 2.21×10⁻⁸ eV. Inference uses EMA weights, charge=0 and spin=0, consistent with the historical training transform.

The data comprise 39,511 structures and 11,916 complete reactions. Of the original 11,926 reactions, 10 incomplete reactions are excluded using the existing exclusion table: 145, 1632, 6781, 7290, 9062, 9211, 9220, 9877, 10561, 10784. No new exclusions were made. The pretrained UMA, data splits, seeds and main hyperparameters match the historical settings; the historical normalizer index convention is retained, so this is not a hyperparameter-correction experiment.

As of 2026-11-11 07:46 UTC, the six 20-epoch continuation runs are still running, at about epoch 11.26–11.52. They were not paused or modified for this analysis, and neither a 100-epoch limit nor early stopping has been set. If training is extended, we recommend computing forward and backward validation MAE every epoch, saving the best checkpoint by their mean, and counting consecutive epochs without meaningful improvement up to 20; the test sets should be used only for fixed milestone evaluations.

**Reproducibility files:**

- [All error metrics](all_metrics.csv): MAE, RMSE, R², Bias, MedianAE, P90AE, P95AE, MaxAE and fraction of errors ≤1, for validation/test of each fold and for OOF.

- [Per-checkpoint records](checkpoint_comparison.csv) and [training validation log](training10_validation_history.json).

- [Paired bootstrap](paired_cluster_bootstrap.csv), [five-fold mean and standard deviation](fold_mean_std.csv), [OOF per-reaction paired results](paired_cv5_oof.csv).

- [Comparison figure PNG](accuracy_comparison.png) / [PDF](accuracy_comparison.pdf), [validation curves for the first 10 epochs](validation_history.png).

- random/ and fold1/–fold5/ contain per-structure predictions, barriers, COMPLETE.json and inference logs. An assertion failure on the model index in the first random-split inference log has been fixed; the final completion markers and the reproduction of the official errors pass.

- historical/manifest.json pins the historical source version `2aa01d212e019e7ed576860615c221069e5ab7ce` and its SHA256; checksums of all local analysis files are in SHA256SUMS.

- Scripts: ../../scripts/evaluate_baseline10.py, ../../scripts/compare_accuracy10.py, ../../scripts/render_accuracy_report.py.

This report and the new figures exist only in a separate analysis directory; Overleaf and GitHub were not modified.
