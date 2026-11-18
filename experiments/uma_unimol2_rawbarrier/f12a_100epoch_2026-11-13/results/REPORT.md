# F12a common-reference comparison

All MAE/RMSE/Bias values are kcal/mol. Test sets are never used for model selection.
Random test (1192), matched DFT (1171), and grouped CV5 OOF (11916) are separate cohorts.
Historical error columns were converted back to predictions before F12a rescoring.
Pretrained UMA uses the official charge=0, multiplicity=1 molecular interface; archived predictions were independently reproduced.
Uni-Mol2 predicts only the forward barrier; no backward values are imputed.
Fresh Uni-Mol2 training starts from official 84M pretraining, never the historical RDB7 dE0 checkpoint_best.pt.
UniMol2_rawbarrier_F12b_archived denotes the separate later raw-barrier experiment; the September-11 dE0 experiment has a different target/split and is not mixed into this F12a comparison.
Geometry hashes define reactant groups. Reference ties are excluded; predicted ties are incorrect.
Numerical DFT exclusions are frozen from the manuscript. No exclusions based on model errors.
Read coverage.json for models unavailable on a complete cohort. Difficulty labels cover random-test reactions.

| Cohort | Model | Direction | N | MAE | RMSE | Bias |
|---|---|---|---:|---:|---:|---:|
| random_test | AIQM1 | forward | 1192 | 8.6711 | 10.9731 | 2.6842 |
| random_test | AIQM1 | backward | 1192 | 8.5118 | 10.8802 | 4.7860 |
| random_test | AIQM1 | reaction_energy | 1192 | 4.5131 | 7.2289 | -2.1018 |
| random_test | GFN2-xTB | forward | 1192 | 7.7015 | 10.3745 | 0.8732 |
| random_test | GFN2-xTB | backward | 1192 | 10.1422 | 13.4103 | -4.8328 |
| random_test | GFN2-xTB | reaction_energy | 1192 | 11.3895 | 15.2357 | 5.7060 |
| random_test | ODM2 | forward | 1192 | 11.5434 | 14.4309 | 1.4554 |
| random_test | ODM2 | backward | 1192 | 10.8116 | 13.6477 | 5.5433 |
| random_test | ODM2 | reaction_energy | 1192 | 10.4657 | 13.8553 | -4.0879 |
| random_test | ANI-1ccx | forward | 1192 | 13.7205 | 17.4832 | -1.8163 |
| random_test | ANI-1ccx | backward | 1192 | 12.9629 | 16.5796 | -4.0100 |
| random_test | ANI-1ccx | reaction_energy | 1192 | 7.5500 | 11.7874 | 2.1937 |
| random_test | UMA_archived | forward | 1192 | 1.9146 | 2.6455 | 0.8803 |
| random_test | UMA_archived | backward | 1192 | 1.8400 | 2.5807 | 0.5678 |
| random_test | UMA_archived | reaction_energy | 1192 | 1.3425 | 1.7844 | 0.3125 |
| random_test | PARC_old_random | forward | 1192 | 0.8516 | 1.2340 | 0.0500 |
| random_test | PARC_old_random | backward | 1192 | 0.8914 | 1.2795 | 0.0449 |
| random_test | PARC_old_random | reaction_energy | 1192 | 0.4086 | 0.5651 | 0.0051 |
| random_test | First_finetune | forward | 1192 | 2.0712 | 2.8609 | -0.7058 |
| random_test | First_finetune | backward | 1192 | 2.0685 | 2.8663 | -0.3187 |
| random_test | First_finetune | reaction_energy | 1192 | 1.0605 | 1.5579 | -0.3871 |
| random_test | UniMol2_rawbarrier_F12b_archived | forward | 1192 | 6.4836 | 11.0729 | -0.7416 |
| random_test | UMA_pretrained | forward | 1192 | 1.9146 | 2.6455 | 0.8803 |
| random_test | UMA_pretrained | backward | 1192 | 1.8400 | 2.5807 | 0.5678 |
| random_test | UMA_pretrained | reaction_energy | 1192 | 1.3425 | 1.7844 | 0.3125 |
| random_test | PARC_F12a | forward | 1192 | 0.5937 | 0.9907 | -0.0890 |
| random_test | PARC_F12a | backward | 1192 | 0.6295 | 1.0274 | -0.0433 |
| random_test | PARC_F12a | reaction_energy | 1192 | 0.2106 | 0.3525 | -0.0456 |
| random_test | UniMol2_F12a | forward | 1192 | 5.5746 | 10.3459 | -1.1180 |
| random_test | PARC_F12b_rescored | forward | 1192 | 0.8516 | 1.2340 | 0.0500 |
| random_test | PARC_F12b_rescored | backward | 1192 | 0.8914 | 1.2795 | 0.0449 |
| random_test | PARC_F12b_rescored | reaction_energy | 1192 | 0.4086 | 0.5651 | 0.0051 |
| matched_dft | AIQM1 | forward | 1171 | 8.6421 | 10.9626 | 2.7200 |
| matched_dft | AIQM1 | backward | 1171 | 8.5202 | 10.8902 | 4.7647 |
| matched_dft | AIQM1 | reaction_energy | 1171 | 4.4864 | 7.1930 | -2.0447 |
| matched_dft | GFN2-xTB | forward | 1171 | 7.7242 | 10.4017 | 0.8811 |
| matched_dft | GFN2-xTB | backward | 1171 | 10.1723 | 13.4300 | -4.8761 |
| matched_dft | GFN2-xTB | reaction_energy | 1171 | 11.4525 | 15.3084 | 5.7572 |
| matched_dft | ODM2 | forward | 1171 | 11.5350 | 14.4210 | 1.4257 |
| matched_dft | ODM2 | backward | 1171 | 10.7804 | 13.6048 | 5.4462 |
| matched_dft | ODM2 | reaction_energy | 1171 | 10.4754 | 13.8779 | -4.0205 |
| matched_dft | ANI-1ccx | forward | 1171 | 13.6302 | 17.3994 | -1.7720 |
| matched_dft | ANI-1ccx | backward | 1171 | 12.9548 | 16.5758 | -3.9993 |
| matched_dft | ANI-1ccx | reaction_energy | 1171 | 7.5182 | 11.7621 | 2.2273 |
| matched_dft | UMA_archived | forward | 1171 | 1.9140 | 2.6484 | 0.8898 |
| matched_dft | UMA_archived | backward | 1171 | 1.8428 | 2.5857 | 0.5682 |
| matched_dft | UMA_archived | reaction_energy | 1171 | 1.3371 | 1.7832 | 0.3216 |
| matched_dft | PARC_old_random | forward | 1171 | 0.8530 | 1.2377 | 0.0550 |
| matched_dft | PARC_old_random | backward | 1171 | 0.8906 | 1.2784 | 0.0440 |
| matched_dft | PARC_old_random | reaction_energy | 1171 | 0.4060 | 0.5594 | 0.0110 |
| matched_dft | First_finetune | forward | 1171 | 2.0719 | 2.8600 | -0.7149 |
| matched_dft | First_finetune | backward | 1171 | 2.0739 | 2.8735 | -0.3173 |
| matched_dft | First_finetune | reaction_energy | 1171 | 1.0549 | 1.5535 | -0.3976 |
| matched_dft | UniMol2_rawbarrier_F12b_archived | forward | 1171 | 6.4918 | 11.0872 | -0.7703 |
| matched_dft | DFT_wB97M-V | forward | 1171 | 1.8865 | 2.6152 | 0.8880 |
| matched_dft | DFT_wB97M-V | backward | 1171 | 1.8170 | 2.5558 | 0.5728 |
| matched_dft | DFT_wB97M-V | reaction_energy | 1171 | 1.3313 | 1.7755 | 0.3152 |
| matched_dft | UMA_pretrained | forward | 1171 | 1.9140 | 2.6484 | 0.8898 |
| matched_dft | UMA_pretrained | backward | 1171 | 1.8428 | 2.5857 | 0.5682 |
| matched_dft | UMA_pretrained | reaction_energy | 1171 | 1.3371 | 1.7832 | 0.3216 |
| matched_dft | PARC_F12a | forward | 1171 | 0.5943 | 0.9940 | -0.0865 |
| matched_dft | PARC_F12a | backward | 1171 | 0.6283 | 1.0265 | -0.0433 |
| matched_dft | PARC_F12a | reaction_energy | 1171 | 0.2088 | 0.3451 | -0.0432 |
| matched_dft | UniMol2_F12a | forward | 1171 | 5.5868 | 10.3687 | -1.1372 |
| matched_dft | PARC_F12b_rescored | forward | 1171 | 0.8530 | 1.2377 | 0.0550 |
| matched_dft | PARC_F12b_rescored | backward | 1171 | 0.8906 | 1.2784 | 0.0440 |
| matched_dft | PARC_F12b_rescored | reaction_energy | 1171 | 0.4060 | 0.5594 | 0.0110 |
| cv5_oof | AIQM1 | forward | 11916 | 8.8135 | 11.1748 | 2.9036 |
| cv5_oof | AIQM1 | backward | 11916 | 8.8352 | 11.2411 | 5.1682 |
| cv5_oof | AIQM1 | reaction_energy | 11916 | 4.4184 | 7.1990 | -2.2646 |
| cv5_oof | GFN2-xTB | forward | 11916 | 7.6454 | 10.2553 | 0.6580 |
| cv5_oof | GFN2-xTB | backward | 11916 | 9.9493 | 13.2280 | -4.9693 |
| cv5_oof | GFN2-xTB | reaction_energy | 11916 | 11.4294 | 15.5133 | 5.6273 |
| cv5_oof | ODM2 | forward | 11916 | 11.1148 | 14.0321 | 1.6300 |
| cv5_oof | ODM2 | backward | 11916 | 10.6978 | 13.5129 | 5.7273 |
| cv5_oof | ODM2 | reaction_energy | 11916 | 10.1497 | 13.3264 | -4.0973 |
| cv5_oof | ANI-1ccx | forward | 11916 | 13.7835 | 17.4780 | -1.6680 |
| cv5_oof | ANI-1ccx | backward | 11916 | 13.1484 | 16.9303 | -3.6352 |
| cv5_oof | ANI-1ccx | reaction_energy | 11916 | 7.6720 | 12.2935 | 1.9672 |
| cv5_oof | UMA_pretrained | forward | 11916 | 1.9068 | 2.7038 | 0.8473 |
| cv5_oof | UMA_pretrained | backward | 11916 | 1.8345 | 2.6201 | 0.5824 |
| cv5_oof | UMA_pretrained | reaction_energy | 11916 | 1.3172 | 1.7490 | 0.2650 |
| cv5_oof | PARC_F12a | forward | 11916 | 0.7167 | 1.1540 | -0.1330 |
| cv5_oof | PARC_F12a | backward | 11916 | 0.7349 | 1.1774 | -0.0870 |
| cv5_oof | PARC_F12a | reaction_energy | 11916 | 0.2645 | 0.4651 | -0.0460 |
| cv5_oof | UniMol2_F12a | forward | 11916 | 6.2617 | 10.9570 | -0.7846 |
| cv5_oof | PARC_F12b_rescored | forward | 11916 | 0.9524 | 1.4156 | -0.1195 |
| cv5_oof | PARC_F12b_rescored | backward | 11916 | 0.9875 | 1.4512 | -0.1168 |
| cv5_oof | PARC_F12b_rescored | reaction_energy | 11916 | 0.4622 | 0.6794 | -0.0027 |
