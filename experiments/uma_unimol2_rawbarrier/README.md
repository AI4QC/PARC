# RDB7 Final Results

## 0. How to read these results

An archive of results from UMA and Uni-Mol2 experiments that were trained and
evaluated on separate GPU infrastructure. The directory holds the configs,
the dataset manifest, the per-reaction predictions and the LaTeX tables; the
model checkpoints and LMDB databases live on the training machine, and the
absolute paths inside the scripts and its README refer to that machine. Treat
this as a record of what was run, not as something to re-run here.

Target: the raw electronic forward barrier `ΔE‡ = E_TS − E_R`, in kcal/mol.
11 916 complete reactions, split by reaction into 9 534 train / 1 190
validation / 1 192 test. Ten reactions are excluded for being incomplete —
`rxn009220` has only a reactant, three lack a transition state and six lack a
product.

Test-set performance (kcal/mol, N = 1192):

| Model | Fwd MAE | Fwd RMSE | Fwd R² | Bwd MAE |
|---|---:|---:|---:|---:|
| Reaction-aware UMA final | 0.84 | 1.23 | 0.9970 | 0.88 |
| UMA-S-1p1 pretrained | 1.90 | 2.60 | 0.9864 | 1.84 |
| Previous UMA fine-tune | 2.10 | 2.90 | 0.9831 | 2.07 |
| Uni-Mol2 raw-barrier | 6.49 | 11.10 | 0.7520 | — |

Two things worth knowing when reading these numbers:

* The **pretrained** UMA-S-1p1 already beats the earlier fine-tune (1.90 vs
  2.10); only the reaction-aware retraining improves on it.
* The split is random with respect to difficulty, so the test set is 49.7 %
  easy / 37.9 % intermediate / 12.3 % unclassified — roughly the whole-set
  proportions. The headline MAE is therefore a mixed-difficulty average. The
  per-tier breakdown was 0.76 / 0.80 / 1.27 kcal/mol for easy / intermediate /
  unclassified (from the September draft's analysis tables, since removed).

The experiment's manifest and this repository's data agree exactly: its
`ref_kcal_mol` column is row-for-row identical to `ref` in
`data/benchmarks/Green-mol.csv`, and the `E_TS − E_R` it derives matches the `ref`
column of `data/benchmarks/Green-reaction.csv` to within rounding (±0.0001 kcal/mol).
That confirms the `ref` column of the reaction files **is** the raw electronic
forward barrier — not the `dE0` target used in an earlier Uni-Mol2 run, which
is a different quantity and should not share a column with these results.

---

---

## 1. Final comparison protocol

All directly comparable forward-barrier results use the same definition:

\[
\Delta E^\ddagger_{\mathrm{forward}}
=
E_{\mathrm{TS}} - E_{\mathrm{R}}
\]

Unit: kcal/mol.

The final reaction-aware dataset contains:

- Total complete reactions: 11,916
- Train: 9,534
- Validation: 1,190
- Test: 1,192

The same 1,192 test reactions are used for the final forward-barrier comparison.

Excluded incomplete reactions:

145, 1632, 6781, 7290, 9062, 9211, 9220, 9877, 10561, 10784

---

## 2. Reaction-aware split target statistics

Raw forward barrier target: E_TS - E_R

Train:
- N = 9534
- mean = 83.958993167610 kcal/mol
- std = 22.454521553924 kcal/mol
- min = 11.114800000010
- max = 189.561900000001

Validation:
- N = 1190
- mean = 83.948807974790 kcal/mol
- std = 22.623023662369 kcal/mol

Test:
- N = 1192
- mean = 83.970394597315 kcal/mol
- std = 22.284988302126 kcal/mol

---

## 3. Final forward-barrier test results

| Method | N | MAE | RMSE | R2 | Bias |
|---|---:|---:|---:|---:|---:|
| UMA-S-1p1 pretrained | 1192 | 1.896587 | 2.600404 | 0.986384 | +0.745906 |
| Previous UMA fine-tune | 1192 | 2.095153 | 2.898420 | 0.983084 | -0.840171 |
| Reaction-aware UMA final | 1192 | 0.839568 | 1.225981 | 0.996973 | -0.084371 |
| Uni-Mol2 raw-barrier | 1192 | 6.491100 | 11.096820 | 0.752050 | -0.875989 |

All MAE, RMSE, and Bias values are in kcal/mol.

---

## 4. UMA forward and backward results

| Method | Fwd MAE | Fwd RMSE | Fwd R2 | Fwd Bias | Bwd MAE | Bwd RMSE | Bwd R2 | Bwd Bias |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| UMA-S-1p1 pretrained | 1.896587 | 2.600404 | 0.986384 | +0.745906 | 1.836039 | 2.558519 | 0.991627 | +0.411791 |
| Previous UMA fine-tune | 2.095153 | 2.898420 | 0.983084 | -0.840171 | 2.074427 | 2.881912 | 0.989377 | -0.474647 |
| Reaction-aware UMA final | 0.839568 | 1.225981 | 0.996973 | -0.084371 | 0.884493 | 1.280262 | 0.997903 | -0.111086 |

---

## 5. Final UMA model

Final model:

`uma_rdb7_reaction_aware_FINAL.pt (stored on the training machine; not included here)`

Training configuration:

`uma_rdb7_reaction_aware_FINAL_train.yaml`

Data configuration:

`uma_rdb7_reaction_aware_FINAL_data.yaml`

Final reaction-aware manifest:

`rdb7_uma_reaction_aware_manifest.csv`

Final test predictions:

`uma_reaction_aware_FINAL_test_barrier_predictions.csv`

Final validation predictions:

`uma_reaction_aware_FINAL_valid_barrier_predictions.csv`

---

## 6. Uni-Mol2 raw-barrier experiment

Task name:

`rdb7_rawbarrier`

Input representation:

Transition-state geometry.

Training target:

`E_TS - E_R`

Training normalization:

- mean = 83.958993167610
- std = 22.454521553924

Architecture:

`unimol2_84M`

Pretrained checkpoint:

`Uni-Mol2 checkpoint_84m.pt`

Training settings:

- epochs = 40
- batch size = 16
- update frequency = 2
- effective batch size ~= 32
- learning rate = 1e-4
- optimizer = Adam
- LR scheduler = polynomial decay
- warmup ratio = 0.06
- seed = 0
- fp16 = enabled

Best validation checkpoint:

`Uni-Mol2 best checkpoint`

Best epoch:

39

Best validation MAE:

6.53196 kcal/mol

Test predictions:

`unimol2_rdb7_rawbarrier_test_predictions.csv`

Test metrics:

- N = 1192
- MAE = 6.49110 kcal/mol
- RMSE = 11.09682 kcal/mol
- R2 = 0.75205
- Bias = -0.875989 kcal/mol

---

## 7. Final result tables

Forward comparison CSV:

`rdb7_forward_barrier_final_comparison.csv`

Forward comparison LaTeX:

`rdb7_forward_barrier_final_comparison.tex`

UMA forward/backward CSV:

`rdb7_uma_forward_backward_final_comparison.csv`

UMA forward/backward LaTeX:

`rdb7_uma_forward_backward_final_comparison.tex`

Standalone LaTeX wrapper:

`rdb7_results_tables.tex`

---

## 8. Important note about the old Uni-Mol2 result

The previous Uni-Mol2 experiment used the RDB7 `dE0` target.

That target is not numerically identical to the raw electronic forward barrier:

`E_TS - E_R`

Therefore, the old Uni-Mol2 dE0 result should NOT be placed in the same main comparison column as the final raw-barrier results.

The final fair Uni-Mol2 comparison is the retrained `rdb7_rawbarrier` experiment reported above.
