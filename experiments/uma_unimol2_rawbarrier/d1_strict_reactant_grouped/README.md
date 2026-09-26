# D1: Strict Reactant-Grouped Retraining

## Purpose

This directory records the first strict reactant-grouped retraining experiment
for the RDB7 UMA barrier study.

Unlike the earlier grouped evaluation, where an UMA model trained on the
original random reaction split was evaluated on a reactant-grouped test set,
this experiment retrains UMA from the pretrained UMA-S-1p1 checkpoint using
a split in which the held-out reactants are excluded from the training set.

This is therefore the first strict unseen-reactant retraining result used for
D1.

## Split

Split definition:

- source split file: `reactant_grouped_v1.json`
- grouped manifest: `rdb7_uma_reactant_grouped_manifest.csv`
- split unit: reaction, grouped by reactant identity
- training structures: 31,702
- validation reactions evaluated: 1,097
- strict test reactions evaluated: 1,252

The test-set reactant groups are held out from training.

## Model and training setup

Base model:

- UMA-S-1p1
- FairChem base commit:
  `21c61be936879d96fdab7098dde07933535cfe93`

Training protocol was matched to the historical final UMA fine-tuning run:

- optimizer: AdamW
- learning rate: 1e-4
- weight decay: 1e-3
- batch size: 16
- max neighbors: 300
- epochs: 10
- seed: 0
- evaluation interval: 500 steps
- checkpoint interval: 1000 steps
- total completed steps: 19,820
- task: system-level energy regression
- loss: per-atom MAE energy loss
- loss coefficient: 20

Training configuration:

`grouped_historical_full_10epoch.yaml`

Dataset configuration:

`uma_conserving_data_task_energy.yaml`

## Element references and normalization provenance

Element reference coefficients were fit only on the strict grouped training
partition using the FairChem linear least-squares procedure.

For the grouped training split, the fitted references include:

- H: -16.615160640864133
- C: -1034.2507039894845
- N: -1487.7851059270022
- O: -2044.8016259467588

The historical UMA fine-tuning pipeline used an energy scaling factor derived
from a manual residual calculation that indexed the fitted element-reference
array as `Z - 1`. FairChem itself applies element references with the correct
atomic-number indexing, `elem_refs[Z]`.

For the original random training split:

- historical scaling factor: 98.87184688824568
- correctly indexed per-atom residual standard deviation: 0.1975762117943096

For the strict grouped training split:

- historical-protocol scaling factor: 97.97934141035263
- correctly indexed per-atom residual standard deviation: 0.1959223225637134

The D1 experiment reported here intentionally uses the historical-protocol
scaling factor, 97.97934141035263, so that the training/optimization protocol
remains matched to the original final UMA experiment and the primary changed
factor is the data split.

A separate corrected-normalization smoke experiment was performed for
diagnostic purposes. Using the mathematically corrected ~0.196 eV/atom scale
with the historical learning rate and loss coefficient substantially changed
the optimization regime and produced severe reaction-barrier degradation after
500 steps. Those diagnostic runs are not used as the D1 result.

The historical scaling factor should therefore not be described as the true
per-atom residual standard deviation in manuscript text.

## Validation result

Strict reactant-grouped validation set:

- N = 1,097 reactions

Forward barrier:

- MAE = 0.9478275819 kcal/mol
- RMSE = 1.3870557361 kcal/mol
- R2 = 0.9964293650
- bias = -0.3949118839 kcal/mol

Backward barrier:

- MAE = 0.9847865670 kcal/mol
- RMSE = 1.4108926356 kcal/mol
- R2 = 0.9974119603
- bias = -0.3042899711 kcal/mol

Per-reaction predictions:

`grouped_historical_full10_valid_barriers.csv`

## Strict unseen-reactant test result

Strict test set:

- N = 1,252 reactions

Forward barrier:

- MAE = 0.9285471559 kcal/mol
- RMSE = 1.3613631400 kcal/mol
- R2 = 0.9961555055
- bias = -0.4009705190 kcal/mol

Backward barrier:

- MAE = 0.9358702620 kcal/mol
- RMSE = 1.3817074571 kcal/mol
- R2 = 0.9977082929
- bias = -0.3538741711 kcal/mol

Per-reaction predictions:

`grouped_historical_full10_STRICT_TEST_barriers.csv`

## Reaction-level bootstrap confidence intervals

Bootstrap unit: reaction

Number of bootstrap resamples: 10,000

Forward barrier:

- MAE = 0.928547 kcal/mol
- 95% CI = [0.874144, 0.985145] kcal/mol
- RMSE = 1.361363 kcal/mol
- 95% CI = [1.250570, 1.481784] kcal/mol
- bias = -0.400971 kcal/mol
- 95% CI = [-0.473021, -0.329540] kcal/mol

Backward barrier:

- MAE = 0.935870 kcal/mol
- 95% CI = [0.880343, 0.993936] kcal/mol
- RMSE = 1.381707 kcal/mol
- 95% CI = [1.264969, 1.507224] kcal/mol
- bias = -0.353874 kcal/mol
- 95% CI = [-0.428505, -0.280932] kcal/mol

Summary file:

`D1_strict_test_bootstrap_95CI.csv`

## Checkpoint

The final model checkpoint is intentionally not stored in Git because it is
approximately 1.1 GB.

Local recovery copy:

`~/Downloads/uma_recovery/D1_STRICT_REACTANT_GROUPED_FINAL/inference_ckpt.pt`

Local SHA256:

`a73cdf5384cdff76119ece875ad31403e038fb6b18a16f9249838821cb004afd`

The server-side original checkpoint, server-side archive copy, and local
recovery copy were verified to have this identical SHA256.

## Interpretation

This experiment demonstrates that the UMA fine-tuning pipeline remains
accurate when the model is retrained under a strict reactant-grouped split.

The strict unseen-reactant test MAEs are approximately 0.93 kcal/mol in both
directions, and the validation and test errors are similar in magnitude.

This result must be distinguished from the earlier grouped evaluation of the
random-split-trained model, because that earlier model had already seen
reactant groups overlapping the grouped evaluation set during training.

## Remaining D1 work

This directory records `reactant_grouped_v1`, the first formal strict split.

The current experimental plan calls for multi-fold reactant-grouped
retraining. The remaining folds have not yet been completed and should be
reported separately rather than treating this single split as a five-fold
result.
