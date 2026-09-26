# D1: Five-fold reactant-grouped cross-validation

This directory contains the strict five-fold reactant-grouped
cross-validation experiment for UMA-S-1p1 fine-tuning on rRDB7.

## Purpose

The original random reaction split allows pathways from the same
reactant to occur in both training and test sets. D1 evaluates
generalization to entirely unseen reactant groups.

This CV5 experiment is distinct from the earlier
`reactant_grouped_v1` strict 80/10/10 holdout experiment.

## Group definition

- Total reactions: 11,926
- Reactant groups: 1,155
- Group key: `reactant_group`
- All reactions sharing an identical reactant group remain in the
  same outer-test fold.

## Outer CV construction

The 1,155 sorted reactant groups are permuted with NumPy
`RandomState(42)` and divided with `np.array_split` into five
outer-test folds.

Each fold therefore contains 231 reactant groups.

Each reactant group, and therefore each reaction, appears in the
outer test set exactly once across the five folds.

Within each outer-training partition, 116 reactant groups are held
out for validation using the same deterministic seed-42 procedure.

## Training protocol

Each fold is trained independently from the UMA-S-1p1 pretrained
checkpoint.

The training protocol matches the historical final UMA fine-tuning
run:

- energy-only fine-tuning
- 10 epochs
- AdamW
- learning rate: 1e-4
- weight decay: 1e-3
- batch size: 16
- max neighbors: 300
- validation every 500 steps
- checkpoint every 1000 steps
- gradient clipping: 100
- cosine learning-rate schedule
- seed: 0

Fold-specific element reference energies are fitted using that
fold's training partition only.

For strict comparability with the historical final run, D1 uses the
historical pipeline scaling convention. Corrected normalization is
treated separately as a diagnostic and is not mixed into the D1 CV5
result.

## Current status

### Fold 1

Outer-test reactions: 2,381

Forward barrier:

- MAE: 1.002833645 kcal/mol
- RMSE: 1.498071021 kcal/mol
- R2: 0.995354611
- Bias: -0.365320288 kcal/mol

Backward barrier:

- MAE: 1.007631381 kcal/mol
- RMSE: 1.520502251 kcal/mol
- R2: 0.997208283
- Bias: -0.325711852 kcal/mol

Folds 2--5 are currently being trained.

## Final D1 outputs

After all five folds are complete, `aggregate_cv5_oof.py` produces:

- per-fold forward/backward metrics
- fold mean and standard deviation
- one out-of-fold prediction for every reaction
- overall OOF MAE
- overall OOF RMSE
- overall OOF R2
- overall OOF bias
- reaction-level bootstrap 95% confidence intervals
- integrity checks for duplicate or missing OOF reactions

The final OOF prediction table must contain exactly 11,926 unique
reaction IDs.
