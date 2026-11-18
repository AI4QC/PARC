# F12a training and evaluation, 2026-11-13

Final results for PARC and Uni-Mol2: one random split and five grouped folds per
model, all trained to 100 epochs. Checkpoints were selected using validation
metrics. All barrier and reaction-energy errors below are in **kcal/mol** against
CCSD(T)-F12a electronic energies. Energy validation logs separately use eV per
structure. The historical F12b models are rescored against the same F12a
references for comparison; this does not change their training labels.

| Cohort | Reactions | PARC forward MAE | PARC backward MAE | Uni-Mol2 forward MAE |
|---|---:|---:|---:|---:|
| Random test | 1,192 | 0.593651 | 0.629483 | 5.574593 |
| Pooled five-fold OOF | 11,916 | 0.716660 | 0.734910 | 6.261736 |
| Matched DFT | 1,171 | 0.594339 | 0.628313 | 5.586820 |

Random-test PARC forward/backward MAE previously was 0.851615/0.891386 after
rescoring the historical model against F12a. Training budgets and other protocol
details differ, so this comparison is not an isolated label-change experiment.
The matched DFT admission mask is unchanged. Missing historical cohort coverage
is recorded in `results/coverage.json`; missing entries are not fabricated.

## Files

- `results/`: complete prediction table (lossless gzip), metrics by tier and
  direction, selectivity, paired reactant-cluster bootstrap intervals, fold
  summaries, selected checkpoints, coverage, report and checksums.
- `training/`: measured validation histories, best epochs, configuration and
  environment provenance, and checkpoint hashes. `training/resolved/` contains
  the six recovered PARC configurations, READY records, continuation state, and
  losslessly compressed split manifests. The manifests reproduce the preparation
  hashes; absolute experiment-root prefixes in portable configurations are replaced
  by `<EXPERIMENT_ROOT>`. Raw server-log archives and model weights are not included.
- `epoch10/`: the earlier 10-epoch evaluation and comparison snapshot.
- `reproduction/`: controlled UMA multiplicity probe, complete restored UMA
  outputs, and comparison with all 1,192 archived test predictions.
- `code/`: training, resumption, early stopping, evaluation, scoring and tests.
  These are snapshots of the compute workflow. Original server paths are retained
  in runtime scripts/configurations and must be adapted for a new installation.
  SSH credentials and access helpers are not included.

The 12 selected model weight files (12.85 GB total) remain on the compute server.
`training/model_artifact_locations.json` records each exact path, size and SHA256;
the weight binaries are not stored in Git. Predictions and measured logs needed
to verify the published figures are included here.

## Baseline identity

The original pretrained UMA baseline was independently reproduced with the
official UMA-S-1p1 checkpoint, neutral charge and singlet multiplicity. Across all
1,192 archived test reactions, the maximum forward/backward reproduction
difference is below 0.000055 kcal/mol. Its signed gap from current PARC has
difficult-tier ROC AUC 0.876796. `UMA_pretrained` identifies the corrected complete
inference; `UMA_archived` retains the original prediction record for provenance.
PARC retains the conditioning used in its training. Diagnostic multiplicity-zero
pretrained outputs are excluded from the canonical result table and paper plots.

Uni-Mol2 uses the 84M backbone and source revisions corresponding to
`unimol2_rdb7_de0_2026-09-11`, initialized from the upstream **pretrained** weights,
not that experiment's RDB7-fine-tuned checkpoint. Details and hashes are in
`training/unimol_initialization.json`.

## Verify and plot

From the repository root, with Python, NumPy and pandas:

```bash
python experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13/verify_results.py
python PARC_JACS_Au/evidence/recompute_checks.py experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13/results/predictions.csv.gz
python PARC_JACS_Au/evidence/generate_supplement.py
```

The current manuscript and preserved redrawn figures are in `PARC_JACS_Au/` on
`Paper-new`. All panel data and measured learning histories are supplied in
`PARC_JACS_Au/figure_source_data/`. This branch also updates the associated main
text and SI descriptions. See the manuscript README for compilation.
