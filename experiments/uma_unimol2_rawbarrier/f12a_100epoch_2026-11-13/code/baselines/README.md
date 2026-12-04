# F12a baseline training and automatic continuation

Local: `<WORKDIR>/parc_f12a_20261110/baselines`

Server: `<EXPERIMENT_ROOT>/baselines`

## Start condition

All downstream inference, evaluation and new training start **only after all six
PARC 100-epoch runs have finished**. Reaching 100 epochs or early stopping under the
approved 20-epoch patience both count as a normal finish. Preparing the environment,
input data and CPU unit tests runs no scientific inference.

`supervise.py` checks all of the following: the six original processes are no longer
running, the current phase exited with code 0, `FINISHED.json`,
`COMPLETION_REASON.json`, the early-stop marker (where applicable), and
`COMPLETE/.metadata/state.json` of the best validation-barrier checkpoint. An abnormal
process exit does not release the gate. Each GPU keeps using the original project's
`records/gpuN.lock` so that jobs never share a card.

## Automatic tasks

1. Once the gate opens, run a small Uni-Mol2 GPU training and checkpoint read/write
   check, and rescore the fixed predictions against F12a. The small check is not part
   of the scientific results.
2. Each of the six cards evaluates the **best-validation-barrier PARC EMA** weights of
   random/fold1–5.
3. GPU 0 additionally runs fixed pretrained-UMA inference on the full data set; the
   other cards may move on to the next step.
4. Each card trains Uni-Mol2 84M on its split, then evaluates the checkpoint selected
   on the validation set.
5. Aggregate all baselines, five-fold OOF, per-fold mean/standard deviation, reaction
   energies, pathway ranking, top-1, difficulty groups (original random test set),
   reactant-cluster bootstrap, comparison tables and PNG/PDF figures.

The fixed baselines are: historical PARC, pretrained UMA, the first fine-tune,
historical Uni-Mol2, AIQM1, GFN2-xTB, ODM2, ANI-1ccx, and same-geometry
ωB97M-V/def2-TZVPD. Historical results are always rescored against F12a from their
recovered predictions; old error columns are never used as predictions. All matching
uses reaction IDs; Uni-Mol2 row numbers must never be used as row numbers of other
tables.

## Uni-Mol2 protocol and resumption

The model source was checked against the
[2026-09-11 experiment archive](../../../unimol2_rdb7_de0_2026-09-11/). That directory
records an **RDB7 dE0 fine-tuning experiment**: `checkpoint_best.pt` at epoch 40 holds
fine-tuned weights. All six new training runs start instead from the **official
Uni-Mol2-84M pretrained weights** before fine-tuning (historical file name
`checkpoint_84m.pt`). The architecture and the two upstream Uni-Mol/Uni-Core commits
match the archive.

The archive has no checksum of the original pretrained file, so the file in use cannot
be claimed byte-identical to the one used then; the file in use was verified against
the official published SHA256. The fine-tuned checkpoint hash recorded in the archive,
`f6a533902b27f29805c8faa80c2c1ffb191c70ab0fef1c2585a31e3b99c068dc`,
must not be used to initialize new training. Sources, code versions and the roles of
the two kinds of weights are recorded in `records/model_initialization.json`; the
training entry point and every configuration verify and store this information.

These runs use the same **F12a electronic barrier labels and splits** as PARC; the old
dE0 results are not mixed into the current comparison. The 6.49 in earlier tables comes
from a separate, later raw-barrier experiment; its output is now named explicitly
`UniMol2_rawbarrier_F12b_archived` rather than generically "old Uni-Mol2".

- Official 84M initialization weights, SHA256:
  `5b9241630f1cf0b173fb06d1e76096e5daf5f91c3e51b066ba69524dafe60e35`.
- Current PARC F12a TS coordinates, the same random split and five folds; hydrogens
  removed, centred, `drop_feat_prob=1`, no 2D coordinates. The official dropped-graph
  features and the simplified construction are tested tensor by tensor.
- Predicts only the electronic forward barrier `E_TS-E_R`, in kcal/mol; the mean and
  standard deviation are fitted on each fold's training set only.
- Official Uni-Mol2 model and featurization code with a native PyTorch training loop.
  Smooth-L1 on the normalized target, Adam 1e-4, betas=(0.9,0.99), eps=1e-6, clip=1,
  batch=16×2 accumulation, seed=0.
- At most **100 epochs**, 6% warm-up then linear decay to 1e-6; early stop after 20
  consecutive epochs without a validation forward-MAE improvement above
  0.001 kcal/mol. The lowest-error checkpoint is still saved separately.
- FP32 master weights and AMP FP16; optimizer, scaler, RNG, epoch/step, early-stop
  state and data and configuration fingerprints are saved in full. Each epoch is
  written atomically, so at most one epoch is redone.
- On an AMP gradient overflow, GradScaler first skips that update and lowers the scale;
  the batch RNG is then restored and the same batch recomputed. No training sample is
  skipped and the learning-rate step does not advance. At most 9 consecutive retries;
  a non-finite loss or persistently non-finite gradients still stop training. Overflow
  events, scale values and the running count are written to the log and checkpoint.
- Resumes automatically from `last.json`; keeps the latest, the best and the epoch-40
  checkpoint (if reached). The test set is never used for training, checkpoint
  selection or early stopping.
- Historical Uni-Mol2 trained for only 40 epochs; the new 100-epoch protocol and native
  AMP are not a bit-for-bit reproduction of the historical run, and the final report
  must disclose the differences in labels, training budget and implementation.

## Evaluation scope

- Random test 1,192, matched DFT 1,171 and five-fold OOF 11,916 are reported
  separately.
- Validation and test are kept apart; every complete baseline uses all reaction IDs of
  that cohort.
- Model/cohort combinations that do not exist are written to `coverage.json`; sample
  sizes are never shrunk silently.
- Uni-Mol2 predicts no backward barriers or reaction energies, and no such metrics are
  made up for it.
- Pretrained UMA uses the official molecular interface with charge=0, spin=1
  (multiplicity); the full reproduction is in `evaluation/uma_pretrained_spin1` and the
  combined summary in `evaluation/final_verified`. PARC keeps the spin=0 conditioning
  input it was trained with; that convention must not be applied to the pretrained
  model, which was not fine-tuned. The spin=0 results in `evaluation/uma_pretrained`
  are kept only as a debugging record and are not a baseline.
- The DFT numerical-outlier exclusions follow the manuscript; no samples are removed
  based on this run's prediction errors.
- Pathway selection groups reactions by the hash of the shared reactant geometry. Ties
  in the reference barrier are not ranked; ties in the prediction count as wrong.
- Produces analysis tables and figures only.

## Status and recovery

```bash
cd <EXPERIMENT_ROOT>/baselines
../env/bin/python supervise.py --status
systemctl --user status parc-baselines-after100.service
tail -f logs/supervisor.log
cat records/queue_state.json
```

A failed task is retried automatically up to 3 times, resuming from any complete
checkpoint. A failure is never recorded as completion; dependent tasks keep waiting
and independent tasks may continue. After fixing the cause, reset the task's attempts
to zero, set its status to pending and restart the service; do not delete scientific
checkpoints.

Outputs: `evaluation/final/REPORT.md`, `metrics.csv`, `selectivity.csv`,
`paired_cluster_bootstrap.csv`, `fold_mean_std.csv`, `selected_checkpoints.json`,
`predictions.csv`, `comparison.png/pdf`, `COMPLETE.json`.

## Implementation and verification

`prepare.py`: data hashes, structure roles, group isolation, OOF coverage, train-only
normalizer.
`unimol.py`: training, resumption, prediction and CPU weight-compatibility checks.
`evaluate_parc.py`: reuses the verified PARC inference path and checks that the best
validation metrics are reproduced.
`evaluate_pretrained.py`: fixed full-set UMA inference, persisted per structure,
resumable.
`score.py`: common statistics; `supervise.py`: strict waiting and persistent task
dependencies.

```bash
CUDA_VISIBLE_DEVICES='' env/bin/python -m unittest discover -s tests -v
CUDA_VISIBLE_DEVICES='' env/bin/python unimol.py preflight --device cpu
```

GPU tests run after the gate; the preparation phase does not claim that real GPU
training has been tested. Sources are recorded in `records/vendor.json`,
`input_sources.json` and `environment.lock.txt`. Official code and model sources:
[Uni-Mol2](https://github.com/deepmodeling/Uni-Mol/tree/main/unimol2),
[84M checkpoint](https://huggingface.co/dptech/Uni-Mol2/blob/main/modelzoo/84M/checkpoint.pt).
