# Historical Uni-Mol2-84M RDB7 `dE0` experiment — 2026-09-11

This folder archives the **September 11, 2026 original experiment** and its provenance. **Do not conflate it with the later Uni-Mol2 raw electronic forward-barrier run or the F12a reactant-geometry-grouped CV5 benchmark.**

## Task and split

- Architecture: `unimol2_84M`, initialized from Uni-Mol2-84M pretrained weights (`checkpoint_84m.pt`, path noted in code-version inventory).
- Input: **transition-state 3D geometry**; direct scalar regression.
- Original target: RDB7 **`dE0`**, as named in the original experiment summary. This run does **not** establish raw electronic barrier `E_TS - E_R` supervision.
- Historical random split (seed 42): **9,541 train / 1,193 validation / 1,192 test** reactions. This is distinct from the later 9,534 / 1,190 / 1,192 split and from grouped CV5.
- Target standardization: mean `80.04795966146106` kcal/mol and standard deviation `21.854101680044987` kcal/mol.

## Historical training settings

| Setting | Original recorded value |
|---|---|
| Training epochs | 40 |
| Batch size/GPU | 16 |
| Update frequency | 2 (effective batch approximately 32) |
| Optimizer | Adam |
| Initial learning rate | `1e-4` |
| Scheduler | polynomial decay |
| Warmup ratio | 0.06 |
| Precision | fp16 |
| GPU | NVIDIA A800-SXM4-40GB |
| Best-validation epoch | 40 |
| Validation MAE | **6.19767 kcal/mol** |
| Validation R² | 0.77216 |

The excerpted original log reports validation at epoch 40 (11,929 updates) with `valid_agg_mae 6.19767`, then copying `checkpoint40.pt` to `checkpoint_best.pt`. See `metadata/checkpoint_selection.md` for the distinction between what was checked from the pasted log versus the entire tarball.

## Historical held-out test metrics

| Metric | Value |
|---|---:|
| N | 1,192 |
| MAE | **5.91701 kcal/mol** |
| RMSE | 10.08008 kcal/mol |
| R² | 0.78288 |

The test values above are **taken from the archived experiment summary quoted by the user**. They have not been independently recalculated here from the per-reaction test prediction CSV. The raw predictions can be extracted from the original local tarball using the package's preparation script for a later independent check.

## Code and environment provenance

- Uni-Mol upstream commit: `90f52c41299a1a582da0f9765e9f87aa21faa16a`.
- Uni-Core upstream commit: `ace6fae1c8479a9751f2bb1e1d6e4047427bc134`.
- The Uni-Mol working tree had a **modified** `unimol2/unimol2/tasks/unimol_finetune.py`. Preserve the modified file (from the tarball) under `code/`; an upstream SHA alone cannot reproduce the run.
- `unimol2/checkpoint_84m.pt` was listed as **untracked** in the original code-version report; no validated SHA-256 of the pretrained weights is available from the shared excerpt.
- The exact launch command is not present in the provided excerpts. Do not claim bit-for-bit retraining reproducibility until this is recovered or reconstituted and tested.

## Artifact layout after local extraction

| Path | Contents |
|---|---|
| `code/` | Original data preparation, evaluation, locally modified Uni-Mol2 task |
| `environment/` | Original Conda YAML, pip freeze and repository-version report |
| `results/` | Original split IDs, test predictions and reaction-feature analyses |
| `logs/` | Original training log and experiment summary |
| `figures/` | Original diagnostic images |
| `metadata/` | Source archive, checkpoint and extracted file checksums; structured metadata |

The original 732 MB `unimol2_rdb7_FINAL_2026-09-11.tar.gz` contains the model checkpoint at `unimol2_rdb7_full/checkpoint_best.pt`, but **neither the tarball nor any model weights belong in Git**. The local extraction script records their SHA-256 without placing them inside the GitHub upload folder.

## Comparison boundary

The later historical Uni-Mol2 `rdb7_rawbarrier` experiment in `../uma_unimol2_rawbarrier/` used the target `E_TS - E_R` and a **different** reaction-random split. Its historical test MAE was 6.49110 kcal/mol. That experiment's checkpoint is **not** the September 11 `dE0` checkpoint. No F12a reactant-geometry-grouped five-fold Uni-Mol2 performance is asserted here. In addition, direct barrier regression and UMA's separate structure-energy predictions are not supervision-equivalent; observed differences cannot be assigned to architecture alone.
