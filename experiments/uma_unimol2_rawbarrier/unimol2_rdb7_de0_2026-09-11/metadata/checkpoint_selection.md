# Historical best-checkpoint selection

Source: an excerpt of the training log `unimol2_rdb7_full.log` and the experiment summary.

- Epoch 37: validation MAE **6.22307** kcal/mol; 11,035 updates.
- Epoch 38: validation MAE **6.24144** kcal/mol; 11,333 updates.
- Epoch 39: validation MAE **6.20506** kcal/mol; 11,630 updates.
- Epoch 40: validation MAE **6.19767** kcal/mol; 11,929 updates; summary reports best epoch 40.
- After the last epoch, the log reports copying `checkpoint40.pt` to `/root/projects/unimol2_rdb7_full/checkpoint_best.pt` and `checkpoint_last.pt`.

A checkpoint named `unimol2_rdb7_full/checkpoint_best.pt` is present in the original local tarball, according to `tar -tzf`. Its contents and hash are not recorded in this repository.

This file documents the historical selection behavior. It does not claim that the original tarball's checkpoint has been loaded or independently re-evaluated.
