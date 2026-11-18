# Recovered PARC run configurations

Each directory contains READY.json, the exact losslessly compressed split manifest, and a portable canonical_config.yaml recovered from the November 11 continuation checkpoint. The progress.json, early_stopping.json, and resume_verified.json files are snapshots from that continuation, near epoch 13; they are not final epoch-100 states. Final learning histories, selected checkpoint scores, and final artifact hashes are recorded in the parent training directory and results/selected_checkpoints.json.

Manifest SHA256 values reproduce the original preparation records. Numerical element references and normalizer values match exactly between each READY record and configuration. The absolute experiment-root prefix is replaced by <EXPERIMENT_ROOT> in portable configuration/state files.
