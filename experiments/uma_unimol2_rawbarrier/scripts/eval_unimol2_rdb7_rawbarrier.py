import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import torch
from sklearn.metrics import r2_score

# Make Uni-Mol2 package importable and register its task/model/loss.
sys.path.insert(0, "/root/projects/Uni-Mol/unimol2")
import unimol2  # noqa: F401

from unicore import tasks, utils


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--checkpoint", required=True)
    parser.add_argument("--split", choices=["valid", "test"], required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--batch-size", type=int, default=16)
    args_cli = parser.parse_args()

    ckpt_path = Path(args_cli.checkpoint)
    print("Loading checkpoint:", ckpt_path)

    state = torch.load(
        ckpt_path,
        map_location="cpu",
        weights_only=False,
    )

    # Reuse the exact args stored in the trained checkpoint.
    args = state["args"]

    # Explicitly pin the important RDB7 settings.
    args.data = "/root/projects/unimol2_rdb7_rawbarrier"
    args.user_dir = "/root/projects/Uni-Mol/unimol2/unimol2"
    args.task = "mol_finetune"
    args.task_name = "rdb7_rawbarrier"
    args.classification_head_name = "rdb7_rawbarrier"
    args.num_classes = 1
    args.reg = True
    args.conf_size = 1
    args.drop_feat_prob = 1.0
    args.use_2d_pos_prob = 0.0

    args.batch_size = args_cli.batch_size
    args.batch_size_valid = args_cli.batch_size
    args.num_workers = 4

    args.cpu = False
    args.distributed_world_size = 1
    args.distributed_rank = 0
    args.device_id = 0

    print("Building task...")
    task = tasks.setup_task(args)

    if "task_state" in state:
        task.load_state_dict(state["task_state"])

    print("Loading dataset:", args_cli.split)
    task.load_dataset(args_cli.split, combine=False, epoch=1)

    print("Building model...")
    model = task.build_model(args)
    loss = task.build_loss(args)

    result = model.load_state_dict(
        state["model"],
        strict=False,
        model_args=args,
    )

    print("missing keys:", result.missing_keys)
    print("unexpected keys:", result.unexpected_keys)

    # Match training precision.
    if getattr(args, "fp16", False):
        model = model.half()
        loss = loss.half()
    elif getattr(args, "bf16", False):
        model = model.bfloat16()
        loss = loss.bfloat16()

    model = model.cuda()
    loss = loss.cuda()

    model.eval()
    loss.eval()

    dataset = task.dataset(args_cli.split)

    epoch_itr = task.get_batch_iterator(
        dataset=dataset,
        batch_size=args_cli.batch_size,
        ignore_invalid_inputs=True,
        required_batch_size_multiple=1,
        seed=args.seed,
        num_shards=1,
        shard_id=0,
        num_workers=4,
        epoch=1,
        data_buffer_size=10,
        disable_iterator_cache=True,
    )

    itr = epoch_itr.next_epoch_itr(
        shuffle=False,
        set_dataset_epoch=False,
    )

    preds = []
    targets = []

    print("Running inference...")

    with torch.no_grad():
        for step, sample in enumerate(itr, start=1):
            sample = utils.move_to_cuda(sample)

            _, _, log = loss(model, sample)

            # In eval mode the Uni-Mol2 regression loss already converts
            # predictions back from normalized space to original target units.
            preds.append(log["predict"].float().cpu())
            targets.append(log["target"].float().cpu())

            if step % 20 == 0:
                print("batches:", step)

    y_pred = torch.cat(preds, dim=0)
    y_true = torch.cat(targets, dim=0)

    # Same aggregation logic as finetune_smooth_mae.
    y_pred = (
        y_pred.view(-1, args.conf_size, args.num_classes)
        .numpy()
        .mean(axis=1)
        .reshape(-1)
    )

    y_true = (
        y_true.view(-1, args.conf_size, args.num_classes)
        .numpy()
        .mean(axis=1)
        .reshape(-1)
    )

    mae = float(np.mean(np.abs(y_pred - y_true)))
    rmse = float(np.sqrt(np.mean((y_pred - y_true) ** 2)))
    r2 = float(r2_score(y_true, y_pred))

    print("\n=== RDB7 RESULTS ===")
    print("split:", args_cli.split)
    print("N:", len(y_true))
    print(f"MAE:  {mae:.5f} kcal/mol")
    print(f"RMSE: {rmse:.5f} kcal/mol")
    print(f"R2:   {r2:.5f}")

    out = Path(args_cli.output)

    with out.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["index", "target_kcal_mol", "prediction_kcal_mol", "error_kcal_mol"])

        for i, (yt, yp) in enumerate(zip(y_true, y_pred)):
            w.writerow([i, float(yt), float(yp), float(yp - yt)])

    print("saved:", out)


if __name__ == "__main__":
    main()
