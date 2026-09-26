import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import yaml
from ase.io import read


ROOT = Path("/root/projects")
FAIRCHEM = ROOT / "fairchem_uma_ft"

BASE_DATA = ROOT / "uma_rdb7_reaction_aware_FINAL_data.yaml"
BASE_TRAIN = ROOT / "uma_rdb7_reaction_aware_FINAL_train.yaml"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fold", type=int, required=True, choices=range(1, 6))
    args = ap.parse_args()

    fold = args.fold
    work = ROOT / f"rdb7_uma_cv5_fold{fold}"
    prepared = work / "prepared"
    dataset = work / "dataset"
    manifest = work / f"fold{fold}_manifest.csv"

    if not prepared.exists():
        raise RuntimeError(f"Missing prepared data: {prepared}")

    if dataset.exists():
        raise RuntimeError(
            f"{dataset} already exists. "
            "Remove it manually only if you intentionally want to rebuild."
        )

    # ========================================================
    # 1. ASE trajectories -> FairChem ASE DB
    #    Also fits element references on TRAIN only.
    # ========================================================

    creator = (
        FAIRCHEM
        / "src/fairchem/core/scripts/create_uma_finetune_dataset.py"
    )

    cmd = [
        sys.executable,
        str(creator),
        "--train-dir",
        str(prepared / "ase_inputs/train"),
        "--val-dir",
        str(prepared / "ase_inputs/valid"),
        "--uma-task",
        "omol",
        "--regression-tasks",
        "e",
        "--output-dir",
        str(dataset),
        "--num-workers",
        "16",
    ]

    print("Running dataset creation:")
    print(" ".join(cmd))

    subprocess.run(
        cmd,
        cwd=FAIRCHEM,
        check=True,
    )

    generated_data = (
        dataset
        / "data/uma_conserving_data_task_energy.yaml"
    )

    with generated_data.open() as f:
        generated_cfg = yaml.safe_load(f)

    elem_refs = np.asarray(
        generated_cfg["elem_refs"],
        dtype=float,
    )

    # ========================================================
    # 2. Reproduce historical energy scaling convention
    #    on THIS FOLD'S TRAIN partition only.
    #
    # Historical protocol used elem_refs[Z-1] in the manual
    # scaling calculation, while FairChem itself applies refs
    # correctly with elem_refs[Z].
    # ========================================================

    historical_values = []
    correct_values = []

    with manifest.open() as f:
        reader = csv.DictReader(f)

        for row in reader:
            if row["split"] != "train":
                continue

            atoms = read(row["xyz_path"])
            z = atoms.get_atomic_numbers()

            e = float(row["energy_ev"])
            n = len(atoms)

            ref_historical = sum(
                elem_refs[int(zi) - 1]
                for zi in z
            )

            ref_correct = sum(
                elem_refs[int(zi)]
                for zi in z
            )

            historical_values.append(
                (e - ref_historical) / n
            )

            correct_values.append(
                (e - ref_correct) / n
            )

    historical_values = np.asarray(
        historical_values,
        dtype=float,
    )

    correct_values = np.asarray(
        correct_values,
        dtype=float,
    )

    historical_mean = float(
        historical_values.mean()
    )

    historical_std = float(
        historical_values.std()
    )

    correct_mean = float(
        correct_values.mean()
    )

    correct_std = float(
        correct_values.std()
    )

    # ========================================================
    # 3. Build data YAML from exact historical FINAL structure
    # ========================================================

    with BASE_DATA.open() as f:
        data_cfg = yaml.safe_load(f)

    data_cfg["elem_refs"] = elem_refs.tolist()
    data_cfg["normalizer_rmsd"] = historical_std

    data_cfg["train_dataset"]["splits"]["train"]["src"] = (
        str(dataset / "train")
    )

    data_cfg["val_dataset"]["splits"]["val"]["src"] = (
        str(dataset / "val")
    )

    for task in data_cfg["tasks_list"]:
        if task.get("name") == "energy":
            task["normalizer"]["mean"] = 0.0
            task["normalizer"]["rmsd"] = (
                "${data.normalizer_rmsd}"
            )

    with generated_data.open("w") as f:
        yaml.safe_dump(
            data_cfg,
            f,
            sort_keys=False,
        )

    assert [
        t["name"]
        for t in data_cfg["tasks_list"]
    ] == ["energy"]

    # ========================================================
    # 4. Build full 10-epoch training config
    # ========================================================

    with BASE_TRAIN.open() as f:
        train_cfg = yaml.safe_load(f)

    train_cfg["job"]["run_dir"] = (
        str(ROOT / f"rdb7_uma_runs_cv5_fold{fold}") + "/"
    )

    train_cfg["job"]["run_name"] = (
        f"uma_reactant_cv5_fold{fold}"
    )

    train_cfg["epochs"] = 10
    train_cfg["steps"] = None
    train_cfg["evaluate_every_n_steps"] = 500
    train_cfg["checkpoint_every_n_steps"] = 1000

    # Storage-only change.
    # Does not alter optimization; prevents another disk-full event.
    for cb in train_cfg["runner"]["callbacks"]:
        target = cb.get("_target_", "")
        if target.endswith("TrainCheckpointCallback"):
            cb["max_saved_checkpoints"] = 2

    train_yaml = (
        dataset
        / f"cv5_fold{fold}_full_10epoch.yaml"
    )

    with train_yaml.open("w") as f:
        yaml.safe_dump(
            train_cfg,
            f,
            sort_keys=False,
        )

    # ========================================================
    # 5. Provenance record
    # ========================================================

    metadata = {
        "fold": fold,
        "manifest": str(manifest),
        "dataset": str(dataset),
        "element_refs": {
            "H": float(elem_refs[1]),
            "C": float(elem_refs[6]),
            "N": float(elem_refs[7]),
            "O": float(elem_refs[8]),
        },
        "historical_scaling": {
            "mean_not_used": historical_mean,
            "rmsd_used": historical_std,
            "indexing": "elem_refs[Z-1]",
        },
        "correct_reference_diagnostic": {
            "mean": correct_mean,
            "std": correct_std,
            "indexing": "elem_refs[Z]",
        },
        "training": {
            "epochs": 10,
            "batch_size": train_cfg["batch_size"],
            "lr": train_cfg["lr"],
            "weight_decay": train_cfg["weight_decay"],
            "max_neighbors": train_cfg["max_neighbors"],
            "seed": train_cfg["job"].get("seed", 0),
            "checkpoint_retention": 2,
        },
    }

    meta_out = work / "fold_training_metadata.json"

    with meta_out.open("w") as f:
        json.dump(
            metadata,
            f,
            indent=2,
        )

    print()
    print("========================================")
    print(f"CV5 FOLD {fold} READY")
    print("========================================")
    print("train structures used for scaling:",
          len(historical_values))
    print("historical residual mean:",
          historical_mean)
    print("historical scaling RMSD:",
          historical_std)
    print("correct residual mean:",
          correct_mean)
    print("correct residual std:",
          correct_std)
    print()
    print("H:", elem_refs[1])
    print("C:", elem_refs[6])
    print("N:", elem_refs[7])
    print("O:", elem_refs[8])
    print()
    print("data YAML:", generated_data)
    print("train YAML:", train_yaml)
    print("metadata:", meta_out)


if __name__ == "__main__":
    main()
