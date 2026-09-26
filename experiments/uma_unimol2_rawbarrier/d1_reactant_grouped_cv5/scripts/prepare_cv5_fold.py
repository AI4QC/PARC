import argparse
import csv
import json
import shutil
from pathlib import Path

import numpy as np
import yaml
from ase.io import read, write
from ase.calculators.singlepoint import SinglePointCalculator


EV_PER_KCAL_MOL = 0.0433641153087705

ROOT = Path("/root/projects")

BASE_MANIFEST = ROOT / "rdb7_uma_reaction_aware_manifest.csv"
BASE_DATA_YAML = ROOT / "uma_rdb7_reaction_aware_FINAL_data.yaml"
BASE_TRAIN_YAML = ROOT / "uma_rdb7_reaction_aware_FINAL_train.yaml"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fold", type=int, required=True, choices=range(1, 6))
    args = ap.parse_args()

    fold = args.fold

    split_json = (
        ROOT / "reactant_grouped_cv5"
        / f"reactant_grouped_cv5_fold{fold}.json"
    )

    work = ROOT / f"rdb7_uma_cv5_fold{fold}"
    manifest_out = work / f"fold{fold}_manifest.csv"
    prepared = work / "prepared"
    dataset = work / "dataset"

    if work.exists():
        raise RuntimeError(
            f"{work} already exists. Remove manually only if intentional."
        )

    work.mkdir(parents=True)

    # ========================================================
    # Build fold-specific manifest
    # ========================================================

    with split_json.open() as f:
        split = json.load(f)

    mapping = {}

    for name in ["train", "val", "test"]:
        for rxn in split[name]:
            if rxn in mapping:
                raise RuntimeError(f"duplicate reaction: {rxn}")
            mapping[rxn] = name

    with BASE_MANIFEST.open() as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fields = reader.fieldnames

    out_rows = []

    for row in rows:
        rxn = row["reaction"]

        if rxn not in mapping:
            continue

        row = dict(row)
        row["split"] = mapping[rxn]
        out_rows.append(row)

    if len(out_rows) != len(rows):
        raise RuntimeError(
            f"Manifest mismatch: {len(out_rows)} vs {len(rows)}"
        )

    with manifest_out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(out_rows)

    # ========================================================
    # XYZ -> ASE trajectories
    # ========================================================

    counts = {"train": 0, "valid": 0, "test": 0}

    for s in counts:
        (prepared / "ase_inputs" / s).mkdir(
            parents=True,
            exist_ok=True,
        )

    for i, row in enumerate(out_rows, start=1):
        mol = row["Mol"]
        typ = row["type"]

        split_name = row["split"]
        if split_name == "val":
            split_name = "valid"

        atoms = read(row["xyz_path"])
        atoms.pbc = False

        energy_ev = float(row["energy_ev"])

        forces = np.zeros(
            (len(atoms), 3),
            dtype=np.float64,
        )

        atoms.calc = SinglePointCalculator(
            atoms,
            energy=energy_ev,
            forces=forces,
        )

        role_map = {"R": 0, "TS": 1, "P": 2}
        role_code = role_map[typ]

        if typ == "P" and "_" in mol:
            frag_id = int(mol.rsplit("_", 1)[1])
        else:
            frag_id = 0

        atoms.info["mol_id"] = mol
        atoms.info["reaction"] = row["reaction"]
        atoms.info["rxn_id"] = int(row["rxn_id"])
        atoms.info["structure_type"] = typ
        atoms.info["role_code"] = role_code
        atoms.info["frag_id"] = frag_id
        atoms.info["split"] = split_name
        atoms.info["ref_kcal_mol"] = float(row["ref_kcal_mol"])

        write(
            prepared / "ase_inputs" / split_name / f"{mol}.traj",
            atoms,
        )

        counts[split_name] += 1

        if i % 5000 == 0:
            print(f"prepared {i}/{len(out_rows)}")

    shutil.copy2(
        manifest_out,
        prepared / "manifest_structures.csv",
    )

    print("\nASE counts:", counts)

    # Save marker for next stage.
    info = {
        "fold": fold,
        "split_json": str(split_json),
        "manifest": str(manifest_out),
        "prepared": str(prepared),
        "dataset": str(dataset),
        "reaction_counts": {
            k: len(split[k])
            for k in ["train", "val", "test"]
        },
        "structure_counts": counts,
    }

    with (work / "prepare_info.json").open("w") as f:
        json.dump(info, f, indent=2)

    print("\nPrepared fold:", fold)
    print("work:", work)
    print("manifest:", manifest_out)
    print("prepared:", prepared)


if __name__ == "__main__":
    main()
