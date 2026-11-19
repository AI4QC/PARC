import csv
import lmdb
import pickle
import random
from pathlib import Path

import numpy as np
from rdkit import Chem

CSV_PATH = Path("/root/projects/goflow_lean/data/RDB7/raw_data/rdb7_full.csv")
XYZ_PATH = Path("/root/projects/goflow_lean/data/RDB7/raw_data/rdb7_full.xyz")
OUT_ROOT = Path("/root/projects/unimol2_rdb7")
TASK_NAME = "rdb7_barrier"

SEED = 42
TRAIN_FRAC = 0.8
VAL_FRAC = 0.1


def read_xyz_frames(path):
    frames = []

    with path.open() as f:
        while True:
            line = f.readline()
            if not line:
                break

            line = line.strip()
            if not line:
                continue

            n = int(line)

            # comment line
            f.readline()

            atoms = []
            coords = []

            for _ in range(n):
                parts = f.readline().split()
                atoms.append(parts[0])
                coords.append([float(parts[1]), float(parts[2]), float(parts[3])])

            frames.append(
                {
                    "atoms": np.array(atoms),
                    "coordinates": np.asarray(coords, dtype=np.float32),
                }
            )

    return frames


def strip_atom_maps(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")

    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)

    return Chem.MolToSmiles(mol, canonical=False)


def write_lmdb(records, path):
    path.parent.mkdir(parents=True, exist_ok=True)

    if path.exists():
        path.unlink()

    env = lmdb.open(
        str(path),
        subdir=False,
        map_size=int(10e9),
        readonly=False,
        lock=False,
        readahead=False,
        meminit=False,
        max_readers=1,
    )

    txn = env.begin(write=True)

    for i, item in enumerate(records):
        txn.put(
            str(i).encode("ascii"),
            pickle.dumps(item, protocol=-1),
        )

        if (i + 1) % 1000 == 0:
            txn.commit()
            txn = env.begin(write=True)

    txn.commit()
    env.sync()
    env.close()


def main():
    with CSV_PATH.open(newline="") as f:
        rows = list(csv.DictReader(f))

    frames = read_xyz_frames(XYZ_PATH)

    print("CSV reactions:", len(rows))
    print("XYZ frames:", len(frames))

    assert len(frames) == len(rows) * 3, (
        len(frames),
        len(rows),
    )

    samples = []

    mismatches = []

    for i, row in enumerate(rows):
        reactant_smi = row["smiles"].split(">>")[0]
        reactant_smi = strip_atom_maps(reactant_smi)

        # RDB7 full.xyz is R, TS, P triplets
        r_frame = frames[3 * i]
        ts_frame = frames[3 * i + 1]
        p_frame = frames[3 * i + 2]

        # TS and R should contain the same atoms
        if list(r_frame["atoms"]) != list(ts_frame["atoms"]):
            mismatches.append((i, "R/TS atom order mismatch"))
            continue

        # Uni-Mol2 expects coordinates to be a list of conformers.
        item = {
            "smi": reactant_smi,
            "atoms": ts_frame["atoms"],
            "coordinates": [ts_frame["coordinates"]],
            "target": float(row["dE0"]),
            "rxn_id": int(row["rxn"]),
        }

        samples.append(item)

    print("valid samples:", len(samples))
    print("mismatches:", len(mismatches))

    if mismatches:
        print("first mismatches:", mismatches[:10])

    # Match the UMA experiment exactly:
    # sort reaction IDs first, shuffle with Python random seed=42,
    # then use round() for 80/10/10 split sizes.
    rxn_ids = sorted(x["rxn_id"] for x in samples)

    rng = random.Random(SEED)
    rng.shuffle(rxn_ids)

    n = len(rxn_ids)
    n_train = int(round(n * TRAIN_FRAC))
    n_val = int(round(n * VAL_FRAC))

    train_ids = set(rxn_ids[:n_train])
    valid_ids = set(rxn_ids[n_train:n_train + n_val])
    test_ids = set(rxn_ids[n_train + n_val:])

    train = [x for x in samples if x["rxn_id"] in train_ids]
    valid = [x for x in samples if x["rxn_id"] in valid_ids]
    test = [x for x in samples if x["rxn_id"] in test_ids]

    out_dir = OUT_ROOT / TASK_NAME
    out_dir.mkdir(parents=True, exist_ok=True)

    write_lmdb(train, out_dir / "train.lmdb")
    write_lmdb(valid, out_dir / "valid.lmdb")
    write_lmdb(test, out_dir / "test.lmdb")

    print("\n=== SPLITS ===")
    print("train:", len(train))
    print("valid:", len(valid))
    print("test :", len(test))

    for name, split in [
        ("train", train),
        ("valid", valid),
        ("test", test),
    ]:
        y = np.array([x["target"] for x in split])
        print(
            f"{name}: target mean={y.mean():.4f}, "
            f"std={y.std():.4f}, "
            f"min={y.min():.4f}, "
            f"max={y.max():.4f}"
        )

    print("\nSaved to:", out_dir)


if __name__ == "__main__":
    main()
