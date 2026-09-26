import csv
import lmdb
import pickle
import random
from pathlib import Path

import numpy as np
from rdkit import Chem

CSV_PATH = Path("/root/projects/goflow_lean/data/RDB7/raw_data/rdb7_full.csv")
XYZ_PATH = Path("/root/projects/goflow_lean/data/RDB7/raw_data/rdb7_full.xyz")
OUT_ROOT = Path("/root/projects/unimol2_rdb7_rawbarrier")
TASK_NAME = "rdb7_rawbarrier"

REACTION_AWARE_MANIFEST = Path(
    "/root/projects/rdb7_uma_reaction_aware_manifest.csv"
)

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
    # ============================================================
    # 1. Load original RDB7 CSV + xyz triplets
    # ============================================================
    with CSV_PATH.open(newline="") as f:
        rows = list(csv.DictReader(f))

    frames = read_xyz_frames(XYZ_PATH)

    print("Original CSV reactions:", len(rows))
    print("XYZ frames:", len(frames))

    assert len(frames) == len(rows) * 3, (
        len(frames),
        len(rows),
    )

    # ============================================================
    # 2. Load reaction-aware manifest
    #
    # Target:
    #   raw forward barrier = E_TS - E_R
    # Unit:
    #   kcal/mol
    # ============================================================
    reaction_info = {}

    with REACTION_AWARE_MANIFEST.open(newline="") as f:
        reader = csv.DictReader(f)

        for row in reader:
            rid = int(row["rxn_id"])

            if rid not in reaction_info:
                reaction_info[rid] = {
                    "split": row["split"],
                }

            # One reaction must belong to exactly one split.
            assert reaction_info[rid]["split"] == row["split"]

            if row["type"] == "R":
                reaction_info[rid]["R"] = float(row["ref_kcal_mol"])

            elif row["type"] == "TS":
                reaction_info[rid]["TS"] = float(row["ref_kcal_mol"])

    print("Reaction-aware reactions:", len(reaction_info))

    bad_manifest = []

    for rid, info in reaction_info.items():
        if "R" not in info or "TS" not in info:
            bad_manifest.append((rid, info))

    if bad_manifest:
        raise RuntimeError(
            "Reaction-aware manifest contains reactions without R/TS: "
            f"{bad_manifest[:10]}"
        )

    assert len(reaction_info) == 11916, len(reaction_info)

    # ============================================================
    # 3. Construct Uni-Mol2 samples
    #
    # Input stays exactly the same as the old experiment:
    #   TS geometry
    #
    # Only target/split change:
    #   target = E_TS - E_R
    #   split  = reaction-aware manifest split
    # ============================================================
    samples = []
    mismatches = []
    skipped_incomplete = []

    csv_rxn_ids = set()

    for i, row in enumerate(rows):
        rid = int(row["rxn"])
        csv_rxn_ids.add(rid)

        # Skip the 10 reactions removed by reaction-aware filtering.
        if rid not in reaction_info:
            skipped_incomplete.append(rid)
            continue

        reactant_smi = row["smiles"].split(">>")[0]
        reactant_smi = strip_atom_maps(reactant_smi)

        # RDB7 full.xyz:
        #   3*i     = R
        #   3*i + 1 = TS
        #   3*i + 2 = P
        r_frame = frames[3 * i]
        ts_frame = frames[3 * i + 1]

        if list(r_frame["atoms"]) != list(ts_frame["atoms"]):
            mismatches.append(
                (rid, "R/TS atom order mismatch")
            )
            continue

        info = reaction_info[rid]

        raw_barrier = info["TS"] - info["R"]

        item = {
            "smi": reactant_smi,
            "atoms": ts_frame["atoms"],
            "coordinates": [ts_frame["coordinates"]],
            "target": float(raw_barrier),
            "rxn_id": rid,
            "split": info["split"],
        }

        samples.append(item)

    print("\n=== SAMPLE CHECK ===")
    print("samples:", len(samples))
    print("skipped incomplete:", len(skipped_incomplete))
    print("R/TS mismatches:", len(mismatches))
    print("Skipped reaction IDs:", sorted(skipped_incomplete))

    if mismatches:
        print("First R/TS mismatches:", mismatches[:10])

    assert len(skipped_incomplete) == 10, len(skipped_incomplete)
    assert len(mismatches) == 0, mismatches[:10]
    assert len(samples) == 11916, len(samples)

    missing_from_csv = sorted(
        set(reaction_info) - csv_rxn_ids
    )

    assert not missing_from_csv, missing_from_csv

    # ============================================================
    # 4. EXACT reaction-aware split
    # ============================================================
    train = [
        x for x in samples
        if x["split"] == "train"
    ]

    valid = [
        x for x in samples
        if x["split"] == "valid"
    ]

    test = [
        x for x in samples
        if x["split"] == "test"
    ]

    print("\n=== SPLITS ===")
    print("train:", len(train))
    print("valid:", len(valid))
    print("test :", len(test))

    assert len(train) == 9534, len(train)
    assert len(valid) == 1190, len(valid)
    assert len(test) == 1192, len(test)

    # ============================================================
    # 5. Remove helper-only split field before LMDB serialization
    # ============================================================
    for split in (train, valid, test):
        for item in split:
            item.pop("split", None)

    # ============================================================
    # 6. Save LMDB
    # ============================================================
    out_dir = OUT_ROOT / TASK_NAME
    out_dir.mkdir(parents=True, exist_ok=True)

    write_lmdb(
        train,
        out_dir / "train.lmdb",
    )

    write_lmdb(
        valid,
        out_dir / "valid.lmdb",
    )

    write_lmdb(
        test,
        out_dir / "test.lmdb",
    )

    # ============================================================
    # 7. Report target statistics
    # ============================================================
    print("\n=== RAW FORWARD BARRIER STATISTICS ===")

    for name, split in [
        ("train", train),
        ("valid", valid),
        ("test", test),
    ]:
        y = np.array(
            [x["target"] for x in split],
            dtype=np.float64,
        )

        print(
            f"{name}: "
            f"N={len(y)}, "
            f"mean={y.mean():.12f}, "
            f"std={y.std():.12f}, "
            f"min={y.min():.12f}, "
            f"max={y.max():.12f}"
        )

    # ============================================================
    # 8. Sanity check
    # ============================================================
    check_rid = 27

    check = next(
        x for x in samples
        if x["rxn_id"] == check_rid
    )

    expected = (
        reaction_info[check_rid]["TS"]
        - reaction_info[check_rid]["R"]
    )

    print("\n=== RXN000027 SANITY CHECK ===")
    print("split:", reaction_info[check_rid]["split"])
    print("target:", check["target"])
    print("expected TS-R:", expected)

    assert abs(check["target"] - expected) < 1e-9

    print("\nSaved to:", out_dir)
    print("ALL RAW-BARRIER PREPARATION CHECKS PASSED")


if __name__ == "__main__":
    main()

