import os
import hashlib
import pandas as pd
import numpy as np


RDB7_DIR = "tmp_rdb7/RDB7_xyz"
OUT = "data/splits/reactant_groups.csv"


def read_xyz(path):
    with open(path) as f:
        lines = f.readlines()

    n = int(lines[0].strip())

    atoms = []
    coords = []

    for line in lines[2:2+n]:
        parts = line.split()
        atoms.append(parts[0])
        coords.append(
            [float(parts[1]), float(parts[2]), float(parts[3])]
        )

    return atoms, np.array(coords)


def reactant_hash(path):

    atoms, coords = read_xyz(path)

    # center coordinates
    coords = coords - coords.mean(axis=0)

    # round coordinates
    coords = np.round(coords, 4)

    # sort atoms by element + coordinates
    data = sorted(
        zip(
            atoms,
            coords[:,0],
            coords[:,1],
            coords[:,2]
        )
    )

    text = "\n".join(
        [
            f"{a}_{x:.4f}_{y:.4f}_{z:.4f}"
            for a,x,y,z in data
        ]
    )

    return hashlib.sha256(
        text.encode()
    ).hexdigest()[:12]


records = []

for rxn in sorted(os.listdir(RDB7_DIR)):

    rxn_dir = os.path.join(RDB7_DIR, rxn)

    if not os.path.isdir(rxn_dir):
        continue

    rid = rxn.replace("rxn", "")

    reactant = os.path.join(
        rxn_dir,
        f"r{rid}.xyz"
    )

    if not os.path.exists(reactant):
        continue

    group = reactant_hash(reactant)

    records.append(
        {
            "reaction_id": rxn,
            "reactant_group": group
        }
    )


df = pd.DataFrame(records)

df.to_csv(
    OUT,
    index=False
)

print(df.head())
print("Total reactions:", len(df))
print("Reactant groups:", df.reactant_group.nunique())

