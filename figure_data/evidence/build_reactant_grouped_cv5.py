import csv
import json
import math
from pathlib import Path
from collections import defaultdict, Counter

import numpy as np


ROOT = Path("/root/projects")
GROUP_CSV = ROOT / "reactant_groups.csv"
OUT_DIR = ROOT / "reactant_grouped_cv5"

SEED = 42
N_FOLDS = 5
VAL_FRAC_OF_REMAINING = 0.125


# ============================================================
# Load stable reactant-group mapping
# ============================================================

with GROUP_CSV.open(newline="") as f:
    rows = list(csv.DictReader(f))

rxn_to_group = {
    r["reaction_id"]: r["reactant_group"]
    for r in rows
}

group_to_rxns = defaultdict(list)

for rxn, group in rxn_to_group.items():
    group_to_rxns[group].append(rxn)

for g in group_to_rxns:
    group_to_rxns[g] = sorted(group_to_rxns[g])

all_groups = np.asarray(sorted(group_to_rxns.keys()))

assert len(rxn_to_group) == 11926
assert len(all_groups) == 1155


# ============================================================
# Outer 5-fold assignment
# ============================================================

rng_outer = np.random.RandomState(SEED)

perm = rng_outer.permutation(len(all_groups))
shuffled_groups = all_groups[perm]

outer_test_folds = np.array_split(
    shuffled_groups,
    N_FOLDS,
)

assert all(len(x) == 231 for x in outer_test_folds)


# ============================================================
# Helpers
# ============================================================

def reactions_for_groups(groups):
    rxns = []

    for g in groups:
        rxns.extend(group_to_rxns[g])

    return sorted(rxns)


def make_val_split(remaining_groups):
    """
    Match the v1 convention as closely as possible:
    sort remaining groups, shuffle with RandomState(42),
    then hold out ceil(12.5%) of groups for validation.

    Since 80% remains after the outer test fold,
    12.5% of remaining ~= 10% of all groups.
    """

    remaining_groups = np.asarray(
        sorted(remaining_groups)
    )

    n_val = int(
        math.ceil(
            VAL_FRAC_OF_REMAINING
            * len(remaining_groups)
        )
    )

    rng = np.random.RandomState(SEED)
    perm = rng.permutation(len(remaining_groups))

    val_groups = set(
        remaining_groups[perm[:n_val]]
    )

    train_groups = set(
        remaining_groups[perm[n_val:]]
    )

    return train_groups, val_groups


# ============================================================
# Build folds
# ============================================================

OUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)

summary_rows = []
fold_test_groups = []
fold_test_rxns = []

for fold_idx in range(N_FOLDS):

    fold_num = fold_idx + 1

    test_groups = set(
        outer_test_folds[fold_idx].tolist()
    )

    remaining_groups = (
        set(all_groups.tolist())
        - test_groups
    )

    train_groups, val_groups = make_val_split(
        remaining_groups
    )

    # ----------------------------------------
    # Strict group-separation checks
    # ----------------------------------------

    assert not (train_groups & val_groups)
    assert not (train_groups & test_groups)
    assert not (val_groups & test_groups)

    assert (
        train_groups
        | val_groups
        | test_groups
    ) == set(all_groups.tolist())

    assert len(train_groups) == 808
    assert len(val_groups) == 116
    assert len(test_groups) == 231

    train_rxns = reactions_for_groups(train_groups)
    val_rxns = reactions_for_groups(val_groups)
    test_rxns = reactions_for_groups(test_groups)

    assert not (set(train_rxns) & set(val_rxns))
    assert not (set(train_rxns) & set(test_rxns))
    assert not (set(val_rxns) & set(test_rxns))

    assert (
        len(train_rxns)
        + len(val_rxns)
        + len(test_rxns)
        == 11926
    )

    result = {
        "name": f"reactant_grouped_cv5_fold{fold_num}",
        "scheme": "reactant_grouped_cv5_v1",
        "seed": SEED,
        "fold": fold_num,
        "n_folds": N_FOLDS,
        "group_key": "reactant_group",
        "description": (
            "Five-fold cross-validation over stable reactant "
            "geometry groups. Each reactant group appears in "
            "the outer test partition exactly once across the "
            "five folds. Validation groups are selected only "
            "from the non-test groups."
        ),
        "outer_assignment": (
            "sorted reactant groups -> "
            "np.random.RandomState(42).permutation -> "
            "np.array_split(..., 5)"
        ),
        "validation_assignment": (
            "remaining sorted groups -> "
            "np.random.RandomState(42).permutation -> "
            "ceil(12.5%) groups held out for validation"
        ),
        "train": train_rxns,
        "val": val_rxns,
        "test": test_rxns,
    }

    out = (
        OUT_DIR
        / f"reactant_grouped_cv5_fold{fold_num}.json"
    )

    with out.open("w") as f:
        json.dump(
            result,
            f,
            indent=2,
        )

    summary_rows.append({
        "fold": fold_num,
        "train_groups": len(train_groups),
        "val_groups": len(val_groups),
        "test_groups": len(test_groups),
        "train_reactions": len(train_rxns),
        "val_reactions": len(val_rxns),
        "test_reactions": len(test_rxns),
    })

    fold_test_groups.append(test_groups)
    fold_test_rxns.append(set(test_rxns))

    print(
        f"fold {fold_num}: "
        f"train={len(train_rxns)} rxns / {len(train_groups)} groups, "
        f"val={len(val_rxns)} / {len(val_groups)}, "
        f"test={len(test_rxns)} / {len(test_groups)}"
    )


# ============================================================
# Global CV checks
# ============================================================

all_group_test_counts = Counter()

for groups in fold_test_groups:
    for g in groups:
        all_group_test_counts[g] += 1

assert len(all_group_test_counts) == 1155
assert set(all_group_test_counts.values()) == {1}


all_rxn_test_counts = Counter()

for rxns in fold_test_rxns:
    for rxn in rxns:
        all_rxn_test_counts[rxn] += 1

assert len(all_rxn_test_counts) == 11926
assert set(all_rxn_test_counts.values()) == {1}


for i in range(N_FOLDS):
    for j in range(i + 1, N_FOLDS):
        assert not (
            fold_test_groups[i]
            & fold_test_groups[j]
        )

        assert not (
            fold_test_rxns[i]
            & fold_test_rxns[j]
        )


# ============================================================
# Save summary
# ============================================================

summary_csv = (
    OUT_DIR
    / "reactant_grouped_cv5_summary.csv"
)

with summary_csv.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=[
            "fold",
            "train_groups",
            "val_groups",
            "test_groups",
            "train_reactions",
            "val_reactions",
            "test_reactions",
        ],
    )

    writer.writeheader()
    writer.writerows(summary_rows)


print()
print("========================================")
print("GLOBAL CV CHECKS")
print("========================================")
print("Total reactant groups:", 1155)
print("Every group test exactly once: PASS")
print("Every reaction test exactly once: PASS")
print("Pairwise test-fold group overlap: 0")
print("Pairwise test-fold reaction overlap: 0")
print()
print("Saved:", OUT_DIR)
print("Summary:", summary_csv)

