import pandas as pd
import json
from sklearn.model_selection import GroupShuffleSplit


INPUT = "data/splits/reactant_groups.csv"
OUTPUT = "data/splits/reactant_grouped_v1.json"


SEED = 42


df = pd.read_csv(INPUT)


# First split: train+val vs test
gss1 = GroupShuffleSplit(
    n_splits=1,
    test_size=0.1,
    random_state=SEED
)

train_val_idx, test_idx = next(
    gss1.split(
        df,
        groups=df["reactant_group"]
    )
)


train_val = df.iloc[train_val_idx]
test = df.iloc[test_idx]


# Second split: train vs val
gss2 = GroupShuffleSplit(
    n_splits=1,
    test_size=0.1111,
    random_state=SEED
)

train_idx, val_idx = next(
    gss2.split(
        train_val,
        groups=train_val["reactant_group"]
    )
)


train = train_val.iloc[train_idx]
val = train_val.iloc[val_idx]


split = {
    "name": "reactant_grouped_v1",
    "seed": SEED,
    "group_key": "reactant_group",
    "description": 
        "Grouped split where identical reactant geometries "
        "are assigned to the same partition.",
    "train": train["reaction_id"].tolist(),
    "val": val["reaction_id"].tolist(),
    "test": test["reaction_id"].tolist()
}


with open(OUTPUT, "w") as f:
    json.dump(
        split,
        f,
        indent=2
    )


print("Train:", len(train))
print("Val:", len(val))
print("Test:", len(test))

print("Saved:", OUTPUT)
