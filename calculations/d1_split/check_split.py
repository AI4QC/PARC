import pandas as pd
import json


groups = pd.read_csv(
    "data/splits/reactant_groups.csv"
)

with open(
    "data/splits/reactant_grouped_v1.json"
) as f:
    split = json.load(f)


train_groups = set(
    groups[
        groups.reaction_id.isin(split["train"])
    ].reactant_group
)

val_groups = set(
    groups[
        groups.reaction_id.isin(split["val"])
    ].reactant_group
)

test_groups = set(
    groups[
        groups.reaction_id.isin(split["test"])
    ].reactant_group
)


print(
    "Train/Test overlap:",
    len(train_groups & test_groups)
)

print(
    "Train/Val overlap:",
    len(train_groups & val_groups)
)

print(
    "Val/Test overlap:",
    len(val_groups & test_groups)
)
