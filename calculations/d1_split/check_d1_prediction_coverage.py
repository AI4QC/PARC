import pandas as pd
import json


pred = pd.read_csv(
    "experiments/uma_unimol2_rawbarrier/results/uma_reaction_aware_FINAL_test_barrier_predictions.csv"
)

with open(
    "data/splits/reactant_grouped_v1.json"
) as f:
    split = json.load(f)


test_ids = set(split["test"])

pred_ids = set(pred["reaction"])


print("Grouped test reactions:", len(test_ids))
print("Available predictions:", len(pred_ids))

print(
    "Coverage:",
    len(test_ids & pred_ids),
    "/",
    len(test_ids)
)

missing = test_ids - pred_ids

print("\nMissing examples:")
print(list(missing)[:20])
