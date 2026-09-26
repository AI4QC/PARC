import pandas as pd
import numpy as np


RESULTS = {
    "random":
    "experiments/uma_unimol2_rawbarrier/results/uma_reaction_aware_FINAL_test_barrier_predictions.csv",

    "reactant_grouped":
    "experiments/uma_unimol2_rawbarrier/results/uma_reaction_aware_FINAL_reactant_grouped_predictions.csv"
}


def evaluate(df):

    metrics = {}

    for name in ["forward", "backward"]:

        ref = df[f"ref_{name}"]
        pred = df[f"pred_{name}"]

        err = pred - ref

        metrics[f"{name}_MAE"] = np.mean(
            np.abs(err)
        )

        metrics[f"{name}_RMSE"] = np.sqrt(
            np.mean(err ** 2)
        )

        metrics[f"{name}_Bias"] = np.mean(err)

    return metrics


rows = []

for split, path in RESULTS.items():

    df = pd.read_csv(path)

    result = {
        "split": split,
        "N": len(df)
    }

    result.update(
        evaluate(df)
    )

    rows.append(result)


out = pd.DataFrame(rows)

print(out)

out.to_csv(
    "calculations/d1_split/d1_results_summary.csv",
    index=False
)

print(
    "\nSaved:",
    "calculations/d1_split/d1_results_summary.csv"
)
