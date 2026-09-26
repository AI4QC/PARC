import pandas as pd
import numpy as np
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]

ROOT = (
    REPO
    / "experiments"
    / "uma_unimol2_rawbarrier"
    / "results"
)


FILES = {
    4000: "uma_polish4k_valid_barrier_predictions.csv",
    8000: "uma_polish8k_valid_barrier_predictions.csv",
    9534: "uma_reaction_aware_FINAL_valid_barrier_predictions.csv",
}


REPO = Path(__file__).resolve().parents[2]

groups = pd.read_csv(
    REPO / "data" / "splits" / "reactant_groups.csv"
)

groups = groups.rename(
    columns={"reaction_id": "reaction"}
)


results = []


for size, filename in FILES.items():

    df = pd.read_csv(
        ROOT / filename
    )

    df = df.merge(
        groups[["reaction", "reactant_group"]],
        on="reaction",
        how="left"
    )


    correct = []
    pairs = 0


    for _, g in df.groupby("reactant_group"):

        if len(g) < 2:
            continue

        ref = g["ref_forward"].values
        pred = g["pred_forward"].values

        for i in range(len(g)):
            for j in range(i + 1, len(g)):

                correct.append(
                    (ref[i] < ref[j])
                    ==
                    (pred[i] < pred[j])
                )

                pairs += 1


    results.append(
        {
            "training_reactions": size,
            "pairs": pairs,
            "ranking_accuracy": np.mean(correct)
        }
    )


out = pd.DataFrame(results)

print(out)

out.to_csv(
    ROOT / "d6_ranking_curve.csv",
    index=False
)

print("saved")
