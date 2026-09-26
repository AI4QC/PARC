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
    4000:
    "uma_polish4k_valid_barrier_predictions.csv",

    8000:
    "uma_polish8k_valid_barrier_predictions.csv",

    9534:
    "uma_reaction_aware_FINAL_valid_barrier_predictions.csv",
}


rows = []


for size, file in FILES.items():

    df = pd.read_csv(ROOT / file)

    ferr = df.pred_forward - df.ref_forward
    berr = df.pred_backward - df.ref_backward

    rows.append(
        {
            "training_reactions": size,
            "N": len(df),

            "forward_MAE":
                ferr.abs().mean(),

            "forward_RMSE":
                np.sqrt((ferr ** 2).mean()),

            "backward_MAE":
                berr.abs().mean(),

            "backward_RMSE":
                np.sqrt((berr ** 2).mean()),
        }
    )


out = pd.DataFrame(rows)

print(out)

out.to_csv(
    ROOT / "d6_learning_curve.csv",
    index=False
)

print("saved")
