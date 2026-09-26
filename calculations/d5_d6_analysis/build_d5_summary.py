import pandas as pd
import numpy as np
from pathlib import Path


FILES = {
    "step4000":
    "uma_step_4000_valid_barrier_predictions.csv",

    "step8000":
    "uma_step_8000_valid_barrier_predictions.csv",

    "step12000":
    "uma_step_12000_valid_barrier_predictions.csv",


    "FINAL":
    "uma_reaction_aware_FINAL_valid_barrier_predictions.csv",
}


REPO = Path(__file__).resolve().parents[2]

ROOT = (
    REPO
    / "experiments"
    / "uma_unimol2_rawbarrier"
    / "results"
)


rows = []


for name, file in FILES.items():

    df = pd.read_csv(ROOT / file)

    forward_error = df["pred_forward"] - df["ref_forward"]
    backward_error = df["pred_backward"] - df["ref_backward"]

    rows.append(
        {
            "checkpoint": name,
            "N": len(df),

            "forward_MAE":
                forward_error.abs().mean(),

            "forward_RMSE":
                np.sqrt((forward_error**2).mean()),

            "forward_Bias":
                forward_error.mean(),

            "backward_MAE":
                backward_error.abs().mean(),

            "backward_RMSE":
                np.sqrt((backward_error**2).mean()),

            "backward_Bias":
                backward_error.mean(),
        }
    )


out = pd.DataFrame(rows)

print(out)

out.to_csv(
    ROOT / "d5_finetuning_summary.csv",
    index=False
)

print("saved")
