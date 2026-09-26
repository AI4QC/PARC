import pandas as pd
from pathlib import Path
import numpy as np

files = {
    "step17000":
    str(
    Path(__file__).resolve().parents[2]
    / "experiments"
    / "uma_unimol2_rawbarrier"
    / "results"
    / "uma_reaction_aware_step17000_valid_barrier_predictions.csv"
),

    "FINAL":
    str(
    Path(__file__).resolve().parents[2]
    / "experiments"
    / "uma_unimol2_rawbarrier"
    / "results"
    / "uma_reaction_aware_FINAL_valid_barrier_predictions.csv"
),
}

rows=[]

for name,path in files.items():

    df=pd.read_csv(path)

    r_err=df.pred_R-df.ref_R
    ts_err=df.pred_TS-df.ref_TS
    p_err=df.pred_P_sum-df.ref_P_sum

    rows.append({
        "checkpoint":name,
        "R_MAE":r_err.abs().mean(),
        "TS_MAE":ts_err.abs().mean(),
        "P_MAE":p_err.abs().mean(),
        "TS_R_error_corr":np.corrcoef(
            r_err,
            ts_err
        )[0,1]
    })

out=pd.DataFrame(rows)

print(out)

out.to_csv(
str(
    Path(__file__).resolve().parent
    / "d5_ts_bottleneck.csv"
),
index=False
)
