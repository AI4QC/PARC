"""Independently validate complete prediction tables and aggregate reported errors."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
for name, expected in json.loads((BASE / "results/SHA256.json").read_text()).items():
    with (BASE / "results" / name).open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == expected, name
pred = pd.read_csv(BASE / "results/predictions.csv.gz")
metrics = pd.read_csv(BASE / "results/metrics.csv")
keys = ["cohort", "model", "direction"]
assert not pred.duplicated(keys + ["reaction"]).any()
assert np.isfinite(pred[["reference", "prediction", "error"]]).all().all()
assert np.allclose(pred.prediction - pred.reference, pred.error, rtol=0, atol=1e-10)
assert set(pred.unit) == {"kcal/mol"}
assert "UMA_pretrained" in set(pred.model)
assert "UMA_current_spin0" not in set(pred.model)
grouped = pred.groupby(keys)
checked = 0
for row in metrics[metrics.tier == "all"].itertuples():
    group = grouped.get_group((row.cohort, row.model, row.direction))
    assert len(group) == row.N
    error = group.error.to_numpy()
    for actual, reported in [(np.abs(error).mean(), row.MAE),
                             (np.sqrt(np.square(error).mean()), row.RMSE),
                             (error.mean(), row.Bias)]:
        assert np.isclose(actual, reported, rtol=1e-10, atol=1e-10), row
    checked += 1
replay = json.loads((BASE / "reproduction/VERIFIED.json").read_text())
assert replay["n_reactions"] == 11916 and replay["n_structures"] == 39511
assert replay["archived_test_reactions_compared"] == 1192
assert max(x["max_abs_difference"] for x in replay["archived_reproduction"].values()) < 0.001
print(json.dumps({"prediction_rows": len(pred), "overall_metric_rows_verified": checked,
                  "archived_UMA_reactions_reproduced": 1192}, indent=2))
