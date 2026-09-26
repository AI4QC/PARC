#!/usr/bin/env bash

set -euo pipefail

REPO="$HOME/Documents/PARC"
BASE="$REPO/experiments/uma_unimol2_rawbarrier/d1_reactant_grouped_cv5"
ARCHIVE="$HOME/Downloads/uma_recovery/D1_CV5_FINAL"

cd "$REPO"

"$BASE/scripts/sync_cv5_from_server.sh"

echo
echo "Running final five-fold OOF aggregation..."

python "$BASE/scripts/aggregate_cv5_oof.py" \
    --input-root "$ARCHIVE" \
    --split-root "$BASE/splits" \
    --output-dir "$BASE/results" \
    --expected-reactions 11926 \
    --bootstrap 10000

echo
echo "Rendering manuscript-ready CV5 summary..."

python "$BASE/scripts/render_cv5_summary.py" \
    --results-dir "$BASE/results"

echo
echo "========================================"
echo "FINAL CV5 SUMMARY"
echo "========================================"

cat "$BASE/results/cv5_oof_metrics.csv"

echo
cat "$BASE/results/cv5_fold_mean_sd.csv"

echo
cat "$BASE/results/cv5_oof_bootstrap_95CI.csv"

echo
echo "Checking OOF row count..."

python - <<'PY'
from pathlib import Path
import pandas as pd

p = Path.home() / (
    "Documents/PARC/experiments/"
    "uma_unimol2_rawbarrier/"
    "d1_reactant_grouped_cv5/results/"
    "cv5_oof_predictions.csv"
)

df = pd.read_csv(p)

print("rows:", len(df))
print("unique reaction_id:", df["reaction_id"].nunique())
print("duplicate reaction_id:", df["reaction_id"].duplicated().sum())

assert len(df) == 11926
assert df["reaction_id"].nunique() == 11926
assert df["reaction_id"].duplicated().sum() == 0

print("OOF INTEGRITY CHECK PASSED")
PY
