#!/usr/bin/env bash

set -euo pipefail

# Aggregate the five folds once each fold's results directory has been copied
# from the training machine into $CV5_ARCHIVE/fold{1..5}/ (model checkpoints
# and logs are not needed).

BASE="$(cd "$(dirname "$0")/.." && pwd)"
REPO="$(cd "$BASE/../../.." && pwd)"
ARCHIVE="${CV5_ARCHIVE:?set CV5_ARCHIVE to the directory holding fold1..fold5}"

cd "$REPO"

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

python - "$BASE/results/cv5_oof_predictions.csv" <<'PY'
import sys
from pathlib import Path
import pandas as pd

p = Path(sys.argv[1])

df = pd.read_csv(p)

print("rows:", len(df))
print("unique reaction_id:", df["reaction_id"].nunique())
print("duplicate reaction_id:", df["reaction_id"].duplicated().sum())

assert len(df) == 11926
assert df["reaction_id"].nunique() == 11926
assert df["reaction_id"].duplicated().sum() == 0

print("OOF INTEGRITY CHECK PASSED")
PY
