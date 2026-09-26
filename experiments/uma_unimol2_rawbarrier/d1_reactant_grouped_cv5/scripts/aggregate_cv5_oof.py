#!/usr/bin/env python3

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


REACTION_COLUMNS = [
    "reaction_id",
    "reaction",
    "rxn_id",
    "rxn",
]

COLUMN_ALIASES = {
    "ref_forward": [
        "ref_forward",
        "reference_forward",
        "forward_ref",
    ],
    "pred_forward": [
        "pred_forward",
        "prediction_forward",
        "forward_pred",
    ],
    "forward_error": [
        "forward_error",
        "error_forward",
    ],
    "ref_backward": [
        "ref_backward",
        "reference_backward",
        "backward_ref",
    ],
    "pred_backward": [
        "pred_backward",
        "prediction_backward",
        "backward_pred",
    ],
    "backward_error": [
        "backward_error",
        "error_backward",
    ],
}


def find_column(df, candidates, required=True):
    for col in candidates:
        if col in df.columns:
            return col

    if required:
        raise RuntimeError(
            "Could not find any of these columns: "
            + ", ".join(candidates)
            + "\nAvailable columns: "
            + ", ".join(df.columns)
        )

    return None


def r2_score(ref, pred):
    ref = np.asarray(ref, dtype=float)
    pred = np.asarray(pred, dtype=float)

    ss_res = np.sum((pred - ref) ** 2)
    ss_tot = np.sum((ref - np.mean(ref)) ** 2)

    if ss_tot == 0:
        return np.nan

    return 1.0 - ss_res / ss_tot


def standardize_file(path, fold):
    df = pd.read_csv(path)

    reaction_col = find_column(df, REACTION_COLUMNS)

    cols = {}

    for canonical, aliases in COLUMN_ALIASES.items():
        cols[canonical] = find_column(
            df,
            aliases,
            required=False,
        )

    required_predictions = [
        "ref_forward",
        "pred_forward",
        "ref_backward",
        "pred_backward",
    ]

    missing = [
        key for key in required_predictions
        if cols[key] is None
    ]

    if missing:
        raise RuntimeError(
            f"{path}: missing required reference/prediction columns: "
            + ", ".join(missing)
        )

    out = pd.DataFrame()

    out["reaction_id"] = df[reaction_col].astype(str)

    for canonical in required_predictions:
        out[canonical] = pd.to_numeric(
            df[cols[canonical]],
            errors="raise",
        )

    if cols["forward_error"] is not None:
        out["forward_error"] = pd.to_numeric(
            df[cols["forward_error"]],
            errors="raise",
        )
    else:
        out["forward_error"] = (
            out["pred_forward"] - out["ref_forward"]
        )

    if cols["backward_error"] is not None:
        out["backward_error"] = pd.to_numeric(
            df[cols["backward_error"]],
            errors="raise",
        )
    else:
        out["backward_error"] = (
            out["pred_backward"] - out["ref_backward"]
        )

    out["cv_fold"] = fold

    return out


def metrics_for_direction(df, direction):
    ref = df[f"ref_{direction}"].to_numpy(dtype=float)
    pred = df[f"pred_{direction}"].to_numpy(dtype=float)
    err = pred - ref

    return {
        "N": len(df),
        "MAE": float(np.mean(np.abs(err))),
        "RMSE": float(np.sqrt(np.mean(err ** 2))),
        "R2": float(r2_score(ref, pred)),
        "Bias": float(np.mean(err)),
    }


def bootstrap_metrics(df, n_bootstrap, seed):
    rng = np.random.default_rng(seed)

    n = len(df)

    errors = {
        "forward": (
            df["pred_forward"].to_numpy(dtype=float)
            - df["ref_forward"].to_numpy(dtype=float)
        ),
        "backward": (
            df["pred_backward"].to_numpy(dtype=float)
            - df["ref_backward"].to_numpy(dtype=float)
        ),
    }

    samples = {
        direction: {
            "MAE": np.empty(n_bootstrap),
            "RMSE": np.empty(n_bootstrap),
            "Bias": np.empty(n_bootstrap),
        }
        for direction in errors
    }

    for b in range(n_bootstrap):
        idx = rng.integers(0, n, size=n)

        for direction, err_all in errors.items():
            err = err_all[idx]

            samples[direction]["MAE"][b] = np.mean(
                np.abs(err)
            )

            samples[direction]["RMSE"][b] = np.sqrt(
                np.mean(err ** 2)
            )

            samples[direction]["Bias"][b] = np.mean(err)

    rows = []

    for direction, metric_dict in samples.items():
        point = metrics_for_direction(df, direction)

        for metric in ["MAE", "RMSE", "Bias"]:
            x = metric_dict[metric]

            rows.append({
                "direction": direction,
                "metric": metric,
                "value": point[metric],
                "ci_low": float(np.percentile(x, 2.5)),
                "ci_high": float(np.percentile(x, 97.5)),
                "n_bootstrap": n_bootstrap,
                "N": n,
            })

    return pd.DataFrame(rows)


def verify_against_split(df, fold, split_root):
    path = (
        split_root
        / f"reactant_grouped_cv5_fold{fold}.json"
    )

    if not path.exists():
        raise RuntimeError(
            f"Missing split definition: {path}"
        )

    with path.open() as f:
        split = json.load(f)

    expected = set(map(str, split["test"]))
    observed = set(df["reaction_id"].astype(str))

    missing = sorted(expected - observed)
    extra = sorted(observed - expected)

    if missing or extra:
        raise RuntimeError(
            f"Fold {fold} does not match split JSON.\n"
            f"Expected test reactions: {len(expected)}\n"
            f"Observed predictions: {len(observed)}\n"
            f"Missing: {missing[:20]}\n"
            f"Extra: {extra[:20]}"
        )

    print(
        f"Fold {fold}: exact outer-test match "
        f"({len(expected)} reactions)"
    )


def main():
    ap = argparse.ArgumentParser()

    ap.add_argument(
        "--input-root",
        required=True,
        type=Path,
        help="Directory containing fold1 ... fold5",
    )

    ap.add_argument(
        "--split-root",
        type=Path,
        default=None,
        help="Directory containing CV5 split JSON files",
    )

    ap.add_argument(
        "--output-dir",
        required=True,
        type=Path,
    )

    ap.add_argument(
        "--expected-reactions",
        type=int,
        default=11926,
    )

    ap.add_argument(
        "--bootstrap",
        type=int,
        default=10000,
    )

    ap.add_argument(
        "--seed",
        type=int,
        default=20260926,
    )

    ap.add_argument(
        "--allow-partial",
        action="store_true",
    )

    args = ap.parse_args()

    args.output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    found = {}

    for path in args.input_root.glob(
        "fold*/cv5_fold*_test_barriers.csv"
    ):
        m = re.search(
            r"cv5_fold(\d+)_test_barriers\.csv$",
            path.name,
        )

        if not m:
            continue

        fold = int(m.group(1))

        if fold in found:
            raise RuntimeError(
                f"Duplicate result for fold {fold}"
            )

        found[fold] = path

    folds = sorted(found)

    print("Found folds:", folds)

    if not folds:
        raise RuntimeError("No fold test CSV files found.")

    if not args.allow_partial and folds != [1, 2, 3, 4, 5]:
        raise RuntimeError(
            "Full CV5 requires folds 1,2,3,4,5. "
            f"Found: {folds}"
        )

    all_frames = []
    fold_metric_rows = []

    for fold in folds:
        path = found[fold]

        print()
        print("=" * 70)
        print(f"Fold {fold}")
        print(path)
        print("=" * 70)

        df = standardize_file(path, fold)

        if df["reaction_id"].duplicated().any():
            duplicates = (
                df.loc[
                    df["reaction_id"].duplicated(),
                    "reaction_id",
                ]
                .tolist()
            )

            raise RuntimeError(
                f"Fold {fold} has duplicate reactions: "
                f"{duplicates[:20]}"
            )

        if args.split_root is not None:
            verify_against_split(
                df,
                fold,
                args.split_root,
            )

        all_frames.append(df)

        for direction in ["forward", "backward"]:
            m = metrics_for_direction(df, direction)

            fold_metric_rows.append({
                "fold": fold,
                "direction": direction,
                **m,
            })

            print(
                f"{direction:8s} "
                f"N={m['N']:5d} "
                f"MAE={m['MAE']:.6f} "
                f"RMSE={m['RMSE']:.6f} "
                f"R2={m['R2']:.6f} "
                f"Bias={m['Bias']:.6f}"
            )

    fold_metrics = pd.DataFrame(fold_metric_rows)

    fold_metrics.to_csv(
        args.output_dir / "cv5_fold_metrics.csv",
        index=False,
    )

    oof = pd.concat(
        all_frames,
        ignore_index=True,
    )

    if oof["reaction_id"].duplicated().any():
        dup = (
            oof.loc[
                oof["reaction_id"].duplicated(
                    keep=False
                ),
                ["reaction_id", "cv_fold"],
            ]
            .sort_values("reaction_id")
        )

        print(dup.head(50))

        raise RuntimeError(
            "The same reaction appears in more than "
            "one outer-test fold."
        )

    oof = oof.sort_values(
        "reaction_id"
    ).reset_index(drop=True)

    n_oof = len(oof)

    full_cv = folds == [1, 2, 3, 4, 5]

    if full_cv and n_oof != args.expected_reactions:
        raise RuntimeError(
            f"Expected {args.expected_reactions} unique OOF "
            f"reactions, got {n_oof}"
        )

    oof.to_csv(
        args.output_dir / "cv5_oof_predictions.csv",
        index=False,
    )

    oof_metric_rows = []

    print()
    print("=" * 70)
    print("OOF METRICS")
    print("=" * 70)

    for direction in ["forward", "backward"]:
        m = metrics_for_direction(oof, direction)

        oof_metric_rows.append({
            "direction": direction,
            **m,
        })

        print(
            f"{direction:8s} "
            f"N={m['N']:5d} "
            f"MAE={m['MAE']:.6f} "
            f"RMSE={m['RMSE']:.6f} "
            f"R2={m['R2']:.6f} "
            f"Bias={m['Bias']:.6f}"
        )

    oof_metrics = pd.DataFrame(oof_metric_rows)

    oof_metrics.to_csv(
        args.output_dir / "cv5_oof_metrics.csv",
        index=False,
    )

    summary_rows = []

    for direction in ["forward", "backward"]:
        part = fold_metrics[
            fold_metrics["direction"] == direction
        ]

        for metric in ["MAE", "RMSE", "R2", "Bias"]:
            values = part[metric].to_numpy(dtype=float)

            summary_rows.append({
                "direction": direction,
                "metric": metric,
                "fold_mean": float(np.mean(values)),
                "fold_sd": (
                    float(np.std(values, ddof=1))
                    if len(values) > 1
                    else np.nan
                ),
                "n_folds": len(values),
            })

    fold_summary = pd.DataFrame(summary_rows)

    fold_summary.to_csv(
        args.output_dir / "cv5_fold_mean_sd.csv",
        index=False,
    )

    if args.bootstrap > 0:
        print()
        print(
            f"Running {args.bootstrap} reaction-level "
            "bootstrap replicates..."
        )

        boot = bootstrap_metrics(
            oof,
            args.bootstrap,
            args.seed,
        )

        boot.to_csv(
            args.output_dir
            / "cv5_oof_bootstrap_95CI.csv",
            index=False,
        )

        print(boot.to_string(index=False))

    summary = {
        "folds_found": folds,
        "n_folds": len(folds),
        "n_oof_predictions": n_oof,
        "expected_full_oof_reactions": (
            args.expected_reactions
        ),
        "full_cv5": full_cv,
        "duplicate_reactions": int(
            oof["reaction_id"].duplicated().sum()
        ),
        "oof_metrics": {
            row["direction"]: {
                key: row[key]
                for key in [
                    "N",
                    "MAE",
                    "RMSE",
                    "R2",
                    "Bias",
                ]
            }
            for row in oof_metric_rows
        },
    }

    with (
        args.output_dir / "cv5_summary.json"
    ).open("w") as f:
        json.dump(
            summary,
            f,
            indent=2,
        )

    print()
    print("=" * 70)

    if full_cv:
        print("FULL CV5 COMPLETE")
        print(
            f"Unique OOF reactions: {n_oof}/"
            f"{args.expected_reactions}"
        )
    else:
        print("PARTIAL CV5 SUMMARY")
        print("Folds currently available:", folds)
        print("Unique OOF reactions:", n_oof)

    print("=" * 70)
    print("Saved to:", args.output_dir)


if __name__ == "__main__":
    main()
