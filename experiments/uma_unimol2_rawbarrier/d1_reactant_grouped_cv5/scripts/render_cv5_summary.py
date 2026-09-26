#!/usr/bin/env python3

import argparse
import json
from pathlib import Path

import pandas as pd


def get_metric(df, direction):
    row = df[df["direction"] == direction]
    if len(row) != 1:
        raise RuntimeError(
            f"Expected exactly one {direction} OOF row, got {len(row)}"
        )
    return row.iloc[0]


def get_ci(df, direction, metric):
    row = df[
        (df["direction"] == direction)
        & (df["metric"] == metric)
    ]
    if len(row) != 1:
        raise RuntimeError(
            f"Expected one CI row for {direction}/{metric}, got {len(row)}"
        )
    return row.iloc[0]


def get_fold_summary(df, direction, metric):
    row = df[
        (df["direction"] == direction)
        & (df["metric"] == metric)
    ]
    if len(row) != 1:
        raise RuntimeError(
            f"Expected one fold-summary row for "
            f"{direction}/{metric}, got {len(row)}"
        )
    return row.iloc[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", required=True, type=Path)
    args = ap.parse_args()

    d = args.results_dir

    summary_path = d / "cv5_summary.json"
    oof_path = d / "cv5_oof_metrics.csv"
    ci_path = d / "cv5_oof_bootstrap_95CI.csv"
    fold_path = d / "cv5_fold_metrics.csv"
    fold_summary_path = d / "cv5_fold_mean_sd.csv"

    for p in [
        summary_path,
        oof_path,
        ci_path,
        fold_path,
        fold_summary_path,
    ]:
        if not p.exists():
            raise RuntimeError(f"Missing required file: {p}")

    summary = json.loads(summary_path.read_text())
    oof = pd.read_csv(oof_path)
    ci = pd.read_csv(ci_path)
    fold = pd.read_csv(fold_path)
    fold_summary = pd.read_csv(fold_summary_path)

    folds = summary["folds_found"]
    full = bool(summary["full_cv5"])
    n_oof = int(summary["n_oof_predictions"])

    f = get_metric(oof, "forward")
    b = get_metric(oof, "backward")

    f_mae_ci = get_ci(ci, "forward", "MAE")
    b_mae_ci = get_ci(ci, "backward", "MAE")

    f_fold_mae = get_fold_summary(
        fold_summary, "forward", "MAE"
    )
    b_fold_mae = get_fold_summary(
        fold_summary, "backward", "MAE"
    )

    print("=" * 72)
    print("CV5 SUMMARY")
    print("=" * 72)
    print("folds:", folds)
    print("full_cv5:", full)
    print("OOF reactions:", n_oof)
    print()

    print(
        f"Forward OOF:  MAE {f.MAE:.6f}, "
        f"RMSE {f.RMSE:.6f}, "
        f"R2 {f.R2:.6f}, "
        f"Bias {f.Bias:.6f}"
    )
    print(
        f"Forward MAE 95% CI: "
        f"[{f_mae_ci.ci_low:.6f}, "
        f"{f_mae_ci.ci_high:.6f}]"
    )

    print(
        f"Backward OOF: MAE {b.MAE:.6f}, "
        f"RMSE {b.RMSE:.6f}, "
        f"R2 {b.R2:.6f}, "
        f"Bias {b.Bias:.6f}"
    )
    print(
        f"Backward MAE 95% CI: "
        f"[{b_mae_ci.ci_low:.6f}, "
        f"{b_mae_ci.ci_high:.6f}]"
    )

    print()
    print(
        f"Fold forward MAE: "
        f"{f_fold_mae.fold_mean:.6f} "
        f"± {f_fold_mae.fold_sd:.6f}"
    )
    print(
        f"Fold backward MAE: "
        f"{b_fold_mae.fold_mean:.6f} "
        f"± {b_fold_mae.fold_sd:.6f}"
    )

    # ------------------------------------------------------
    # Markdown table
    # ------------------------------------------------------

    md = []

    if not full:
        md.append(
            f"> WARNING: partial CV summary only. "
            f"Available folds: {folds}."
        )
        md.append("")

    md.append(
        "| Fold | N | Forward MAE | Forward RMSE | "
        "Backward MAE | Backward RMSE |"
    )
    md.append(
        "|---:|---:|---:|---:|---:|---:|"
    )

    for fold_id in sorted(fold["fold"].unique()):
        ff = fold[
            (fold["fold"] == fold_id)
            & (fold["direction"] == "forward")
        ].iloc[0]

        bb = fold[
            (fold["fold"] == fold_id)
            & (fold["direction"] == "backward")
        ].iloc[0]

        md.append(
            f"| {int(fold_id)} "
            f"| {int(ff.N)} "
            f"| {ff.MAE:.3f} "
            f"| {ff.RMSE:.3f} "
            f"| {bb.MAE:.3f} "
            f"| {bb.RMSE:.3f} |"
        )

    md.append("")
    md.append(
        f"OOF forward MAE: **{f.MAE:.3f} kcal/mol** "
        f"(95% CI {f_mae_ci.ci_low:.3f}–"
        f"{f_mae_ci.ci_high:.3f}); "
        f"RMSE {f.RMSE:.3f}; "
        f"R² {f.R2:.4f}; "
        f"bias {f.Bias:.3f} kcal/mol."
    )

    md.append("")
    md.append(
        f"OOF backward MAE: **{b.MAE:.3f} kcal/mol** "
        f"(95% CI {b_mae_ci.ci_low:.3f}–"
        f"{b_mae_ci.ci_high:.3f}); "
        f"RMSE {b.RMSE:.3f}; "
        f"R² {b.R2:.4f}; "
        f"bias {b.Bias:.3f} kcal/mol."
    )

    (d / "cv5_summary.md").write_text(
        "\n".join(md) + "\n"
    )

    # ------------------------------------------------------
    # LaTeX fragment
    # ------------------------------------------------------

    tex = []

    if not full:
        tex.append(
            "% WARNING: PARTIAL CV5 RESULTS -- "
            "DO NOT USE AS FINAL MANUSCRIPT VALUES"
        )

    tex.extend([
        "% Auto-generated by render_cv5_summary.py",
        f"\\newcommand{{\\CVFiveN}}{{{n_oof:,}}}",
        (
            "\\newcommand{\\CVFiveForwardMAE}"
            f"{{{f.MAE:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveForwardMAELow}"
            f"{{{f_mae_ci.ci_low:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveForwardMAEHigh}"
            f"{{{f_mae_ci.ci_high:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveForwardRMSE}"
            f"{{{f.RMSE:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveForwardRsq}"
            f"{{{f.R2:.3f}}}"
        ),
        (
            "\\newcommand{\\CVFiveForwardBias}"
            f"{{{f.Bias:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveBackwardMAE}"
            f"{{{b.MAE:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveBackwardMAELow}"
            f"{{{b_mae_ci.ci_low:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveBackwardMAEHigh}"
            f"{{{b_mae_ci.ci_high:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveBackwardRMSE}"
            f"{{{b.RMSE:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveBackwardRsq}"
            f"{{{b.R2:.3f}}}"
        ),
        (
            "\\newcommand{\\CVFiveBackwardBias}"
            f"{{{b.Bias:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveForwardFoldMAE}"
            f"{{{f_fold_mae.fold_mean:.2f}"
            f" $\\pm$ {f_fold_mae.fold_sd:.2f}}}"
        ),
        (
            "\\newcommand{\\CVFiveBackwardFoldMAE}"
            f"{{{b_fold_mae.fold_mean:.2f}"
            f" $\\pm$ {b_fold_mae.fold_sd:.2f}}}"
        ),
    ])

    (d / "cv5_summary_commands.tex").write_text(
        "\n".join(tex) + "\n"
    )

    print()
    print("Saved:")
    print(d / "cv5_summary.md")
    print(d / "cv5_summary_commands.tex")

    if not full:
        print()
        print(
            "NOTE: this is still a PARTIAL result. "
            "Do not use these values as final CV5 results."
        )


if __name__ == "__main__":
    main()
