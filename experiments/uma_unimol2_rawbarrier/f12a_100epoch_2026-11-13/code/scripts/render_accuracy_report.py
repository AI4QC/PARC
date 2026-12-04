"""Render a source-linked, descriptive report from verified evaluation tables."""
from pathlib import Path
import hashlib
import json
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'analysis/accuracy_20261111_baseline10'


def table(columns, rows):
    return '\n'.join(['| '+' | '.join(columns)+' |','| '+' | '.join(['---']*len(columns))+' |']+['| '+' | '.join(map(str,row))+' |' for row in rows])


def main():
    m=pd.read_csv(OUT/'all_metrics.csv'); b=pd.read_csv(OUT/'checkpoint_comparison.csv');boot=pd.read_csv(OUT/'paired_cluster_bootstrap.csv')
    runs=['random']+[f'fold{i}' for i in range(1,6)]
    def row(run,split,model,ref,direction):
        return m[(m.run==run)&(m.split==split)&(m.model==model)&(m.reference==ref)&(m.direction==direction)].iloc[0]
    out=['**PARC F12a retraining: 10-epoch accuracy check and comparison with the historical model**','Date of analysis: 2026-11-11. This report evaluates only the fixed epoch-10 EMA weights; weights from the subsequent continued training are not included.',
    '**Conclusion: the results are plausible. Overall MAE and test-set RMSE are better than for the historical model, but not every metric improves, and the results do not show convergence.** Random-split validation and test errors are similar; the reactant-grouped five-fold errors are slightly higher, as expected for a stricter generalization task. For all six models, the best checkpoint within the first 10 epochs, selected by validation total-energy MAE, is epoch 10.',
    'Three scoring schemes are compared. Old model/F12b: the original historical report. Old model/F12a: the fixed old predictions rescored against F12a reference values. New model/F12a: this retraining on F12a labels. Below, "old → new" refers to the same reactions and the same F12a reference values. All energy differences are in kcal/mol.',
    '**Validation MAE, compared fold by fold. The five validation folds must not be pooled as an independent test set.**']
    rows=[]
    for run in runs:
        f=lambda model,ref,d: row(run,'val',model,ref,d).MAE
        rows.append([run,int(row(run,'val','old','F12a','forward').N),f"{f('old','F12b','forward'):.4f} / {f('old','F12b','backward'):.4f}",f"{f('old','F12a','forward'):.4f} / {f('old','F12a','backward'):.4f}",f"{f('new10','F12a','forward'):.4f} / {f('new10','F12a','backward'):.4f}",10])
    out.append(table(['Model','Validation reactions','Old original F12b fwd/bwd','Old rescored F12a fwd/bwd','New F12a fwd/bwd','New best-energy epoch'],rows))
    out += ['Across-fold mean ± sample standard deviation of five-fold validation MAE: forward, old 0.9416±0.0279 → new 0.8894±0.0333; backward, old 0.9729±0.0401 → new 0.9142±0.0228. This standard deviation describes variation between folds, not the uncertainty from retraining with different random seeds.',
    '**Other validation metrics, same F12a scheme:**']
    rows=[]
    for run in runs:
        for d in ['forward','backward']:
            old=row(run,'val','old','F12a',d);new=row(run,'val','new10','F12a',d)
            rows.append([run,d,f'{old.RMSE:.4f} → {new.RMSE:.4f}',f'{old.R2:.6f} → {new.R2:.6f}',f'{old.Bias:+.4f} → {new.Bias:+.4f}',f'{old.P95AE:.4f} → {new.P95AE:.4f}'])
    out.append(table(['Model','Direction','RMSE old→new','R² old→new','Bias old→new','P95 absolute error old→new'],rows))
    out += ['For fold 2, forward validation MAE falls by only about 0.0025, RMSE rises from 1.4647 to 1.4775 and R² falls slightly, so this fold does not improve on all metrics. Bias is defined as prediction − reference; negative values mean the barrier is underestimated.',
    '**Fixed test sets:** the random test set has 1,192 reactions; the five-fold OOF set has 11,916 reactions, each in the outer test set of its model exactly once, covering 1,155 reactant-geometry groups.']
    rows=[]
    for run in ['random','cv5_oof']:
        for d in ['forward','backward']:
            orig=row(run,'test','old','F12b',d);old=row(run,'test','old','F12a',d);new=row(run,'test','new10','F12a',d)
            rows.append([run,d,f'{orig.MAE:.4f}',f'{old.MAE:.4f} → {new.MAE:.4f}',f'{100*(1-new.MAE/old.MAE):.2f}%',f'{old.RMSE:.4f} → {new.RMSE:.4f}',f'{old.Bias:+.4f} → {new.Bias:+.4f}',f'{old.R2:.6f} → {new.R2:.6f}'])
    out.append(table(['Set','Direction','Old F12b MAE','F12a MAE old→new','MAE reduction','RMSE old→new','Bias old→new','R² old→new'],rows))
    out += ['Limitations: the random-test forward bias changes from +0.0500 to −0.1338 and the five-fold forward bias from −0.1195 to −0.1668, so systematic underestimation increases. A lower overall MAE does not imply a smaller bias. For the new five-fold models, about 68.9%/68.6% of forward/backward prediction errors are at most 1 kcal/mol; the P95 errors are 2.73/2.79 and the maxima 15.15/15.44. A mean MAE below 1 does not mean every reaction meets that threshold. All prediction errors are retained; no outliers were removed post hoc based on error size.',
    '**Paired statistics:** reactant-geometry groups are the resampling unit; 10,000 bootstrap replicates with fixed random seed 20261111. The intervals refer to the paired errors of these trained models and do not cover variation from retraining or different random seeds.']
    rows=[]
    for r in boot.itertuples():
        rows.append([r.dataset,r.direction,r.n_groups,f'{r.delta_mae:+.4f}',f'[{r.delta_ci95_low:+.4f}, {r.delta_ci95_high:+.4f}]'])
    out.append(table(['Set','Direction','Geometry groups','ΔMAE new−old','95% paired group bootstrap CI'],rows))
    out += ['For both directions on the random test set and the five-fold OOF set, the ΔMAE intervals lie below zero, supporting a real reduction in the mean error of these fixed models. The reduction cannot be attributed entirely to the F12a labels: this environment uses fairchem-core 2.10.0, the historical code version and database order are not guaranteed to be identical, and no strict ablation retraining that changes only the labels was performed.',
    '**Best checkpoint and convergence:**']
    rows=[]
    for r in b.itertuples():
        rows.append([r.run,r.best_energy_epoch,r.best_energy_step,f'{r.previous_epoch_energy_mae_ev:.8f}',f'{r.best_validation_energy_mae_ev:.8f}',f'{100*(1-r.best_validation_energy_mae_ev/r.previous_epoch_energy_mae_ev):.2f}%', '10 epochs FINAL; best epoch unknown'])
    out.append(table(['Model','New best epoch','step','Epoch 9 energy MAE/eV','Epoch 10 energy MAE/eV','Reduction 9→10','Historical checkpoint evidence'],rows))
    out += ['"Best" refers to the per-structure total-energy validation MAE in the training log, not the reaction-barrier MAE. Barriers were computed in full only for epoch 10, so the epoch with the best barrier accuracy among epochs 1–10 is unknown. From epoch 9 to 10 the energy error still falls by about 0.50%–1.10%; improvement has slowed, but there is no evidence of 20 consecutive epochs without improvement or of overfitting.',
    'The historical archive contains final-model predictions and the 10-epoch configuration but no verifiable full per-epoch validation curve, so the old best epoch cannot be given. An additionally inspected reaction-aware step17000 archive has all forward predictions equal to zero and backward predictions near zero; the cause has not been verified, and this file cannot be used to reconstruct a valid barrier learning curve. This comparison uses the FINAL and full five-fold OOF predictions on which the historical manuscript and repository summaries are based.',
    'Historical per-structure energy predictions and full validation logs were also not archived, so the old and new "all-structure per-structure energy MAE" cannot be strictly recomputed and compared item by item. The reconstructable errors for R, TS and summed product-fragment energies are in component_energy_mae.csv; the summed-product error must not be read as a per-fragment error. All available barrier metrics are listed in all_metrics.csv under the three schemes: old F12b, old rescored F12a and new F12a.',
    '**Computation and verification:** the original training splits are unchanged; geometries and F12a labels come from a frozen manifest. In each validation database, the explicit Subset indices match the manifest energy labels one by one; R and TS are one structure each, and P is summed over fragments. The old and new reaction IDs for the random split and five folds are identical; no checkpoint was selected using the test set. Independent inference with all six models reproduces the official validation total-energy MAE with a maximum difference of 2.21×10⁻⁸ eV. Inference uses EMA weights, charge=0 and spin=0, consistent with the historical training transform.',
    'The data comprise 39,511 structures and 11,916 complete reactions. Of the original 11,926 reactions, 10 incomplete reactions are excluded using the existing exclusion table: 145, 1632, 6781, 7290, 9062, 9211, 9220, 9877, 10561, 10784. No new exclusions were made. The pretrained UMA, data splits, seeds and main hyperparameters match the historical settings; the historical normalizer index convention is retained, so this is not a hyperparameter-correction experiment.',
    'As of 2026-11-11 07:46 UTC, the six 20-epoch continuation runs are still running, at about epoch 11.26–11.52. They were not paused or modified for this analysis, and neither a 100-epoch limit nor early stopping has been set. If training is extended, we recommend computing forward and backward validation MAE every epoch, saving the best checkpoint by their mean, and counting consecutive epochs without meaningful improvement up to 20; the test sets should be used only for fixed milestone evaluations.',
    '**Reproducibility files:**',
    '- [All error metrics](all_metrics.csv): MAE, RMSE, R², Bias, MedianAE, P90AE, P95AE, MaxAE and fraction of errors ≤1, for validation/test of each fold and for OOF.',
    '- [Per-checkpoint records](checkpoint_comparison.csv) and [training validation log](training10_validation_history.json).',
    '- [Paired bootstrap](paired_cluster_bootstrap.csv), [five-fold mean and standard deviation](fold_mean_std.csv), [OOF per-reaction paired results](paired_cv5_oof.csv).',
    '- [Comparison figure PNG](accuracy_comparison.png) / [PDF](accuracy_comparison.pdf), [validation curves for the first 10 epochs](validation_history.png).',
    '- random/ and fold1/–fold5/ contain per-structure predictions, barriers, COMPLETE.json and inference logs. An assertion failure on the model index in the first random-split inference log has been fixed; the final completion markers and the reproduction of the official errors pass.',
    '- historical/manifest.json pins the historical source version `2aa01d212e019e7ed576860615c221069e5ab7ce` and its SHA256; checksums of all local analysis files are in SHA256SUMS.',
    '- Scripts: ../../scripts/evaluate_baseline10.py, ../../scripts/compare_accuracy10.py, ../../scripts/render_accuracy_report.py.',
    'This report and the new figures exist only in a separate analysis directory; Overleaf and GitHub were not modified.']
    (OUT/'REPORT.md').write_text('\n\n'.join(out)+'\n')
    files=[p for p in OUT.rglob('*') if p.is_file() and p.name not in ['SHA256SUMS','evaluation_tables.tar.gz']]
    (OUT/'SHA256SUMS').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.relative_to(OUT))+'\n' for p in sorted(files)))
    print('Wrote',OUT/'REPORT.md')


if __name__=='__main__':main()
