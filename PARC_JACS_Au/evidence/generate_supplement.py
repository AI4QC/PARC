"""Generate SI numerical tables from the verified F12a release."""
from pathlib import Path
import json
import pandas as pd

PAPER = Path(__file__).resolve().parents[1]
EXP = PAPER.parent / 'experiments/uma_unimol2_rawbarrier/f12a_100epoch_2026-11-13'
METRICS = pd.read_csv(EXP / 'results/metrics.csv')
SELECTED = json.loads((EXP / 'results/selected_checkpoints.json').read_text())
VALUES = pd.read_csv(PAPER / 'evidence/resolved_training_values.csv')

def table(caption, label, spec, header, rows, small=False):
    return '\n'.join([
        r'\begin{table}[htbp]\centering',
        r'\small\setlength{\tabcolsep}{4pt}' if small else '',
        '\\caption{' + caption + '}', '\\label{' + label + '}',
        '\\begin{tabular}{' + spec + r'}\toprule', header + r' \\\midrule',
        *[row + r' \\' for row in rows],
        r'\bottomrule\end{tabular}', r'\end{table}', ''])

rows=[]
for item in SELECTED:
    run=item['run']; v=item['UniMol2_validation']
    rows.append(f"{run.capitalize()} & {item['UniMol2_best_epoch']} & {v['N']:,} & {v['MAE']:.5f}")
training = r'''
Measured PARC validation histories are plotted in Figure~\ref{fig:S3}a--c. The energy metric is the total-energy MAE per structure in eV; barrier errors are in kcal~mol$^{-1}$. The epoch-10 barrier values were evaluated retrospectively. Continuous barrier monitoring began at the recorded continuation point near epochs 13--14, and no values are supplied for unmeasured early epochs. The patience-20 condition did not stop any run before the 100-epoch limit.

Uni-Mol2 uses the 84M backbone and source revisions associated with the archived September 11 experiment, but starts from the official pretrained weights before RDB7 fine-tuning. It predicts the F12a electronic forward barrier from the transition-state geometry, with a separate training-set target mean and standard deviation for each split. It does not use the historical RDB7 dE0-fine-tuned checkpoint. The initialization file and SHA256 are documented in \path{training/unimol_initialization.json}.

Uni-Mol2 training uses Adam with learning rate $10^{-4}$, $\beta_1=0.9$, $\beta_2=0.99$, and $\epsilon=10^{-6}$. Batches contain 16 reactions, with two-batch gradient accumulation, normalized smooth-L1 loss, and gradient-norm clipping at 1. Mixed precision uses FP16 autocasting with FP32 master weights. The learning-rate schedule uses a 6\% warm-up fraction and a $10^{-6}$ floor. Seed 0 is used. Each run has a 100-epoch maximum and validation-based early stopping with patience 20 and minimum improvement 0.001 kcal~mol$^{-1}$. All six runs reached 100 epochs; selected checkpoints and validation scores are listed in Table~\ref{tab:unimol-selection}, and the measured histories are in Figure~\ref{fig:S3}d.
'''
training += table('Selected Uni-Mol2 checkpoints. Validation MAEs refer to forward electronic barriers in kcal~mol$^{-1}$.',
                  'tab:unimol-selection','lrrr','Run & Epoch & Validation reactions & MAE', rows)
(PAPER / 'si_training_details.tex').write_text(training)

normalization = r'''
The archived \texttt{READY.json} records and the resolved continuation configurations have been recovered for all six runs. Their element references and normalizer scales agree exactly. Reconstructed per-run manifests reproduce the original SHA256 hashes recorded at data preparation. These checks concern the configurations actually used; they do not replace or recompute the trained models. Table~\ref{tab:normalizer-values} reports the numerical values used by the models. The full 100-element arrays and full-precision values are provided in \path{training/resolved/}. Absolute machine-specific experiment-root prefixes in the portable configuration copies are replaced by \texttt{<EXPERIMENT\_ROOT>}; numerical settings are unchanged.
'''
rows=[]
for row in VALUES.to_dict('records'):
    rows.append(row['run'].capitalize()+' & '+' & '.join(f"{row[k]:.8f}" for k in ['e_H_eV','e_C_eV','e_N_eV','e_O_eV','normalizer_rmsd']))
normalization += table('Element reference energies in eV and normalizer scale $s$ for each run. Values are rounded only for display; the archived configurations retain full precision.',
                       'tab:normalizer-values','lrrrrr',r'Run & $e_{\rm H}$ & $e_{\rm C}$ & $e_{\rm N}$ & $e_{\rm O}$ & $s$', rows, True)
(PAPER / 'si_normalization_table.tex').write_text(normalization)

models=[('GFN2-xTB','GFN2-xTB'),('ODM2','ODM2'),('AIQM1','AIQM1'),('ANI-1ccx','ANI-1ccx'),
        ('UMA_pretrained','Pretrained UMA'),('PARC_F12b_rescored','Historical PARC (F12b)'),
        ('UniMol2_F12a','Uni-Mol2'),('DFT_wB97M-V',r'UKS $\omega$B97M-V'),('PARC_F12a','PARC (F12a)')]

def value(cohort, model, direction, field='MAE'):
    q=METRICS[(METRICS.cohort==cohort)&(METRICS.model==model)&(METRICS.direction==direction)&(METRICS.tier=='all')]
    if q.empty:return None
    assert len(q)==1
    return q.iloc[0][field]

results = r'''
\FloatBarrier
\section*{S10. Complete baseline and fold comparisons}
All numerical comparisons in Tables~\ref{tab:all-random}--\ref{tab:fold-results} use the F12a electronic references and kcal~mol$^{-1}$. Each table defines its own common cohort. A dash denotes a target not predicted or a method unavailable on the complete cohort. The full per-reaction predictions, tier-specific MAEs, RMSEs, signed errors, coverage, and paired bootstrap results are provided in \path{results/}. The historical PARC models were trained on earlier labels and are rescored against F12a here. Their training budgets and protocols differ from the current runs, so the comparison in Figure~\ref{fig:S2} is not an isolated test of changing the reference labels.
'''
for cohort,label,caption in [
    ('random_test','tab:all-random','Common reaction-level test comparison on 1,192 reactions.'),
    ('cv5_oof','tab:all-oof','Common 11,916-reaction comparison. PARC and Uni-Mol2 predictions are pooled from held-out reactant-group folds.'),
    ('matched_dft','tab:all-matched','Common DFT-cohort comparison on 1,171 reactions, retaining the frozen admission mask.')]:
    rows=[]
    for model, display in models:
        vals=[value(cohort,model,d) for d in ['forward','backward','reaction_energy']]
        if all(v is None for v in vals):continue
        rows.append(display+' & '+' & '.join('--' if v is None else f'{v:.5f}' for v in vals))
    results+=table(caption+' Entries are MAEs.', label,'lrrr','Model & Forward & Backward & Reaction energy',rows,True)

rows=[]
for i in range(1,6):
    cohort=f'fold{i}_test'; n=int(value(cohort,'PARC_F12a','forward','N'))
    vals=[value(cohort,'PARC_F12a',d) for d in ['forward','backward','reaction_energy']]
    vals.append(value(cohort,'UniMol2_F12a','forward'))
    rows.append(f'Fold {i} & {n:,} & '+' & '.join(f'{v:.5f}' for v in vals))
results+=table('Held-out fold MAEs. F and B denote forward and backward barriers, and reaction denotes reaction energy. Fold sizes differ; the pooled OOF estimate is computed from unique predictions, not from an unweighted mean of these rows.',
               'tab:fold-results','lrrrrr','Fold & Reactions & PARC F & PARC B & PARC reaction & Uni-Mol2 F',rows,True)
(PAPER/'si_results_tables.tex').write_text(results)
print('Generated four supplementary TeX inputs from verified records.')
