"""Independent local comparison with every archived test reaction and new PARC."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
REPO=Path('<WORKDIR>')
sys.path.insert(0,str(ROOT/'baselines'))
from core import metrics
from score import selectivity

current=HERE/'verified/baselines/evaluation/uma_pretrained_spin1'
completion=json.loads((current/'COMPLETE.json').read_text())
assert completion['spin']==1 and completion['charge']==0 and completion['task_name']=='omol'
assert completion['checkpoint_sha256']==json.loads((ROOT/'records/checkpoint_provenance.json').read_text())['sha256']
assert hashlib.sha256((current/'all_barriers.csv').read_bytes()).hexdigest()==completion['all_barriers_sha256']
new=pd.read_csv(current/'all_barriers.csv').set_index('reaction').sort_index()
old=pd.read_csv(REPO/'experiments/uma_unimol2_rawbarrier/results/uma_pretrained_FINAL_test_barrier_predictions.csv').set_index('reaction').sort_index()
assert len(new)==11916 and len(old)==1192 and new.index.is_unique
same=new.loc[old.index]
diffs=same[['pred_R','pred_TS','pred_P_sum','pred_forward','pred_backward']]-old[['pred_R','pred_TS','pred_P_sum','pred_forward','pred_backward']]
assert np.isfinite(diffs).all().all()
stats={c:dict(mean_abs_difference=float(diffs[c].abs().mean()),max_abs_difference=float(diffs[c].abs().max())) for c in diffs}
# Numerical tolerance is fixed before seeing the full-cohort result, based on the
# controlled pilot (max < 4.4e-5 kcal/mol), not selected for an accuracy benefit.
assert diffs.abs().max().max()<.001,stats
diffs.to_csv(HERE/'all_archived_prediction_differences.csv')
final=ROOT/'analysis/final_results_20261113/final'
p=pd.read_csv(final/'predictions.csv')
template=p[p.model=='UMA_current_spin0'].copy()
for direction,ix in template.groupby('direction').groups.items():
    ids=template.loc[ix,'reaction']
    values=(new.pred_forward-new.pred_backward) if direction=='reaction_energy' else new['pred_'+direction]
    template.loc[ix,'prediction']=ids.map(values)
template['model']='UMA_pretrained';template['error']=template.prediction-template.reference
assert np.isfinite(template[['prediction','reference','error']]).all().all()
template.to_csv(HERE/'verified_pretrained_predictions.csv',index=False)
tiers=pd.read_csv(REPO/'paper/analysis/tables/test_set_merged_errors.csv').set_index('rxn')
groups=json.loads((REPO/'paper/figures_f12a_2026-11-13/inputs/reactant_groups.json').read_text())
ms=[];ranking=[]
for (cohort,direction),q in template.groupby(['cohort','direction']):
    ms.append(dict(cohort=cohort,model='UMA_pretrained',direction=direction,tier='all',unit='kcal/mol',reference='F12a',**metrics(q.prediction.tolist(),q.reference.tolist())))
    if direction!='reaction_energy' and set(q.reaction)<=set(tiers.index):
        s='f' if direction=='forward' else 'b'
        for tier in ['easy','intermediate','difficult']:
            sub=q[q.reaction.map(tiers['cat_'+s])==tier]
            ms.append(dict(cohort=cohort,model='UMA_pretrained',direction=direction,tier=tier,unit='kcal/mol',reference='F12a',**metrics(sub.prediction.tolist(),sub.reference.tolist())))
    if direction=='forward':ranking.append(dict(cohort=cohort,model='UMA_pretrained',**selectivity([dict(reaction=r.reaction,ref=r.reference,pred=r.prediction,group=groups[r.reaction]) for r in q.itertuples()])))
pd.DataFrame(ms).to_csv(HERE/'verified_pretrained_metrics.csv',index=False)
pd.DataFrame(ranking).to_csv(HERE/'verified_pretrained_selectivity.csv',index=False)
parc=p[(p.model=='PARC_F12a')&(p.cohort=='random_test')&(p.direction=='forward')].set_index('reaction').sort_index()
labels=tiers.loc[parc.index].cat_f.eq('difficult');delta=new.loc[parc.index].pred_forward-parc.prediction
auc=roc_auc_score(labels,delta)
report=dict(n_reactions=11916,n_structures=39511,archived_test_reactions_compared=1192,unit='kcal/mol',source_checkpoint_sha256=completion['checkpoint_sha256'],archived_reproduction=stats,new_PARC_gap_AUC=float(auc),root_cause='Pretrained omol inference must use molecular spin multiplicity=1; the diagnostic spin=0 input caused the discrepancy. Controlled weight/geometry/runtime experiment and complete archived-cohort replay reproduce the original baseline.',PARC_conditioning='Fine-tuned checkpoints retain spin=0 as used in training and their validated evaluation. They must not be switched to spin=1 at inference.',manuscript_baseline='Original pretrained UMA is numerically reproduced; retain its manuscript role, with current F12a PARC.',manuscript_changed=False)
(HERE/'VERIFIED.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
print(pd.DataFrame(ms).query('tier=="all" and cohort in ["random_test","matched_dft","cv5_oof"]')[['cohort','direction','N','MAE']].to_string(index=False))
