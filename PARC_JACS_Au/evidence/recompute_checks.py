import pandas as pd,numpy as np,json,hashlib,itertools
from pathlib import Path
import argparse
parser=argparse.ArgumentParser(description='Recompute archived aggregate metrics and ranking counts.')
parser.add_argument('predictions', type=Path, help='Path to predictions.csv.gz from the pinned GitHub results directory')
args=parser.parse_args()
out=Path(__file__).resolve().parent;p=pd.read_csv(args.predictions);metrics=pd.read_csv(out/'metrics.csv');sel=pd.read_csv(out/'selectivity.csv');groups=pd.read_csv(out/'reactant_groups.csv').set_index('reaction_id').reactant_group
assert hashlib.sha256(args.predictions.read_bytes()).hexdigest()==json.loads((out/'SHA256.json').read_text())['predictions.csv.gz']
assert not p.duplicated(['cohort','model','direction','reaction']).any()
assert np.isfinite(p[['reference','prediction','error']]).all().all()
assert np.allclose(p.prediction-p.reference,p.error,atol=1e-10,rtol=0)
checked=0
for r in metrics[metrics.tier=='all'].itertuples():
 q=p[(p.cohort==r.cohort)&(p.model==r.model)&(p.direction==r.direction)];e=q.error.to_numpy()
 assert len(q)==r.N
 assert np.allclose([abs(e).mean(),np.sqrt((e*e).mean()),e.mean()],[r.MAE,r.RMSE,r.Bias],atol=1e-10,rtol=1e-10)
 checked+=1
checks=[]
for cohort in ['random_test','cv5_oof','matched_dft']:
 for model in ['PARC_F12a','UMA_pretrained','UniMol2_F12a','DFT_wB97M-V','AIQM1','GFN2-xTB','ODM2','ANI-1ccx']:
  q=p[(p.cohort==cohort)&(p.model==model)&(p.direction=='forward')].copy()
  if q.empty:continue
  q['group']=q.reaction.map(groups);assert q.group.notna().all()
  counts={k:[0,0] for k in ['all','0-1','1-2','2-5','5+']};top=[0,0];candidate=ties=0
  for _,d in q.groupby('group'):
   if len(d)<2:continue
   tr=d.loc[abs(d.reference-d.reference.min())<=1e-8,'reaction'].tolist();pr=d.loc[abs(d.prediction-d.prediction.min())<=1e-8,'reaction'].tolist()
   if len(tr)==1:top[1]+=1;top[0]+=int(len(pr)==1 and pr[0]==tr[0])
   for a,b in itertools.combinations(d.itertuples(),2):
    candidate+=1;dr=a.reference-b.reference;dp=a.prediction-b.prediction;g=abs(dr)
    if g<=1e-8:ties+=1;continue
    ok=int(dr*dp>0 and abs(dp)>1e-8);bn='0-1'if g<1 else '1-2'if g<2 else '2-5'if g<5 else '5+'
    for bn in [bn,'all']:counts[bn][0]+=ok;counts[bn][1]+=1
  r=sel[(sel.cohort==cohort)&(sel.model==model)].iloc[0]
  assert top[1]==r.top1_N and np.isclose(top[0]/top[1],r.top1_accuracy)
  for k,(correct,n)in counts.items():assert n==r[f'pair_{k}_N']and np.isclose(correct/n,r[f'pair_{k}_accuracy'])
  checks.append(dict(cohort=cohort,model=model,reactions=len(q),candidate_pairs=candidate,reference_ties=ties,top1=top,pairs=counts))
for model in ['PARC_F12a','UniMol2_F12a']:
 q=p[(p.model==model)&(p.direction=='forward')];folds=q[q.cohort.str.match('fold[1-5]_test')];oof=q[q.cohort=='cv5_oof'];assert len(folds)==11916 and folds.reaction.nunique()==11916
 m=folds.merge(oof,on='reaction');assert np.allclose(m.prediction_x,m.prediction_y,atol=1e-10,rtol=0)
report=dict(prediction_rows=len(p),overall_metric_rows_verified=checked,ranking_comparisons_verified=len(checks),oof_unique_coverage=11916,checks=checks)
(out/'independent_checks.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items()if k!='checks'})
