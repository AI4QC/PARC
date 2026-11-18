"""Common F12a scoring with explicit IDs, cohorts and historical label provenance."""
import argparse
import itertools
import math
from pathlib import Path
import statistics
from core import RUNS,read_csv,read_json,write_json,write_csv,sha,metrics

BASE=Path(__file__).resolve().parent
FAST=['AIQM1','GFN2-xTB','ODM2','ANI-1ccx']

def prediction_from_error(reference,error):
    value=float(reference)+float(error)
    if not math.isfinite(value):raise ValueError('Nonfinite archived prediction')
    return value

def selectivity(rows):
    groups={}
    for r in rows:groups.setdefault(r['group'],[]).append(r)
    top=[];pairs={'all':[],'0-1':[],'1-2':[],'2-5':[],'5+':[]}
    for rs in groups.values():
        if len(rs)<2:continue
        best=min(r['ref'] for r in rs);true=[r['reaction'] for r in rs if abs(r['ref']-best)<=1e-8]
        pred=min(r['pred'] for r in rs);chosen=[r['reaction'] for r in rs if abs(r['pred']-pred)<=1e-8]
        # Exclude ambiguous reference minima; predicted ties count as incorrect.
        if len(true)==1:top.append(len(chosen)==1 and chosen[0]==true[0])
        for a,b in itertools.combinations(rs,2):
            dr=a['ref']-b['ref'];dp=a['pred']-b['pred']
            if abs(dr)<=1e-8:continue
            ok=dr*dp>0 and abs(dp)>1e-8
            delta=abs(dr);bin='0-1' if delta<1 else '1-2' if delta<2 else '2-5' if delta<5 else '5+'
            pairs['all'].append(ok);pairs[bin].append(ok)
    out=dict(top1_N=len(top),top1_accuracy=statistics.mean(top) if top else None)
    for k,v in pairs.items():out.update({f'pair_{k}_N':len(v),f'pair_{k}_accuracy':statistics.mean(v) if v else None})
    return out

def insert(store,model,reaction,direction,value):
    row=store.setdefault(model,{}).setdefault(reaction,{})
    if direction in row:raise ValueError(f'Duplicate {model}/{reaction}/{direction}')
    v=float(value)
    if not math.isfinite(v):raise ValueError(f'Nonfinite {model}/{reaction}/{direction}')
    row[direction]=v

def from_barriers(path):
    result={}
    for r in read_csv(path):
        k=r.get('reaction',r.get('reaction_id'))
        if k in result:raise ValueError('Duplicate reaction in '+str(path))
        result[k]={d:float(r['pred_'+d]) for d in ['forward','backward'] if 'pred_'+d in r}
    return result

def fixed_predictions():
    store={}
    for name,rec in read_json(BASE/'records/input_sources.json').items():
        if sha(BASE/'inputs'/name)!=rec['sha256']:raise ValueError('Archived input modified: '+name)
    for r in read_csv(BASE/'inputs/Green-reaction.csv'):
        rid,suffix=r['reaction'].rsplit('_',1)
        direction={'f':'forward','b':'backward'}[suffix]
        for method in FAST:insert(store,method,rid,direction,prediction_from_error(r['ref'],r[method]))
    pairs=read_csv(BASE/'inputs/paired_reactions.csv');matched=[];tiers={}
    for r in read_csv(BASE/'inputs/test_reactions.csv'):
        k=r['rxn'];tiers[k]={'forward':r['cat_f'],'backward':r['cat_b']}
        for prefix,name in [('UMA-pre','UMA_archived'),('UMA-FT','PARC_old_random'),('UMA-Eonly','First_finetune'),('UniMol2','UniMol2_rawbarrier_F12b_archived')]:
            for d,s in [('forward','f'),('backward','b')]:
                key=prefix+'_'+s
                if key in r and r[key] not in ('','nan'):
                    insert(store,name,k,d,prediction_from_error(r['ref_'+s],r[key]))
    for r in pairs:
        k=r['rxn']
        if r['paired'].lower()=='true':
            matched.append(k)
            for d in ['forward','backward']:insert(store,'DFT_wB97M-V',k,d,r['d2_'+d])
    if len(matched)!=1171 or len(set(matched))!=1171:raise ValueError('Matched DFT cohort changed')
    return store,matched,tiers

def paired_bootstrap(ids,pred_a,pred_b,ref,groups,samples=10000):
    import numpy as np
    sums={}
    for k in ids:
        row=sums.setdefault(groups[k],[0,0,0]);row[0]+=abs(pred_a[k]-ref[k]);row[1]+=abs(pred_b[k]-ref[k]);row[2]+=1
    arr=np.array(list(sums.values()));rng=np.random.default_rng(20261111);draw=[];baseline_draw=[];parc_draw=[]
    for start in range(0,samples,100):
        idx=rng.integers(0,len(arr),(min(100,samples-start),len(arr)))
        total=arr[idx].sum(axis=1);draw.extend((total[:,1]-total[:,0])/total[:,2])
        baseline_draw.extend(total[:,0]/total[:,2]);parc_draw.extend(total[:,1]/total[:,2])
    return dict(cluster_N=len(arr),samples=samples,delta_mae=float((arr[:,1].sum()-arr[:,0].sum())/arr[:,2].sum()),ci95_low=float(np.quantile(draw,.025)),ci95_high=float(np.quantile(draw,.975)),
        baseline_ci95_low=float(np.quantile(baseline_draw,.025)),baseline_ci95_high=float(np.quantile(baseline_draw,.975)),
        parc_ci95_low=float(np.quantile(parc_draw,.025)),parc_ci95_high=float(np.quantile(parc_draw,.975)))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--fixed-only',action='store_true');a=ap.parse_args()
    out=BASE/'evaluation'/('fixed' if a.fixed_only else 'final_verified');out.mkdir(parents=True,exist_ok=True)
    refs=read_json(BASE/'datasets/references.json');groups=read_json(BASE/'datasets/reactant_groups.json')
    fixed,matched,tiers=fixed_predictions()
    ids_random={s:[r['reaction'] for r in read_json(BASE/f'datasets/random/{s}.json')] for s in ['val','test']}
    cohorts=[]
    if a.fixed_only:
        cohorts=[('random_test',ids_random['test'],fixed),('matched_dft',matched,fixed)]
    else:
        pretrained_path=BASE/'evaluation/uma_pretrained_spin1'
        provenance=read_json(pretrained_path/'COMPLETE.json')
        if provenance.get('spin')!=1 or provenance.get('charge')!=0 or provenance.get('task_name')!='omol':
            raise ValueError('Unverified pretrained molecular conditioning')
        pretrained=from_barriers(pretrained_path/'all_barriers.csv')
        fixed['UMA_pretrained']=pretrained
        parc_oof={};unimol_oof={}
        old_oof=from_barriers(BASE/'inputs/cv5_old.csv')
        for run in RUNS:
            for split in ['val','test']:
                ids=[r['reaction'] for r in read_json(BASE/f'datasets/{run}/{split}.json')]
                models=dict(fixed)
                new=from_barriers(BASE/f'evaluation/parc/{run}/{split}_barriers.csv')
                uni=from_barriers(BASE/f'runs/{run}/{split}_predictions.csv')
                if set(new)!=set(ids) or set(uni)!=set(ids):raise ValueError('Prediction cohort mismatch')
                models['PARC_F12a']=new;models['UniMol2_F12a']=uni
                if run=='random':old=from_barriers(BASE/f"inputs/old_random_{'valid' if split=='val' else 'test'}.csv")
                elif split=='val':old=from_barriers(BASE/f'inputs/old_{run}_valid.csv')
                else:old={k:old_oof[k] for k in ids}
                if set(old)!=set(ids):raise ValueError('Historical cohort mismatch')
                models['PARC_F12b_rescored']=old
                cohorts.append((f'{run}_{split}',ids,models))
                if run=='random' and split=='test':cohorts.append(('matched_dft',matched,models))
                if run!='random' and split=='test':
                    if set(new)&set(parc_oof):raise ValueError('Duplicate OOF reaction')
                    parc_oof.update(new);unimol_oof.update(uni)
        if set(parc_oof)!=set(refs) or set(unimol_oof)!=set(refs):raise ValueError('OOF incomplete')
        models=dict(fixed,PARC_F12a=parc_oof,UniMol2_F12a=unimol_oof,PARC_F12b_rescored=old_oof)
        cohorts.append(('cv5_oof',sorted(refs),models))
    records=[];rank=[];coverage=[];boot=[];predictions=[]
    for cohort,ids,models in cohorts:
        for name,original in models.items():
            # Partial model coverage is recorded, never silently changes N.
            missing=set(ids)-set(original)
            if missing:
                coverage.append(dict(cohort=cohort,model=name,status='not_available_for_entire_cohort',missing=len(missing)));continue
            pred={k:dict(original[k]) for k in ids}
            for k,row in pred.items():
                if 'forward' in row and 'backward' in row:row['reaction_energy']=row['forward']-row['backward']
            for direction in ['forward','backward','reaction_energy']:
                if not all(direction in pred[k] for k in ids):continue
                p=[pred[k][direction] for k in ids];r=[refs[k][direction] for k in ids]
                records.append(dict(cohort=cohort,model=name,direction=direction,tier='all',unit='kcal/mol',reference='F12a',**metrics(p,r)))
                for tier in ['easy','intermediate','difficult']:
                    subset=[k for k in ids if tiers.get(k,{}).get(direction)==tier]
                    # Tier labels currently cover original random-test cohort.
                    if subset and all(k in tiers for k in ids):records.append(dict(cohort=cohort,model=name,direction=direction,tier=tier,unit='kcal/mol',reference='F12a',**metrics([pred[k][direction] for k in subset],[refs[k][direction] for k in subset])))
                if not a.fixed_only and name!='PARC_F12a' and 'PARC_F12a' in models and all(direction in models['PARC_F12a'][k] or direction=='reaction_energy' and 'backward' in models['PARC_F12a'][k] for k in ids) and cohort in ('random_test','matched_dft','cv5_oof'):
                    new={k:(models['PARC_F12a'][k]['forward']-models['PARC_F12a'][k]['backward'] if direction=='reaction_energy' else models['PARC_F12a'][k][direction]) for k in ids}
                    boot.append(dict(cohort=cohort,baseline=name,direction=direction,comparison='PARC_F12a_minus_baseline',**paired_bootstrap(ids,{k:pred[k][direction] for k in ids},new,{k:refs[k][direction] for k in ids},groups)))
                for k in ids:predictions.append(dict(cohort=cohort,model=name,reaction=k,direction=direction,reference=refs[k][direction],prediction=pred[k][direction],error=pred[k][direction]-refs[k][direction],unit='kcal/mol'))
            if all('forward' in pred[k] for k in ids):rank.append(dict(cohort=cohort,model=name,**selectivity([dict(reaction=k,ref=refs[k]['forward'],pred=pred[k]['forward'],group=groups[k]) for k in ids])))
    write_csv(out/'metrics.csv',records);write_csv(out/'selectivity.csv',rank);write_csv(out/'predictions.csv',predictions)
    write_json(out/'coverage.json',coverage)
    if boot:write_csv(out/'paired_cluster_bootstrap.csv',boot)
    if not a.fixed_only:
        import pandas as pd
        frame=pd.DataFrame(records)
        fold=frame[frame.cohort.str.match(r'fold[1-5]_test') & (frame.tier=='all')]
        fold.groupby(['model','direction'])[['MAE','RMSE','Bias']].agg(['mean','std','count']).to_csv(out/'fold_mean_std.csv')
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig,axes=plt.subplots(1,3,figsize=(14,5),layout='constrained')
        for ax,cohort in zip(axes,['random_test','matched_dft','cv5_oof']):
            q=frame[(frame.cohort==cohort)&(frame.tier=='all')&(frame.direction=='forward')].sort_values('MAE')
            ax.barh(q.model,q.MAE);ax.invert_yaxis();ax.set(xlabel='Forward MAE (kcal/mol)',title=cohort)
        fig.savefig(out/'comparison.png',dpi=200);fig.savefig(out/'comparison.pdf');plt.close(fig)
        checkpoints=[]
        for run in RUNS:
            uni=read_json(BASE/f'runs/{run}/EVALUATED.json');parc=read_json(BASE/f'evaluation/parc/{run}/COMPLETE.json')
            checkpoints.append(dict(run=run,PARC_best_epoch=parc['selection']['policy']['best_epoch'],PARC_validation=parc['metrics']['val'],UniMol2_best_epoch=uni['best_epoch'],UniMol2_validation=uni['metrics']['val']))
        write_json(out/'selected_checkpoints.json',checkpoints)
    lines=['# F12a common-reference comparison','', 'All MAE/RMSE/Bias values are kcal/mol. Test sets are never used for model selection.',
           'Random test (1192), matched DFT (1171), and grouped CV5 OOF (11916) are separate cohorts.',
           'Historical error columns were converted back to predictions before F12a rescoring.',
           'Pretrained UMA uses the official charge=0, multiplicity=1 molecular interface; archived predictions were independently reproduced.',
           'Uni-Mol2 predicts only the forward barrier; no backward values are imputed.',
           'Fresh Uni-Mol2 training starts from official 84M pretraining, never the historical RDB7 dE0 checkpoint_best.pt.',
           'UniMol2_rawbarrier_F12b_archived denotes the separate later raw-barrier experiment; the September-11 dE0 experiment has a different target/split and is not mixed into this F12a comparison.',
           'Geometry hashes define reactant groups. Reference ties are excluded; predicted ties are incorrect.',
           'Numerical DFT exclusions are frozen from the manuscript. No exclusions based on model errors.',
           'Read coverage.json for models unavailable on a complete cohort. Difficulty labels cover random-test reactions.', '', '| Cohort | Model | Direction | N | MAE | RMSE | Bias |','|---|---|---|---:|---:|---:|---:|']
    for r in records:
        if r['tier']=='all' and r['cohort'] in ('random_test','matched_dft','cv5_oof'):lines.append(f"| {r['cohort']} | {r['model']} | {r['direction']} | {r['N']} | {r['MAE']:.4f} | {r['RMSE']:.4f} | {r['Bias']:.4f} |")
    (out/'REPORT.md').write_text('\n'.join(lines)+'\n')
    write_json(out/'COMPLETE.json',dict(reference='F12a',cohorts=[x[0] for x in cohorts],fixed_only=a.fixed_only,metrics_sha256=sha(out/'metrics.csv'),coverage=coverage))

if __name__=='__main__':main()
