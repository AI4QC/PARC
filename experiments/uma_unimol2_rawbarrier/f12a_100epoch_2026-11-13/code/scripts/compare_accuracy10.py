"""Paired historical/new evaluation on identical reactions and F12a references."""
from pathlib import Path
import hashlib
import io
import json
import zipfile
import numpy as np
import pandas as pd
from ase.io import read
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'analysis/accuracy_20261111_baseline10'
HIST=OUT/'historical'
EV=0.0433641153087705
RUNS=['random']+[f'fold{i}' for i in range(1,6)]


def metrics(pred, ref):
    err=np.asarray(pred)-np.asarray(ref); ae=np.abs(err)
    assert np.isfinite(err).all()
    return dict(N=len(err),MAE=ae.mean(),RMSE=np.sqrt(np.mean(err**2)),R2=1-np.sum(err**2)/np.sum((ref-np.mean(ref))**2),Bias=err.mean(),MedianAE=np.median(ae),P90AE=np.quantile(ae,.9),P95AE=np.quantile(ae,.95),MaxAE=ae.max(),FractionWithin1=np.mean(ae<=1))


def group_bootstrap(frame, direction, samples=10000):
    # Cluster resampling preserves dependence among reactions sharing a reactant.
    old=np.abs(frame[f'old_pred_{direction}']-frame[f'ref_{direction}'])
    new=np.abs(frame[f'new_pred_{direction}']-frame[f'ref_{direction}'])
    t=pd.DataFrame({'group':frame['reactant_group'],'old':old,'new':new,'n':1}).groupby('group',sort=True)[['old','new','n']].sum().to_numpy()
    rng=np.random.default_rng(20261111); draws=[]
    for start in range(0,samples,100):
        ix=rng.integers(0,len(t),size=(min(100,samples-start),len(t)))
        sums=t[ix].sum(axis=1); draws.append(sums[:,:2]/sums[:,2,None])
    d=np.concatenate(draws); delta=d[:,1]-d[:,0]
    return dict(n_groups=len(t),n_bootstrap=samples,old_mae=float(old.mean()),new_mae=float(new.mean()),delta_mae=float(new.mean()-old.mean()),delta_ci95_low=float(np.quantile(delta,.025)),delta_ci95_high=float(np.quantile(delta,.975)),old_ci95_low=float(np.quantile(d[:,0],.025)),old_ci95_high=float(np.quantile(d[:,0],.975)),new_ci95_low=float(np.quantile(d[:,1],.025)),new_ci95_high=float(np.quantile(d[:,1],.975)))


def main():
    source=ROOT/'source/experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest_f12a.csv'
    manifest=pd.read_csv(source)
    assert len(manifest)==39511 and manifest.reaction.nunique()==11916
    refs=manifest.groupby(['reaction','type']).ref_kcal_mol.sum().unstack()
    refs.columns=['ref_P_sum','ref_R','ref_TS']
    refs['ref_forward']=refs.ref_TS-refs.ref_R;refs['ref_backward']=refs.ref_TS-refs.ref_P_sum
    groups={}
    with zipfile.ZipFile(ROOT/'source/data/geometries/RDB7_xyz.zip') as z:
        for r in manifest[manifest.type=='R'].itertuples():
            name='RDB7_xyz/'+r.xyz_path.split('/RDB7_xyz/',1)[1]
            atoms=read(io.StringIO(z.read(name).decode()),format='xyz')
            groups[r.reaction]=hashlib.sha256(atoms.numbers.astype('<i4').tobytes()+np.round(atoms.positions,6).astype('<f8').tobytes()).hexdigest()
    assert len(set(groups.values()))==1155
    pd.DataFrame(sorted(groups.items()),columns=['reaction','reactant_group']).to_csv(OUT/'reactant_groups.csv',index=False)
    old_oof=pd.read_csv(HIST/'d1_reactant_grouped_cv5/results/cv5_oof_predictions.csv').rename(columns={'reaction_id':'reaction'})
    history=json.loads((OUT/'training10_validation_history.json').read_text())
    all_metrics=[]; paired={}; best=[]; energy=[]
    for run in RUNS:
        complete=json.loads((OUT/run/'COMPLETE.json').read_text())
        assert complete['epochs']==10 and complete['ema'] is True
        assert complete['metrics']['val']['official_reproduction_difference_ev']<1e-5
        vals=pd.DataFrame(history[run]['validation']); v=vals.loc[vals.energy_mae_eV.idxmin()]
        best.append(dict(run=run,best_energy_epoch=int(v.epoch),best_energy_step=int(v.step),best_validation_energy_mae_ev=v.energy_mae_eV,final_epoch=int(vals.iloc[-1].epoch),previous_epoch_energy_mae_ev=float(vals[vals.epoch==9].iloc[-1].energy_mae_eV),best_barrier_epoch='not_tracked',historical_best_epoch='not_available_in_archive',historical_final_epochs=10))
        for split in ['val','test']:
            new=pd.read_csv(OUT/run/f'{split}_barriers.csv').set_index('reaction').sort_index()
            if run=='random':
                label='valid' if split=='val' else 'test'
                old=pd.read_csv(HIST/f'results/uma_reaction_aware_FINAL_{label}_barrier_predictions.csv').set_index('reaction').sort_index()
            elif split=='val':
                i=int(run[-1]);old=pd.read_csv(HIST/f'd1_reactant_grouped_cv5/fold{i}/cv5_fold{i}_valid_barriers.csv').set_index('reaction').sort_index()
            else:
                old=old_oof[old_oof.cv_fold==int(run[-1])].set_index('reaction').sort_index()
            assert new.index.equals(old.index), (run,split)
            assert new.index.is_unique
            common=refs.loc[new.index]
            assert np.allclose(new[['ref_forward','ref_backward']],common[['ref_forward','ref_backward']],rtol=0,atol=1e-8)
            if 'n_products' in old: assert np.array_equal(old.n_products,new.n_products)
            joined=pd.DataFrame(index=new.index)
            for direction in ['forward','backward']:
                joined['ref_'+direction]=common['ref_'+direction]
                joined['old_ref_'+direction]=old['ref_'+direction]
                joined['old_pred_'+direction]=old['pred_'+direction]
                joined['new_pred_'+direction]=new['pred_'+direction]
                for model,reference,pred,target in [('old','F12b',old['pred_'+direction],old['ref_'+direction]),('old','F12a',old['pred_'+direction],common['ref_'+direction]),('new10','F12a',new['pred_'+direction],common['ref_'+direction])]:
                    all_metrics.append(dict(run=run,split=split,model=model,reference=reference,direction=direction,**metrics(pred,target)))
            joined['reactant_group']=[groups[r] for r in joined.index]
            joined['run']=run;joined['split']=split
            paired[(run,split)]=joined
            joined.to_csv(OUT/f'paired_{run}_{split}.csv')
            if 'pred_R' in old:
                for component in ['R','TS','P_sum']:
                    for model,reference,d,t in [('old','F12b',old,old),('old','F12a',old,common),('new10','F12a',new,common)]:
                        energy.append(dict(run=run,split=split,component=component,model=model,reference=reference,MAE_eV=float(np.abs(d['pred_'+component]-t['ref_'+component]).mean()*EV)))
    oof=pd.concat([paired[(r,'test')] for r in RUNS[1:]]).sort_index()
    assert len(oof)==11916 and oof.index.is_unique
    assert set(oof.index)==set(refs.index)
    assert oof.groupby('reactant_group').run.nunique().max()==1
    oof.to_csv(OUT/'paired_cv5_oof.csv')
    for direction in ['forward','backward']:
        for model,reference,pred,target in [('old','F12b',oof['old_pred_'+direction],oof['old_ref_'+direction]),('old','F12a',oof['old_pred_'+direction],oof['ref_'+direction]),('new10','F12a',oof['new_pred_'+direction],oof['ref_'+direction])]:
            all_metrics.append(dict(run='cv5_oof',split='test',model=model,reference=reference,direction=direction,**metrics(pred,target)))
    m=pd.DataFrame(all_metrics);m.to_csv(OUT/'all_metrics.csv',index=False)
    pd.DataFrame(energy).to_csv(OUT/'component_energy_mae.csv',index=False)
    pd.DataFrame(best).to_csv(OUT/'checkpoint_comparison.csv',index=False)
    boot=[]
    for name,frame in [('random_val',paired[('random','val')]),('random_test',paired[('random','test')]),('cv5_oof',oof)]:
        for direction in ['forward','backward']:
            boot.append(dict(dataset=name,direction=direction,**group_bootstrap(frame,direction)))
    pd.DataFrame(boot).to_csv(OUT/'paired_cluster_bootstrap.csv',index=False)
    # Inspect every test error; no post-hoc outlier filtering.
    for name,frame in [('random_test',paired[('random','test')]),('cv5_oof',oof)]:
        for direction in ['forward','backward']:
            frame=frame.copy();frame['abs_error']=abs(frame['new_pred_'+direction]-frame['ref_'+direction])
            frame.nlargest(25,'abs_error').to_csv(OUT/f'largest_errors_{name}_{direction}.csv')
    foldstats=m[m.run.isin(RUNS[1:])].groupby(['split','model','reference','direction'])[['MAE','RMSE','Bias']].agg(['mean','std'])
    foldstats.columns=['_'.join(c) for c in foldstats.columns]
    foldstats.to_csv(OUT/'fold_mean_std.csv')
    # Comparison figure: same F12a target for both models.
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,3,figsize=(13,3.8),layout='constrained')
    fig.suptitle('All predictions scored against the same F12a references',fontsize=11)
    colors=['#7c8a9b','#267da7']
    for ax,direction in zip(axes[:2],['forward','backward']):
        q=m[(m.split=='val')&(m.reference=='F12a')&(m.direction==direction)]
        x=np.arange(6)
        for j,model in enumerate(['old','new10']):
            y=q[q.model==model].set_index('run').loc[RUNS,'MAE']
            ax.bar(x+(j-.5)*.36,y,.36,label=['Historical model','F12a epoch 10'][j],color=colors[j])
        ax.set_xticks(x,['Random','Fold 1','Fold 2','Fold 3','Fold 4','Fold 5'],rotation=35,ha='right')
        ax.set_title(direction.capitalize()+' validation barriers');ax.set_ylabel('MAE (kcal/mol)');ax.set_ylim(bottom=0)
    ax=axes[2];names=['random','cv5_oof'];x=np.arange(4)
    for j,model in enumerate(['old','new10']):
        y=[m[(m.run==name)&(m.split=='test')&(m.reference=='F12a')&(m.model==model)&(m.direction==d)].MAE.item() for name in names for d in ['forward','backward']]
        ax.bar(x+(j-.5)*.36,y,.36,label=['Historical model','F12a epoch 10'][j],color=colors[j])
    ax.set_xticks(x,['Random\nforward','Random\nbackward','CV5 OOF\nforward','CV5 OOF\nbackward'])
    ax.set_title('Held-out test barriers');ax.set_ylabel('MAE (kcal/mol)');ax.legend(frameon=False,fontsize=8)
    fig.savefig(OUT/'accuracy_comparison.png',dpi=220);fig.savefig(OUT/'accuracy_comparison.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6,4),layout='constrained')
    for run in RUNS:
        v=pd.DataFrame(history[run]['validation']);ax.plot(v.epoch,v.energy_mae_eV,marker='.',label=run)
    ax.set(xlabel='Epoch',ylabel='Validation system-energy MAE (eV)',yscale='log',title='F12a training: first 10 epochs');ax.legend(ncol=2,frameon=False)
    fig.savefig(OUT/'validation_history.png',dpi=200);plt.close(fig)
    summary={'n_reactions':11916,'n_groups':1155,'no_posthoc_error_exclusions':True,'complete_runs':RUNS,'best':best,'bootstrap':boot,'validation_reproduced_all':True,'max_validation_reproduction_difference_ev':max(json.loads((OUT/r/'COMPLETE.json').read_text())['metrics']['val']['official_reproduction_difference_ev'] for r in RUNS)}
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2))
    files=[p for p in OUT.rglob('*') if p.is_file() and p.name not in ['SHA256SUMS','evaluation_tables.tar.gz']]
    (OUT/'SHA256SUMS').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.relative_to(OUT))+'\n' for p in sorted(files)))
    print(m[(m.reference=='F12a')&(m.split=='val')][['run','model','direction','N','MAE','RMSE','Bias']].to_string(index=False))
    print(m[(m.run.isin(['random','cv5_oof']))&(m.split=='test')][['run','model','reference','direction','N','MAE','RMSE','R2','Bias']].to_string(index=False))
    print(pd.DataFrame(boot).to_string(index=False))


if __name__=='__main__':main()
