"""Numerical preparation for Figure 5. Frozen electronic model; no experimental fit."""
from pathlib import Path
import json,math,hashlib
import numpy as np
import pandas as pd
import yaml
from scipy.constants import R as RJ, physical_constants
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds,rdDepictor
B=Path(__file__).resolve().parents[1];E=B/'inputs';D=B/'data';D.mkdir(exist_ok=True)
R=RJ/4184;H=physical_constants['Hartree energy'][0]*physical_constants['Avogadro constant'][0]/4184
methods=['B3LYP','BVP86','wB97XD','wB97XD3','PARC']
labels=dict(zip(methods,['B3LYP','BVP86','ωB97X-D','ωB97X-D3','PARC']))
# Methods reported in the manuscript; the higher-level wavefunction references are added in the all-method tables.
reported=methods+['CBS-QB3','DLPNO-CCSD(T)-F12_SinglePoint'];panel_methods=methods
allmet=pd.read_csv(E/'results/published_methods_metrics.csv');met=allmet[(allmet.solvation=='BP-TZVP')&(allmet.ensemble=='with_energy_files')&(allmet.cohort=='source_audited_expanded')].copy()
met['label']=met.method.map(labels);met=met[met.method.isin(reported)];met[met.method.isin(methods)].to_csv(D/'fig5a.csv',index=False);met.to_csv(D/'all_methods_4reaction.csv',index=False)
per=pd.read_csv(E/'results/published_methods_per_reaction.csv');per[per.method.isin(panel_methods) & per.reaction.isin([8,9,10,13])].to_csv(D/'fig5b.csv',index=False);per[per.method.isin(reported)].to_csv(D/'all_methods_per_reaction.csv',index=False)
c=pd.read_csv(E/'results/condition_predictions_source_audited.csv');q=c[(c.solvation=='BP-TZVP')&(c.ensemble=='with_energy_files')&(c.reaction.isin([8,9,10,13]))].copy();q['k_pred']=10**q.log10_k_pred;q['k_exp']=10**q.log10_k_exp;q.to_csv(D/'all_conditions_65.csv',index=False);d9=q[q.reaction==9].copy()
# Other published DFT protocols: rates rebuilt from the per-condition free-energy errors of the published full-protocol rates.
pc=pd.read_csv(E/'results/published_methods_condition_comparison.csv');pc=pc[(pc.solvation=='BP-TZVP')&(pc.ensemble=='with_energy_files')&(pc.reaction==9)&pc.method.isin(['BVP86','wB97XD','wB97XD3'])]
ref=d9[d9.model=='PARC'].set_index('record_id');extra=[]
for r in pc.itertuples():
 e0=ref.loc[r.record_id];assert abs(e0.temperature_K-r.temperature_K)<1e-9 and e0.solvent_smiles==r.solvent_smiles
 lk=e0.log10_k_exp-r.error_kcal/(R*r.temperature_K*math.log(10));extra.append(dict(e0.to_dict(),record_id=r.record_id,model=r.method,log10_k_pred=lk,G_effective_pred_kcal=e0.G_effective_exp_kcal+r.error_kcal,error_kcal=r.error_kcal,absolute_error_kcal=abs(r.error_kcal),k_pred=10**lk))
d9=pd.concat([d9,pd.DataFrame(extra)],ignore_index=True);assert len(d9)==25
chk=d9.groupby('model').absolute_error_kcal.mean();pr=per[per.reaction==9].set_index('method').MAE_kcal
assert all(abs(chk[m]-pr[m])<5e-3 for m in panel_methods),(chk,pr)
d9.to_csv(D/'fig5d.csv',index=False)
bar=pd.read_csv(E/'results/electronic_barriers.csv');src=E/'sources/acs_si_zip/SI_for_submission/calculations'
rows=[];T=353.15
for rid,expt in [(9,.79)]:
 for method in methods+['CBS-QB3','DLPNO-CCSD(T)-F12_SinglePoint']:
  parent='B3LYP' if method=='PARC' else method
  y=yaml.safe_load((src/parent/f'QM_gas_phase/reaction_{rid}/rxn{rid}_kgas_param.yml').read_text());ln=[]
  for path in [1,2]:
   a=y[f'path{path}']['calc_arrhenius_parameters'];assert a['Tmin'][0]<=T<=a['Tmax'][0];assert a['A'][1]=='cm^3/(mol*s)' and a['Ea'][1]=='kJ/mol'
   l=math.log(float(a['A'][0])/1000)-float(a['Ea'][0])*1000/(RJ*T)
   if method=='PARC': l-=float(bar[(bar.reaction==rid)&(bar.path==path)].iloc[0].delta_PARC_minus_B3LYP_kcal)/(R*T)
   ln.append(l)
  gap=(ln[0]-ln[1])*R*T;f=1/(1+math.exp(ln[1]-ln[0]));rows.append(dict(reaction=rid,method=method,correction='Common correction',temperature_K=T,endo_fraction=f,exo_fraction=1-f,experiment_endo_fraction=expt,gap_exo_minus_endo_kcal=gap,absolute_fraction_error=abs(f-expt),experiment_doi='10.1039/D0SC04553E',experiment_solvent='benzene',experiment_table_product='4CPD' if rid==9 else '9CPD',source='Chung2023 gas Arrhenius'+(' + frozen PARC electronic shift' if method=='PARC' else ''),differential_solvation_kcal=0.))
solvpath=B/'results/solvation_sensitivity.json'
if solvpath.exists():
 sv=json.loads(solvpath.read_text());s=pd.DataFrame(sv['rows']);assert len(s)==8 and s.converged.all()
 pivot=s.pivot(index=['reaction','path','grid_level'],columns='solvent',values='energy_hartree');pivot['solvation_kcal']=(pivot.benzene-pivot.gas)*H;pivot.to_csv(D/'smd_ts_corrections.csv')
 gaps=pivot.solvation_kcal.unstack('path');gaps['exo_minus_endo_kcal']=gaps[2]-gaps[1];gaps.to_csv(D/'smd_path_differences.csv')
 for old in list(rows):
  if old['method'] not in ['B3LYP','PARC']:continue
  dg=float(gaps.loc[(old['reaction'],5),'exo_minus_endo_kcal']);gap=old['gap_exo_minus_endo_kcal']+dg;f=1/(1+math.exp(-gap/(R*T)))
  n=dict(old,correction='SMD benzene',endo_fraction=f,exo_fraction=1-f,gap_exo_minus_endo_kcal=gap,absolute_fraction_error=abs(f-old['experiment_endo_fraction']),differential_solvation_kcal=dg,source=old['source']+' + fixed-TS SMD benzene-minus-gas correction');rows.append(n)
sel=pd.DataFrame(rows);sel.to_csv(D/'selectivity_all_methods.csv',index=False);# Measured single-point wall time for the 21 R/TS records: median complete-set pass after one warm-up pass.
tp=json.loads((B/'results/dft_timing_protocols.json').read_text());tr=pd.DataFrame(tp['rows']);assert tr.converged.all()
tot=tr[tr.rep>0].groupby(['method','rep']).seconds.agg(['sum','size']);assert (tot['size']==21).all()
ts=json.loads((B/'results/timing_summary.json').read_text());trows=[]
for m in panel_methods[:-1]:
 pp=tp['protocols'][m];trows.append(dict(method=m,label=labels[m],published_protocol=pp['published'],timed_xc=pp['xc'],timed_basis=pp['basis'],substitution=pp['substitution'] or '',n_records=21,pass_seconds=';'.join(f'{v:.3f}' for v in tot.loc[m,'sum']),median_seconds=float(tot.loc[m,'sum'].median()),gpu=tp['gpu'],source='results/dft_timing_protocols.json'))
trows.append(dict(method='PARC',label='PARC',published_protocol='PARC, resident model, batch size 1',timed_xc='',timed_basis='',substitution='',n_records=21,pass_seconds=';'.join(f'{v:.3f}' for v in ts['parc_b1_seconds']),median_seconds=ts['parc_b1_median_seconds'],gpu=ts['gpu'],source='results/timing_summary.json'))
tim=pd.DataFrame(trows);tim['repeat_median_seconds']=float('nan')
# B3LYP keeps the original paired measurement quoted in the text; its repeat in the five-protocol run is recorded alongside.
ib=tim.index[tim.method=='B3LYP'][0];tim.loc[ib,'repeat_median_seconds']=tim.loc[ib,'median_seconds'];tim.loc[ib,'median_seconds']=ts['dft_median_seconds'];tim.loc[ib,'pass_seconds']=';'.join(f'{v:.3f}' for v in ts['dft_measured_total_seconds']);tim.loc[ib,'source']='results/timing_summary.json; repeat in results/dft_timing_protocols.json'
tim['ratio_to_PARC']=tim.median_seconds/ts['parc_b1_median_seconds'];tim.to_csv(D/'timing_all_methods.csv',index=False)
assert abs(tim.loc[ib,'repeat_median_seconds']/ts['dft_median_seconds']-1)<.15,'B3LYP repeat differs from the original run'
fe=sel[(sel.reaction==9)&sel.method.isin(panel_methods)&(sel.correction=='Common correction')].merge(tim[['method','median_seconds','ratio_to_PARC']],on='method',validate='one_to_one');assert len(fe)==5;fe.to_csv(D/'fig5e.csv',index=False)
# Chemical drawing geometry, with stereochemistry derived from published product XYZ.
coords=[];bonds=[];molecules={}
for name,smiles in [('cpd','C1=CCC=C1'),('mvk','C=CC(C)=O')]:molecules[name]=Chem.MolFromSmiles(smiles)
for path,name in [(1,'endo'),(2,'exo')]:
 m=Chem.MolFromXYZFile(str(E/f'data/xyz/rxn9_path{path}_product1_conf0.xyz'));rdDetermineBonds.DetermineBonds(m,charge=0);Chem.AssignStereochemistryFrom3D(m);m=Chem.RemoveHs(m);molecules[name]=m
for name,m in molecules.items():
 rdDepictor.Compute2DCoords(m);Chem.WedgeMolBonds(m,m.GetConformer());positions=m.GetConformer().GetPositions()
 for a,p in zip(m.GetAtoms(),positions):coords.append(dict(molecule=name,index=a.GetIdx(),symbol=a.GetSymbol(),x=p[0],y=p[1],smiles=Chem.MolToSmiles(m)))
 for b in m.GetBonds():
  i,j=b.GetBeginAtomIdx(),b.GetEndAtomIdx();bonds.append(dict(molecule=name,i=i,j=j,order=b.GetBondTypeAsDouble(),direction=str(b.GetBondDir())))
pd.DataFrame(coords).to_csv(D/'fig5c_atoms.csv',index=False);pd.DataFrame(bonds).to_csv(D/'fig5c_bonds.csv',index=False)
# Source-side experimental observation and chemical identity, not generated labels.
exp=pd.read_csv(E/'data/experimental_records.csv');exp[exp.reaction_index.isin([8,9,10,13])].to_csv(D/'experimental_records_65.csv',index=False)
summary=dict(n_reactions=4,n_conditions=q.record_id.nunique(),n_paths=7,n_PARCreaction_improved_vs_B3=3,MAE=met.set_index('method').reaction_balanced_MAE_kcal.to_dict(),R_kcal=R,T_selectivity=T,selectivity=sel[sel.method.isin(['PARC','B3LYP'])].to_dict('records'),source_data_sha256={str(p.relative_to(E)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [E/'results/electronic_barriers.csv',E/'results/parc_structure_predictions.csv',E/'results/published_methods_metrics.csv',E/'results/condition_predictions_source_audited.csv']})
assert summary['n_conditions']==65
(B/'results/figure5_summary.json').write_text(json.dumps(summary,indent=2))
print(sel[sel.method.isin(['B3LYP','PARC'])][['reaction','method','correction','endo_fraction','gap_exo_minus_endo_kcal']].to_string(index=False))
