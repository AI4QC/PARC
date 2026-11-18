"""Controlled reproduction: same UMA weights/geometries, only multiplicity changes."""
from pathlib import Path
import csv,hashlib,io,json,os,time,zipfile
import numpy as np
import torch
from ase.io import read
from fairchem.core.calculate.ase_calculator import FAIRChemCalculator

ROOT=Path('<EXPERIMENT_ROOT>')
OUT=ROOT/'analysis/uma_trace_20261113'
K=0.0433641153087705
torch.set_num_threads(2)
selection=json.loads((OUT/'probe_selection.json').read_text())
old={r['reaction']:r for r in selection['archived']}
model=ROOT/'models/uma-s-1p1.pt'
with model.open('rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
assert digest=='07068e9c76702ca173d13155095f2117c1b327ec228557e64cd2709c777b824a'
manifest=list(csv.DictReader((ROOT/'source/experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest_f12a.csv').open()))
manifest=[r for r in manifest if r['reaction'] in old]
calc=FAIRChemCalculator.from_model_checkpoint(str(model),task_name='omol',device='cuda')
records=[]
with zipfile.ZipFile(ROOT/'source/data/geometries/RDB7_xyz.zip') as z:
    for spin in [0,1]:
        for i,r in enumerate(manifest):
            atom=read(io.StringIO(z.read('RDB7_xyz/'+r['xyz_path'].split('/RDB7_xyz/',1)[1]).decode()),format='xyz')
            atom.info.update(charge=0,spin=spin)
            calc.reset() # ASE does not consider info-only changes a new geometry.
            atom.calc=calc
            e=float(atom.get_potential_energy());assert np.isfinite(e)
            records.append(dict(Mol=r['Mol'],reaction=r['reaction'],role=r['type'],spin=spin,pred_energy_ev=e))
            if i%20==0:print(json.dumps({'spin':spin,'done':i+1,'total':len(manifest)}),flush=True)
groups={}
for r in records:groups.setdefault((r['spin'],r['reaction']),{}).setdefault(r['role'],[]).append(r['pred_energy_ev']/K)
barriers=[]
for (spin,rxn),g in groups.items():
    assert len(g['R'])==len(g['TS'])==1 and g['P']
    r,t,p=g['R'][0],g['TS'][0],sum(g['P'])
    a=dict(reaction=rxn,spin=spin,pred_R=r,pred_TS=t,pred_P_sum=p,pred_forward=t-r,pred_backward=t-p)
    a.update({key+'_minus_archive':a[key]-old[rxn][key] for key in ['pred_R','pred_TS','pred_P_sum','pred_forward','pred_backward']})
    barriers.append(a)
with (OUT/'probe_structures.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)
with (OUT/'probe_barriers.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=barriers[0]);w.writeheader();w.writerows(barriers)
summary={'checkpoint_sha256':digest,'n_reactions':len(old),'n_structures':len(manifest),'charge':0,'varied_only':'spin multiplicity','results':{}}
for spin in [0,1]:
    q=[r for r in barriers if r['spin']==spin]
    summary['results'][str(spin)]={c:{'mean_abs_difference_kcal_mol':float(np.mean([abs(r[c+'_minus_archive']) for r in q])),'max_abs_difference_kcal_mol':float(max(abs(r[c+'_minus_archive']) for r in q))} for c in ['pred_R','pred_TS','pred_P_sum','pred_forward','pred_backward']}
(OUT/'probe_complete.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2),flush=True)
