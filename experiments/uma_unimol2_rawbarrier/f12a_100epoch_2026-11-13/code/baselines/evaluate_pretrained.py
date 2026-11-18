"""Official pretrained molecular UMA inference: charge=0, multiplicity=1.

Fine-tuned PARC keeps its trained conditioning. Its constant spin=0 training
input must not be copied into the unmodified pretrained molecular model.
"""
import csv
import io
import math
from pathlib import Path
import time
import zipfile
from core import read_csv,read_json,write_json,write_csv,sha,EV_PER_KCAL

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'baselines'

def main():
    out=BASE/'evaluation/uma_pretrained_spin1';out.mkdir(parents=True,exist_ok=True)
    if (out/'COMPLETE.json').exists():
        completed=read_json(out/'COMPLETE.json')
        if completed.get('spin')!=1 or completed.get('charge')!=0:
            raise ValueError('Pretrained baseline has incorrect molecular conditioning')
        return
    import torch
    from ase.io import read
    from fairchem.core.calculate.ase_calculator import FAIRChemCalculator
    torch.set_num_threads(2)
    model=ROOT/'models/uma-s-1p1.pt'
    expected='07068e9c76702ca173d13155095f2117c1b327ec228557e64cd2709c777b824a'
    if sha(model)!=expected:raise ValueError('Unexpected UMA checkpoint')
    calc=FAIRChemCalculator.from_model_checkpoint(str(model),task_name='omol',device='cuda')
    rows=read_csv(ROOT/'source/experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest_f12a.csv')
    partial=out/'structures.jsonl';done={}
    if partial.exists():
        lines=partial.read_text().splitlines()
        # Keep an interrupted final append out of the resume prefix.
        valid=[]
        for i,line in enumerate(lines):
            try:r=__import__('json').loads(line)
            except ValueError:
                if i!=len(lines)-1:raise
                break
            if r['Mol'] in done or not math.isfinite(r['pred_energy_ev']):raise ValueError('Bad resume records')
            done[r['Mol']]=r;valid.append(line)
        if len(valid)!=len(lines):partial.write_text('\n'.join(valid)+'\n')
    with zipfile.ZipFile(ROOT/'source/data/geometries/RDB7_xyz.zip') as z,partial.open('a',buffering=1) as f:
        for i,r in enumerate(rows):
            if r['Mol'] in done:continue
            atom=read(io.StringIO(z.read('RDB7_xyz/'+r['xyz_path'].split('/RDB7_xyz/',1)[1]).decode()),format='xyz')
            atom.info.update(charge=0,spin=1);calc.reset();atom.calc=calc
            e=float(atom.get_potential_energy())
            if not math.isfinite(e):raise ValueError('Nonfinite energy')
            record=dict(Mol=r['Mol'],reaction=r['reaction'],type=r['type'],pred_energy_ev=e)
            done[r['Mol']]=record;f.write(__import__('json').dumps(record)+'\n')
            if i%100==0:write_json(out/'progress.json',dict(done=len(done),total=len(rows),time=time.time()))
    if set(done)!={r['Mol'] for r in rows}:raise ValueError('Coverage mismatch')
    groups={}
    for r in rows:groups.setdefault(r['reaction'],{}).setdefault(r['type'],[]).append(done[r['Mol']]['pred_energy_ev']/EV_PER_KCAL)
    barriers=[]
    for name,g in sorted(groups.items()):
        if len(g['R'])!=1 or len(g['TS'])!=1 or not g['P']:raise ValueError('Incomplete reaction')
        barriers.append(dict(reaction=name,pred_forward=g['TS'][0]-g['R'][0],pred_backward=g['TS'][0]-sum(g['P'])))
    write_csv(out/'all_barriers.csv',barriers)
    write_json(out/'COMPLETE.json',dict(n_structures=len(done),n_reactions=len(barriers),checkpoint_sha256=expected,charge=0,spin=1,task_name='omol',ev_per_kcal=EV_PER_KCAL,note='Official molecular multiplicity convention; archived UMA independently reproduced.'))

if __name__=='__main__':main()
