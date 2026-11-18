"""Reproduce official UMA inference at charge=0, multiplicity=1, in six shards.

Only the pretrained reference is rerun. PARC retains its trained conditioning.
The previous spin=0 inference remains an audit artifact and is not overwritten.
"""
import argparse,csv,hashlib,io,json,math,os,time,zipfile
from pathlib import Path

ROOT=Path('<EXPERIMENT_ROOT>')
OUT=ROOT/'analysis/uma_trace_20261113/corrected'
K=0.0433641153087705

def write_json(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2)+'\n');tmp.replace(path)

def main():
    p=argparse.ArgumentParser();p.add_argument('--rank',type=int,required=True);a=p.parse_args()
    assert 0<=a.rank<6
    out=OUT/f'shard{a.rank}';out.mkdir(parents=True,exist_ok=True)
    if (out/'COMPLETE.json').exists():return
    import torch
    from ase.io import read
    from fairchem.core.calculate.ase_calculator import FAIRChemCalculator
    torch.set_num_threads(2)
    manifest=ROOT/'source/experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest_f12a.csv'
    rows=list(csv.DictReader(manifest.open()));ids=sorted({r['reaction'] for r in rows})
    mine=set(ids[a.rank::6]);rows=[r for r in rows if r['reaction'] in mine]
    model=ROOT/'models/uma-s-1p1.pt'
    calc=FAIRChemCalculator.from_model_checkpoint(str(model),task_name='omol',device='cuda')
    done={};part=out/'structures.jsonl'
    if part.exists():
        for line in part.read_text().splitlines():
            r=json.loads(line);assert r['Mol'] not in done and math.isfinite(r['pred_energy_ev']);done[r['Mol']]=r
    started=time.time()
    with zipfile.ZipFile(ROOT/'source/data/geometries/RDB7_xyz.zip') as z,part.open('a',buffering=1) as f:
        for r in rows:
            if r['Mol'] in done:continue
            atoms=read(io.StringIO(z.read('RDB7_xyz/'+r['xyz_path'].split('/RDB7_xyz/',1)[1]).decode()),format='xyz')
            atoms.info.update(charge=0,spin=1);calc.reset();atoms.calc=calc
            energy=float(atoms.get_potential_energy());assert math.isfinite(energy)
            record=dict(Mol=r['Mol'],reaction=r['reaction'],type=r['type'],pred_energy_ev=energy)
            f.write(json.dumps(record)+'\n');done[r['Mol']]=record
            if len(done)%100==0:
                progress=dict(rank=a.rank,done=len(done),total=len(rows),elapsed_seconds=time.time()-started)
                write_json(out/'progress.json',progress);print(json.dumps(progress),flush=True)
    assert set(done)=={r['Mol'] for r in rows}
    write_json(out/'COMPLETE.json',dict(rank=a.rank,n_reactions=len(mine),n_structures=len(done),charge=0,spin_multiplicity=1,task='omol',elapsed_seconds=time.time()-started,manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest()))

if __name__=='__main__':main()
