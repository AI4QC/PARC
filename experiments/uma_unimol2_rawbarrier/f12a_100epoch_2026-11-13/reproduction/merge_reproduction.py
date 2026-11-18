"""Merge only complete shards; preserve all original inference artifacts."""
import csv,hashlib,json,tarfile
from pathlib import Path
ROOT=Path('<EXPERIMENT_ROOT>')
OUT=ROOT/'analysis/uma_trace_20261113'
parts=[OUT/'corrected'/f'shard{i}' for i in range(6)]
assert all((p/'COMPLETE.json').exists() for p in parts),'Reproduction still running'
rows=list(csv.DictReader((ROOT/'source/experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest_f12a.csv').open()))
pred={}
for p in parts:
    assert json.loads((p/'COMPLETE.json').read_text())['spin_multiplicity']==1
    for line in (p/'structures.jsonl').read_text().splitlines():
        r=json.loads(line);assert r['Mol'] not in pred;pred[r['Mol']]=r
assert len(pred)==39511 and set(pred)=={r['Mol'] for r in rows}
K=0.0433641153087705;groups={}
for r in rows:
    g=groups.setdefault(r['reaction'],{'R':[],'TS':[],'P':[]})
    g[r['type']].append((float(r['ref_kcal_mol']),pred[r['Mol']]['pred_energy_ev']/K))
barriers=[]
for rxn,g in sorted(groups.items()):
    assert len(g['R'])==len(g['TS'])==1 and len(g['P'])>0
    rr,pr=g['R'][0];rt,pt=g['TS'][0];rp,pp=map(sum,zip(*g['P']))
    barriers.append(dict(reaction=rxn,n_products=len(g['P']),ref_R=rr,pred_R=pr,ref_TS=rt,pred_TS=pt,ref_P_sum=rp,pred_P_sum=pp,ref_forward=rt-rr,pred_forward=pt-pr,ref_backward=rt-rp,pred_backward=pt-pp))
assert len(barriers)==11916
dest=ROOT/'baselines/evaluation/uma_pretrained_spin1';dest.mkdir(exist_ok=True)
with (dest/'all_barriers.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=barriers[0]);w.writeheader();w.writerows(barriers)
with (dest/'structures.jsonl').open('w') as f:
    for key in sorted(pred):f.write(json.dumps(pred[key])+'\n')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
complete=dict(n_structures=len(pred),n_reactions=len(barriers),checkpoint_sha256='07068e9c76702ca173d13155095f2117c1b327ec228557e64cd2709c777b824a',charge=0,spin=1,task_name='omol',ev_per_kcal=K,all_barriers_sha256=sha(dest/'all_barriers.csv'),structures_sha256=sha(dest/'structures.jsonl'),role='verified_pretrained_baseline',note='Official molecular multiplicity convention. Finetuned PARC retains the conditioning used during training.')
(dest/'COMPLETE.json').write_text(json.dumps(complete,indent=2)+'\n')
with tarfile.open('/tmp/parc_uma_verified_results.tar.gz','w:gz') as t:
    for p in [*dest.glob('*'),*OUT.glob('*.py'),OUT/'probe_complete.json',OUT/'reproduction_processes.json',*[(d/'COMPLETE.json') for d in parts]]:
        if p.is_file():t.add(p,arcname=str(p.relative_to(ROOT)))
print(json.dumps(complete,indent=2))
print('archive ready /tmp/parc_uma_verified_results.tar.gz')
