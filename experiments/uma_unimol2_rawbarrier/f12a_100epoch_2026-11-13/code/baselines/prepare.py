"""Build F12a TS-only inputs using the exact six existing PARC partitions."""
import argparse
import json
from pathlib import Path
import statistics
import zipfile
from core import RUNS,read_csv,read_json,write_json,write_csv,sha,references

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1]);a=ap.parse_args()
    root=a.root.resolve();base=root/'baselines';src=root/'source/experiments/uma_unimol2_rawbarrier'
    manifest=src/'data/rdb7_uma_reaction_aware_manifest_f12a.csv'
    rows=read_csv(manifest);refs=references(rows)
    if len(refs)!=11916 or len(rows)!=39511:raise ValueError('Unexpected source coverage')
    source_record=read_json(root/'records/source_manifest.json')
    for rel in ['experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest_f12a.csv','data/geometries/RDB7_xyz.zip']:
        if sha(root/'source'/rel)!=source_record['files'][rel]['sha256']:raise ValueError('Source hash mismatch '+rel)
    ts={r['reaction']:r for r in rows if r['type']=='TS'}
    structs={};group_ids={}
    # Read coordinates only; never infer a model or evaluate any predictions here.
    import numpy as np
    import hashlib
    with zipfile.ZipFile(root/'source/data/geometries/RDB7_xyz.zip') as z:
        for r in rows:
            if r['type'] not in ('TS','R'):continue
            name='RDB7_xyz/'+r['xyz_path'].split('/RDB7_xyz/',1)[1]
            lines=z.read(name).decode().splitlines();n=int(lines[0]);parts=[x.split() for x in lines[2:2+n]]
            atoms=[x[0] for x in parts];coords=[[float(v) for v in x[1:4]] for x in parts]
            if len(parts)!=n or not np.isfinite(coords).all():raise ValueError('Invalid XYZ')
            if r['type']=='TS':structs[r['reaction']]=dict(atoms=atoms,coordinates=coords)
            else:
                numbers=np.array([{'H':1,'C':6,'N':7,'O':8}[x] for x in atoms],dtype='<i4')
                group_ids[r['reaction']]=hashlib.sha256(numbers.tobytes()+np.round(coords,6).astype('<f8').tobytes()).hexdigest()
    entries=[];test_union=[]
    for run in RUNS:
        mapping={k:r['split'] for k,r in refs.items()}
        if run!='random':
            spl=read_json(src/f'd1_reactant_grouped_cv5/splits/reactant_grouped_cv5_{run}.json')
            mapping={}
            for split in ('train','val','test'):
                for k in spl[split]:
                    if k in mapping:raise ValueError('Duplicate split membership')
                    mapping[k]=split
            groups={s:{group_ids[k] for k in refs if mapping[k]==s} for s in ('train','val','test')}
            if any(groups[x]&groups[y] for x,y in [('train','val'),('train','test'),('val','test')]):raise ValueError('Group leakage')
            test_union.extend(k for k in refs if mapping[k]=='test')
        partitions={s:[] for s in ('train','val','test')}
        for k,r in sorted(refs.items()):
            partitions[mapping[k]].append(dict(reaction=k,target=r['forward'],**structs[k]))
        out=base/'datasets'/run;out.mkdir(parents=True,exist_ok=True)
        values=[r['target'] for r in partitions['train']]
        meta=dict(run=run,reference='F12a',target='TS-R',unit='kcal/mol',train_mean=statistics.mean(values),train_std=statistics.pstdev(values),normalizer_fit='train_only',source_sha256=sha(manifest),counts={s:len(v) for s,v in partitions.items()},splits_sha256={})
        if meta['train_std']<=0:raise ValueError('Invalid normalization')
        for split,data in partitions.items():
            path=out/f'{split}.json';write_json(path,data);meta['splits_sha256'][split]=sha(path)
        write_json(out/'READY.json',meta);entries.append(meta)
        # If the server already has PARC data, verify exact reaction membership.
        existing=root/'datasets'/run/'manifest.csv'
        if existing.exists():
            original=references(read_csv(existing))
            if {k:v['split'] for k,v in original.items()}!={k:mapping[k] for k in refs}:raise ValueError('PARC split differs')
    if len(test_union)!=len(set(test_union)) or set(test_union)!=set(refs):raise ValueError('OOF coverage invalid')
    write_json(base/'datasets/references.json',refs)
    write_json(base/'datasets/reactant_groups.json',group_ids)
    write_json(base/'records/dataset_summary.json',entries)
    print(json.dumps([dict(run=e['run'],counts=e['counts'],mean=e['train_mean'],std=e['train_std']) for e in entries],indent=2))

if __name__=='__main__':main()
