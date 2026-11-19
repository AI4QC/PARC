"""Build six independent F12a datasets from the frozen scientific inputs."""
import csv
import hashlib
import io
import json
import multiprocessing as mp
import os
from pathlib import Path
import zipfile

import numpy as np
import yaml
from ase.io import read
from ase.db import connect
from ase.calculators.singlepoint import SinglePointCalculator
from fairchem.core.datasets import AseDBDataset  # registers ASE LMDB support

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / 'source/experiments/uma_unimol2_rawbarrier'
ROWS = []
ATOMS = []


def prepare(run):
    out = ROOT / 'datasets' / run
    if (out / 'READY.json').exists():
        return json.loads((out / 'READY.json').read_text())
    if out.exists():
        raise RuntimeError(f'Incomplete existing dataset: {out}; inspect before rebuilding')
    out.mkdir(parents=True)
    rows = [dict(x) for x in ROWS]
    if run != 'random':
        split_file = SRC / f'd1_reactant_grouped_cv5/splits/reactant_grouped_cv5_{run}.json'
        split = json.loads(split_file.read_text())
        mapping = {}
        for name in ('train', 'val', 'test'):
            for rxn in split[name]:
                assert rxn not in mapping
                mapping[rxn] = name
        for row in rows:
            row['split'] = mapping[row['reaction']]
    indices = {s: [i for i, r in enumerate(rows) if r['split'] == s]
               for s in ('train', 'val', 'test')}
    assert sum(map(len,indices.values()))==len(rows)
    assert all(indices.values())
    energies = np.array([float(r['energy_ev']) for r in rows], dtype=np.float64)
    features = np.array([np.bincount(a.numbers, minlength=100) for a in ATOMS])
    train = indices['train']
    refs = np.linalg.lstsq(features[train], energies[train], rcond=None)[0]
    hist = np.array([(energies[i] - refs[ATOMS[i].numbers-1].sum()) / len(ATOMS[i]) for i in train])
    correct = (energies[train] - features[train] @ refs) / features[train].sum(axis=1)
    assert np.isfinite(refs).all() and np.isfinite(hist).all() and hist.std() > 0
    with (out / 'manifest.csv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys()); writer.writeheader(); writer.writerows(rows)
    # The test database is frozen for later evaluation, never supplied to training.
    for split_name, ids in indices.items():
        dest = out / split_name; dest.mkdir()
        natoms = []
        with connect(str(dest / 'data.0000.aselmdb')) as db:
            for i in ids:
                row = rows[i]; atoms = ATOMS[i].copy()
                atoms.pbc = False
                atoms.calc = SinglePointCalculator(atoms, energy=energies[i], forces=np.zeros((len(atoms),3)))
                mol = row['Mol']; typ = row['type']
                atoms.info.update(mol_id=mol, reaction=row['reaction'], rxn_id=int(row['rxn_id']),
                    structure_type=typ, role_code={'R':0,'TS':1,'P':2}[typ],
                    frag_id=int(mol.rsplit('_',1)[1]) if typ=='P' and '_' in mol else 0,
                    split='valid' if split_name=='val' else split_name,
                    ref_kcal_mol=float(row['ref_kcal_mol']))
                db.write(atoms, data=atoms.info); natoms.append(len(atoms))
        np.savez_compressed(dest/'metadata.npz', natoms=natoms)
        ds = AseDBDataset({'src':str(dest)})
        assert len(ds)==len(ids)
        for j in (0,len(ids)-1):
            atom = ds.get_atoms(j)
            assert abs(atom.get_potential_energy()-energies[ids[j]]) < 1e-10
    data = yaml.safe_load((SRC/'configs/uma_rdb7_reaction_aware_FINAL_data.yaml').read_text())
    data['elem_refs'] = refs.tolist(); data['normalizer_rmsd'] = float(hist.std())
    for split_name in ('train','val'):
        data[f'{split_name}_dataset']['splits'][split_name]['src'] = str(out/split_name)
    data['tasks_list'][0]['normalizer']['rmsd'] = '${data.normalizer_rmsd}'
    cfg = yaml.safe_load((SRC/'configs/uma_rdb7_reaction_aware_FINAL_train.yaml').read_text())
    cfg.pop('defaults'); cfg['data'] = data
    cfg['job'].update(run_dir=str(ROOT/'runs'/run), run_name=f'parc_f12a_{run}', timestamp_id='baseline10', seed=0, logger=None)
    unit = cfg['runner']['train_eval_unit']
    unit['_target_'] = 'parc_runtime.ResumableUnit'
    unit['model']['checkpoint_location'] = str(ROOT/'models/uma-s-1p1.pt')
    unit['save_inference_ckpt'] = False
    cfg['runner']['callbacks'] = [{'_target_':'parc_runtime.Checkpoints',
        'checkpoint_every_n_steps':'${checkpoint_every_n_steps}', 'max_saved_checkpoints':2}]
    (ROOT/'configs').mkdir(exist_ok=True)
    (ROOT/'configs'/f'{run}.yaml').write_text(yaml.safe_dump(cfg, sort_keys=False))
    meta = {'run':run, 'reference':'RHF:RCCSD(T)-F12a/cc-pVDZ-F12',
            'structures':{s:len(v) for s,v in indices.items()},
            'reactions':{s:len({rows[i]['reaction'] for i in v}) for s,v in indices.items()},
            'historical_normalizer_Z_minus_1':float(hist.std()),
            'correct_reference_diagnostic_std':float(correct.std()),
            'element_refs':{str(z):float(refs[z]) for z in (1,6,7,8)},
            'fit_element_refs_on':'train_only', 'test_used_for_training_or_selection':False,
            'charge_and_spin':'Historical common_transform defaults charge=0, spin=0 retained',
            'database_order':'Frozen manifest order within each partition',
            'manifest_sha256':hashlib.sha256((out/'manifest.csv').read_bytes()).hexdigest()}
    (out/'READY.json').write_text(json.dumps(meta,indent=2))
    print(json.dumps(meta),flush=True)
    return meta


def main():
    global ROWS, ATOMS
    manifest = json.loads((ROOT/'records/source_manifest.json').read_text())
    for rel, info in manifest['files'].items():
        assert hashlib.sha256((ROOT/'source'/rel).read_bytes()).hexdigest()==info['sha256'], rel
    with (SRC/'data/rdb7_uma_reaction_aware_manifest_f12a.csv').open() as f: ROWS=list(csv.DictReader(f))
    for row in ROWS:
        if row['split']=='valid':row['split']='val'
        assert row['split'] in {'train','val','test'}
    assert len(ROWS)==39511 and len({r['reaction'] for r in ROWS})==11916
    assert len({r['Mol'] for r in ROWS})==len(ROWS)
    with zipfile.ZipFile(ROOT/'source/data/geometries/RDB7_xyz.zip') as archive:
        for row in ROWS:
            xyz = 'RDB7_xyz/' + row['xyz_path'].split('/RDB7_xyz/',1)[1]
            atom = read(io.StringIO(archive.read(xyz).decode()),format='xyz')
            assert np.isfinite(atom.positions).all()
            ATOMS.append(atom)
    # Existing outer test partitions must cover each eligible reaction exactly once.
    outer=[]
    eligible={r['reaction'] for r in ROWS}
    reactant_hash={r['reaction']:hashlib.sha256(a.numbers.astype('<i4').tobytes()+np.round(a.positions,6).astype('<f8').tobytes()).hexdigest()
                   for r,a in zip(ROWS,ATOMS) if r['type']=='R'}
    audit={'eligible_reactions':len(eligible),'exact_geometry_groups_at_6_decimals':len(set(reactant_hash.values())),
           'folds':{}}
    for fold in range(1,6):
        split=json.loads((SRC/f'd1_reactant_grouped_cv5/splits/reactant_grouped_cv5_fold{fold}.json').read_text())
        outer.extend(set(split['test']) & eligible)
        groups={s:{reactant_hash[r] for r in split[s] if r in eligible} for s in ('train','val','test')}
        overlaps={f'{a}-{b}':len(groups[a]&groups[b]) for a,b in [('train','val'),('train','test'),('val','test')]}
        assert not any(overlaps.values()),(fold,overlaps)
        audit['folds'][str(fold)]={'geometry_groups':{s:len(g) for s,g in groups.items()},'overlaps':overlaps}
    assert len(outer)==len(set(outer))==len(eligible)
    audit['outer_test_exactly_once']=True
    (ROOT/'records/split_integrity.json').write_text(json.dumps(audit,indent=2))
    with mp.get_context('fork').Pool(6) as pool:
        results=pool.map(prepare,['random']+[f'fold{x}' for x in range(1,6)])
    (ROOT/'records/dataset_summary.json').write_text(json.dumps(results,indent=2))

if __name__=='__main__':main()

