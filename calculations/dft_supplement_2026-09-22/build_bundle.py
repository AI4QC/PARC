#!/usr/bin/env python3
"""Rebuild calculation data from the repository; no quantum calculations are run."""
import collections
import csv
import hashlib
import json
import math
import pathlib
import random
import subprocess
import zipfile

ROOT = pathlib.Path(__file__).resolve().parent
REPO = ROOT.parent.parent
Z = {'H': 1, 'C': 6, 'N': 7, 'O': 8}
MANIFEST = 'experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest.csv'
BATCHES = {
    'd2': ('01_D2_wb97mv_uks', 'orca', True, False),
    'uhf': ('02_D8_uhf', 'orca', True, False),
    'fod': ('03_D8_fod_tpss', 'orca', False, True),
    'force': ('04_D10_force_pilot', 'orca', True, False),
    'rks': ('05_optional_D2_rks', 'orca', True, False),  # no longer optional: see DFT_supplement_adjustment_2026-09-23.md
    'xtb': ('06_optional_D8_xtb_fod', 'xtb', False, True),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def csvread(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def csvwrite(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def xyz_atoms(text):
    lines = text.splitlines()
    n = int(lines[0])
    atoms = [line.split() for line in lines[2:] if line.strip()]
    assert len(atoms) == n
    assert all(len(a) == 4 and a[0] in Z and all(math.isfinite(float(v)) for v in a[1:]) for a in atoms)
    return atoms


def orca_input(batch, xyz):
    atoms = xyz_atoms(xyz)

    if batch == 'uhf':
        keywords = 'UHF GUESSMIX def2-TZVP NORI TightSCF'
    elif batch == 'fod':
        keywords = 'FOD TPSS def2-TZVP def2/J RI TightSCF DEFGRID3'
    else:
        reference = 'RKS' if batch == 'rks' else 'UKS'
        keywords = f'{reference} wB97M-V def2-TZVPD def2/J RIJCOSX TightSCF DEFGRID3'

        if batch == 'force':
            keywords += ' EnGrad'

    scf = ['MaxIter 500']

    if batch in ('d2', 'force', 'rks'):
        scf += [
            'Thresh 1e-12',
            'TCut 1e-13',
        ]

    # OMol25-style symmetry-breaking initialization for the
    # pretraining-level UKS calculations.  This bundle contains only
    # neutral singlet H/C/N/O structures, so there are no ECP electrons
    # to subtract.  ORCA MO indices are zero-based.
    if batch in ('d2', 'force'):
        n_electrons = sum(Z[a[0]] for a in atoms)
        assert n_electrons % 2 == 0

        beta_lumo = n_electrons // 2
        beta_homo = beta_lumo - 1

        scf += [
            'Rotate',
            f'  {{{beta_homo}, {beta_lumo}, 20, 1, 1}}',
            'end',
        ]

    if BATCHES[batch][2]:
        # The paired RKS calculation must preserve the restricted
        # solution even when stability analysis finds an instability.
        restart = 'false' if batch == 'rks' else 'true'

        scf += [
            'STABPerform true',
            f'STABRestartUHFifUnstable {restart}',
        ]

    if batch == 'fod':
        scf += ['SmearTemp 5000']

    return (
        '# rRDB7 supplement: '
        + batch
        + '; neutral singlet; fixed geometry\n! '
        + keywords
        + '\n%pal nprocs 8 end\n'
        + '%maxcore 3000\n'
        + '%scf\n  '
        + '\n  '.join(scf)
        + '\nend\n\n* xyz 0 1\n'
        + '\n'.join(' '.join(a) for a in atoms)
        + '\n*\n'
    )


def main():
    # Prevent regeneration over scientific outputs or active submission lists.
    assert not (ROOT / 'runs').exists(), 'Rebuild refused: runs/ exists'
    assert not (ROOT / 'submissions').exists(), 'Rebuild refused: submissions/ exists'
    rows = [r for r in csvread(REPO / MANIFEST) if r['split'] == 'test']
    rows.sort(key=lambda r: (r['reaction'], r['Mol']))
    reactions = {r['rxn']: r for r in csvread(REPO / 'paper/analysis/tables/test_set_merged_errors.csv')}
    std = {r['Mol']: r['std'] for r in csvread(REPO / 'data/benchmarks/Green-mol.csv')}
    assert len(rows) == 3945 and len(reactions) == 1192
    geometries, digest_to_id, mapping = {}, {}, []
    with zipfile.ZipFile(REPO / 'data/geometries/RDB7_xyz.zip') as archive:
        for row in rows:
            member = f'RDB7_xyz/{row["reaction"]}/{row["Mol"]}.xyz'
            data = archive.read(member)
            digest = sha(data)
            # Fixed q=0, M=1 throughout this source dataset; do not deduplicate by energy.
            sid = digest_to_id.setdefault((digest, 0, 1), row['Mol'])
            geometries[sid] = data.decode()
            atoms = xyz_atoms(data.decode())
            counts = collections.Counter(a[0] for a in atoms)
            nelec = sum(Z[a[0]] for a in atoms)
            assert nelec % 2 == 0
            meta = reactions[row['reaction']]
            mapping.append(dict(Mol=row['Mol'], reaction=row['reaction'], type=row['type'],
                                structure_id=sid, xyz=f'structures/{sid}.xyz', charge=0,
                                multiplicity=1, n_atoms=len(atoms), n_electrons=nelec,
                                formula=''.join(e + str(counts[e]) for e in ('C','H','N','O') if counts[e]),
                                split='test', ref_kcal_mol=row['ref_kcal_mol'],
                                cat_f=meta['cat_f'], cat_b=meta['cat_b'],
                                aiqm1_std_kcal_mol=std[row['Mol']],
                                source_member=member, xyz_sha256=digest))
    assert len(geometries) == 3475
    byrxn = collections.defaultdict(list)
    for row in mapping:
        byrxn[row['reaction']].append(row)
    for rxn, rr in byrxn.items():
        assert sum(r['type']=='R' for r in rr) == sum(r['type']=='TS' for r in rr) == 1
        counts = {}
        for role in ('R','TS','P'):
            counts[role] = collections.Counter()
            for r in rr:
                if r['type'] == role:
                    counts[role].update(a[0] for a in xyz_atoms(geometries[r['structure_id']]))
        assert counts['R'] == counts['TS'] == counts['P'], rxn
        energies = {role:sum(float(r['ref_kcal_mol']) for r in rr if r['type']==role) for role in counts}
        assert abs(energies['TS']-energies['R']-float(reactions[rxn]['ref_f'])) < 0.002
        assert abs(energies['TS']-energies['P']-float(reactions[rxn]['ref_b'])) < 0.002

    (ROOT / 'structures').mkdir(exist_ok=True)
    for sid, xyz in geometries.items():
        (ROOT / 'structures' / f'{sid}.xyz').write_text(xyz)
    csvwrite(ROOT / 'manifests/structure_map.csv', mapping)
    csvwrite(ROOT / 'manifests/test_reactions.csv', list(reactions.values()))

    # Stratification uses reference difficulty and size only, never model errors.
    rng = random.Random(20260922)
    strata = collections.defaultdict(list)
    for rxn, r in sorted(reactions.items()):
        strata[(r['cat_f'], int(r['heavy']))].append(rxn)
    for values in strata.values():
        rng.shuffle(values)
    selected = []
    while len(selected) < 50:
        for key in sorted(strata):
            if strata[key] and len(selected) < 50:
                selected.append(strata[key].pop())
    force_geometries, pilot = {}, []
    for rxn in selected:
        row = next(r for r in byrxn[rxn] if r['type'] == 'TS')
        atoms = xyz_atoms(geometries[row['structure_id']])
        displacement = [[rng.gauss(0, 1) for _ in range(3)] for a in atoms]
        means = [sum(d[k] for d in displacement)/len(atoms) for k in range(3)]
        displacement = [[d[k]-means[k] for k in range(3)] for d in displacement]
        rms = math.sqrt(sum(v*v for d in displacement for v in d)/len(atoms))
        displacement = [[v * 0.05 / rms for v in d] for d in displacement]
        for suffix, sign in [('original',0),('plus',1),('minus',-1)]:
            sid = row['Mol'] + '_' + suffix
            coords = [' '.join([a[0]] + [f'{float(a[k+1])+sign*d[k]:.10f}' for k in range(3)])
                      for a,d in zip(atoms,displacement)]
            xyz = f'{len(atoms)}\n{rxn}; TS force pilot; displacement RMS={abs(sign)*0.05} Angstrom\n'+'\n'.join(coords)+'\n'
            force_geometries[sid] = xyz
            pilot.append(dict(reaction=rxn, Mol=row['Mol'], structure_id=sid,
                              cat_f=row['cat_f'], n_atoms=row['n_atoms'], variant=suffix,
                              displacement_rms_angstrom=abs(sign)*0.05,
                              parent_sha256=row['xyz_sha256'], xyz_sha256=sha(xyz.encode())))
    csvwrite(ROOT / 'manifests/force_pilot.csv', pilot)

    jobs = []
    for batch, (directory, engine, stable, fod) in BATCHES.items():
        inpdir = ROOT / directory / 'inputs'
        inpdir.mkdir(parents=True, exist_ok=True)
        local_jobs = []
        geom = force_geometries if batch == 'force' else geometries
        for sid, xyz in sorted(geom.items()):
            if engine == 'orca':
                input_path = f'{directory}/inputs/{sid}.inp'
                (ROOT / input_path).write_text(orca_input(batch, xyz))
            else:
                input_path = f'structures/{sid}.xyz'
            if batch == 'force':
                xyz_path = f'{directory}/inputs/{sid}.xyz'
                (ROOT / xyz_path).write_text(xyz)
            else:
                xyz_path = f'structures/{sid}.xyz'
            job = dict(job_id=f'{batch}__{sid}', batch=batch, structure_id=sid, engine=engine,
                       input=input_path, xyz=xyz_path, charge=0, multiplicity=1,
                       n_atoms=len(xyz_atoms(xyz)), require_stability=int(stable),
                       require_fod=int(fod), require_gradient=int(batch=='force'),
                       input_sha256=sha((ROOT / input_path).read_bytes()), xyz_sha256=sha(xyz.encode()))
            local_jobs.append(job)
        csvwrite(ROOT / directory / 'jobs.csv', local_jobs)
        jobs.extend(local_jobs)
    csvwrite(ROOT / 'manifests/jobs.csv', jobs)
    # Small real-system pilot spans categories, roles and a fragmented reaction.
    pilot_ids = []
    for cat in ('easy','intermediate','difficult'):
        cand = [rxn for rxn,r in reactions.items() if r['cat_f']==cat]
        rxn = min(cand, key=lambda x:(int(reactions[x]['heavy']), x))
        for r in byrxn[rxn]:
            pilot_ids.append('d2__'+r['structure_id'])
    csvwrite(ROOT / 'manifests/pilot_jobs.csv', [j for j in jobs if j['job_id'] in set(pilot_ids)])

    sources = [MANIFEST, 'data/geometries/RDB7_xyz.zip', 'data/geometries/RDB7_xyz_old.zip', 'data/geometries/diff_new_TS_xyz_round1.zip',
               'paper/paper_plan_rRDB7_UMA_2026-09-21.md', 'paper/manuscript/main.tex',
               'paper/manuscript/si.tex', 'data/benchmarks/Green-mol.csv', 'data/benchmarks/Green-reaction.csv',
               'paper/analysis/tables/test_set_merged_errors.csv']
    inventory = []
    for name in sources:
        p = REPO / name
        inventory.append(dict(path=name, sha256=sha(p.read_bytes()), bytes=p.stat().st_size))
    external = ['<SESSION_DIR>/5faed46a-f64f-4ee0-9243-7c18b3d3cb39.jsonl',
                '<EXTERNAL> Liu BH benchmark 0722.pdf', '<EXTERNAL>/074103_1_online (1).pdf']
    for name in external:
        p = pathlib.Path(name)
        inventory.append(dict(path=name, sha256=sha(p.read_bytes()), bytes=p.stat().st_size))
    (ROOT / 'provenance').mkdir(exist_ok=True)
    summary = dict(created_date='2026-09-22', source_git_commit=subprocess.check_output(
        ['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(), test_reactions=1192,
        structure_records=3945, unique_structures=3475, eliminated_duplicates=470,
        role_counts=dict(collections.Counter(r['type'] for r in mapping)),
        batch_counts=dict(collections.Counter(j['batch'] for j in jobs)),
        scientific_calculations_launched=0, sources=inventory)
    (ROOT/'provenance/source_inventory.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='sources'}, indent=2))


if __name__ == '__main__':
    main()
