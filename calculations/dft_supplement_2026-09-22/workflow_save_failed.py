#!/usr/bin/env python3
"""Portable Slurm submission and fail-closed result collection (Python >=3.9)."""
import argparse
import collections
import csv
import datetime as dt
from contextlib import contextmanager
import uuid
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import socket
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
HARTREE_TO_KCAL = 627.5094740631
FLOAT = r'[-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows and not fields:
        raise ValueError('Empty CSV needs explicit fields')
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def atomic_json(path, data):
    temp = path.with_suffix(path.suffix + f'.{os.getpid()}.tmp')
    temp.write_text(json.dumps(data, indent=2, ensure_ascii=False) + '\n')
    os.replace(temp, path)


def last_number(pattern, text):
    matches = re.findall(pattern, text, re.I | re.M)
    return float(matches[-1].replace('D','E').replace('d','e')) if matches else None


def parse_output(text, engine='orca', require_stability=False, require_fod=False, returncode=0):
    if engine == 'orca':
        energy = last_number(r'^\s*FINAL SINGLE POINT ENERGY\s+(' + FLOAT + ')', text)
        normal = 'ORCA TERMINATED NORMALLY' in text
        converged = bool(re.search(r'SCF\s+CONVERGED\s+AFTER', text))
        failures = re.findall(r'wavefunction is\s+(stable|unstable)', text, re.I)
        stable = failures[-1].lower() if failures else 'unknown'
        s2 = last_number(r'Expectation value of <S\*\*2>\s*:\s*(' + FLOAT + ')', text)
        nfod = last_number(r'\bN_?FOD\s*[:=]\s*(' + FLOAT + ')', text)
        fatal = bool(re.search(r'ORCA finished by error termination|ORCA TERMINATED ABNORMALLY', text, re.I))
        version = re.findall(r'Program Version\s+(\S+)', text)
        runtime = re.findall(r'TOTAL RUN TIME:\s*(.+)', text)
    elif engine == 'xtb':
        energy = last_number(r'\bTOTAL ENERGY\s+(' + FLOAT + ')', text)
        normal = bool(re.search(r'normal termination of xtb', text, re.I))
        converged = bool(re.search(r'convergence criteria satisfied|SCC converged', text, re.I))
        stable, s2 = 'not_applicable', None
        nfod = last_number(r'\bN_?FOD\s*[:=]\s*(' + FLOAT + ')', text)
        fatal = bool(re.search(r'\[ERROR\]|abnormal termination', text, re.I))
        version, runtime = [], []
    else:
        raise ValueError('Unknown engine: ' + engine)
    reasons = []
    if returncode != 0: reasons.append('nonzero_exit')
    if not normal: reasons.append('missing_normal_termination')
    if not converged: reasons.append('missing_scf_convergence')
    if energy is None or not math.isfinite(energy): reasons.append('missing_finite_energy')
    if fatal: reasons.append('native_error')
    if require_stability and stable != 'stable': reasons.append('final_stability_' + stable)
    if require_fod and (nfod is None or not math.isfinite(nfod)): reasons.append('missing_finite_fod')
    return dict(success=not reasons, reason=';'.join(reasons), energy_hartree=energy,
                s2=s2, nfod=nfod, stability=stable, engine=engine,
                program_version=version[-1] if version else '', native_runtime=runtime[-1] if runtime else '')


def aggregate_barriers(mapping, energies):
    grouped = collections.defaultdict(list)
    for r in mapping:
        grouped[r['reaction']].append(r)
    output = []
    for reaction, rows in sorted(grouped.items()):
        roles = {role:[r for r in rows if r['type']==role] for role in ('R','TS','P')}
        missing = [r['Mol'] for r in rows if r['structure_id'] not in energies]
        valid = (len(roles['R']) == len(roles['TS']) == 1 and len(roles['P']) >= 1 and not missing)
        out = dict(reaction=reaction, status='complete' if valid else 'incomplete',
                   n_products=len(roles['P']), missing_structures=';'.join(missing),
                   E_R_hartree='', E_TS_hartree='', E_P_sum_hartree='',
                   forward_kcal_mol='', backward_kcal_mol='', reaction_energy_kcal_mol='')
        if valid:
            totals = {role:sum(energies[r['structure_id']] for r in group) for role,group in roles.items()}
            out.update(E_R_hartree=totals['R'], E_TS_hartree=totals['TS'], E_P_sum_hartree=totals['P'],
                       forward_kcal_mol=(totals['TS']-totals['R'])*HARTREE_TO_KCAL,
                       backward_kcal_mol=(totals['TS']-totals['P'])*HARTREE_TO_KCAL,
                       reaction_energy_kcal_mol=(totals['P']-totals['R'])*HARTREE_TO_KCAL)
        output.append(out)
    return output


def config(path=None):
    p = Path(path).resolve() if path else ROOT/'server.json'
    c = json.loads(p.read_text())
    for k in ('nprocs','memory_gb','maxcore_mb','concurrency','array_chunk_size'):
        if type(c[k]) is not int or c[k] < 1:
            raise ValueError(f'{k} must be a positive integer')
    if c['nprocs'] * c['maxcore_mb'] > c['memory_gb'] * 1024 * .75:
        raise ValueError('maxcore_mb * nprocs must be <= 75% of requested memory')
    if c['array_chunk_size'] > 500:
        raise ValueError('array_chunk_size must be <= 500 for the portable array layout')
    return c


def jobs():
    return read_csv(ROOT/'manifests/jobs.csv')


def verified_path(name):
    p = (ROOT/name).resolve()
    if not p.is_relative_to(ROOT):
        raise ValueError('Path escapes bundle: ' + name)
    return p


def load_status(job):
    path = ROOT/'runs'/job['job_id']/'status.json'
    if not path.exists():
        return None
    status = json.loads(path.read_text())
    # Both the original scientific input and the exact completed native output must match.
    if status.get('source_input_sha256') != job['input_sha256']:
        return dict(success=False, reason='changed_input')
    if status.get('success'):
        out = verified_path(status['output'])
        effective = out.parent/'job.inp' if job['engine']=='orca' else out.parent/'structure.xyz'
        if (not out.exists() or digest(out) != status.get('output_sha256') or
                not effective.exists() or digest(effective) != status.get('effective_input_sha256')):
            return dict(success=False, reason='changed_or_missing_output')
        if int(job['require_gradient']):
            gradient = out.parent/'job.engrad'
            if not gradient.exists() or digest(gradient) != status.get('gradient_sha256'):
                return dict(success=False, reason='changed_or_missing_gradient')
    return status


def executable(engine, conf):
    path = shutil.which(conf[engine])
    if not path:
        raise ValueError(f'{engine} executable not found: {conf[engine]}; edit server.json/env.sh')
    path = Path(path).resolve()
    if engine == 'orca':
        with path.open('rb') as f:
            header = f.read(8192)
        if b'Orca Team' in header or b'orca.screen_reader' in header:
            raise ValueError(f'{path} is the Linux screen reader, not quantum-chemistry ORCA')
        if not any((path.parent / name).exists() for name in ('orca_scf','orca_leanscf')):
            raise ValueError('ORCA sibling orca_scf/orca_leanscf not found; use the real installation path')
        if conf['nprocs'] > 1 and not shutil.which('mpirun'):
            raise ValueError('mpirun not found; load the MPI version required by this ORCA build')
    return str(path)


def verify(check_environment=False, batch='d2', config_path=None):
    conf = config(config_path)
    all_jobs = jobs()
    mapping = read_csv(ROOT/'manifests/structure_map.csv')
    assert len(mapping) == 3945 and len({r['reaction'] for r in mapping}) == 1192
    assert len({r['structure_id'] for r in mapping}) == 3475
    assert len({j['job_id'] for j in all_jobs}) == len(all_jobs)
    cache = {}
    for job in all_jobs:
        for key in ('input','xyz'):
            p = verified_path(job[key])
            if p not in cache: cache[p] = digest(p)
            assert cache[p] == job[key+'_sha256'], str(p)
        coords = verified_path(job['xyz']).read_text().splitlines()
        atoms = [x.split() for x in coords[2:] if x.strip()]
        assert len(atoms) == int(coords[0]) == int(job['n_atoms'])
        assert sum({'H':1,'C':6,'N':7,'O':8}[x[0]] for x in atoms) % 2 == 0
        assert all(math.isfinite(float(v)) for x in atoms for v in x[1:])
        if job['engine'] == 'orca':
            text = verified_path(job['input']).read_text()
            assert '* xyz 0 1' in text and '$new_job' not in text and 'xyzfile' not in text.lower()
            inline = text.split('* xyz 0 1\n')[1].split('*')[0]
            assert [x.split() for x in inline.splitlines() if x.strip()] == atoms
            assert '%pal nprocs 8 end' in text and '%maxcore 3000' in text
    for row in mapping:
        assert digest(ROOT/row['xyz']) == row['xyz_sha256']
    counts = dict(collections.Counter(j['batch'] for j in all_jobs))
    assert counts == {'d2':3475, 'uhf':3475, 'fod':3475, 'force':150, 'rks':3475, 'xtb':3475}, counts
    if check_environment:
        selected = select_jobs(batch)
        for engine in {j['engine'] for j in selected}: executable(engine, conf)
        if not shutil.which('sbatch'): raise ValueError('Slurm sbatch not found')
    report = dict(structure_records=len(mapping), unique_structures=3475, test_reactions=1192,
                  batch_counts=counts, verified_files=len(cache), environment_checked=check_environment)
    print(json.dumps(report, indent=2))
    return report


def select_jobs(batch, pilot=False, retry_failed=False, limit=None):
    batches = {'d2','uhf','fod'} if batch=='all' else set(batch.split(','))
    valid = {'d2','uhf','fod','force','rks','xtb'}
    if not batches <= valid: raise ValueError('Unknown batch: ' + batch)
    pilot_sids = {r['structure_id'] for r in read_csv(ROOT/'manifests/pilot_jobs.csv')} if pilot else None
    selected = []
    for job in jobs():
        if job['batch'] not in batches: continue
        if pilot_sids is not None and job['structure_id'] not in pilot_sids: continue
        status = load_status(job)
        if status and status['success']: continue
        if retry_failed and status is None: continue
        selected.append(job)
    return selected[:limit] if limit is not None else selected


def sbatch_command(conf, count, tasklist, configfile, dependency=None):
    cmd = ['sbatch','--parsable','--nodes=1',f'--ntasks={conf["nprocs"]}',
           '--cpus-per-task=1',f'--mem={conf["memory_gb"]}G',f'--time={conf["walltime"]}',
           f'--array=0-{count-1}%{conf["concurrency"]}','--job-name=rrdb7-dft',
           f'--chdir={ROOT}', f'--output={ROOT}/logs/%A_%a.out',f'--error={ROOT}/logs/%A_%a.err']
    for option in ('partition','account','qos'):
        if conf.get(option): cmd.append(f'--{option}={conf[option]}')
    if dependency: cmd.append('--dependency=afterany:' + dependency)
    cmd += [str(ROOT/'slurm_worker.sh'), str(ROOT), str(tasklist), str(configfile), conf['python']]
    return cmd


def submit(args):
    conf = config(args.config)
    selected = select_jobs(args.batch, args.pilot, args.retry_failed, args.limit)
    if not selected:
        print('No pending jobs selected.'); return
    chunks = [selected[i:i+conf['array_chunk_size']] for i in range(0,len(selected),conf['array_chunk_size'])]
    print(f'{len(selected)} jobs in {len(chunks)} chained arrays; at most {conf["concurrency"]} concurrent jobs per submission.')
    if args.dry_run:
        for i, chunk in enumerate(chunks):
            cmd = sbatch_command(conf,len(chunk), ROOT/f'submissions/SESSION/tasks_{i:03d}.csv',
                                 ROOT/'submissions/SESSION/server.json','PREVIOUS_ARRAY_ID' if i else None)
            print(shlex.join(cmd))
        return
    # No sbatch side effects before preflight succeeds.
    verify(True, args.batch, args.config)
    folder = ROOT/'submissions'/dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    folder.mkdir(parents=True)
    (ROOT/'logs').mkdir(exist_ok=True)
    atomic_json(folder/'server.json',conf)
    dependency = None
    receipts = []
    for i,chunk in enumerate(chunks):
        tasklist = folder/f'tasks_{i:03d}.csv'
        write_csv(tasklist,[{'job_id':j['job_id']} for j in chunk])
        cmd = sbatch_command(conf,len(chunk),tasklist,folder/'server.json',dependency)
        result = subprocess.run(cmd,text=True,capture_output=True)
        receipts.append(dict(command=cmd,returncode=result.returncode,stdout=result.stdout,stderr=result.stderr))
        atomic_json(folder/'receipts.json',receipts)
        if result.returncode: raise RuntimeError(result.stderr.strip())
        dependency = result.stdout.strip().split(';')[0]
        if not dependency.isdigit(): raise RuntimeError('Unrecognized sbatch job id: ' + result.stdout)
        print(f'array {dependency}: {len(chunk)} jobs')


def check_gradient(path, natoms):
    if not path.exists(): return False
    try:
        values = [x.strip() for x in path.read_text().splitlines() if x.strip() and not x.lstrip().startswith('#')]
        if int(values[0]) != natoms: return False
        # ORCA .engrad: atom count, energy, 3N gradients, then N atomic numbers/coordinates.
        if len(values) < 2+4*natoms: return False
        return all(math.isfinite(float(v)) for v in values[1:2+3*natoms])
    except (ValueError, IndexError):
        return False



@contextmanager
def calculation_lock(path):
    """Acquire an atomic directory lock; never reclaim locks automatically."""
    try:
        path.mkdir()
    except FileExistsError:
        yield False
        return

    token = uuid.uuid4().hex
    owner_file = path / 'owner.json'
    owner = dict(
        token=token,
        hostname=socket.gethostname(),
        pid=os.getpid(),
        slurm_job_id=os.environ.get('SLURM_JOB_ID', ''),
        slurm_array_job_id=os.environ.get('SLURM_ARRAY_JOB_ID', ''),
        slurm_array_task_id=os.environ.get('SLURM_ARRAY_TASK_ID', ''),
        acquired_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
    )

    try:
        # Exclusive creation prevents overwriting unexpected lock metadata.
        with owner_file.open('x') as stream:
            json.dump(owner, stream, indent=2)
            stream.write('\n')
    except BaseException:
        # Keep uncertain metadata for inspection; remove only an empty directory.
        try:
            path.rmdir()
        except OSError:
            pass
        raise

    try:
        yield True
    finally:
        try:
            current = json.loads(owner_file.read_text())
            if current.get('token') != token:
                raise RuntimeError('Lock ownership changed')
            owner_file.unlink()
            path.rmdir()
        except (OSError, ValueError, RuntimeError) as exc:
            print(
                f'WARNING: Could not release calculation lock {path}: {exc}',
                file=sys.stderr,
            )


def run_job(args):
    tasklist = Path(args.list).resolve()
    taskrows = read_csv(tasklist)
    if not 0 <= args.index < len(taskrows): raise ValueError('Array index outside task list')
    jobid = taskrows[args.index]['job_id']
    job = next((j for j in jobs() if j['job_id']==jobid),None)
    if not job: raise ValueError('Unknown job id: ' + jobid)
    conf = config(args.config)
    if 'SLURM_NTASKS' in os.environ and int(os.environ['SLURM_NTASKS']) != conf['nprocs']:
        raise ValueError('Slurm allocation and ORCA nprocs disagree')
    source = verified_path(job['input'])
    if digest(source) != job['input_sha256']: raise ValueError('Scientific input changed since generation')
    runroot = ROOT/'runs'/jobid
    runroot.mkdir(parents=True, exist_ok=True)
    with calculation_lock(runroot / 'job.lock.d') as acquired:
        if not acquired:
            raise RuntimeError(
                f'Calculation lock exists: {runroot / "job.lock.d"}. '
                'Another worker may be active, or an interrupted worker '
                'may have left a stale lock.'
            )
        status = load_status(job)
        if status and status['success']:
            print('Validated completed result exists; skipped.'); return
        attempt = runroot/dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
        attempt.mkdir()
        meta = dict(job_id=jobid, source_input_sha256=job['input_sha256'],
                    hostname=socket.gethostname(), slurm_job_id=os.environ.get('SLURM_JOB_ID',''),
                    slurm_array_task_id=os.environ.get('SLURM_ARRAY_TASK_ID',''),
                    nprocs=conf['nprocs'], cpu_model='', config=conf,
                    started_utc=dt.datetime.now(dt.timezone.utc).isoformat())
        if Path('/proc/cpuinfo').exists():
            match = re.search(r'^model name\s*:\s*(.+)',Path('/proc/cpuinfo').read_text(),re.M)
            meta['cpu_model'] = match.group(1) if match else ''
        started = time.monotonic()
        output = attempt/'job.out'
        try:
            binary = executable(job['engine'],conf)
            shutil.copyfile(verified_path(job['xyz']),attempt/'structure.xyz')
            env = os.environ.copy()
            threads = conf['nprocs'] if job['engine']=='xtb' else 1
            for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
                env[key] = str(threads)
            if job['engine']=='orca':
                text = source.read_text()
                text = re.sub(r'%pal nprocs \d+ end', f'%pal nprocs {conf["nprocs"]} end', text)
                text = re.sub(r'%maxcore \d+', f'%maxcore {conf["maxcore_mb"]}', text)
                (attempt/'job.inp').write_text(text)
                effective = attempt/'job.inp'
                cmd = [binary,'job.inp']
            else:
                effective = attempt/'structure.xyz'
                cmd = [binary,'structure.xyz','--gfn','2','--chrg','0','--uhf','0','--etemp','5000','--fod']
            meta.update(command=cmd, effective_input_sha256=digest(effective))
            atomic_json(attempt/'launch.json',meta)
            with output.open('w') as stream:
                result = subprocess.run(cmd,cwd=attempt,stdout=stream,stderr=subprocess.STDOUT,env=env)
            parsed = parse_output(output.read_text(errors='replace'),job['engine'],
                                  bool(int(job['require_stability'])),bool(int(job['require_fod'])),result.returncode)
            if int(job['require_gradient']) and not check_gradient(attempt/'job.engrad',int(job['n_atoms'])):
                parsed.update(success=False,reason=parsed['reason']+';missing_or_invalid_gradient')
            if int(job['require_gradient']) and (attempt/'job.engrad').exists():
                meta['gradient_sha256'] = digest(attempt/'job.engrad')
            if job['batch']=='uhf' and (parsed['s2'] is None or not math.isfinite(parsed['s2'])):
                parsed.update(success=False,reason=parsed['reason']+';missing_finite_s2')
            meta.update(parsed,returncode=result.returncode,output=str(output.relative_to(ROOT)),output_sha256=digest(output))
        except Exception as exc:
            meta.update(success=False,reason=str(exc),returncode=-1)
        meta.update(wall_seconds=time.monotonic()-started, finished_utc=dt.datetime.now(dt.timezone.utc).isoformat())
        atomic_json(attempt/'result.json',meta)
        atomic_json(runroot/'status.json',meta)
        print(json.dumps(meta,indent=2))
        if not meta['success']: raise RuntimeError('Calculation failed validation: ' + meta['reason'])


def collect():
    mapping = read_csv(ROOT/'manifests/structure_map.csv')
    status_rows, valid_by_batch, diagnostics = [], collections.defaultdict(dict), []
    for job in jobs():
        status = load_status(job)
        state = 'pending' if status is None else ('complete' if status['success'] else 'failed')
        status_rows.append(dict(job_id=job['job_id'],batch=job['batch'],structure_id=job['structure_id'],
                                status=state,reason=status.get('reason','') if status else '',
                                energy_hartree=status.get('energy_hartree','') if status else '',
                                s2=status.get('s2','') if status else '',nfod=status.get('nfod','') if status else '',
                                wall_seconds=status.get('wall_seconds','') if status else '',
                                nprocs=status.get('nprocs','') if status else '',
                                hostname=status.get('hostname','') if status else '',
                                program_version=status.get('program_version','') if status else ''))
        if state=='complete':
            valid_by_batch[job['batch']][job['structure_id']] = status
    out = ROOT/'results'
    write_csv(out/'job_status.csv',status_rows)
    references = {r['rxn']:r for r in read_csv(ROOT/'manifests/test_reactions.csv')}
    for batch in ('d2','rks'):
        energies = {sid:s['energy_hartree'] for sid,s in valid_by_batch[batch].items()}
        rows = aggregate_barriers(mapping,energies)
        for r in rows:
            ref = references[r['reaction']]
            r.update(cat_f=ref['cat_f'],cat_b=ref['cat_b'],ref_forward_kcal_mol=ref['ref_f'],
                     ref_backward_kcal_mol=ref['ref_b'],forward_error_kcal_mol='',backward_error_kcal_mol='')
            if r['status']=='complete':
                r['forward_error_kcal_mol'] = r['forward_kcal_mol']-float(ref['ref_f'])
                r['backward_error_kcal_mol'] = r['backward_kcal_mol']-float(ref['ref_b'])
        write_csv(out/f'{batch}_barriers.csv',rows)
    for r in mapping:
        d = {k:r[k] for k in ('Mol','reaction','type','structure_id','cat_f','cat_b','n_electrons','aiqm1_std_kcal_mol')}
        for batch,key in [('uhf','s2'),('d2','s2'),('fod','nfod'),('xtb','nfod')]:
            record = valid_by_batch[batch].get(r['structure_id'],{})
            d[f'{batch}_{key}'] = record.get(key,'')
        diagnostics.append(d)
    write_csv(out/'structure_diagnostics.csv',diagnostics)
    summary = {batch:dict(collections.Counter(r['status'] for r in status_rows if r['batch']==batch))
               for batch in sorted({r['batch'] for r in status_rows})}
    atomic_json(out/'completion_summary.json',summary)
    print(json.dumps(summary,indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='action',required=True)
    v = sub.add_parser('verify'); v.add_argument('--environment',action='store_true')
    v.add_argument('--batch',default='d2'); v.add_argument('--config')
    s = sub.add_parser('submit'); s.add_argument('--batch',default='d2')
    s.add_argument('--pilot',action='store_true'); s.add_argument('--dry-run',action='store_true')
    s.add_argument('--retry-failed',action='store_true'); s.add_argument('--limit',type=int)
    s.add_argument('--config')
    r = sub.add_parser('run'); r.add_argument('--list',required=True)
    r.add_argument('--index',required=True,type=int); r.add_argument('--config')
    sub.add_parser('collect')
    args = p.parse_args()
    if getattr(args,'limit',None) is not None and args.limit < 1: p.error('--limit must be positive')
    if args.action=='verify': verify(args.environment,args.batch,args.config)
    elif args.action=='submit': submit(args)
    elif args.action=='run': run_job(args)
    elif args.action=='collect': collect()



def save_unfinished_csv():
    parser = argparse.ArgumentParser(
        description="Export tasks without validated successful results."
    )
    parser.add_argument("--batch", default="d2")
    parser.add_argument("--output-dir", default="unfinished_exports")
    args = parser.parse_args(sys.argv[2:])

    selected = jobs()
    valid_batches = {job["batch"] for job in selected}
    if args.batch not in valid_batches:
        parser.error("Unknown batch: " + args.batch)

    fields = list(selected[0]) + ["export_status", "export_reason"]
    unfinished, missing, failed = [], [], []
    completed = 0

    for job in selected:
        if job["batch"] != args.batch:
            continue
        try:
            status = load_status(job)
        except (OSError, ValueError, KeyError) as exc:
            status = dict(success=False, reason="status_validation_error: " + str(exc))

        if status and status.get("success"):
            completed += 1
            continue

        row = dict(job)
        row["export_status"] = (
            "no_final_status" if status is None else "failed_or_invalid"
        )
        row["export_reason"] = status.get("reason", "") if status else ""
        unfinished.append(row)
        (missing if status is None else failed).append(row)

    out = Path(args.output_dir)
    exports = {
        f"{args.batch}_unfinished.csv": unfinished,
        f"{args.batch}_no_final_status.csv": missing,
        f"{args.batch}_failed_or_invalid.csv": failed,
    }

    # Refuse to overwrite an earlier export.
    existing = [str(out / name) for name in exports if (out / name).exists()]
    if existing:
        parser.error("Export files already exist: " + ", ".join(existing))

    out.mkdir(parents=True, exist_ok=True)
    for name, rows in exports.items():
        with (out / name).open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        print(f"{out / name}: {len(rows)} tasks")

    print(f"Validated complete: {completed}")
    print("No-final-status tasks may still be running; check the scheduler.")


if __name__ == "__main__" and sys.argv[1:2] == ["save-unfinished"]:
    save_unfinished_csv()
    sys.exit(0)

if __name__ == '__main__':
    try:
        main()
    except (ValueError,RuntimeError,AssertionError,FileNotFoundError) as exc:
        print('ERROR: ' + str(exc),file=sys.stderr)
        sys.exit(1)
