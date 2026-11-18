"""Launch, inspect and resume independent single-GPU training jobs."""
import argparse
import datetime
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import yaml

ROOT=Path(__file__).resolve().parents[1]
RUNS=['random']+[f'fold{i}' for i in range(1,6)]


def latest(run):
    found=[]
    for marker in (ROOT/'runs'/run).glob('**/COMPLETE'):
        p=marker.parent
        if not (p/'.metadata').exists():continue
        d=json.loads((p/'state.json').read_text())
        n=d['progress']['num_steps_completed']
        found.append((n,p.name=='final',p.stat().st_mtime,p))
    if not found:raise RuntimeError(f'No complete full-state checkpoint for {run}')
    return max(found)[-1]


def active(run):
    path=ROOT/'records'/f'{run}.process.json'
    if not path.exists():return False
    rec=json.loads(path.read_text())
    try:
        p=Path('/proc')/str(rec['pid'])
        return (p/'stat').read_text().split()[21]==rec['start_ticks'] and 'train.py' in (p/'cmdline').read_bytes().decode().replace('\0',' ')
    except FileNotFoundError:return False


def launch(run, config):
    if active(run):raise RuntimeError(f'{run} is already running')
    gpu=RUNS.index(run)
    name=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    log=ROOT/'logs'/f'{run}_{name}.log'
    env=os.environ.copy()
    env.update(CUDA_VISIBLE_DEVICES=str(gpu),OMP_NUM_THREADS='4',MKL_NUM_THREADS='4',OPENBLAS_NUM_THREADS='1',
               PYTHONPATH=str(ROOT/'scripts'),PYTHONUNBUFFERED='1',HF_HUB_OFFLINE='1',WANDB_MODE='disabled')
    cmd=[str(ROOT/'env/bin/python'),str(__file__),'worker','--run',run,'--config',str(config)]
    with log.open('w') as f:
        p=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,cwd=ROOT,env=env,start_new_session=True)
    ticks=(Path('/proc')/str(p.pid)/'stat').read_text().split()[21]
    record={'run':run,'gpu':gpu,'pid':p.pid,'start_ticks':ticks,'config':str(config),'log':str(log),'launched_unix':time.time()}
    (ROOT/'records'/f'{run}.process.json').write_text(json.dumps(record,indent=2))
    if config.name==f'{run}.yaml':
        (ROOT/'records'/f'{run}.baseline_start.json').write_text(json.dumps(record,indent=2))
    print(json.dumps(record),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['start','resume','extend','status','worker'])
    p.add_argument('--run',choices=RUNS+['all'],default='all')
    p.add_argument('--epochs',type=int)
    p.add_argument('--checkpoint',type=Path)
    p.add_argument('--config',type=Path)
    a=p.parse_args()
    runs=RUNS if a.run=='all' else [a.run]
    if a.action=='worker':
        assert a.run in RUNS and a.config
        with (ROOT/'records'/f'gpu{RUNS.index(a.run)}.lock').open('w') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            code=subprocess.call([str(ROOT/'env/bin/fairchem'),'-c',str(a.config)])
            (ROOT/'records'/f'{a.run}.exit.json').write_text(json.dumps({'returncode':code,'time':time.time(),'config':str(a.config)}))
            raise SystemExit(code)
    for run in runs:
        if a.action=='status':
            rec={'run':run,'active':active(run)}
            paths=list((ROOT/'runs'/run).glob('*/progress.json'))
            if paths:rec['progress']=json.loads(max(paths,key=lambda p:p.stat().st_mtime).read_text())
            try:rec['checkpoint']=str(latest(run))
            except RuntimeError:rec['checkpoint']=None
            print(json.dumps(rec));continue
        if a.action=='start':
            if a.epochs not in (None,10):raise ValueError('Baseline is fixed at 10 epochs; use extend after it finishes')
            config=a.config or ROOT/'configs'/f'{run}.yaml'
            if not a.config and (ROOT/'runs'/run).exists():
                raise RuntimeError(f'Existing run {run}: use resume instead')
            launch(run,config);continue
        if active(run):raise RuntimeError(f'{run} is already running; let it finish before extending')
        checkpoint=a.checkpoint or latest(run)
        if not checkpoint.resolve().is_relative_to((ROOT/'runs'/run).resolve()):
            raise ValueError(f'Checkpoint does not belong to {run}: {checkpoint}')
        assert (checkpoint/'COMPLETE').exists()
        cfg=yaml.safe_load((checkpoint/'resume.yaml').read_text())
        epochs=cfg['runner']['max_epochs']
        progress=json.loads((checkpoint/'state.json').read_text())['progress']
        if a.action=='extend':
            assert a.epochs and a.epochs>epochs, 'Extension epochs is a TOTAL, must exceed previous target'
            assert progress['num_epochs_completed']>=epochs, 'Finish baseline first with resume; preserves the 10-epoch result'
            cfg['runner']['max_epochs']=a.epochs
            # Keep the saved cosine scheduler and optimizer exactly. The original
            # schedule stays at its floor after epoch 10 (LR=1e-6), no restart.
        elif a.epochs and a.epochs!=epochs:
            raise ValueError('Use extend after the original target has finished')
        elif progress['num_epochs_completed']>=epochs:
            raise ValueError(f'{run} has already finished {epochs} epochs; use extend')
        phase=('extend'+str(a.epochs) if a.action=='extend' else 'resume')+'_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
        cfg['job'].update(timestamp_id=phase,runner_state_path=str(checkpoint),run_dir=str(ROOT/'runs'/run))
        cfg['job'].pop('metadata',None)
        # Canonical checkpoints inline the old job config into the unit. Rebind
        # it so save_state/read-back uses this new phase's canonical config.
        cfg['runner']['train_eval_unit']['job_config']='${job}'
        dest=ROOT/'configs'/f'{run}_{phase}.yaml'
        dest.write_text(yaml.safe_dump(cfg,sort_keys=False))
        launch(run,dest)

if __name__=='__main__':main()

