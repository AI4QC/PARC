"""Guarded handoff of six running jobs at fresh complete checkpoints."""
import copy
import argparse
import json
import os
from pathlib import Path
import shutil
import signal
import socket
import time
import yaml

ROOT=Path(__file__).resolve().parents[1]
RUNS=['random']+[f'fold{i}' for i in range(1,6)]


def make_config(source,root,run,checkpoint,phase):
    cfg=copy.deepcopy(source)
    cfg['job'].pop('metadata',None)
    cfg['job'].update(timestamp_id=phase,run_dir=str(root/'runs'/run),runner_state_path=str(checkpoint))
    cfg['runner'].update(max_epochs=100,max_steps=None,evaluate_every_n_steps=None)
    cfg['runner']['train_eval_unit']['job_config']='${job}'
    cfg['runner']['callbacks']=[dict(_target_='parc_early_stop.BarrierCheckpoints',checkpoint_every_n_steps=1000,max_saved_checkpoints=2,manifest_path=str(root/'datasets'/run/'manifest.csv'),baseline_metrics_path=str(root/'analysis/accuracy_20261111_baseline10'/run/'metrics.json'),baseline_checkpoint=str(root/'runs'/run/'baseline10/checkpoints/final'),patience=20,min_delta=.001)]
    return cfg


def write(path,obj):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2));tmp.replace(path)


def identity(record):
    p=Path('/proc')/str(record['pid'])
    try:
        cmd=(p/'cmdline').read_text().replace('\0',' ')
        return p.stat().st_uid==os.getuid() and (p/'stat').read_text().split()[21]==record['start_ticks'] and 'train.py worker' in cmd and record['config'] in cmd and os.getpgid(record['pid'])==record['pid']
    except (FileNotFoundError,ProcessLookupError):return False


def wait_for_gpu_lock(path,timeout=30):
    import fcntl
    deadline=time.monotonic()+timeout
    with Path(path).open('a') as lock:
        while True:
            try:
                fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                return
            except BlockingIOError:
                if time.monotonic()>=deadline:raise TimeoutError(f'GPU lock remains held: {path}')
                time.sleep(.1)


def main():
    from train import latest,active,launch
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--resume',action='store_true');args=ap.parse_args()
    assert socket.gethostname()=='huan-System-Product-Name' and os.getuid()==1000
    assert json.loads((ROOT/'records/early_stop_gpu_verification.json').read_text())['status']=='passed'
    record_path=ROOT/'records/extend100_migration.json'
    if args.resume:
        record=json.loads(record_path.read_text())
        assert record['status'] in ('migration_error','timed_out')
        record.setdefault('recovery_history',[]).append({k:record.get(k) for k in ('status','error','failed_run','old_terminated')})
        for key in ('error','failed_run','old_terminated'):record.pop(key,None)
        phase=record['phase'];stamp=phase.removeprefix('extend100_stop20_')
        record['status']='resuming_migration'
    else:
        assert not record_path.exists(),'Migration already recorded; inspect before rerunning'
        stamp=time.strftime('%Y%m%d_%H%M%S');phase='extend100_stop20_'+stamp
        record={'phase':phase,'started_unix':time.time(),'status':'waiting_for_fresh_checkpoints','runs':{},'policy':{'max_epochs':100,'patience_epochs':20,'min_delta_kcal_mol':.001,'monitor':'mean_forward_backward_validation_barrier_mae','lr':'original scheduler retained; current floor 1e-6'}}
    write(record_path,record)
    pending=set(RUNS)
    for run,item in record['runs'].items():
        if item['status']=='launched':
            current=json.loads((ROOT/'records'/f'{run}.process.json').read_text())
            assert active(run) and current['config']==item['config']
            pending.remove(run)
        elif item['status']=='checkpoint_preserved':
            assert not active(run),'Original worker must be stopped before saved handoff can resume'
            assert (Path(item['protected_snapshot'])/'COMPLETE').exists()
            wait_for_gpu_lock(ROOT/'records'/f'gpu{RUNS.index(run)}.lock')
            launch(run,Path(item['config']))
            item.update(status='launched',new_process=json.loads((ROOT/'records'/f'{run}.process.json').read_text()),launched_unix=time.time())
            pending.remove(run);write(record_path,record)
    deadline=time.time()+1800
    while pending and time.time()<deadline:
        for run in RUNS:
            if run not in pending:continue
            old=json.loads((ROOT/'records'/f'{run}.process.json').read_text())
            assert identity(old),(run,'Original process identity mismatch')
            source=latest(run);s=json.loads((source/'state.json').read_text())
            progress=json.loads((source.parent.parent/'progress.json').read_text())
            if time.time()-s['created_unix']>3 or progress['step']>s['progress']['num_steps_completed']:continue
            pid=old['pid'];frozen=False;terminated=False
            try:
                assert identity(old)
                os.killpg(pid,signal.SIGSTOP);frozen=True
                time.sleep(.15)
                assert identity(old)
                # Re-read complete checkpoint and the last progress report after freezing.
                source=latest(run);s=json.loads((source/'state.json').read_text())
                progress=json.loads((source.parent.parent/'progress.json').read_text())
                lag=progress['step']-s['progress']['num_steps_completed']
                if lag>0:
                    os.killpg(pid,signal.SIGCONT);frozen=False;continue
                snapshot=ROOT/'runs'/run/('handoff100_'+stamp)/'checkpoints/pre_transition'
                snapshot.parent.mkdir(parents=True,exist_ok=True)
                shutil.copytree(source,snapshot)
                assert (snapshot/'COMPLETE').exists() and (snapshot/'.metadata').exists()
                assert (snapshot/'state.json').read_bytes()==(source/'state.json').read_bytes()
                cfg=make_config(yaml.safe_load((snapshot/'resume.yaml').read_text()),ROOT,run,snapshot,phase)
                config=ROOT/'configs'/f'{run}_{phase}.yaml';config.write_text(yaml.safe_dump(cfg,sort_keys=False))
                item={'old_process':old,'source_checkpoint':str(source),'protected_snapshot':str(snapshot),'saved_progress':s['progress'],'last_reported_progress':progress,'rollback_upper_bound_batches':max(0,lag+9),'config':str(config),'status':'checkpoint_preserved','time':time.time()}
                record['runs'][run]=item;write(record_path,record)
                assert identity(old)
                os.killpg(pid,signal.SIGTERM);os.killpg(pid,signal.SIGCONT);frozen=False;terminated=True
                for _ in range(100):
                    if not active(run):break
                    time.sleep(.1)
                if active(run):
                    assert identity(old);os.killpg(pid,signal.SIGKILL)
                    for _ in range(50):
                        if not active(run):break
                        time.sleep(.1)
                assert not active(run),'Old worker still active'
                # Lock must also be released by all child processes before starting.
                wait_for_gpu_lock(ROOT/'records'/f'gpu{RUNS.index(run)}.lock')
                launch(run,config)
                item.update(status='launched',new_process=json.loads((ROOT/'records'/f'{run}.process.json').read_text()),launched_unix=time.time())
                pending.remove(run);write(record_path,record)
                print('MIGRATED',run,s['progress'],flush=True)
            except BaseException as exc:
                if frozen and identity(old):os.killpg(pid,signal.SIGCONT)
                record.update(status='migration_error',error=repr(exc),failed_run=run,old_terminated=terminated)
                write(record_path,record);raise
        time.sleep(.25)
    if pending:
        record.update(status='timed_out',pending=sorted(pending));write(record_path,record)
        raise RuntimeError('No fresh complete checkpoint before migration timeout')
    record.update(status='all_six_launched',finished_unix=time.time());write(record_path,record)
    write(ROOT/'records/active_training_policy.json',dict(record['policy'],phase=phase,runs=RUNS,updated_unix=time.time()))
    print('ALL_SIX_LAUNCHED',phase,flush=True)


if __name__=='__main__':main()
