"""Durable post-100-epoch queue. No compute starts before all six succeed."""
import argparse
import fcntl
import os
from pathlib import Path
import subprocess
import sys
import time
from core import RUNS,gate,read_json,write_json,process_alive,sha

BASE=Path(__file__).resolve().parent
ROOT=BASE.parent

def plan(root):
    b=root/'baselines';py=str(root/'env/bin/python');up=str(b/'env/bin/python')
    tasks=[]
    def add(name,cmd,marker,gpu=None,deps=()):tasks.append(dict(name=name,command=cmd,marker=str(marker),gpu=gpu,deps=list(deps)))
    add('unimol_smoke',[up,str(b/'unimol.py'),'smoke'],b/'smoke/random/EVALUATED.json',0)
    add('fixed_scores',[py,str(b/'score.py'),'--fixed-only'],b/'evaluation/fixed/COMPLETE.json')
    for i,r in enumerate(RUNS):
        add(f'parc_{r}',[py,str(b/'evaluate_parc.py'),'--run',r],b/f'evaluation/parc/{r}/COMPLETE.json',i)
    add('pretrained_uma',[py,str(b/'evaluate_pretrained.py')],b/'evaluation/uma_pretrained_spin1/COMPLETE.json',0,['parc_random'])
    for i,r in enumerate(RUNS):
        deps=['unimol_smoke',f'parc_{r}']+(['pretrained_uma'] if r=='random' else [])
        add(f'unimol_train_{r}',[up,str(b/'unimol.py'),'train','--run',r],b/f'runs/{r}/FINISHED.json',i,deps)
        add(f'unimol_eval_{r}',[up,str(b/'unimol.py'),'evaluate','--run',r],b/f'runs/{r}/EVALUATED.json',i,[f'unimol_train_{r}'])
    add('aggregate',[py,str(b/'score.py')],b/'evaluation/final_verified/COMPLETE.json',None,[t['name'] for t in tasks])
    return tasks

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--status',action='store_true');ap.add_argument('--once',action='store_true');ap.add_argument('--poll',type=int,default=30);a=ap.parse_args()
    state_path=BASE/'records/queue_state.json'
    if a.status:
        print(__import__('json').dumps(dict(gate=gate(ROOT),queue=read_json(state_path) if state_path.exists() else None),indent=2));return
    with (BASE/'records/queue.lock').open('a+') as supervisor_lock:
        fcntl.flock(supervisor_lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        state=read_json(state_path) if state_path.exists() else dict(tasks={})
        tasks=plan(ROOT);children={};held_locks={}
        while True:
            check=gate(ROOT);state.update(updated_unix=time.time(),gate=check,supervisor_pid=os.getpid())
            # Keep the gate closed even on a restart until predecessor completion
            # evidence is present. Never kill or signal predecessor processes.
            if check['status']!='ready':
                state['status']='waiting_for_parc100' if check['status']=='waiting' else 'blocked_predecessor'
                write_json(state_path,state)
                if a.once:return
                time.sleep(a.poll);continue
            preparation=BASE/'records/preparation_ready.json'
            valid=preparation.exists()
            if valid:
                prepared=read_json(preparation)
                valid=prepared.get('cpu_tests_passed') is True and prepared.get('weight_compatible') is True
                valid=valid and all(sha(BASE/name)==digest for name,digest in prepared['runtime_hashes'].items())
            if not valid:
                state['status']='blocked_preparation';write_json(state_path,state)
                if a.once:return
                time.sleep(a.poll);continue
            busy=set()
            for t in tasks:
                name=t['name'];s=state['tasks'].setdefault(name,dict(status='pending',attempts=0))
                p=children.get(name)
                if p is not None and p.poll() is not None:
                    s['returncode']=p.returncode;children.pop(name)
                    if name in held_locks:held_locks.pop(name).close()
                    if p.returncode==0 and Path(t['marker']).exists():s.update(status='complete',finished_unix=time.time())
                    else:s.update(status='retry' if s['attempts']<3 else 'failed',last_failure_unix=time.time())
                elif s['status']=='running':
                    if process_alive(s,Path(t['command'][1]).name):
                        if t['gpu'] is not None:busy.add(t['gpu'])
                        continue
                    s['status']='complete' if Path(t['marker']).exists() else 'retry' if s['attempts']<3 else 'failed'
                # A marker is accepted for skipped/resumed tasks only when it
                # parses as valid JSON; no empty or half-written success markers.
                if s['status'] not in ('running','failed') and Path(t['marker']).exists():
                    read_json(t['marker']);s['status']='complete'
            for t in tasks:
                name=t['name'];s=state['tasks'][name]
                if s['status'] in ('running','complete','failed'):continue
                if any(state['tasks'][d]['status']!='complete' for d in t['deps']):continue
                if time.time()-s.get('last_failure_unix',0)<120:continue
                gpu=t['gpu']
                if gpu in busy:continue
                env=os.environ.copy();env.update(OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1',PYTHONUNBUFFERED='1',HF_HUB_OFFLINE='1',WANDB_MODE='disabled')
                env['CUDA_VISIBLE_DEVICES']='' if gpu is None else str(gpu)
                lock=None
                if gpu is not None:
                    lock=(ROOT/'records'/f'gpu{gpu}.lock').open('a+')
                    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                    except BlockingIOError:lock.close();continue
                log=BASE/'logs'/f"{name}.attempt{s['attempts']+1}.log";log.parent.mkdir(exist_ok=True)
                s['attempts']+=1
                try:
                    with log.open('a') as f:
                        p=subprocess.Popen(t['command'],stdin=subprocess.DEVNULL,stdout=f,stderr=subprocess.STDOUT,cwd=BASE,env=env,start_new_session=True,pass_fds=() if lock is None else (lock.fileno(),))
                except OSError as exc:
                    if lock is not None:lock.close()
                    s.update(status='retry' if s['attempts']<3 else 'failed',error=str(exc),last_failure_unix=time.time())
                    write_json(state_path,state);continue
                children[name]=p
                if lock is not None:held_locks[name]=lock;busy.add(gpu)
                try:ticks=(Path('/proc')/str(p.pid)/'stat').read_text().rsplit(')',1)[1].split()[19]
                except FileNotFoundError:ticks=''
                s.update(status='running',pid=p.pid,start_ticks=ticks,started_unix=time.time(),log=str(log),gpu=gpu,command=t['command'])
                write_json(state_path,state)
            values=[s['status'] for s in state['tasks'].values()]
            state['status']='complete' if all(s=='complete' for s in values) else 'blocked_task_failure' if 'failed' in values else 'running'
            write_json(state_path,state)
            if state['status']=='complete' or a.once:return
            time.sleep(a.poll)

if __name__=='__main__':main()
