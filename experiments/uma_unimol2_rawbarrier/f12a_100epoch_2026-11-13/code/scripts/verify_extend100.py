"""Read-only live acceptance check for the six production continuations."""
import json
import math
import os
from pathlib import Path
import subprocess
import time
import yaml
from train import active,RUNS,ROOT


def main():
    migration=json.loads((ROOT/'records/extend100_migration.json').read_text())
    result={'checked_unix':time.time(),'migration_status':migration['status'],'runs':[]}
    complete=migration['status']=='all_six_launched'
    for run in RUNS:
        item=migration['runs'].get(run)
        rec={'run':run,'migration_status':item.get('status') if item else 'pending'}
        if not item or item['status']!='launched':
            complete=False;result['runs'].append(rec);continue
        phase=ROOT/'runs'/run/migration['phase']
        cfg=yaml.safe_load(Path(item['config']).read_text())
        cb=cfg['runner']['callbacks'][0]
        assert cfg['runner']['max_epochs']==100 and cb['patience']==20 and cb['min_delta']==.001
        assert cfg['runner']['evaluate_every_n_steps'] is None
        assert (ROOT/'runs'/run/'baseline10/checkpoints/final/COMPLETE').exists()
        assert (Path(item['protected_snapshot'])/'COMPLETE').exists()
        rec.update(active=active(run),max_epochs=100,patience=20,min_delta=.001,source_steps=item['saved_progress']['num_steps_completed'])
        restored=phase/'resume_verified.json';policy=phase/'early_stopping.json';progress=phase/'progress.json'
        if restored.exists():
            d=json.loads(restored.read_text())
            assert d['loaded_from']==item['protected_snapshot']
            assert d['progress']==item['saved_progress']
            assert d['rng_restored'] and d['optimizer_restored'] and d['scheduler_restored']
            rec.update(resume_verified=True,restored_lr=d['lr'])
        if policy.exists():
            p=json.loads(policy.read_text())
            assert p['policy']['patience']==20 and p['policy']['min_delta']==.001
            assert (Path(p['best_checkpoint'])/'COMPLETE').exists()
            rec.update(validation_barriers=p['latest_metrics'],best_checkpoint=p['best_checkpoint'],best_epoch=p['policy']['best_epoch'],stop_requested=p['stop_requested'])
        if progress.exists():
            d=json.loads(progress.read_text());rec['progress']=d
            rec['advanced_steps']=d['step']-rec['source_steps']
            assert math.isfinite(d['loss']) and abs(d['lr'][0]-1e-6)<1e-15
        good=rec.get('active') and rec.get('resume_verified') and rec.get('validation_barriers') and rec.get('advanced_steps',0)>0
        rec['accepted']=bool(good);complete=complete and bool(good)
        if not good:
            process=json.loads((ROOT/'records'/f'{run}.process.json').read_text())
            rec['log_tail']=Path(process['log']).read_text()[-1200:]
        result['runs'].append(rec)
    result['status']='passed' if complete else 'in_progress'
    result['gpus']=subprocess.check_output(['nvidia-smi','--query-gpu=index,name,memory.used,utilization.gpu','--format=csv,noheader'],text=True)
    if complete:(ROOT/'records/extend100_acceptance.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
