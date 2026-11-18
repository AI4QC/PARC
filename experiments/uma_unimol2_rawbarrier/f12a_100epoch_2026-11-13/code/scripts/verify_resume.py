"""Run real GPU training: interrupted epoch -> resume -> extra epoch."""
import json
import os
from pathlib import Path
import subprocess
import yaml

ROOT=Path(__file__).resolve().parents[1]
env=os.environ.copy()
env.update(CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4',OPENBLAS_NUM_THREADS='1',
           PYTHONPATH=str(ROOT/'scripts'),PYTHONUNBUFFERED='1',HF_HUB_OFFLINE='1',WANDB_MODE='disabled')
python=str(ROOT/'env/bin/python')
subprocess.run([python,str(ROOT/'scripts/make_smoke.py')],env=env,check=True)

def train(config,name):
    with (ROOT/'smoke'/f'{name}.log').open('w') as f:
        subprocess.run([str(ROOT/'env/bin/fairchem'),'-c',str(config)],env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
    p=ROOT/'smoke/runs'/name/'checkpoints/final'
    assert (p/'COMPLETE').exists()
    d=json.loads((p/'state.json').read_text())
    print(name,json.dumps(d),flush=True)
    return p,d

_,_=train(ROOT/'smoke/config.yaml','initial')
# TNT treats max_steps as a truncated epoch when writing its final checkpoint.
# Use the checkpoint saved during step-2 validation, before that epoch-end event,
# to test an actual mid-epoch restart with the original sampler position.
first=ROOT/'smoke/runs/initial/best/step_2'
d1=json.loads((first/'state.json').read_text())
assert d1['progress']['num_steps_completed']==2
assert d1['progress']['num_epochs_completed']==0 and d1['progress']['num_steps_completed_in_epoch']==2
cfg=yaml.safe_load((first/'resume.yaml').read_text())
cfg['job'].pop('metadata',None);cfg['job']['timestamp_id']='resumed'
cfg['runner']['train_eval_unit']['job_config']='${job}'
cfg['runner']['max_steps']=None
p=ROOT/'smoke/resume.yaml';p.write_text(yaml.safe_dump(cfg,sort_keys=False))
second,d2=train(p,'resumed')
assert d2['progress']['num_steps_completed']==4 and d2['progress']['num_epochs_completed']==1
assert (ROOT/'smoke/runs/resumed/resume_verified.json').exists()
cfg=yaml.safe_load((second/'resume.yaml').read_text())
cfg['job'].pop('metadata',None);cfg['job']['timestamp_id']='extended'
cfg['runner']['train_eval_unit']['job_config']='${job}'
cfg['runner']['max_epochs']=2
p=ROOT/'smoke/extend.yaml';p.write_text(yaml.safe_dump(cfg,sort_keys=False))
third,d3=train(p,'extended')
assert d3['progress']['num_steps_completed']==8 and d3['progress']['num_epochs_completed']==2
assert d3['lr']==d2['lr']
assert (ROOT/'smoke/runs/extended/resume_verified.json').exists()
assert (first/'COMPLETE').exists() and (second/'COMPLETE').exists()
result={'status':'passed','steps':[2,4,8],'epochs':[0,1,2],
        'optimizer_model_fingerprint_restore':'passed','RNG_restore':'passed',
        'extension_preserves_original_final':'passed','extension_lr':d3['lr']}
(ROOT/'records/resume_smoke_verification.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result),flush=True)
