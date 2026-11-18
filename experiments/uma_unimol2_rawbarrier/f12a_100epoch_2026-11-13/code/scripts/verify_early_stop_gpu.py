"""Isolated real-GPU check: baseline restore -> early stop -> stopped resume."""
import json
import os
from pathlib import Path
import subprocess
import time
import yaml

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'smoke_early_stop'


def launch(cfg,name):
    cfg['job'].pop('metadata',None)
    cfg['job'].update(timestamp_id=name,run_dir=str(BASE/'runs'),run_name='barrier_early_stop_smoke')
    cfg['runner']['train_eval_unit']['job_config']='${job}'
    path=BASE/f'{name}.yaml';path.write_text(yaml.safe_dump(cfg,sort_keys=False))
    env=os.environ.copy();env.update(CUDA_VISIBLE_DEVICES='0',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1',PYTHONPATH=str(ROOT/'scripts'),HF_HUB_OFFLINE='1',PYTHONUNBUFFERED='1',WANDB_MODE='disabled')
    with (BASE/f'{name}.log').open('w') as f:
        subprocess.run([str(ROOT/'env/bin/fairchem'),'-c',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,check=True)
    phase=BASE/'runs'/name
    assert (phase/'EARLY_STOPPED.json').exists()
    final=phase/'checkpoints/final'
    assert (final/'COMPLETE').exists() and (final/'barrier_early_stopping.json').exists()
    return final,json.loads((final/'state.json').read_text())


def main():
    BASE.mkdir(exist_ok=False)
    source=ROOT/'runs/random/baseline10/checkpoints/final'
    cfg=yaml.safe_load((source/'resume.yaml').read_text())
    cfg['runner'].update(max_epochs=100,max_steps=None,evaluate_every_n_steps=None)
    cfg['runner']['train_dataloader']['dataset']['dataset_configs']['omol']['splits']['train']['first_n']=32
    cfg['runner']['callbacks']=[dict(_target_='parc_early_stop.BarrierCheckpoints',checkpoint_every_n_steps=None,max_saved_checkpoints=2,manifest_path=str(ROOT/'datasets/random/manifest.csv'),baseline_metrics_path=str(ROOT/'analysis/accuracy_20261111_baseline10/random/metrics.json'),baseline_checkpoint=str(source),patience=1,min_delta=1000.)]
    first,s1=launch(cfg,'stopped')
    assert s1['progress']['num_epochs_completed']==11
    assert s1['progress']['num_steps_completed']==19782
    history=[json.loads(x) for x in (BASE/'runs/stopped/barrier_validation.jsonl').read_text().splitlines()]
    original=json.loads((ROOT/'analysis/accuracy_20261111_baseline10/random/metrics.json').read_text())['val']
    for key in ('forward_mae_kcal_mol','backward_mae_kcal_mol'):
        assert abs(history[0][key]-original[key])<1e-5
    cfg=yaml.safe_load((first/'resume.yaml').read_text())
    second,s2=launch(cfg,'resumed_stopped')
    assert s2['progress']==s1['progress'],(s1,s2)
    restored=json.loads((BASE/'runs/resumed_stopped/resume_verified.json').read_text())
    assert restored['rng_restored'] and restored['optimizer_restored'] and restored['scheduler_restored']
    stop1=json.loads((first/'barrier_early_stopping.json').read_text())
    stop2=json.loads((second/'barrier_early_stopping.json').read_text())
    assert stop1['policy']['last_improvement_epoch']==stop2['policy']['last_improvement_epoch']==10
    result=dict(status='passed',time=time.time(),baseline_barriers_reproduced=True,real_gpu_early_stop_epoch=11,resume_did_not_reset_patience=True,no_extra_steps_after_stopped_resume=True,optimizer_scheduler_rng_restored=True,initial_checkpoint=str(source),test_final=str(second),production_patience=20,production_min_delta=.001)
    (ROOT/'records/early_stop_gpu_verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)


if __name__=='__main__':main()
