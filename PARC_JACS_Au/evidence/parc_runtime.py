"""Full-state checkpoints plus validation-only model selection for PARC."""
import json
import math
import os
from pathlib import Path
import random
import shutil
import time
import numpy as np
import torch
from fairchem.core.units.mlip_unit.mlip_unit import MLIPTrainEvalUnit
from fairchem.core.components.train.train_runner import TrainCheckpointCallback


def write_json(path, value):
    path=Path(path); tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2)); tmp.replace(path)


class ResumableUnit(MLIPTrainEvalUnit):
    def save_state(self, checkpoint_location):
        path=Path(checkpoint_location);path.mkdir(parents=True,exist_ok=True)
        if (path/'COMPLETE').exists():
            raise RuntimeError(f'Refusing to overwrite complete checkpoint {path}')
        rng={'python':random.getstate(),'numpy':np.random.get_state(),'torch':torch.get_rng_state(),
             'cuda':torch.cuda.get_rng_state_all()}
        super().save_state(str(path))
        torch.save(rng,path/'rng.pt')
        state={'progress':self.train_progress.state_dict(),
               'fingerprints':self.fingerprints(),
               'lr':[g['lr'] for g in self.optimizer.param_groups],
               'scheduler_last_epoch':self.scheduler.last_epoch,
               'optimizer_state_entries':len(self.optimizer.state),
               'created_unix':time.time(), 'checkpoint':str(path)}
        write_json(path/'state.json',state)
        if hasattr(self,'barrier_early_stopping'):
            write_json(path/'barrier_early_stopping.json',self.barrier_early_stopping)
        (path/'COMPLETE').write_text('model optimizer EMA scheduler progress RNG saved\n')

    def fingerprints(self):
        sample=lambda t: [float(x) for x in t.detach().flatten()[:8].cpu()]
        first=next(iter(self.model.parameters()))
        first_state=next(iter(self.optimizer.state.values()),{})
        return {'model':sample(first), 'optimizer':{k:sample(v) for k,v in first_state.items() if torch.is_tensor(v)}}

    def _execute_load_state(self, checkpoint_location):
        path=Path(checkpoint_location)
        assert (path/'COMPLETE').exists(), f'Incomplete checkpoint: {path}'
        super()._execute_load_state(str(path))
        rng=torch.load(path/'rng.pt',map_location='cpu',weights_only=False)
        random.setstate(rng['python']);np.random.set_state(rng['numpy'])
        torch.set_rng_state(rng['torch']);torch.cuda.set_rng_state_all(rng['cuda'])
        saved=json.loads((path/'state.json').read_text())
        assert self.train_progress.state_dict()==saved['progress']
        assert self.fingerprints()==saved['fingerprints']
        assert self.scheduler.last_epoch==saved['scheduler_last_epoch']
        assert len(self.optimizer.state)==saved['optimizer_state_entries']
        assert [g['lr'] for g in self.optimizer.param_groups]==saved['lr']
        if (path/'barrier_early_stopping.json').exists():
            self.barrier_early_stopping=json.loads((path/'barrier_early_stopping.json').read_text())
        report={'loaded_from':str(path),**saved,'restored_unix':time.time(),
                'rng_restored':True,'optimizer_restored':True,'scheduler_restored':True}
        write_json(Path(self.job_config.metadata.checkpoint_dir).parent/'resume_verified.json',report)

    def train_step(self,state,data):
        super().train_step(state,data)
        if not math.isfinite(self.last_loss):
            raise FloatingPointError(f'Non-finite loss at {self.train_progress.num_steps_completed}')


class Checkpoints(TrainCheckpointCallback):
    def on_train_step_start(self,state,unit):
        step=unit.train_progress.num_steps_completed
        if step and self.checkpoint_every_n_steps and (step==10 or step % self.checkpoint_every_n_steps==0):
            dest=Path(self.checkpoint_dir)/f'step_{step}'
            if not (dest/'COMPLETE').exists():self.save_callback(str(dest))
            candidates=sorted((p for p in Path(self.checkpoint_dir).glob('step_*') if (p/'COMPLETE').exists()),key=lambda p:int(p.name.split('_')[1]))
            for p in candidates[:-self.max_saved_checkpoints]:shutil.rmtree(p)

    def on_train_step_end(self,state,unit):
        step=unit.train_progress.num_steps_completed
        if step<=5 or step%10==0:
            write_json(Path(self.checkpoint_dir).parent/'progress.json',
                       {'step':step,'epoch':unit.train_progress.num_epochs_completed,
                        'step_in_epoch':unit.train_progress.num_steps_completed_in_epoch,
                        'loss':unit.last_loss,'lr':[g['lr'] for g in unit.optimizer.param_groups],
                        'updated_unix':time.time(),'pid':os.getpid()})

    def on_eval_end(self,state,unit):
        metrics=unit.eval_unit.running_metrics['energy']
        vals=list(metrics.values());total=sum(float(x['mae'].total) for x in vals)
        count=sum(int(x['mae'].numel) for x in vals)
        mae=total/count
        if not math.isfinite(mae):raise FloatingPointError('Non-finite validation MAE')
        run=Path(self.checkpoint_dir).parent; step=unit.train_progress.num_steps_completed
        record={'step':step,'epoch':unit.train_progress.num_epochs_completed,'energy_mae_eV':mae,'n':count,'time':time.time()}
        with (run/'validation.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
        best_path=run/'best.json'
        old=json.loads(best_path.read_text()) if best_path.exists() else None
        if old is None or mae<old['energy_mae_eV']:
            dest=run/'best'/f'step_{step}'
            if not (dest/'COMPLETE').exists():self.save_callback(str(dest))
            record['checkpoint']=str(dest);write_json(best_path,record)
            if old and old['checkpoint']!=str(dest):shutil.rmtree(old['checkpoint'])
            selected=run.parent/'selected_checkpoint.json'
            previous=json.loads(selected.read_text()) if selected.exists() else None
            if previous is None or mae<previous['energy_mae_eV']:
                write_json(selected,record)

    def on_train_end(self,state,unit):
        dest=Path(self.checkpoint_dir)/'final'
        if not (dest/'COMPLETE').exists():self.save_callback(str(dest))
        write_json(Path(self.checkpoint_dir).parent/'FINISHED.json',
                   {'progress':unit.train_progress.state_dict(),'checkpoint':str(dest),'time':time.time()})

