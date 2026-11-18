"""EMA barrier validation, best checkpoints and durable early stopping."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import time
import torch
from barrier_policy import EarlyStopping,barrier_statistics
from parc_runtime import Checkpoints,write_json


def evaluate_validation_barriers(unit,state,manifest_path):
    manifest_path=Path(manifest_path)
    rows=[r for r in csv.DictReader(manifest_path.open()) if r['split'] in ('val','valid')]
    dataset=state.eval_state.dataloader.dataset
    assert len(dataset.datasets)==1 and len(dataset)==len(rows)
    order=[int(i) for i in dataset.datasets[0].indices]
    assert sorted(order)==list(range(len(rows)))
    rows=[rows[i] for i in order]
    loader=torch.utils.data.DataLoader(dataset,batch_size=16,shuffle=False,num_workers=0,collate_fn=state.eval_state.dataloader.collate_fn,generator=torch.Generator().manual_seed(0))
    model=unit.eval_unit.model
    assert unit.ema_model is not None and model is unit.ema_model
    task=next(t for t in unit.tasks if t.name=='energy')
    device=next(model.parameters()).device
    previous_mode=model.training;model.eval()
    predictions=[];targets=[];done=0
    try:
        with torch.random.fork_rng(devices=[device.index]):
            for batch in loader:
                batch=batch.to(device);n=batch.natoms.numel()
                expected=torch.tensor([float(r['energy_ev']) for r in rows[done:done+n]],device=device,dtype=batch.energy.dtype)
                assert torch.equal(batch.energy.reshape(-1),expected), f'Prediction order mismatch at {done}'
                assert torch.all(batch.charge==0) and torch.all(batch.spin==0)
                with torch.enable_grad():
                    result=model(batch)
                    pred=task.normalizer.denorm(result[task.name][task.property])
                    pred=task.element_references.undo_refs(batch,pred)
                assert torch.isfinite(pred).all()
                predictions.extend(pred.detach().cpu().reshape(-1).tolist());targets.extend(batch.energy.cpu().reshape(-1).tolist())
                done+=n
                del batch,pred,result
    finally:model.train(previous_mode)
    assert done==len(rows)
    stats,barriers=barrier_statistics(rows,predictions)
    stats['energy_mae_eV_training_target']=sum(abs(p-y) for p,y in zip(predictions,targets))/len(rows)
    stats['manifest_sha256']=hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    return stats,barriers


class BarrierCheckpoints(Checkpoints):
    def __init__(self,checkpoint_every_n_steps,max_saved_checkpoints,manifest_path,baseline_metrics_path,baseline_checkpoint,patience=20,min_delta=.001):
        super().__init__(checkpoint_every_n_steps,max_saved_checkpoints)
        self.manifest_path=Path(manifest_path)
        self.baseline_metrics_path=Path(baseline_metrics_path)
        self.baseline_checkpoint=Path(baseline_checkpoint)
        self.patience=patience;self.min_delta=min_delta;self.policy=None

    def on_train_start(self,state,unit):
        saved=getattr(unit,'barrier_early_stopping',None)
        if saved:
            self.policy=EarlyStopping.from_dict(saved['policy'])
            assert self.policy.state['patience']==self.patience and self.policy.state['min_delta']==self.min_delta
            assert (Path(saved['best_checkpoint'])/'COMPLETE').exists()
        else:
            self.policy=EarlyStopping(self.patience,self.min_delta)
            base=json.loads(self.baseline_metrics_path.read_text())['val']
            score=(base['forward_mae_kcal_mol']+base['backward_mae_kcal_mol'])/2
            checkpoint=json.loads((self.baseline_checkpoint/'state.json').read_text())
            assert (self.baseline_checkpoint/'COMPLETE').exists()
            epoch=checkpoint['progress']['num_epochs_completed']
            self.policy.observe(score,epoch)
            unit.barrier_early_stopping={'policy':self.policy.to_dict(),'best_checkpoint':str(self.baseline_checkpoint),'monitor':'mean_forward_backward_barrier_mae_kcal_mol','baseline_metrics':base}
        # Score the resumed weights once before further optimization.
        self._validate(state,unit,official_energy_mae=None,event='resume_validation')

    def on_eval_end(self,state,unit):
        super().on_eval_end(state,unit)
        vals=list(unit.eval_unit.running_metrics['energy'].values())
        mae=sum(float(v['mae'].total) for v in vals)/sum(int(v['mae'].numel) for v in vals)
        self._validate(state,unit,official_energy_mae=mae,event='epoch_validation')

    def _validate(self,state,unit,official_energy_mae,event):
        phase=Path(self.checkpoint_dir).parent
        epoch=unit.train_progress.num_epochs_completed+unit.train_progress.num_steps_completed_in_epoch/len(state.train_state.dataloader)
        step=unit.train_progress.num_steps_completed
        stats,preds=evaluate_validation_barriers(unit,state,self.manifest_path)
        if official_energy_mae is not None:
            stats['official_energy_mae_eV']=official_energy_mae
            stats['official_reproduction_difference_eV']=abs(stats['energy_mae_eV_training_target']-official_energy_mae)
            assert stats['official_reproduction_difference_eV']<1e-5
        decision=self.policy.observe(stats['mean_barrier_mae_kcal_mol'],epoch)
        previous=unit.barrier_early_stopping['best_checkpoint']
        dest=phase/'barrier_best'/f'step_{step}'
        unit.barrier_early_stopping.update(policy=self.policy.to_dict(),latest_metrics=stats,latest_epoch=epoch,latest_step=step,stop_requested=decision['stop'])
        if decision['new_best']:unit.barrier_early_stopping['best_checkpoint']=str(dest)
        record=dict(epoch=epoch,step=step,event=event,time=time.time(),**stats,**decision)
        predictions_path=phase/'barrier_predictions'/f'step_{step}.csv';predictions_path.parent.mkdir(exist_ok=True)
        with predictions_path.open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(preds[0]));w.writeheader();w.writerows(preds)
        if decision['new_best']:
            unit.barrier_early_stopping['best_predictions']=str(predictions_path)
            if not (dest/'COMPLETE').exists():self.save_callback(str(dest))
        write_json(phase/'early_stopping.json',unit.barrier_early_stopping)
        write_json(phase.parent/'selected_barrier_checkpoint.json',unit.barrier_early_stopping)
        with (phase/'barrier_validation.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
        if decision['new_best'] and previous!=str(dest) and Path(previous).parent==dest.parent:
            shutil.rmtree(previous)
        if decision['stop']:
            # Final full-state checkpoint is written by on_train_end, after an epoch boundary.
            write_json(phase/'EARLY_STOPPED.json',record)
            state.stop()
        print('BARRIER_VALIDATION '+json.dumps(record),flush=True)

    def on_train_end(self,state,unit):
        super().on_train_end(state,unit)
        phase=Path(self.checkpoint_dir).parent
        write_json(phase/'COMPLETION_REASON.json',{'reason':'early_stopping' if (phase/'EARLY_STOPPED.json').exists() else 'max_epochs_or_requested_limit','max_epochs':state.train_state.max_epochs,'progress':unit.train_progress.state_dict(),'best_checkpoint':unit.barrier_early_stopping['best_checkpoint'],'best_score_kcal_mol':unit.barrier_early_stopping['policy']['best_score']})
