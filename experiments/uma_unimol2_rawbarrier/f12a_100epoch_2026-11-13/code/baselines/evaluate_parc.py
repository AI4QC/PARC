"""Evaluate validation-selected final PARC EMA checkpoint, only after queue gate."""
import argparse
import copy
import csv
import hashlib
import json
import os
from pathlib import Path
import time

ROOT = Path(__file__).resolve().parents[1]
EV_PER_KCAL = 0.0433641153087705


def write_json(path, obj):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(obj, indent=2))
    temp.replace(path)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', required=True)
    a = p.parse_args()
    out = ROOT/'baselines/evaluation/parc'/a.run
    out.mkdir(parents=True, exist_ok=True)
    if (out/'COMPLETE.json').exists():
        print('Already complete', out); return
    started = time.time()
    import numpy as np
    import torch
    import hydra
    from omegaconf import OmegaConf
    from fairchem.core.units.mlip_unit.mlip_unit import convert_train_checkpoint_to_inference_checkpoint, mt_collater_adapter
    from fairchem.core.units.mlip_unit.utils import load_inference_model
    torch.set_num_threads(2)
    torch.manual_seed(0)
    selection = json.loads((ROOT/'runs'/a.run/'selected_barrier_checkpoint.json').read_text())
    source = Path(selection['best_checkpoint'])
    phase = source.parent.parent
    state = json.loads((source/'state.json').read_text())
    assert (source/'COMPLETE').exists()
    active_phase = json.loads((ROOT/'records/active_training_policy.json').read_text())['phase']
    assert (ROOT/'runs'/a.run/active_phase/'FINISHED.json').exists(), 'Training must finish before final evaluation'
    config_path = phase/'canonical_config.yaml'
    config = OmegaConf.load(config_path)
    checkpoint = out/'inference_ema.pt'
    if not checkpoint.exists():
        print('Exporting', source, flush=True)
        temp = out/'export.tmp.pt'
        convert_train_checkpoint_to_inference_checkpoint(str(source), str(temp))
        temp.replace(checkpoint)
    print('Loading EMA model', flush=True)
    model, ckpt = load_inference_model(str(checkpoint), use_ema=True)
    model = model.to('cuda').eval()
    tasks = [hydra.utils.instantiate(c) for c in ckpt.tasks_config]
    task = next(t for t in tasks if t.name == 'energy')
    task.normalizer.to('cuda')
    task.element_references.to('cuda')
    collate = mt_collater_adapter(tasks)
    del ckpt
    manifest_path = ROOT/'datasets'/a.run/'manifest.csv'
    manifest = list(csv.DictReader(manifest_path.open()))
    print('Selected barrier checkpoint', source, flush=True)
    summaries = {}
    for split in ['val', 'test']:
        rows = [r for r in manifest if r['split'] == split]
        assert rows and len({r['Mol'] for r in rows}) == len(rows)
        ds_config = copy.deepcopy(config.runner.eval_dataloader.dataset)
        ds_config.dataset_configs.omol.splits = {split: {'src': str(ROOT/'datasets'/a.run/split)}}
        dataset = hydra.utils.instantiate(ds_config)
        assert len(dataset) == len(rows), (split, len(dataset), len(rows))
        # Fairchem create_dataset permutes even validation/test by default.
        # Use its explicit Subset indices, never assume database iteration order.
        assert len(dataset.datasets) == 1
        order = [int(i) for i in dataset.datasets[0].indices]
        assert sorted(order) == list(range(len(rows)))
        rows = [rows[i] for i in order]
        loader = torch.utils.data.DataLoader(dataset, batch_size=16, shuffle=False, num_workers=0, collate_fn=collate)
        done = 0
        predictions, labels, atomic_counts = [], [], []
        for batch in loader:
            batch = batch.to('cuda')
            n = batch.natoms.numel()
            expected = torch.tensor([float(r['energy_ev']) for r in rows[done:done+n]], device='cuda', dtype=batch.energy.dtype)
            assert torch.equal(batch.energy.reshape(-1), expected), f'Manifest order mismatch at {done}'
            assert torch.all(batch.spin == 0) and torch.all(batch.charge == 0)
            with torch.enable_grad():
                result = model(batch)
                pred = task.normalizer.denorm(result[task.name][task.property])
                pred = task.element_references.undo_refs(batch, pred)
            assert torch.isfinite(pred).all()
            predictions.extend(pred.detach().cpu().reshape(-1).tolist())
            labels.extend(batch.energy.detach().cpu().reshape(-1).tolist())
            atomic_counts.extend(batch.natoms.cpu().tolist())
            del pred, result, batch
            done += n
            if done % 256 == 0 or done == len(rows):
                progress = {'run': a.run, 'split': split, 'done': done, 'total': len(rows), 'elapsed_s': time.time()-started, 'updated_unix': time.time()}
                write_json(out/'progress.json', progress)
                print(json.dumps(progress), flush=True)
        pred = np.asarray(predictions, dtype=np.float64)
        target = np.asarray([float(r['energy_ev']) for r in rows])
        summaries[split] = {'n_structures': len(rows), 'energy_mae_ev_manifest64': float(np.abs(pred-target).mean()), 'energy_mae_ev_training_target': float(np.abs(pred-np.asarray(labels)).mean())}
        with (out/f'{split}_structures.csv').open('w') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0])+['pred_energy_ev', 'training_target_ev', 'natoms'])
            writer.writeheader()
            writer.writerows(dict(r, pred_energy_ev=e, training_target_ev=y, natoms=n) for r,e,y,n in zip(rows,predictions,labels,atomic_counts))
        reactions = {}
        for row, energy in zip(rows, predictions):
            reactions.setdefault(row['reaction'], []).append((row,energy/EV_PER_KCAL))
        barriers = []
        for reaction, members in sorted(reactions.items()):
            reactants = [(r,e) for r,e in members if r['type']=='R']
            transitions = [(r,e) for r,e in members if r['type']=='TS']
            products = [(r,e) for r,e in members if r['type']=='P']
            assert len(reactants)==len(transitions)==1 and len(products)>0, reaction
            rr, pr = reactants[0]; rt, pt = transitions[0]
            ref_r, ref_t = float(rr['ref_kcal_mol']), float(rt['ref_kcal_mol'])
            ref_p = sum(float(r['ref_kcal_mol']) for r,e in products)
            pred_p = sum(e for r,e in products)
            barriers.append({'reaction':reaction,'n_products':len(products), 'ref_R':ref_r,'pred_R':pr,'ref_TS':ref_t,'pred_TS':pt,'ref_P_sum':ref_p,'pred_P_sum':pred_p,'ref_forward':ref_t-ref_r,'pred_forward':pt-pr,'ref_backward':ref_t-ref_p,'pred_backward':pt-pred_p})
        with (out/f'{split}_barriers.csv').open('w') as f:
            writer=csv.DictWriter(f, fieldnames=list(barriers[0]));writer.writeheader();writer.writerows(barriers)
        summaries[split]['n_reactions'] = len(barriers)
        for direction in ['forward','backward']:
            errors=np.asarray([r[f'pred_{direction}']-r[f'ref_{direction}'] for r in barriers])
            summaries[split][direction+'_mae_kcal_mol'] = float(np.abs(errors).mean())
        if split=='val':
            score=(summaries[split]['forward_mae_kcal_mol']+summaries[split]['backward_mae_kcal_mol'])/2
            expected=float(selection['policy']['best_score'])
            summaries[split]['selected_barrier_mae']=expected
            summaries[split]['reproduction_difference']=abs(score-expected)
            assert abs(score-expected)<1e-4, (score,expected)
        write_json(out/'metrics.json', summaries)
    write_json(out/'COMPLETE.json', {'run':a.run,'source_checkpoint':str(source),'checkpoint_state':state,'ema':True,'config_sha256':hashlib.sha256(config_path.read_bytes()).hexdigest(),'manifest_sha256':hashlib.sha256(manifest_path.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'torch':torch.__version__,'charge':0,'spin':0,'reference':'F12a','epochs':state['progress']['num_epochs_completed'],'selection':selection,'ev_per_kcal_mol':EV_PER_KCAL,'started_unix':started,'finished_unix':time.time(),'metrics':summaries})
    print(json.dumps(summaries, indent=2), flush=True)


if __name__=='__main__':
    main()
