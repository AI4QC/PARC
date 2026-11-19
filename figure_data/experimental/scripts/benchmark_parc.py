"""Frozen PARC random and predetermined held-out checkpoint inference."""
from pathlib import Path
import csv,hashlib,io,json,time,copy,zipfile,argparse
import numpy as np
import torch,hydra
from omegaconf import OmegaConf
from ase.io import read
from ase.db import connect
from ase.calculators.singlepoint import SinglePointCalculator
from fairchem.core.units.mlip_unit.mlip_unit import mt_collater_adapter
from fairchem.core.units.mlip_unit.utils import load_inference_model
ROOT=Path('<EXPERIMENT_ROOT>')
BENCH=Path(__file__).resolve().parents[1]
BASE=Path(str(Path(__file__).resolve().parents[1]/'inputs'))
load_start=time.perf_counter()
parser=argparse.ArgumentParser();parser.add_argument('--run',default='random');args=parser.parse_args();assert args.run in ['random','fold1','fold2','fold3','fold4','fold5']
OUT=BASE/'results'/'parc'/args.run;OUT.mkdir(parents=True,exist_ok=True)
torch.set_num_threads(2);torch.manual_seed(0)
manifest=json.loads((BASE/'data/calculation_manifest.json').read_text());atoms=[];names=[]
for r in manifest['structures']:
 if args.run!='random' and args.run not in r['inference_runs']:continue
 p=BASE/r['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'];atoms.append(read(p));names.append(r['name'])
assert atoms,'No selected structures'
controls=list(csv.DictReader((ROOT/'baselines/evaluation/parc'/args.run/'test_structures.csv').open()))[:8]
with zipfile.ZipFile(ROOT/'source/data/geometries/RDB7_xyz.zip') as z:
 for r in controls:
  p='RDB7_xyz/'+r['xyz_path'].split('/RDB7_xyz/',1)[1]
  atoms.append(read(io.StringIO(z.read(p).decode()),format='xyz'));names.append('control_'+r['Mol'])
manifest_sha=hashlib.sha256((BASE/'data/calculation_manifest.json').read_bytes()).hexdigest()
dest=BASE/'data'/('inference_'+args.run+'_'+manifest_sha[:12]);dest.mkdir(exist_ok=True)
dbpath=dest/'data.0000.aselmdb'
if not dbpath.exists():
 with connect(str(dbpath)) as db:
  for name,atom in zip(names,atoms):
   atom.pbc=False;atom.calc=SinglePointCalculator(atom,energy=0.,forces=np.zeros((len(atom),3)));db.write(atom,data={'name':name})
 np.savez_compressed(dest/'metadata.npz',natoms=[len(a) for a in atoms])
ckpt=ROOT/'baselines/evaluation/parc'/args.run/'inference_ema.pt'
with ckpt.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
selection=json.loads((ROOT/'runs'/args.run/'selected_barrier_checkpoint.json').read_text())
config=OmegaConf.load(Path(selection['best_checkpoint']).parent.parent/'canonical_config.yaml')
model,checkpoint=load_inference_model(str(ckpt),use_ema=True);model=model.to('cuda').eval()
tasks=[hydra.utils.instantiate(c) for c in checkpoint.tasks_config];task=next(t for t in tasks if t.name=='energy')
task.normalizer.to('cuda');task.element_references.to('cuda')
cfg=copy.deepcopy(config.runner.eval_dataloader.dataset);cfg.dataset_configs.omol.splits={'test':{'src':str(dest)}}
ds=hydra.utils.instantiate(cfg);order=[int(i) for i in ds.datasets[0].indices];assert sorted(order)==list(range(len(atoms)))
loader=torch.utils.data.DataLoader(ds,batch_size=8,shuffle=False,num_workers=0,collate_fn=mt_collater_adapter(tasks))

load_seconds=time.perf_counter()-load_start
timing_names={r['name'] for r in json.loads((BENCH/'data/timing_structures.json').read_text())}
indices=[j for j,k in enumerate(order) if names[k] in timing_names]
subset=torch.utils.data.Subset(ds,indices)
bench_names=[names[order[j]] for j in indices]
results=[]
for batch_size in [1,8]:
 loader=torch.utils.data.DataLoader(subset,batch_size=batch_size,shuffle=False,num_workers=0,collate_fn=mt_collater_adapter(tasks))
 for rep in range(4):
  torch.cuda.synchronize();start=time.perf_counter();predictions=[]
  for batch in loader:
   batch=batch.to('cuda')
   with torch.enable_grad():
    raw=model(batch);pred=task.element_references.undo_refs(batch,task.normalizer.denorm(raw[task.name][task.property]))
   predictions.extend(pred.detach().cpu().reshape(-1).tolist())
  torch.cuda.synchronize();elapsed=time.perf_counter()-start
  results.append(dict(batch_size=batch_size,rep=rep,seconds=elapsed,n_structures=len(predictions),energies_ev=predictions))
  print('PARC',batch_size,rep,elapsed,flush=True)
(BENCH/'results/parc_timing.json').write_text(json.dumps(dict(load_seconds=load_seconds,checkpoint_sha256=sha,torch=torch.__version__,gpu=torch.cuda.get_device_name(),names=bench_names,rows=results,notes='rep0 warmup per batch size; includes collation, transfers, energy denormalization, host copy; energy+model forward outputs'),indent=2))
print('PARC_TIMING_COMPLETE',flush=True)
