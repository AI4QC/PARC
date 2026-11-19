"""Predetermined SMD benzene differential-solvation check, no experimental fitting."""
from pathlib import Path
import json,hashlib,time
import numpy as np
import pyscf,gpu4pyscf,cupy
from pyscf import gto,lib
from gpu4pyscf.dft import rks
from gpu4pyscf.solvent import smd
lib.num_threads(2)
B=Path(__file__).resolve().parents[1];S=Path(str(Path(__file__).resolve().parents[1]/'inputs'))
rows=json.loads((B/'data/timing_structures.json').read_text());out=[]
for grid in [3,5]:
 for r in rows:
  if int(r['reaction']) not in [9] or r['role']!='TS':continue
  xyz=S/r['file'];assert hashlib.sha256(xyz.read_bytes()).hexdigest()==r['sha256']
  mol=gto.M(atom='\n'.join(xyz.read_text().splitlines()[2:]),basis='6-31g(2df,p)',spin=0,charge=0,verbose=4,output=str(B/'results'/f"{r['name']}_solvation_grid{grid}.log"))
  energies={}
  for solvent in ['gas','benzene']:
   mf=rks.RKS(mol,xc='b3lypg').density_fit();mf.grids.level=grid;mf.conv_tol=1e-10;mf.max_cycle=200
   if solvent=='benzene':
    mf=mf.SMD();mf.with_solvent.solvent='benzene'
   start=time.perf_counter();e=float(mf.kernel());assert mf.converged and np.isfinite(e)
   energies[solvent]=e
   out.append(dict(name=r['name'],reaction=int(r['reaction']),path=int(r['path']),grid_level=grid,solvent=solvent,energy_hartree=e,converged=bool(mf.converged),seconds=time.perf_counter()-start))
   (B/'results/solvation_sensitivity.json').write_text(json.dumps(dict(settings={'xc':'b3lypg','basis':'6-31g(2df,p)','density_fit':True,'conv_tol':1e-10,'SMD_solvent':'benzene','geometry':'fixed published gas TS','pyscf':pyscf.__version__,'gpu4pyscf':gpu4pyscf.__version__},rows=out),indent=2))
   print(grid,r['name'],solvent,e,flush=True)
  print('DG_SOLV_KCAL',grid,r['name'],(energies['benzene']-energies['gas'])*627.5094740631,flush=True)
print('SOLVATION_COMPLETE',flush=True)
