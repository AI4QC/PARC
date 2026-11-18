"""Single-point timing only. Same structures/GPU as PARC; no geometry/frequency costs."""
from pathlib import Path
import json,time,hashlib,platform
import numpy as np
import pyscf,gpu4pyscf,cupy
from pyscf import gto,lib
from gpu4pyscf.dft import rks
BASE=Path(__file__).resolve().parents[1]
SRC=Path(str(Path(__file__).resolve().parents[1]/'inputs'))
lib.num_threads(2)
rows=json.loads((BASE/'data/timing_structures.json').read_text())
settings=dict(xc='b3lyp',basis='6-31g(2df,p)',density_fit=True,grid_level=3,conv_tol=1e-9,spin=0,charge=0,threads=2)
results=[]
for rep in range(3):
 for s in rows:
  xyz=SRC/s['file']; assert hashlib.sha256(xyz.read_bytes()).hexdigest()==s['sha256']
  cupy.cuda.runtime.deviceSynchronize();start=time.perf_counter()
  mol=gto.M(atom='\n'.join(xyz.read_text().splitlines()[2:]),basis=settings['basis'],spin=0,charge=0,unit='Angstrom',verbose=0)
  mf=rks.RKS(mol,xc='b3lyp').density_fit();mf.grids.level=3;mf.conv_tol=1e-9;mf.max_cycle=150
  energy=float(mf.kernel());cupy.cuda.runtime.deviceSynchronize();elapsed=time.perf_counter()-start
  assert mf.converged and np.isfinite(energy)
  results.append(dict(name=s['name'],rep=rep,seconds=elapsed,energy_hartree=energy,n_atoms=mol.natm,n_basis=mol.nao_nr(),converged=bool(mf.converged)))
  print(s['name'],rep,round(elapsed,3),flush=True)
  (BASE/'results/dft_timing.json').write_text(json.dumps(dict(settings=settings,software={'pyscf':pyscf.__version__,'gpu4pyscf':gpu4pyscf.__version__},host=platform.node(),gpu=cupy.cuda.runtime.getDeviceProperties(0)['name'].decode(),rows=results),indent=2))
  del mf,mol;cupy.get_default_memory_pool().free_all_blocks()
print('DFT_TIMING_COMPLETE',flush=True)
