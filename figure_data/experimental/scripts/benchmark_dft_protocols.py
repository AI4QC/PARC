"""Single-point timing of the four DFT protocols of Figure 5 on the PARC timing structures.

Same 21 reactant/TS records, GPU, density fitting, grid, convergence and thread count as
benchmark_dft.py. Each protocol uses its published functional and basis. Two substitutions
are recorded in the output: the Ahlrichs TZVP basis of the BVP86 protocol is not shipped with
PySCF and is replaced by def2-TZVP, and empirical dispersion terms are not evaluated (their
cost is negligible next to the SCF). Geometry, frequency and solvent costs are excluded.
"""
from pathlib import Path
import json,time,hashlib,platform,os,sys
import numpy as np
import pyscf,gpu4pyscf,cupy
from pyscf import gto,lib
from gpu4pyscf.dft import rks
BASE=Path(__file__).resolve().parents[1]
SRC=Path(os.environ.get('PARC_TIMING_XYZ_ROOT',BASE/'inputs'))
OUT=BASE/'results/dft_timing_protocols.json'
lib.num_threads(2)
PROTOCOLS={
 'B3LYP':dict(xc='b3lyp',basis='6-31g(2df,p)',published='B3LYP/6-31G(2df,p)',substitution=None),
 'BVP86':dict(xc='b88,p86vwn',basis='def2-tzvp',published='BVP86/TZVP/DGA1',substitution='def2-TZVP with the default fitting basis replaces Ahlrichs TZVP/DGA1'),
 'wB97XD':dict(xc='HYB_GGA_XC_WB97X_D',basis='def2-tzvp',published='omegaB97X-D/def2-TZVP',substitution='dispersion term not evaluated'),
 'wB97XD3':dict(xc='HYB_GGA_XC_WB97X_D3',basis='def2-tzvp',published='omegaB97X-D3/def2-TZVP',substitution='dispersion term not evaluated'),
}
common=dict(density_fit=True,grid_level=3,conv_tol=1e-9,spin=0,charge=0,threads=2,repeats=3)
rows=json.loads((BASE/'data/timing_structures.json').read_text())
results=json.loads(OUT.read_text())['rows'] if OUT.exists() else []
done={r['method'] for r in results if r['rep']==2 and r['name']==rows[-1]['name']}
results=[r for r in results if r['method'] in done]
for method in (sys.argv[1:] or list(PROTOCOLS)):
 if method in done:continue
 p=PROTOCOLS[method]
 for rep in range(3):
  for s in rows:
   xyz=SRC/s['file'];assert hashlib.sha256(xyz.read_bytes()).hexdigest()==s['sha256']
   cupy.cuda.runtime.deviceSynchronize();start=time.perf_counter()
   mol=gto.M(atom='\n'.join(xyz.read_text().splitlines()[2:]),basis=p['basis'],spin=0,charge=0,unit='Angstrom',verbose=0)
   mf=rks.RKS(mol,xc=p['xc']).density_fit();mf.grids.level=3;mf.conv_tol=1e-9;mf.max_cycle=150
   energy=float(mf.kernel());cupy.cuda.runtime.deviceSynchronize();elapsed=time.perf_counter()-start
   assert mf.converged and np.isfinite(energy),(method,s['name'])
   results.append(dict(method=method,name=s['name'],rep=rep,seconds=elapsed,energy_hartree=energy,n_atoms=mol.natm,n_basis=int(mol.nao_nr()),converged=bool(mf.converged)))
   print(method,s['name'],rep,round(elapsed,3),flush=True)
   OUT.write_text(json.dumps(dict(common_settings=common,protocols=PROTOCOLS,software={'pyscf':pyscf.__version__,'gpu4pyscf':gpu4pyscf.__version__},host=platform.node(),gpu=cupy.cuda.runtime.getDeviceProperties(0)['name'].decode(),rows=results),indent=1))
   del mf,mol;cupy.get_default_memory_pool().free_all_blocks()
print('DFT_PROTOCOL_TIMING_COMPLETE',flush=True)
