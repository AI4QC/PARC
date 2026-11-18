#!/usr/bin/env bash
set -euo pipefail
TASK_ROOT=<EXPERIMENT_ROOT>
cd "$TASK_ROOT"
<CONDA_ROOT>/envs/cgtnet/bin/python -m venv "$TASK_ROOT/env"
"$TASK_ROOT/env/bin/python" -m pip install --no-index --no-deps "$TASK_ROOT"/wheelhouse/*.whl
"$TASK_ROOT/env/bin/python" -m pip install --timeout 90 --retries 5 \
  --index-url https://pypi.tuna.tsinghua.edu.cn/simple --find-links "$TASK_ROOT/wheelhouse" \
  'fairchem-core==2.10.0' 'pandas>=2.2,<3' 'pyarrow' 'psutil'
"$TASK_ROOT/env/bin/python" -m pip freeze > "$TASK_ROOT/records/environment.lock.txt"
"$TASK_ROOT/env/bin/python" - <<'PY'
import json,torch,platform,importlib.metadata
from pathlib import Path
assert torch.cuda.is_available()
x=torch.randn(128,128,device='cuda',requires_grad=True)
(x@x).square().mean().backward()
assert torch.isfinite(x.grad).all()
r={'python':platform.python_version(),'torch':torch.__version__,'cuda':torch.version.cuda,
   'fairchem-core':importlib.metadata.version('fairchem-core'),
   'gpu_count':torch.cuda.device_count(),'gpu':torch.cuda.get_device_name(0),
   'gpu_arch':torch.cuda.get_device_capability(0),'cuda_backward':'passed'}
Path('<EXPERIMENT_ROOT>/records/environment_verification.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps(r,indent=2))
PY
