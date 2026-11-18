#!/usr/bin/env bash
set -euo pipefail
baseline_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(dirname -- "$baseline_dir")"
# Separate site-packages; inherit the working CUDA torch build read-only.
"$project_dir/env/bin/python" -m venv "$baseline_dir/env"
base_site="$("$project_dir/env/bin/python" -c 'import site;print(site.getsitepackages()[0])')"
new_site="$("$baseline_dir/env/bin/python" -c 'import site;print(site.getsitepackages()[0])')"
printf '%s\n' "$base_site" > "$new_site/parc_parent_readonly.pth"
"$baseline_dir/env/bin/python" -m pip install --find-links "$baseline_dir/wheels" 'numpy==1.26.4' 'rdkit==2022.9.5' 'ml_collections==1.1.0' 'tensorboardX==2.6.4' 'numba==0.61.2' 'tokenizers==0.22.1' 'scikit-learn==1.6.1'
CUDA_VISIBLE_DEVICES='' "$baseline_dir/env/bin/python" "$baseline_dir/unimol.py" preflight --device cpu
"$baseline_dir/env/bin/python" -m pip freeze > "$baseline_dir/records/environment.lock.txt"
