#!/usr/bin/env bash
set -euo pipefail
bundle_dir=$1
task_list=$2
config_file=$3
python_executable=$4
source "$bundle_dir/env.sh"
exec "$python_executable" "$bundle_dir/workflow.py" run \
  --list "$task_list" --index "${SLURM_ARRAY_TASK_ID:?missing array task id}" \
  --config "$config_file"
