#!/usr/bin/env bash
set -euo pipefail
bundle_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$bundle_dir/env.sh"
exec python3 "$bundle_dir/workflow.py" submit "$@"
