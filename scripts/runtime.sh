#!/usr/bin/env bash
set -euo pipefail
project_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
local_venv="${MERS_VENV:-$HOME/.cache/mers-cov-phylogenomics/venv}"
export PATH="$local_venv/bin:$project_root/.venv/bin:$project_root/.runtime/bin:$PATH"
# Reuse the pinned conda tool environment without modifying the shared installation.
existing_runtime="/opt/homebrew/Caskroom/miniforge/base/envs/mers-phylogenomics-tools/bin"
if [[ -d "$existing_runtime" ]]; then
  export PATH="$PATH:$existing_runtime"
fi
export MPLCONFIGDIR="$HOME/.cache/mers-cov-phylogenomics/matplotlib"
export PYTHONPYCACHEPREFIX="$HOME/.cache/mers-cov-phylogenomics/pycache"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
cd -- "$project_root"
exec "$@"
