#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
export MPLBACKEND=Agg
export PYTHONUTF8=1
if [[ -x .venv/bin/python ]]; then
  exec .venv/bin/python run_all.py
fi
exec python3 run_all.py
