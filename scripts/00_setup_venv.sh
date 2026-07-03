#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
python3 -m venv .venv
./.venv/bin/pip install -U pip wheel
./.venv/bin/pip install -r requirements.txt
echo "OK: venv pronto in $ROOT/.venv"
