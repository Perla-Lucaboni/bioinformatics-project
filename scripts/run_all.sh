#!/usr/bin/env bash
# Pipeline analisi 01-12 (fetch, allineamento, HMM, metriche, figure).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
if [[ ! -d .venv ]]; then
  echo "Esegui prima: bash scripts/00_setup_venv.sh" >&2
  exit 1
fi
# shellcheck disable=SC1091
source .venv/bin/activate
export PATH="/usr/local/bin:/opt/homebrew/bin:$PATH"

python scripts/01_fetch_training.py
python scripts/02_cluster_mmseqs.py
python scripts/03_align_pdbefold.py --fetch-pdbefold || true
python scripts/03_align_pdbefold.py
python scripts/04_hmm_build_and_selfcheck.py
python scripts/05_fetch_validation.py
python scripts/06_remove_leakage.py
python scripts/07_hmmsearch_and_metrics.py
python scripts/08_list_fn_fp.py
python scripts/09_pfam_benchmark.py
python scripts/10_collect_software_versions.py
python scripts/11_make_hmm_logo.py
python scripts/12_plot_figures.py

echo "OK: pipeline completata."
