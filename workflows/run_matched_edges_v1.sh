#!/usr/bin/env bash
# Run from the repo root. The host's Seagate link and archived inputs are required.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 scripts/seagate_project.py
export TMPDIR="$PWD/results/seagate/structural_comparisons"
mkdir -p "$TMPDIR/matched-edges-v1/logs"
for stage in profiles coverage comparisons screen; do
    python3 -u "scripts/matched_${stage}_v1.py" 2>&1 | tee -a "$TMPDIR/matched-edges-v1/logs/$stage.log"
done
python3 -u scripts/check_matched_edges_v1.py 2>&1 | tee -a "$TMPDIR/matched-edges-v1/logs/audit.log"
python3 scripts/seagate_project.py
