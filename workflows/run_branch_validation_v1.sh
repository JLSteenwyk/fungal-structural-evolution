#!/usr/bin/env bash
# Complete the frozen matched-edges-v1 screen first. Launch from the repository root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 scripts/seagate_project.py
out="$PWD/results/seagate/structural_comparisons/branch-validation-v1"
export TMPDIR="$out/tmp"
mkdir -p "$out/logs" "$TMPDIR"
for stage in census alternate_tips tree_checks root_audit validation_fits pooled_tips small_families local_masks mask_fits validation_audit; do
    python3 -u "scripts/branch_${stage}_v1.py" 2>&1 | tee -a "$out/logs/$stage.log"
done
