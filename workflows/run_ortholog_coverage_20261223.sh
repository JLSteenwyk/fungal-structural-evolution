#!/usr/bin/env bash
# Reproduce from the project checkout with all original input archives mounted.
set -euo pipefail

project="$(pwd -P)"
python_bin="$(command -v python3)"
if [[ ! -f scripts/index_ortholog_structures_v1.py ]]; then
    echo "Run from the project root" >&2
    exit 1
fi
root="$(mktemp --directory "$project/results/orthology/coverage-replay.XXXXXXXX")"
echo "Fresh output workspace is $root"
mkdir -p "$root/metadata" "$root/results/orthology"
ln -s "$project/scripts" "$root/scripts"
for input in phylogeny structures gene_representatives; do
    ln -s "$project/results/$input" "$root/results/$input"
done
for input in expanded-reconciliation-execution-20260923-v3 guide-discovery-merge-v1 \
    expanded-reconciliation-inputs-complete-v2 ortholog-pair-reciprocity-{profile,mafft}-20260926-v1 \
    grouped-ortholog-identities-{profile,mafft}-20260926-v2; do
    ln -s "$project/results/orthology/$input" "$root/results/orthology/$input"
done
for input in "$project"/metadata/{ortholog_pair_guide_overlap_completed_20260926,orthology_input_receipt,\
gene_representatives_receipt,guide_discovery_merge_completed_readback,full_prediction_atlas_union_completed_20261005_v1,\
full_atlas_cluster_identity_map_20261007_v1,full_atlas_cluster_identity_map_readback_20261007_v1,\
structural_marker_tree_projection_completed_20261003_v1,expanded_resolved_tree_completed_receipt_20260923,\
expanded_resolved_tree_{profile,mafft}_completed_readback_20260923}.json "$project/metadata/orthology_input_manifest.tsv"; do
    test -f "$input"
    ln -s "$input" "$root/metadata/"
done

run_orthology_coverage_stage() {
    systemd-run --user --wait --collect --working-directory="$root" \
        --property=CPUQuota=200% --property=MemoryMax=16G --property=MemorySwapMax=0 \
        --property=Nice=10 --setenv=OPENBLAS_NUM_THREADS=1 --setenv=OMP_NUM_THREADS=1 \
        "$python_bin" -u "scripts/$1.py"
}

"$python_bin" tests/test_ortholog_structure_coverage_v1.py
run_orthology_coverage_stage index_ortholog_structures_v1
run_orthology_coverage_stage readback_ortholog_structure_index_v1
run_orthology_coverage_stage count_ortholog_structure_pairs_v1
run_orthology_coverage_stage ortholog_family_coverage_v1
run_orthology_coverage_stage project_ortholog_structures_v1
run_orthology_coverage_stage reconcile_ortholog_panels_v1
run_orthology_coverage_stage publish_ortholog_coverage_v1
run_orthology_coverage_stage ortholog_local_reconciliation_v1
run_orthology_coverage_stage check_local_branch_table_v1
