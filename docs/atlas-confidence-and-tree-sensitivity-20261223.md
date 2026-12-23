# Confidence screening and tree sensitivity, 23 December 2026

## Species-tree comparisons

The 16 completed PMSF fits from the [native taxon plan](../metadata/species_taxon_pmsf_plan_20261001.json)
include 16,000 bootstrap trees. We compared eight newly fitted PMSF tree views
(four alignment/guide combinations, each represented by maximum likelihood and
consensus), eight pruned concatenated references and six coalescent trees per
taxon set. The 140 comparisons per set comprise the 28 pairs among the new
views and 112 comparisons against the other methods. The [independent
audit](../metadata/native_subset_tree_comparisons_completed_20261223_v1.json)
verified 560 comparisons, including split identities, conflicts and support.
Views reuse data and are correlated.

The table counts internal splits for which one side consists exclusively
of a proper subset of the sampled fungi. It excludes the entire fungi–outgroups
split. Each row is a separate sensitivity analysis. Counts cannot be summed
across rows. A split can be missing due to an unresolved consensus.

| Exclusion | Fungi | Possible internal fungal splits | Shared by all 8 refit views | Shared by all 22 views | Also supported in every view |
| --- | ---: | ---: | ---: | ---: | ---: |
| Below 10% unambiguous residues in either alignment | 499 | 497 | 466 | 397 | 354 |
| Curated hybrids | 499 | 497 | 469 | 390 | 347 |
| Hybrids and uncertain labels | 478 | 476 | 440 | 373 | 328 |
| Sparse boundary taxon | 500 | 498 | 471 | 398 | 354 |

The last column uses the existing support rules for each tree. Refit ML
requires SH-aLRT ≥80% and empirical ultrafast bootstrap ≥95%. Consensus and
projected references require empirical ultrafast bootstrap ≥95%. Coalescent
trees require local posterior ≥0.95. The strict intersection is a sensitivity
set. Retain alternative topologies and the full panel for subsequent analyses.
The fungal boundary was present in 84/88 views. The four exceptions involve
the projected profile/profile ML and consensus views in the two hybrid
exclusions. No rates, divergence times or causal effects follow from these counts.

Reproduce from the project root with the original data, Git history and user
systemd session. Each comparison stage uses 2 CPUs, 16 GiB RAM and no swap.
The runner extracts the exact pinned historical journal helper from Git commit
`1931c56e` into an isolated replay directory. All other scripts are linked from
the current checkout. The local collection receipt is
`metadata/species_taxon_pmsf_resume_collection_completed_20261021_v1.json`. The runner's
`--resume` option skips stages with existing receipts. Audit the failed stage
before reusing any paths from an interrupted run.

```bash
python3 scripts/run_native_tree_sensitivity_20261223.py
python3 scripts/summarize_fungal_splits_v1.py
```

The branch table is `results/phylogeny/fungal-split-stability-20261223-v1/splits.tsv`.
Match by taxon set and fungal side, never by row number.

## PAE and coordinate quality control

The December audit works on a fresh copy of the 2,905,096-model AFDB
recovery ledger. It inherits previously verified states and independently
checks identity, receipt, gzip, decompressed JSON and all matrix entries for
6,933 direct successes and 26,612 paced successes. Only an explicit failure
can be replaced. The 145 earlier retry successes are already in the base
ledger. Full atlas screening also includes the original 30,637 AFDB and
25,322 ESMFold matrices. The 2,961,055 total counts source predictions.
Coverage of representative proteins has a different denominator.

The [audit](../metadata/full_atlas_pae_final_readback_20261223_v1.json)
verified all 33,545 retried matrices and their 4,205,330,588 entries. The
[recovery history](../metadata/full_atlas_pae_final_lineage_20261223_v1.json)
records zero unresolved failures. Joint confidence screening began on 23 December.

To reproduce, run the following stages in order from the repository root with
the source data in place and no previous outputs for these stages. The actual
systemd jobs use four CPU equivalents per stage, a 16 GiB memory cap, zero
swap, one BLAS thread and no GPUs. The ledger copy is about 3 GiB. We expect
less than 10 GiB of new summaries and temporary files. Full QC scans about
661 billion directional entries, with an initial estimate of 6–48 hours
depending on I/O and decoding speed. No external retrieval or paid resources
are needed. Stop admitting new shards below 100 GiB free.

```bash
python3 tests/test_atlas_confidence_v1.py
systemd-run --user --wait --unit=fungal-pae-final-readback-20261223-v1 \
  --working-directory="$PWD" -p CPUQuota=400% -p MemoryMax=16G -p MemorySwapMax=0 \
  -p Nice=10 --setenv=OPENBLAS_NUM_THREADS=1 --setenv=OMP_NUM_THREADS=1 \
  "$(command -v python3)" -u scripts/close_atlas_pae_retries_v1.py --workers 4
systemd-run --user --unit=fungal-atlas-confidence-20261223-v1 \
  --working-directory="$PWD" -p CPUQuota=400% -p MemoryMax=16G -p MemorySwapMax=0 \
  -p Nice=10 --setenv=OPENBLAS_NUM_THREADS=1 --setenv=OMP_NUM_THREADS=1 \
  "$(command -v python3)" -u scripts/atlas_confidence_v1.py --workers 4
python3 scripts/report_live_pipeline_status_v1.py
```

The QC stage checks original receipt digests and source profiles, records
predictor/configuration identity and exports one row per model. It reports
Cα radius of gyration in Å, mean directional PAE including the diagonal,
pLDDT counts at 50/70/90, and off-diagonal directional pair counts at PAE
≤5/10/20 Å, both overall and with both residues at pLDDT ≥70. The latter
denominator is k(k−1) for k eligible residues. Zero denominators indicate
unavailable fractions. These descriptive thresholds do not exclude models
or establish domain boundaries. Radius of gyration is sensitive to flexible
tails and domain placement. Keep it separate from within-domain distances.

The output under `results/structures/full-atlas-confidence-20261223-v1`
uses 1,481 resumable shards. Restart the same QC command to reuse
checksum-matched outputs. The final producer receipt requires a complete
census. After the first shard completes, run
`python3 scripts/check_atlas_confidence_shards_v1.py` to check every published
shard against the original profile rows, checksums, pair counts and denominators.
Add `--require-complete` once the final receipt exists. Independent recalculation
from the matrices and predictor calibration remain separate.

## Next analyses

1. Check coverage and missingness by taxon, length, family and predictor.
   Compare matched predictions and experimental structures. Flag uncertain
   inter-domain orientations separately from within-domain confidence.
2. Within reconciled gene families, compare aligned protein and domain
   structures using direct geometry and contacts. Benchmark 3Di estimates
   against these measures and retain coverage and mapping uncertainty.
3. Estimate amino-acid and structural change on matched gene-tree branches,
   map supported branches to the species-tree alternatives and quantify
   discordance. Without validated dates, report relative divergence.
4. Test excess structural change conditional on sequence divergence with
   family effects, shared ancestry, coverage, predictor and branch-duration
   controls. Use simulations, sensitivity analyses and multiple-testing
   control before naming accelerated clades. Add repeat covariates later.
