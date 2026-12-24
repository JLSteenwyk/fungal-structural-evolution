# Matched protein and branch comparisons

## Results for the frozen cohort

The [run summary](../metadata/matched_edges_v1.json) links the local receipt
hashes to the [branch table](../metadata/matched_edges_branches_v1.tsv).
There are 3,019,669 modeled representatives among 5,815,847 proteins.
Fungal coverage varies sharply across taxa. Of 501 fungi, 214 have models
for less than 10% of proteins and 227 have models for at least 90%.
Among 722 representatives with both predictors there are 683 distinct
sequence hashes. Counting all repeated sequences as independent would
overstate the size of the predictor comparison.

Of 15,866 family pairs, 7,816 passed the pair filters. Spearman correlations
were 0.800 between amino acid mismatch and geometric divergence, 0.832
between 3Di and geometry and 0.893 between 3Di and contact divergence.
These describe selected protein pairs. They do not estimate branch effects.

Of 41,092 candidate family–branch matches, 36,517 were measurable and
20,653 passed the main filters. Requiring repeated observations per family
left 19,483 comparisons from 1,905 families across 332 branches. The fitted
average slope for sequence divergence was 0.0808 (family-clustered SE
0.0038). The corresponding slopes across the four geometry sensitivity
fits ranged from 0.0805 to 0.0846. Changing the gap opening cost gave a
geometry rank correlation of 0.991 across the 20,615 matches passing both
alignment screens.

The primary screen tested 127 branches and flagged five. The other 261
shared splits lack a test here. All five residuals remained positive in the
gap, AFDB, PAE, taxon coverage and contact fits. This checks direction only.
The exploratory adjusted p values were 0.0084, 0.0099, 0.0155, 0.0315
and 0.0454. Interpret them cautiously. Switching available predictions
gave a median absolute change of 0.0132 across 73 comparable quartets.
The five *branch means* were smaller (0.0017–0.0052). Single-quartet
changes and branch means are different quantities, and even the direction
of a predictor bias at the branch level needs further testing.

## Next work

Repeat the contrast calculations under alternative quartet selections,
gene-tree roots and domain masks, including local PAE checks for the
specific geometric pairs. Calibrate branch-level error with simulated
traits on the phylogeny, missingness and prediction uncertainty and
benchmark against experimental structures. Review split support across
the taxon-exclusion trees. Reserve dated rate claims for trees with
defensible branch durations. Incorporate repeat covariates separately
after the full genome annotation audit.

## Storage and resumption

This is the handoff for the 23 December 2026 Pacific run on bizon. Use Seagate
for new project data. The ignored link `results/seagate` resolves to
`/mnt/85740f55-8e9a-4214-9500-be446866627e/STRUCTURAL_GENOMICS/results`.
The drive is mounted by filesystem UUID. The repository, earlier source
archives and ongoing RepeatModeler work stay in place. Two historical
interrupted reconciliation directories now resolve to Seagate through
symlinks. Their transfer manifests are in the sibling `records` directory.
The drive must remain mounted. The archive is a relocation, not a backup.

Run from the repository root with the archived upstream inputs. An ordinary
Git checkout lacks the local data. On a fresh checkout on this same host,
if the link is absent, confirm the mount and restore just the link. Never
create a replacement directory at the mount point.

```bash
mountpoint /mnt/85740f55-8e9a-4214-9500-be446866627e
# Only if the drive is mounted and the link is absent
ln -sT /mnt/85740f55-8e9a-4214-9500-be446866627e/STRUCTURAL_GENOMICS/results results/seagate
```

Check current work, then verify or resume the run with the following commands.

```bash
python3 scripts/seagate_project.py
python3 scripts/report_live_pipeline_status_v1.py | jq '{storage,matched_edges,host_memory}'
systemctl --user list-units --all 'fungal-matched-*'
squeue -u "$USER"
OPENBLAS_NUM_THREADS=1 python3 tests/test_matched_edges_v1.py
# If no copy of the workflow is running
bash workflows/run_matched_edges_v1.sh
```

The wrapper checks completed stages before reusing them. It appends logs
under `results/seagate/structural_comparisons/matched-edges-v1/logs`.
All relative output filenames below refer to this matched-edges-v1 root.
A single stage can be run with the corresponding Python command in the
wrapper. Run `python3 scripts/check_matched_edges_v1.py` to verify the
complete result. Inspect `audit.json` and the stage receipts before use.
The status report reads markers without hashing the data.

The original run used separate user systemd units with CPUQuota=400%,
MemoryMax=32G, MemorySwapMax=0, Nice=5, single-threaded BLAS and OpenMP,
and TMPDIR under `results/seagate/structural_comparisons`. The first services
were `fungal-matched-profiles-v1`, `fungal-matched-coverage-v1`,
`fungal-matched-coverage-v1b` and `fungal-matched-comparisons-v1`.
The first coverage export stopped on a reserved SQL alias. The corrected
export reran from the complete profile cache. For historical logs use
`journalctl --user -u 'fungal-matched-*'`. The wrapper runs the same analysis
steps in the foreground. Four workers process the coordinate and comparison
stages. No GPU is used.

The remaining units were `fungal-matched-screen-v1`, `fungal-matched-audit-v1`
and `fungal-matched-audit-v1b`. The first audit found a second decimal
conversion changed seven geometry values by at most 3.4 × 10⁻²¹. Using
round-trip parsing for the fitted table restores exact equality without
changing the fit. Raw logs are under `logs/*.journal.log`. Reconstruct the
small public summary with `python3 scripts/summarize_matched_edges_v1.py`.
The public branch file is a byte-for-byte copy of `branches.tsv`.

Each stage publishes a JSON receipt with hashes, software and timestamps.
The start marker records a launch only. A receipt takes precedence over its
start marker. Final checks include the script hashes because scripts can be
developed during a run before their Git commit. Absolute script paths in
receipts bind this execution to the host checkout. For a different mount
or implementation, use a new run version, change the storage binding and
regenerate the affected stages. Do not edit prior receipts. After interruption,
profile blocks and comparison batches with matching receipts are reused.
Unfinished coverage or screen tables are regenerated. If verification fails,
identify the changed input or damaged file before making a new run. A
25 GiB minimum-free check is specific to this workflow.

## Data and units

The source is the [full cohort and orthology crosswalk](ortholog-structure-coverage-20261223.md).
The previous [model summaries](atlas-confidence-and-tree-sensitivity-20261223.md)
are checked against every coordinate profile, file checksum and model count.
The earlier producer status remains frozen. This check does not decode all
PAE matrices again. The 47 blocks under `profiles/` contain model summaries
and a compact cache of panel sequences, original Cα coordinates and pLDDT.
Cache offsets count residues in the NumPy dtype in `matched_profiles_v1.py`.

- `taxon.tsv`, `length_bin.tsv`, `profile.tsv` and `mafft.tsv` count every
  representative including missing models and singleton families. The two
  family indices are distinct. Model availability takes the union. When
  both predictors exist, the primary summaries prefer AlphaFold DB to avoid
  counting a protein twice. Confident residue fractions pool residues at
  pLDDT ≥70. Reliable pair fractions pool ordered off-diagonal pairs with
  PAE ≤10 Å among residues both at pLDDT ≥70. Mean PAE averages model means.
- `predictors.tsv` counts representative links separately per predictor.
  `paired_predictors.tsv` retains both predictions for matched representatives.
  `panel.tsv` connects native IDs, accessions, family, taxon and model IDs.
  Multiple representatives can share a model. Some source models have no
  representative in this panel.
- `comparisons/batch-*.tsv` records a deterministic comparison per candidate
  family and every local family–branch match, including exclusions. Combine by
  column name. The family pair consists of the two lowest SHA-256 ranks of
  `pair-v1/{profile}/{native_id}`. This gives equal representation to families,
  without enumerating every pair. Family summaries require distinct sequences,
  ≥50 shared sites and ≥25% coverage of the longest sequence, plus the basic
  geometry check. Predictor alternatives stay separate.
- For each unique internal FastTree split, select the closest modeled tip
  by gene-tree distance on each of the four incident arms. Break ties by
  native ID. AB lie on the named fungal side and CD on the opposite side.
  The mapping already required agreement across 14 species tree views and
  local reconciliation across six guide and species tree combinations.
  No arbitrary resolution is added. The gap sensitivity uses the same tips.
- Align all six pairs globally using Parasail BLOSUM62, gap opening 11
  (sensitivity 15) and extension 1. Retain transitive, ungapped columns with
  standard amino acids at pLDDT ≥70 in all sequences. Use the same columns
  for amino acid mismatch and coordinate changes. Require ≥30 sites and
  ≥30 neighborhood pairs for a measurable comparison.
- For each column pair separated by ≥3 residues in every sequence, include
  it if any Cα separation is ≤15 Å. Geometry is the mean fraction of distance
  differences exceeding 0.5, 1, 2 and 4 Å on that union. Contact disagreement
  uses the union of contacts at ≤8 Å. These measures are invariant to rigid
  rotations and translations. Foldseek 3Di mismatch uses jointly uppercase,
  non-X, internal positions. Source indices and record lengths are checked.
  The encodings are inherited from the [verified native records](full-atlas-foldseek-database-20261006.md).
- For each metric estimate the signed internal contrast
  `(AC + AD + BC + BD)/4 − (AB + CD)/2`. Retain negative values. This recovers
  the internal edge for additive distances. Observed mismatch and geometry
  need not be additive. These are relative divergence proxies. There is no
  ancestral reconstruction or division by elapsed time.

## Exploratory branch screen

The main screen uses four distinct sequences, ≥50 aligned high-confidence
sites, ≥25% of the longest sequence, ≥10 contact pairs and a FastTree
local support label ≥0.90. Missing support does not qualify. Retain families
on at least two eligible branches for within-family estimation. This is a
study-specific exploratory rule. It is not a universal confidence threshold.

Regress geometry contrasts on linear and quadratic amino acid contrasts
within family. Adjust for aligned site count (log), alignment fraction,
minimum mean aligned confidence, minimum whole-model reliable pair fraction,
maximum model mean PAE, ESMFold count, gene support, minimum taxon coverage
and the log median and range of species-tree amino acid branch lengths.
The first eight eigenvectors of the centered mean shared-path matrix across
three rootable PMSF ML trees adjust for broad shared ancestry. Paths end at
the focal branch's parent. Species branch length is in substitutions per
site and does not establish duration. Report average fitted derivatives
and family-clustered standard errors in `models.tsv`.

The primary one-sided excess screen takes the mean residual per branch.
Use one shared random sign per family in each of 9,999 draws (seed 20261223)
and project the signed residuals through the nuisance fit. Divide by the
observed family contribution norm. Compare each score to the maximum over
all tested branches in each draw with a plus-one correction. Require ≥20
families and positive residual variance. Flag a positive contrast at adjusted
p ≤0.05. The seven fits include higher gap cost, AFDB-only quartets, minimum
reliable pair fraction ≥0.5, minimum taxon coverage ≥10%, contact discrepancy
and 3Di mismatch. Alternative predictor switches are paired diagnostics where
both structures exist. Sensitivity checks are not additional discovery tests.

`branches.tsv` preserves all 388 splits including zeros, actual taxon lists,
coverage, effect estimates and multiplicity results. `fitted.tsv` links residuals
to family and tips. `cost_of_filters.tsv` retains screening counts. The audit
checks stage hashes, membership, distance arithmetic, fitted rows, residual
centering and summaries. Predictions share sequence inputs, missingness is
strongly nonrandom and tips recur across families. The sign simulation assumes
independent symmetric family contributions after adjustment. Ancestry covariates
do not exhaust phylogenetic dependence. The screen cannot establish accelerated
evolution, causation or a time-calibrated rate.
