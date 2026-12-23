# Orthology, structural coverage and phylogenetic comparisons

On 23 December 2026 we integrated both OrthoFinder partitions with the frozen
model atlas for 501 fungal and 25 outgroup taxa. The [branch table](../metadata/ortholog_structure_local_branches_20261223_v1.tsv)
shows how many families could contribute to each branch before structural
quality screening. Evolutionary rates and statistical power remain unknown.

## Results

| Cumulative screen | Internal fungal splits with ≥1 family | ≥10 | ≥50 | ≥100 |
|---|---:|---:|---:|---:|
| Same family and distinct positive gene edge across 14 views | 383 | 325 | 171 | 157 |
| Plus local reconciliation across six combinations | 347 | 230 | 124 | 101 |
| Plus distinct sequences for all modeled members of the family | 294 | 132 | 83 | 47 |
| Plus AlphaFold DB coverage for each modeled member | 174 | 131 | 80 | 47 |

The denominator is 388 unrooted splits with an exclusively fungal proper
subset on one side and presence in all 14 full-panel species trees.
Ten families illustrates coverage. It is neither a test of power nor a
criterion for declaring acceleration. The four earlier taxon-exclusion
analyses have different denominators and support rules.

The [full coverage report](../metadata/ortholog_structure_coverage_20261223_v1.json)
and [shared-split counts](../metadata/ortholog_structure_shared_branches_20261223_v1.tsv)
retain alternative screens. The [local reconciliation report](../metadata/ortholog_structure_local_reconciliation_20261223_v1.json)
records 41,092 surviving family–branch combinations from 6,986 families.
The same family can contribute to several branches.

## Protein and family selection

We checked 5,815,847 representative sequences against the FASTAs and
reconstructed each family fingerprint. The profile and MAFFT guide partitions
have 658,183 and 658,522 families, including singletons. Exactly 656,507
have identical membership across guides. Protein identities use taxon and
accession. Family IDs are specific to their guide. Of 3,019,669 representatives
with models, some share a prediction. The unlinked alternative product stays
outside the representative analysis.

The native reciprocal pair streams share 557,815,636 unordered pairs.
Both endpoints have models in 152,606,886 pairs. In 43,775,763 of these,
both endpoints are the only representatives of their respective taxa in the
family under both guides. These include 20,122 pairs of identical sequences.
The separate two- and three-gene supplements remain excluded from native counts.

We require identical family membership across guides. Within each family we
identify taxa represented once, before applying any structural filter. Keep a
protein if both native pair streams link it to every other single-copy member.
The broader screen allows duplicate copies in other taxa but excludes those
taxa from the modeled comparison. The strict screen requires every family
member to pass. These screens reduce ambiguity but cannot rule out hidden paralogy.

| Minimum number of modeled taxa | Broader screen | Strict screen |
|---|---:|---:|
| 4 | 15,866 | 6,798 |
| 10 | 5,165 | 925 |
| 50 | 1,430 | 29 |
| 100 | 819 | 0 |
| 200 | 367 | 0 |

Four is the minimum for a nontrivial unrooted split. The resulting 329,098
proteins retain all mapped predictor alternatives. Of the 15,866 families,
15,517 have at least four distinct modeled sequences. A family with four or
more distinct sequences can still contain repeated sequences.

## Mapping and reconciliation

We pruned 8 PMSF views and 6 coalescent views to the observed taxa per
family for each of three panels (any model, AlphaFold DB, ESMFold).
We required at least two observed taxa on each side, a single contributing
species edge, and the same split on a single positive-length FastTree edge.
The two staged gene trees were byte-identical for all selected families.
Positive length refers to sequence divergence and confers no support threshold.
Shared-split counts intersect family identities across all 14 views.
The views reuse data and cannot be counted as independent observations.

For 15,866 families we retained the original OrthoFinder roots and resolved
genealogies under both guides. For each we mapped all descendants, including
unmodeled copies, to the least common ancestor (LCA) in each of the three
PMSF maximum-likelihood trees containing the fungi–outgroup split. The
profile/profile tree lacks this split and remains in the unrooted analysis.
This gives 95,196 conditional reconciliations. Re-estimation of gene roots,
gene-tree uncertainty and alternative resolutions remain open.

A binary node receives a duplication flag if it maps to the same species
node as a child. Discordance can generate these flags. The first run stopped
on a multifurcation. The completed revision preserves unresolved nodes, maps
their descendants and leaves the event unclassified. The 116-byte interrupted
header is excluded. In 1,104 families an unresolved join of modeled lineages
or nonbinary root affects at least one genealogy. Requiring zero such issues
and zero duplication flags at all joins of modeled lineages across all six
combinations retains 2,480 families, just 15 with ≥10 modeled taxa.

Our local sensitivity instead requires two adjacent binary speciation mappings,
a positive edge, modeled representatives on both sides of both joins, a
matching modeled descendant set, the same descendant species node in all three
rooted trees, direct parent adjacency and a binary gene root. Both
genealogies must pass. This permits disagreement elsewhere in the family.
The final column of the local table lists fungal taxon IDs from the sampling
manifest. The all-AlphaFold column requires AlphaFold availability for the
entire modeled subset without removing ESMFold-only taxa to improve coverage.

## Reproduction

From the repository root with the archived inputs in place, run
`bash workflows/run_ortholog_coverage_20261223.sh`. The script stages a fresh
directory and runs the stages in order. The original run overlapped independent
stages. Python 3.10.13, NumPy 2.2.6, TreeSwift 1.1.45, g++ 13.3.0 and a user
systemd session were used. Each analysis service was limited to two CPU
equivalents and 16 GiB of memory with swap disabled. The input pair streams
are about 31 GB combined. Allow 2 GiB for outputs and scratch, with 100 GiB
free for the startup check. Budget about 10–30 minutes depending on I/O.
No GPUs or paid resources are used.

The original run lives under `results/orthology/ortholog-structure-coverage-20261223-v1`.
Use only files covered by completed receipts. Each stage checks prior receipts
or archived checksums. Rerun the affected stage in a fresh workspace after an
interruption. The public summaries bind checksums for the local tables.

- `candidate-proteins.tsv.gz` links both family indices to original protein
  and model identifiers, configuration, sequence digest and source paths.
- `families-{profile,mafft}.tsv.gz` covers every family, including zeros.
  Index 82 denotes OG0000082 in the corresponding partition.
- `branches.tsv` and `edge-families.tsv.gz` preserve view-specific coverage.
  The indices are local to the view. Match by taxon split across views.
- `conditional-lca-v2.tsv.gz` reports uncertainty and LCA flags.
  `local-branch-families.tsv.gz` links surviving families to taxon masks
  using positions in `branches.json`.

Next, verify the completed PAE and pLDDT summaries, apply aligned residue and
domain masks, and recompute branch coverage. Benchmark 3Di against direct
geometry and contacts on the same residues. Estimate matched amino-acid and
structural divergence, model their association with family and phylogenetic
dependence, and calibrate residual outliers with simulation and multiple-testing
control. Report relative divergence unless branch duration can be established.
Predictor and experimental sensitivity are needed because predictions derive
from sequence. Repeat covariates enter later.
