# Choosing additional structures for the branch analysis

24 December 2026. The [run record](../metadata/coverage_plan_v1.json)
summarizes eight checked stages on Seagate. The [validation](branch-validation-v1.md)
and the original atlas remain frozen. This is a prospective plan. No new
structure predictions, structural comparisons or significance tests have run.

## What additional structures could change

Starting with 501 fungi and 25 outgroups, we previously linked 3,019,669
of 5,815,847 representative proteins to at least one model. The remaining
2,796,178 records represent 2,753,228 distinct sequences. Availability in
this snapshot does not describe the entire public database landscape.

We considered all 21,149 families with at least four eligible single-copy
representatives and at least three modeled representatives. The other 1,850
families with three modeled representatives had no eligible fourth member.
For each missing representative, we added just that tip, keeping the other
modeled tips, both resolved genealogies, and the species trees fixed.

* A branch must survive pruning as a unique split across all 14 views,
  with all four incident groups represented. Require local speciation on
  adjacent nodes under both gene roots and three rootable species trees.
  The original raw gene trees have the same recorded hashes across guides
  for all 21,149 families. With zero additions, the projection reproduces
  all 41,092 original family–branch combinations by identity.
* Keep new matches with unique positive gene edges and support ≥0.90.
  Prefer additional comparisons on the 51 branches currently represented
  by 10–19 qualifying families, then an existing qualifying comparison
  in the same family, more new edges, an archived AlphaFold DB reference,
  lower expected GPU time and the frozen atlas row. Neither the five
  exploratory flags nor measured divergence enters the ranking.
* Choose one in-range addition per family to avoid counting mutually
  incompatible alternatives. This is a heuristic. It does not optimize
  multi-tip additions or consider rescue of an existing low-quality quartet.
  Replay original species pruning and nearest and second-nearest tip choice
  for 32,240 family–branch combinations. At least one choice must contain
  four distinct sequences. Apply these checks before reporting panel counts.

### Cumulative choices after the six downloads

| Scope | Selected families | Remaining sequences | Potential new comparisons | GPU hours | GiB |
|---|---:|---:|---:|---:|---:|
| 1. Improve branches with 10–19 qualifying families | 2,055 | 2,049 | 2,455 | 9.54 | 2.22 |
| 2. Include other families with at least two projected comparisons | 3,826 | 3,820 | 4,468 | 19.03 | 4.33 |
| 3. Allow single comparisons as well | 5,897 | 5,891 | 6,539 | 27.33 | 6.36 |

Each row includes the preceding row. The 478 families gaining a fourth
representative in scope 3 cannot supply two different internal edges with
just four tips. They can inform the separate analysis allowing single
comparisons. Many of the most useful additions fill a missing part of
the tree in families already well represented elsewhere.

Scope 1 covers 47 taxa. Of its 2,455 potential additions, 2,374 fall on
35 of the 51 targeted branches. If existing observations remain usable
and every new comparison qualifies, 28 of these branches and two other
branches could reach 20 families. These are optimistic projections.
New tips can change representative choice. Confidence, alignment, contacts,
sequence quality, availability of a second qualifying edge, and the
recomputed family effects all still matter. The 20-family screening rule
does not imply statistical power or evidence of accelerated evolution.

## Database search and cost assumptions

We verified sequence hashes against the original representative FASTAs
and compared them with all 526 archived UniProt taxon queries (2026_03).
The last matched record per taxon was used. F1708541 had 5,291 comma-only
separator lines, which were counted and skipped. Of 444,151 uncovered
sequences with an exact archived UniProt hit, 4,331 had an AlphaFold DB
cross-reference. Among these, 3,630 had retrieval errors, 502 had no prior
attempt in the frozen inventory and 199 lacked an exact full-length model
for those cross-referenced accessions. A cross-reference alone establishes
neither a sequence match in a model nor current availability.

Of 2,055 priority sequences, 289 had matching accessions. Querying
[AlphaFold DB](https://www.alphafold.ebi.ac.uk/download) by these IDs yielded
283 HTTP 404 responses and six exact full-length monomer matches. All
six had previous retrieval errors. We cached the six version 6 coordinate
files and PAE matrices after checking sequence identity, complete alpha-carbon
coverage, coordinates, pLDDT values and PAE dimensions and range. Files
remain outside the original atlas. These checks establish file integrity.
The predictions still need the study's confidence checks. See the API
responses and model hashes on Seagate for provenance. Retain AFDB attribution
and [licensing information](https://www.alphafold.ebi.ac.uk/faq) for reuse.

For a wider search, refresh accession mappings first, then check
[3D-Beacons](https://www.ebi.ac.uk/pdbe/pdbe-kb/services) and other public
records. Keep experimental structures as independent benchmarks.
Fragments and close homologs cannot substitute for exact complete sequences
in this panel. Report coverage by clade and model source before fitting
the expanded analysis, including sensitivity to source mix.

Costs use 25,322 verified local ESMFold prediction receipts. We sum
per-sequence medians in 64-residue bins, starting with residues 70–128.
Each bin has at least 348 observations. The fast and slow scenarios sum
the bin-specific 10th and 90th percentiles. For scope 1 these give
8.48–13.44 GPU hours. This range describes timing scenarios only.
Timing excludes setup, I/O, failures, waiting for GPUs and downstream work.
Disk estimates include PDB, mmCIF, compressed PAE and receipt bytes.
Reserve additional space for temporary files, indices and comparisons.

Before the six downloads, predicting all 2,404,622 missing standard-amino-acid
sequences of length 70–1,024 would have required about 11,499 GPU hours
and 2.60 TiB. We did not price 16,920 noncanonical sequences, 52,265
shorter canonical sequences or 279,421 longer canonical sequences.
No completion time for the entire atlas is implied.

## Restart and handoff

Use the [Seagate storage rules](../AGENTS.md). All bulk files are under
`results/seagate/structural_comparisons/coverage-plan-v1/`. Re-run from
the repository root. Existing receipts require matching input and output
hashes. The last command verifies the eight stages and regenerates the
small public summary. The recorded Git revision is the parent commit.
Each receipt binds the actual script used by SHA-256. The stages ran as
user services with a four-CPU ceiling, 32 GiB memory, swap disabled,
nice level 5 and one thread per numerical library. Logs are in `logs/`.
The lookup and verification stages use the network on a fresh run.
New database snapshots require a new version.

```bash
set -e
python3 scripts/seagate_project.py
export TMPDIR="$PWD/results/seagate/structural_comparisons"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for step in inventory budget opportunities rank accessions readback lookup verify summary
do
    python3 -u "scripts/coverage_${step}_v1.py"
done
python3 -m unittest discover -s tests -p 'test_coverage_plan_v1.py'
```

* `plan.tsv` is authoritative. Select `postcheck == 1` and
  `action == unfilled` for the 2,049 priority candidates. Join on
  `digest` and verify the representative amino-acid sequence again.
  For wider scopes use `postcheck <= 2` or `postcheck <= 3`.
  Keep the six `cached` entries with their AFDB version and checksums.
* `coverage.tsv` gives branch membership, observed counts and projected
  additions. `quartets.tsv.gz` holds both tip choices. Earlier
  `priority.tsv` and `targets.tsv.gz` precede the database checks.
* `missing.tsv.gz`, `lookup.tsv.gz`, `api.tsv`, `api/` and `models/`
  preserve the inventory, public accession history and retrieval evidence.
  `timing-bins.tsv` records the cost model.
* No GPU job is queued by this workflow. Check current GPU occupancy
  and temperature, Slurm and free space first. Use a new versioned
  Seagate directory for inference. Recheck exact database coverage before
  allocating GPU time, then rebuild the expanded panel separately and
  rerun all eligibility and sensitivity checks. Keep the original results
  available for comparison.
