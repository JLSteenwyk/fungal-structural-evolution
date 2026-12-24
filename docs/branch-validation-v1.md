# Validation of the five branch candidates and broader ortholog coverage

24 December 2026 UTC. The [original study design and screen](matched-edges-v1.md)
define the five candidates. Every follow-up here is exploratory. The
[branch checks](../metadata/branch_validation_candidates_v1.tsv) include
taxon identifiers and all five candidates, even where testing is impossible.
See the [run record](../metadata/branch_validation_v1.json) for output
hashes, model counts and software. Branches are identified by the set
of sampled fungal descendants on one side of a split.

## Why the numbers differ

An ortholog pair, an orthogroup and an observation on a particular
branch count different things. The two native orthology guides share
152,606,886 modeled pairs. A protein can occur in many pairs and
several copies in the same species may be involved. Reusing those
pairs as independent observations would greatly inflate precision.

The [attrition table](../metadata/branch_validation_attrition_v1.tsv) follows
the profile partition. Counts are cumulative in the order shown.
Changing that order can change which filter appears responsible for a loss.

| Requirement | Families left |
| --- | ---: |
| Profile partition, including singletons | 658,183 |
| Multiple proteins | 158,070 |
| At least four distinct taxa | 45,127 |
| At least four taxa with models | 26,503 |
| Identical family membership under both guides | 26,145 |
| At least four mutually supported single-copy representatives | 18,565 |
| At least four such representatives with models | 15,866 |
| Same family and positive gene edge on at least one shared fungal split across 14 tree views | 8,397 |
| Local reconciliation in both genealogies and three rooted species trees | 6,986 |
| At least one primary quartet passing alignment, sequence, geometry and support checks | 3,075 |
| At least two eligible branches in the family for the original within-family model | 1,905 |

For a central unrooted edge the selected representatives must come from
each of the four incident groups. A pair can give a distance but cannot
separate the change on that internal edge from changes on the terminal paths.
Having four models is necessary and can still leave a family uninformative.
The last step reflects the statistical model. A family with a single
observation has zero variation after subtracting its own mean.

## What additional data contribute

**Smaller groups.** Across the same reciprocally supported single-copy
sets, 32,980 families have at least two modeled taxa. We measured all
31,380 pairs in the 17,114 families with two or three such representatives.
The primary pair filters require two distinct sequences, ≥50 jointly
confident aligned sites, ≥25% coverage of the longer protein and ≥30
neighborhood pairs. A total of 10,279 pairs from 6,071 families qualified.
The one-pair-per-family analysis fixes a pair by the original identifier hash
before inspecting distances. This retained 5,366 extra families. Added to
7,816 from the larger families, this gives 13,182 qualifying fixed pairs,
one per family. In the new subset Spearman's correlation between amino acid
mismatch and geometric divergence was 0.807, compared with 0.800 in the
original subset. Both measurements derive from the same aligned positions
and predictions are sequence-derived. The samples do not constitute
independent experimental validation.

**Alternative representatives.** Each arm with a choice uses the second
nearest modeled gene by sequence-tree path length. The other arms keep
their only available representative. All 41,092 original tip choices were
reproduced first. Of these comparisons, 40,433 could change at least one
tip. To improve coverage, first keep each eligible original quartet, then
use an eligible alternative where the original failed. No comparison enters
twice. The rescue adds 666 observations and 81 eligible families. There
are 21,319 usable family–branch combinations, including 20,124 observations
from 1,961 families in the within-family fit. The 56 additional fitted
families include families newly observed on a second branch. This panel
still tests 127 branches. The checks below compare the two choices directly.

**A model allowing one observation.** We also averaged both qualifying
tip choices within each family–branch combination, giving every combination
equal weight. The standard fixed-effects fit still includes 1,961 families.
A separate regression decomposes each covariate into its within-family
deviation and family mean, includes an intercept and uses family-clustered
wild signs. This lets 1,195 single-observation families inform the
between-family component and branch residuals. It uses 3,156 families and
tests 129 branches. Single-observation families contribute no within-family
deviations. This model assumes the family-level regressors capture systematic
differences among families. It is a sensitivity analysis. It does not replace
the original fixed effects or retroactively change the discovery set.

## Candidate validation

For each sensitivity fit, we recalculated the family model and the
one-sided maximum-statistic correction over the complete testable panel.
Each panel requires at least 20 distinct contributing families per branch.
The table counts passes among the original five. Other branches flagged
in sensitivity fits are outside this assessment. The fits overlap in data,
so counting passes as independent replication would be misleading.

| Check | Original candidates with adjusted p ≤0.05 |
| --- | ---: |
| Reproduction of original fit | 5 |
| Midpoint rooting of gene trees | 5 |
| Gene support ≥0.95 and every taxon ≥10% modeled | 1 |
| Second choice of tips where possible | 1 |
| Second choice on the same qualifying family–branch combinations as the first choice, changed tips only | 0 |
| Original first, then backup for failed quartets | 5 |
| Average qualifying choices, within-family model | 3 |
| Average qualifying choices, within and between families | 4 |
| Pair-level PAE ≤10 Å in both directions for all four models | 5 |
| Pair-level PAE within shared domain intervals | 1 of 3 testable |

The overall within-family association remained positive. The average
derivative was 0.0808 in the original model, 0.0824 for second-choice
tips and 0.0814 after rescuing failed quartets. Individual branch signals
were much less stable. With the alternative representatives all five effects
were positive, but only one cleared the threshold. On 19,558 matched
eligible observations with a changed tip, the common within-family fit
contained 18,600 observations. None of the five cleared the threshold
with second-choice tips on those matched observations. These results argue
against naming any of the five a validated acceleration.

**Trees.** All five candidate splits were present, unique among the 388
projected shared splits and supported in all 22 views of each of four
taxon exclusions. We used the archived support rules for each tree and
matched bipartitions on the retained taxa. These views reuse biological
data. This supports branch placement, not structural acceleration.
We repeated local reconciliation under both guides and three rootable
PMSF ML trees after placing each gene root on its diameter midpoint edge.
Only the root edge matters for the local test. A separate audit checked
the midpoint edge and conservation of unrooted splits and lengths in
13,972 trees. There were 40,524 retained matches out of 41,092 before
structural filters. Rerooting holds the resolved topologies fixed.

**Shared ancestry.** The baseline model controls for eight shared-path
eigenvectors. A stress test adds a correlated Gaussian branch effect with
covariance proportional to the path shared from the fungal root through
the focal branches. Each of the three rooted ML kernels is standardized
to unit variance and the kernels are averaged. We keep the observed
missingness pattern and nuisance design and project each simulated shock
through the family and regression fits. The null draws combine family
wild signs weighted by √(1−v) and the branch effect weighted by √v times
the observed residual standard deviation. They use the original score
denominators and the maximum over the same 127 branches. In 9,999 draws
with seed 518043, all five passed at v = 0 and none passed at v = 0.01
or 0.05. These are hypothetical variance settings, not estimates of
phylogenetic variance. This measures sensitivity to residual dependence.
It does not establish a calibrated false-positive rate.

**Local confidence and domains.** We replayed the original geometry of
all 20,653 eligible quartets using 58,571 model records. Of 110,279,532
neighborhood pairs across those quartets, 109,637,502 passed the PAE
threshold in both directions in every protein. For the domain sensitivity
we retained pairs that were also inside the same aligned Pfam interval
in all four proteins. We required a shared accession and one qualifying
hit per protein and accession under the union of the archived annotation
policies. We used the union of matched intervals, counting a pair once.
The [interval registry](completed-domain-extraction-20261005.md) is AFDB-only.
These masks are annotation-based proxies for within-domain structure.

Both fits retained the original eligibility gate, then required at least
30 retained pairs and 30 distinct endpoints. We recomputed sequence
divergence at the retained endpoints, structural divergence over the
retained pairs, the endpoint count and the aligned fraction. Other
quality covariates retained their original values. The domain mask retained
14,289,197 pairs across all screened observations. There were 4,906
eligible observations and 4,642 fitted observations from 500 families.
Only 70 branches were testable in that panel. Of the five candidates,
two had only 16 or 19 families. Of the remaining three, one passed the
domain fit, while none passed using original distances on the identical
domain-eligible panel. This calls for caution about both mask and
composition sensitivity. The larger local PAE panel retained all five.

**Experimental coverage.** We checked predicted model ID and exact sequence
hash against the frozen experimental Cα agreement table at pLDDT ≥70.
There were 68 model–sequence references, with matches to 11 representatives
across the candidate panel. None of the original five branches' fitted
quartets included even one matched reference. This is a coverage limit of
our local experimental data. No experimental replication is claimed.

## Reproduction and custody

Run from the repository root on bizon after the [Seagate preflight](matched-edges-v1.md).
The validation reads the archived original inputs, including the completed
matched screen. All new bulk products live at
`results/seagate/structural_comparisons/branch-validation-v1/`. The original
matched results stay unchanged. A public checkout needs the archived data
and the same local input paths to replay these computations.

```bash
python3 scripts/seagate_project.py
python3 scripts/report_live_pipeline_status_v1.py | jq '.branch_validation'
systemctl --user list-units --all 'fungal-matched-*'
OPENBLAS_NUM_THREADS=1 python3 tests/test_branch_validation_v1.py
# If no validation stage is running
bash workflows/run_branch_validation_v1.sh
```

The workflow verifies completed stage receipts and resumes missing work.
The first run used separate user systemd units with the prefix
`fungal-matched-`, CPUQuota 400%, MemoryMax 32G, no swap, Nice 5, one
BLAS/OpenMP thread, and temporary storage on Seagate. Independent jobs
overlapped. The wrapper runs sequentially. Each JSON stage receipt contains
input and output hashes, the executed command, versions and UTC timestamps.
Use the script hashes for the original run, as code was committed afterward.
Start markers record attempts only. A changed script or input requires a
new run version. Logs sit under `logs/`.

- `census.json` covers `attrition.tsv` and `experimental.tsv`.
- `tips.json` covers 64 corrected batches under `tips-replay/`. The original
  `second-tips-v1` run stopped when adding a shared edge rounded two distinct
  distances to a tie for family 2865. The corrected child list merge preserves
  the original winner. The `second-tips-v1b` run recomputed everything.
  Ignore the prior incomplete `tips/` directory.
- `trees.json` and `root-audit.json` cover split support, reconciliation
  and the independent unrooted tree checks. TreeSwift warns about rerooting
  and dropping suppressed root labels. Both topology and lengths were checked.
- `validation.json` covers the primary and alternative fits, matched
  comparisons, stress tests and `extended.tsv`. `pooled.json` covers the
  averaged and inclusive sensitivity fits. `small.json` covers the independent
  family panel in `small-pairs.tsv`.
- `masks.json` covers 80 matched mask batches. `mask-fits.json` covers
  the paired confidence and domain fits. `final.json` covers the validation
  audit, `summary.json` and `candidates.tsv`. The three public files are
  copies of `summary.json`, `candidates.tsv` and `attrition.tsv`.
