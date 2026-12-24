# Project tracker

This tracker maps the full project objective to its current authoritative
evidence. “Prepared” and “running” are not completed scientific analyses.
None of the eight evolutionary aims is complete.

For new analysis outputs use Seagate. The [storage and analysis runbook](matched-edges-v1.md)
records input locations, restart commands and stage-level verification.

### Additional structural coverage

The December 24 [coverage plan](coverage-plan-v1.md) identifies 2,055
priority sequences across 47 taxa. Six exact AlphaFold DB models and
their PAE matrices are verified on Seagate. The other 2,049 would need
about 9.5 GPU hours if predicted locally. No new GPU work was scheduled.
Use `plan.tsv` and the [verified run record](../metadata/coverage_plan_v1.json)
to resume. The branch gains are projections before structural QC.

### Current interpretation after validation

The [validation run](branch-validation-v1.md) reproduces the initial screen,
then changes gene rooting, quartet tips and shared ancestry assumptions.
Only one of the original five passed with second-choice tips and none passed
the matched second-choice comparison or the hypothetical 1% shared-variance
stress test. No candidate has independent experimental replication in the
current reference set. Treat placement of the five branches and evidence
for excess change as separate questions. The expanded within-family panel
uses 1,961 families. A separate sensitivity uses 3,156 families with a
between-family component. The 17,114 smaller families belong only to the
pairwise extension.

### Initial discovery screen

The December 24 UTC [matched screen](../metadata/matched_edges_v1.json)
passed the file and arithmetic audit. It retained 19,483 family–branch
observations across 332 fungal splits. Of the 127 branches with sufficient
families for testing, five have positive excess predicted structural
divergence after maximum-statistic correction. The [full branch table](../metadata/matched_edges_branches_v1.tsv)
retains the untested splits too. Treat the five as exploratory candidates.
Alternative tip sampling, domain-level validation, predictor calibration and
phylogenetic null simulation remain open. RepeatModeler is independent of
this analysis. Its latest recovery array 92835 has 4 running and 9 queued
taxa as of the screen, with 513 completed receipts across the full panel.

## Foundation and data custody

| Requirement | Current evidence | Status and next gate |
| --- | --- | --- |
| 501 fungal species plus 25 non-fungal outgroups | [Sampling manifest](../metadata/sampling_manifest.tsv), [analysis manifest](../metadata/analysis_manifest.tsv), [composition audit](../metadata/analysis_manifest_audit_20261006_v4.json), [outgroup selection record](outgroup-selection-20261006.md), [selection audit](../metadata/outgroup_selection_audit_20261006_v1.json) | The frozen analysis manifest has exactly 501 fungal entries with 501 unique literal species names and 25 non-fungal outgroup names, with no label overlap. The outgroup audit binds all 25 configured taxa to the manifest: one close holomycotan anchor, nine unicellular holozoan comparators, nine metazoans and six broader rooting-sensitivity taxa. It covers 19 explicit fungal phyla and eight frozen outgroup lineages. One additional fungal candidate is retained only in the candidate manifest with its documented no-proteome exclusion; formal taxonomy, strain identity, assembly quality, nomenclature and ecology remain explicit review variables. |
| Assemblies, annotations, proteins and coding sequence | [Original CDS audit](full-unmodified-cds-translation-20261006.md), [coding–structure source join](full-coding-structure-source-coupling-20261005.md) | Complete source custody and readback; annotation/code/compartment review still gates codon analyses. |
| Existing predicted structures | [Prediction-atlas union](full-prediction-atlas-union-20261005.md) | 2,961,055 source models inventoried; models are not automatically accepted for every downstream analysis. |
| Source coordinates and residue confidence | [Full source audit](full-atlas-coordinate-confidence-20261005.md), [producer receipt](../metadata/full_atlas_coordinate_profiles_20261005_v1.json), [independent reader receipt](../metadata/full_atlas_coordinate_profiles_readback_20261006_v1.json) | Every source model was exported with exact Cα coordinates, confidence and explicit backbone disposition under source checks. The independent archive/atom/disposition readback passed all 2,961,055 source models with zero rejected models and zero missing-backbone residues. PAE/context qualification and biological eligibility remain open. |
| Protein/domain structural-search infrastructure | [Full database workflow](full-atlas-foldseek-database-20261006.md), [independent native-record receipt](../metadata/full_atlas_foldseek_readback_20261006_v3.json), [full-atlas clustering handoff](full-atlas-structural-clustering-handoff-20261006.md) | The complete 2,961,055-model producer and independent native-record reader pass. Coordinate-profile readback is complete; PAE qualification, 3Di reconstruction, clustering/homology and evolutionary analyses remain open. |
| PAE uncertainty data | [PAE workflow](full-atlas-pae-20261005.md), [final lineage](../metadata/full_atlas_pae_final_lineage_20261223_v1.json), [retry audit](../metadata/full_atlas_pae_final_readback_20261223_v1.json) | All 2,905,096 missing AFDB matrices are accounted for. Independent rechecking of 33,545 retried matrices left zero unresolved failures. [Joint PAE and pLDDT summaries](atlas-confidence-and-tree-sensitivity-20261223.md) for all 2,961,055 predictions passed file, identity and profile checks. Independent matrix recalculation and predictor calibration remain. |
| Domain intervals and atoms | [Completed domain extraction](completed-domain-extraction-20261005.md), [atom readback](completed-domain-atom-readback-20261006.md) | Full export and retained-output integrity review are complete; biological domain boundary, confidence and homology checks remain. |
| Whole-protein numerical validation | [Full readback and closure](whole-protein-full-grid-readback-20261006.md), [optimization closure receipt](../metadata/full_whole_protein_optimization_completed_20261006_v2.json), [comparison plan](../metadata/full_whole_protein_comparisons_plan_20261006_v2.json), [comparison completion receipt](../metadata/full_whole_protein_comparisons_v2_completed_20261006.json), [launch inventory](../metadata/full_whole_protein_comparisons_v2_launches_20261006.json) | The complete 75,070-input / 375,350-disposition fit-and-audit census and all 1,673 numerical follow-ups are hash-bound. Every flagged follow-up independently replayed under the recorded `1e-6` finite-difference policy; 37 source review statuses remain explicit. The 4,147,200 immutable comparisons across five trees have passed independent source-selection and arithmetic readback and are closure-archived with 527,416 bound source hashes. These are verified numerical records only: model adequacy, calibration and biological inference remain open. |

## Comparative framework

| Requirement | Current evidence | Status and next gate |
| --- | --- | --- |
| Species phylogeny, support and sensitivity | [Phylogenetic workflow](phylogenetic-workflow.md), [native taxon PMSF plan](../metadata/species_taxon_pmsf_plan_20261001.json), [comparison audit](../metadata/native_subset_tree_comparisons_completed_20261223_v1.json) | All 16 fits and 560 matched comparisons are complete. Across four sampling scenarios, 328–354 internal fungal splits per scenario passed every support criterion across 22 tree views. [Branch stability](atlas-confidence-and-tree-sensitivity-20261223.md) informs sensitivity analyses. Gene-tree reconciliation and branch-specific estimates remain. |
| Gene families, domains and reconciliation | [Orthology workflow](orthology-workflow.md), [merged partitions](../metadata/guide_discovery_merge_completed_readback.json), [MAFFT recovery](../metadata/expanded_reconciliation_mafft_recovery_20261006_v2_readback_completed.json), [domain workflow](domain-annotation-workflow.md) | Both native partitions cover 5,815,847 proteins. The MAFFT recovery checked 525 hierarchical orthogroup tables. Conditional LCA analyses used two existing OrthoFinder gene-tree resolutions and three rootable PMSF ML trees. Gene-root sensitivity, duplication interpretation and biological validation remain open. |
| Orthology, structural coverage and branch mapping | [Methods and counts](ortholog-structure-coverage-20261223.md), [branch table](../metadata/ortholog_structure_local_branches_20261223_v1.tsv) | Of 15,866 families with at least four modeled taxa after orthology screening, 6,986 contribute at least one local match. There are 41,092 matches across 347 shared fungal splits. Recompute after aligned confidence masks and direct geometric benchmarking. |
| Genome architecture extension | [Genome architecture/phylogeny workflow](genome-architecture-phylogeny-workflow-20261006.md), [receipt-level resource census](genome-architecture-resource-census-20261006.md), [full gene-order export](full-gene-order-export-20261006.md), [producer receipt](../metadata/full_gene_order_20261006_v1.json), [independent readback](../metadata/full_gene_order_readback_20261006_v1.json), [context summary](../metadata/full_gene_order_context_20261006_v1.json), [covariate inputs](../metadata/genome_architecture_covariate_inputs_20261006_v1.json), [covariate readback](../metadata/genome_architecture_covariate_inputs_readback_20261006_v1.json), [product-coordinate anchor audit](../metadata/full_gene_product_anchors_audit_20261006_v2.json), [software/Dfam provenance](genome-architecture-software-availability-20261006.md), [Dfam audit](../metadata/dfam_fungal_library_20261006_v1.json), [full DNA readback](../metadata/full_panel_repeat_input_readback_20261006_v1.json), [RepeatModeler execution](repeatmodeler-full-panel-execution-20261006.md), [independent RepeatModeler progress audit](../metadata/repeatmodeler_full_panel_progress_audit_20261021_v4.json), [current terminal-audit plan](../metadata/repeatmodeler_recovery_terminal_audit_wait_plan_20261201_v4.json), [RepeatMasker execution](repeatmasker-full-panel-execution-20261006.md), [gene–repeat tables](gene-repeat-proximity-20261006.md) | The all-taxon receipt census bounds immutable gene-order/context tables and retains seven unmatched assembly-statistics dispositions. The completed 526-taxon source-bound export contains 6,000,510 coordinate/ORF rows; a full independent table/hash/schema/order/gap readback passes and retains the two ORF-coordinate taxa as provisional. The 526-row context summary retains 5,523,689 adjacency dispositions, then joins them to all assembly-statistics dispositions as explicit covariates; an independent exact join readback passes. The full selected-product anchor export also passes independent checksum/count audit for all 526 taxa, retaining 5,835,228 annotation product-to-coordinate links and explicit multi-coordinate dispositions. MCScanX 1.0.0/JCVI 1.6.7 and RepeatMasker 4.2.4/RepeatModeler 2.0.9 are now installed in separately locked environments. Dfam 4.0 curated consensus plus root/Fungi uncurated-HMM sensitivity partitions are checksum-recorded, and a fresh 526-taxon genome-DNA readback covers 26,645,610,508 bases. The latest recovery status is recorded at the top of this tracker. The recovery implementation now atomically materializes plain or gzip FASTA inputs and records an explicit no-repeat-family outcome rather than treating it as a classifier failure. Its combined-library builder retains that taxon for RepeatMasker with a Dfam-only library and explicit no-family provenance. A new full audit is due after the recovery tasks reach terminal accounting state. RepeatMasker, lossless per-instance parsing, gene–repeat proximity, and their full-panel audits remain gated on that verified completion. Full collinearity discovery, reconciliation, species-tree support and structural qualification also gate joint inference. No genome-context result is claimed. |
| OG0000017 annotation/repeat-context sensitivity | [Source-annotation audit](og0000017-annotation-repeat-context-20261006.md), [immutable receipt](../metadata/orthology_OG0000017_annotation_repeat_context_20261006_v3.json) | An independent checker reproduced the complete 133,973-product census and 46,787/87,186 focal/background split for the highly concentrated *Austropuccinia psidii* family. The retained table records fragmented-scaffold, hypothetical-label and repeat-associated-Pfam context as sensitivity variables; it does not establish transposable-element identity, duplication, orthology, structural change or a genome-context association. |
| Hydrophobin candidate inventory | [Provisional profile inventory](hydrophobin-profile-inventory-20261006.md), [immutable receipt](../metadata/hydrophobin_profile_inventory_20261006_v1.json), [independent readback](../metadata/hydrophobin_profile_inventory_readback_20261006_v1.json) | All three named Pfam profiles were retained as candidates with taxon/protein links and source-model availability. A full independent reconstruction passes; homology, reconciliation, coordinate qualification and structural/evolutionary inference remain required. |
| Dating | [Dating workflow](dating-workflow.md) | Relative divergence can be reported where warranted; calibrated branch-time analyses require defensible calibration and uncertainty review. |
| Ecological transitions | [Ecology evidence workflow](ecology-evidence-workflow.md), [47-taxon sample-linked addition](aphelid-ecology-evidence-20260928.md), [45-taxon coverage update](reviewed45-ecology-coverage-20260927.md) | The project retains 47 species-level or sample-linked evidence records, but completed coverage and parsimony products retain their frozen 32- or 45-taxon inputs and do not establish independent transitions. Taxonomic/isolate linkage, uncertain states, replicated supported transitions, trait/missingness sensitivity and phylogenetically controlled association tests remain required. |
| Predictor and experimental controls | [Predictor-coordinate controls](predictor-coordinate-and-phylogeny-controls-20261004.md), [experimental-structure workflow](experimental-structure-workflow.md) | Existing controls inform later robustness checks; they do not establish prediction independence or biological effects. |

## Eight evolutionary aims

| Aim | Completion evidence required | Current gate |
| --- | --- | --- |
| 1. Branch/clade structural change | Reconciled homologous families, supported genealogy alternatives, direct-geometry benchmark, uncertainty and multiple-testing results | Exploratory relative divergence screen and direct measures complete. See the remaining calibration checks above. |
| 2. Sequence–structure coupling | Joint branch model with family/shared-ancestry effects, prediction/topology/alignment sensitivity and calibrated inference | Matched estimates and sensitivity fits are available for 1,905 families in the main fit. Phylogenetic calibration and independent structural validation remain open. |
| 3. Domain architecture and turnover | Independently supported gains/losses/fusions/rearrangements on reconciled families, distinct from within-domain change | Full structural clustering/search and family reconciliation remain open. |
| 4. Duplication and structural divergence | Reconciled duplication events, duplicate-pair controls, asymmetry model and mapped functional-site tests | Discovery and measurement controls are preparatory; no calibrated duplication effect is accepted. |
| 5. Ecology/morphology associations | Curated species traits, replicated supported transitions, phylogenetic model, trait/missingness sensitivity and multiplicity control | Trait evidence and same-method structural coverage are insufficient for inference. |
| 6. Functional localization | Core/surface/site/pocket/interface annotations, mapped structural changes and localization uncertainty | Requires eligible structural comparisons and independently supported feature annotations. |
| 7. Selection hypotheses | Eligible codon alignments/divergence, genetic-code and copy controls, selection model diagnostics and structural mapping | Source and translation evidence is ready; family-level eligibility and inference remain open. |
| 8. Ancestral reconstruction/case studies | Supported focal families, ancestral sequence ensembles, structure predictions, propagated uncertainty and proposed experiments | [Promotion protocol](case-study-prioritization-20261006.md) prevents novelty-driven case selection and specifies evidence/validation gates. Computational diagnostics do not establish adequate ancestral posterior inference; focal cases remain to be selected after discovery safeguards. |

## Decision and completion rules

- The [research plan](research-plan.md) defines hypotheses, analysis order and robustness requirements.
- The [project data dictionary](project-data-dictionary.md) defines project-level
  manifest fields, atlas availability states and immutable receipt roles; detailed
  stage dictionaries remain authoritative for their respective output tables.
- The [decision log and unresolved questions](decisions.md) records choices that must not be silently converted into biological conclusions.
- The [annotated bibliography](bibliography.md) records the literature basis for methods and focal biological controls.
- Completion requires evidence for every applicable row above, finalized reproducible outputs, figures/tables/methods, and mechanistic case-study proposals. An unavailable analysis needs an explicit, data-supported applicability determination; it is not silently treated as complete.
