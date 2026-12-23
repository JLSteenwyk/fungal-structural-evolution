#!/usr/bin/env python3
"""Describe recurrent fungal splits across matched taxon sets without pooling supports."""
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path

from readback_full_atlas_missing_pae_recovery_v3 import digest

CLOSED = Path("metadata/native_subset_tree_comparisons_completed_20261223_v1.json")
INPUT = Path("results/phylogeny/native-taxon-refit-inputs-20261001-v1")
OUTPUT = Path("results/phylogeny/fungal-split-stability-20261223-v1")
FAMILIES = {"native_pmsf": 8, "coalescent": 6, "concatenated": 8}


def check(test, message):
    if not test:
        raise ValueError(message)


def fungal_side(side, taxa, fungi):
    check(side < taxa and 2 <= len(side) <= len(taxa)-2, "Invalid split")
    for part in (side, taxa - side):
        if part < fungi:
            return sorted(part)
    return None


def main():
    closed = json.loads(CLOSED.read_text())
    audit = Path(closed["independent_readback"])
    check(closed["status"] == "complete_verified_full_native_subset_tree_comparisons"
          and digest(audit) == closed["independent_readback_sha256"], "Tree audit")
    bound = json.loads(audit.read_text())["source_hashes"]
    table = audit.parent / "split_presence.tsv.gz"
    check(digest(table) == bound[str(table)], "Changed split table")
    groups = defaultdict(dict)
    with gzip.open(table, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = row["cohort"], row["split_taxa_json"]
            check(row["view"] not in groups[key], "Duplicate split in one view")
            groups[key][row["view"]] = row
    check(sum(map(len, groups.values())) == closed["split_presence_rows"], "Incomplete input")
    counts = {}
    rows = []
    for cohort in closed["cohort_summaries"]:
        name = cohort["cohort"]
        source = INPUT / ("mafft-" + name) / "taxa.tsv"
        check(digest(source) == bound[str(source)], "Changed taxa")
        with source.open() as handle:
            roles = {r["taxon_id"]: r["study_role"] for r in csv.DictReader(handle, delimiter="\t")}
        taxa = set(roles)
        fungi = {t for t in taxa if roles[t] == "ingroup"}
        check(len(taxa) == cohort["taxa"] and len(fungi) == cohort["roles"]["ingroup"], name)
        totals = Counter()
        for (label, split), views in sorted(groups.items()):
            if label != name:
                continue
            check(Counter(r["family"] for r in views.values()) == FAMILIES, "Incomplete tree panel")
            present = Counter(r["family"] for r in views.values() if r["present"] == "True")
            supported = Counter(r["family"] for r in views.values() if r["support_rule_met"] == "True")
            native = present["native_pmsf"] == FAMILIES["native_pmsf"]
            shared = present == FAMILIES
            totals["shared_all_native"] += native
            totals["shared_all_views"] += shared
            part = fungal_side(set(json.loads(split)), taxa, fungi)
            if part is None:
                continue
            totals["fungal_splits_in_union"] += 1
            totals["shared_native_fungal"] += native
            totals["shared_all_fungal"] += shared
            totals["shared_all_fungal_meeting_all_support_rules"] += supported == FAMILIES
            line = dict(cohort=name, fungal_side=json.dumps(part), n_fungi=len(part))
            for family in FAMILIES:
                line[family + "_present"] = present[family]
                line[family + "_supported"] = supported[family]
            rows.append(line)
        check(all(totals[k] == cohort[k] for k in ("shared_all_native", "shared_all_views")), name)
        counts[name] = dict(fungi=len(fungi), possible_internal_fungal_splits=len(fungi)-2, **totals)
    OUTPUT.mkdir(exist_ok=False)
    target = OUTPUT / "splits.tsv"
    with target.open("x") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    result = dict(status="descriptive_fungal_split_sensitivity", cohorts=counts, views=FAMILIES,
                  source_receipt_sha256=digest(CLOSED), script_sha256=digest(__file__),
                  table_sha256=digest(target), scientific_eligibility=False,
                  scope="Unrooted splits with an exclusively fungal proper subset on one side. Correlated tree views are sensitivity checks. No evolutionary rates inferred.")
    with (OUTPUT / "receipt.json").open("x") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
