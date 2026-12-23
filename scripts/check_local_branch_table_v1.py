#!/usr/bin/env python3
"""Check published aggregate branch counts against family records and source sequences."""
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
from index_ortholog_structures_v1 import OUT, sha, read, require
from ortholog_local_reconciliation_v1 import FINAL, COUNTS
from publish_ortholog_coverage_v1 import TABLE, PUBLIC


def main():
    receipt=read(FINAL)
    for rc in [read(PUBLIC),receipt]:
        for path,digest in rc["pins"].items():
            require(sha(path)==digest,path)
    positions=read(OUT/"branches.json")["positions"]
    unique=defaultdict(set)
    alpha=Counter()
    n=Counter()
    with gzip.open(OUT/"candidate-proteins.tsv.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            i=r["profile"]
            n[i]+=1
            unique[i].add(r["sequence_sha256"])
            alpha[i]+=bool(r["afdb_model_id"])
    require(sum(n.values())==read(PUBLIC)["candidate_proteins"], "Candidate count")
    by_edge=defaultdict(set)
    with gzip.open(OUT/"local-branch-families.tsv.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            i=r["profile"]
            s=int(r["fungal_side_mask_hex"],16)
            require(i in n and i not in by_edge[s] and (len(unique[i])==n[i])==bool(int(r["all_distinct"]))
                    and (alpha[i]==n[i])==bool(int(r["all_af_available"])), "Family disposition")
            by_edge[s].add(i)
    checked=set()
    totals=[]
    with TABLE.open() as before, COUNTS.open() as after:
        for p,q in zip(csv.DictReader(before,delimiter="\t"),csv.DictReader(after,delimiter="\t"),strict=True):
            require(p["fungal_taxon_ids"]==q["fungal_taxon_ids"] and p["any_model"]==q["before_local"],"Join")
            side=sum(1<<positions[t] for t in q["fungal_taxon_ids"].split(","))
            require(side not in checked and side.bit_count()==int(q["fungi"]),"Branch")
            checked.add(side)
            ids=by_edge[side]
            subset={i for i in ids if n[i]==len(unique[i])}
            observed=[len(ids),len(subset),sum(alpha[i]==n[i] for i in subset)]
            require(observed==[int(q[k]) for k in receipt["branches"]],"Counts")
            totals.append(observed)
    require(len(checked)==receipt["shared_fungal_splits"] and set(by_edge)==checked
            and sum(map(len,by_edge.values()))==receipt["combinations_after"]
            and len(set.union(*by_edge.values()))==receipt["families_with_local_edge"],"Census")
    for j,counts in enumerate(receipt["branches"].values()):
        for threshold,expected in counts.items():
            require(sum(row[j]>=int(threshold) for row in totals)==expected,"Threshold")
    print("Verified",len(totals),"branches and",sum(map(len,by_edge.values())),"local matches")


if __name__=="__main__":
    main()
