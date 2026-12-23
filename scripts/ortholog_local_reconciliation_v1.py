#!/usr/bin/env python3
"""Local LCA sensitivity for the same branch and family across all full-panel views."""
import csv
import gzip
from collections import defaultdict
from functools import reduce
from pathlib import Path

import treeswift

from index_ortholog_structures_v1 import BASE, GUIDES, META, MAPPING, OUT, pinned, read, require, sha, write
from project_ortholog_structures_v1 import load_trees, CLOSED
from publish_ortholog_coverage_v1 import PUBLIC, TABLE
from reconcile_ortholog_panels_v1 import Hierarchy

FINAL = META/"ortholog_structure_local_reconciliation_20261223_v1.json"
COUNTS = META/"ortholog_structure_local_branches_20261223_v1.tsv"


def local(tree, selected, bits, models):
    """Two adjacent resolved speciations and a matching modeled split at positive length."""
    store={}
    full=sum(selected.values())
    valid=set()
    for node in tree.traverse_postorder():
        if node.is_leaf():
            store[node]=([bits[node.label.split("_",1)[0]]]*len(models),selected.get(node.label,0),False)
            continue
        children=[store.pop(child) for child in node.children]
        states=[]
        ok=len(children)==2 and all(c[1] for c in children)
        for t,h in enumerate(models):
            states.append(reduce(h.join,(c[0][t] for c in children)))
            if ok and any(c[0][t]==states[-1] for c in children):
                ok=False
        if ok:
            for child,(below,represented,good) in zip(node.children,children):
                if good and child.edge_length is not None and child.edge_length>0:
                    side=below[0]
                    if all(m==side and h.up.get(m)==p for h,p,m in zip(models,states,below)):
                        if represented==side&full:
                            valid.add(side)
        store[node]=(states,sum(c[1] for c in children),ok)
    require(store[tree.root][1]==full,"Modeled tips missing")
    # A multifurcating root cannot establish the original gene root.
    return valid if len(tree.root.children)==2 else set()


def main():
    require(not FINAL.exists() and not COUNTS.exists(), "Existing results")
    prior=read(PUBLIC)
    pins={str(p):sha(p) for p in (PUBLIC,Path(__file__),CLOSED,Path("scripts/reconcile_ortholog_panels_v1.py"),
                                Path("scripts/project_ortholog_structures_v1.py"))}
    for p in (TABLE,OUT/"branches.tsv",OUT/"edge-families.tsv.gz",OUT/"lca.json",OUT/"candidate-proteins.tsv.gz"):
        pinned(p,prior["pins"][str(p)],pins)
    lca=read(OUT/"lca.json")
    pinned(MAPPING,lca["pins"][str(MAPPING)],pins)
    pos,views,_=load_trees(pins)
    bits={t:1<<i for t,i in pos.items()}
    with MAPPING.open() as f:
        fungi=sum(bits[r["taxon_id"]] for r in csv.DictReader(f,delimiter="\t") if r["study_role"]=="ingroup")
    models=[Hierarchy(views[v],526,fungi) for v in lca["views"]]
    edges={}
    with (OUT/"branches.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            side=int(r["fungal_side_mask_hex"],16)
            if side and r["in_all_14"]=="1":
                edges[int(r["view_index"]),int(r["edge_index"])]=side
    support=defaultdict(dict)
    with gzip.open(OUT/"edge-families.tsv.gz","rt") as f:
        next(f)
        for line in f:
            fid,alt,v,label,*rest=line.rstrip("\n").split("\t")
            if label!="any" or not rest[-1]:
                continue
            v=int(v)
            for edge in map(int,rest[-1].split(",")):
                side=edges.get((v,edge))
                if side:
                    x=support[int(fid)]
                    x[side]=x.get(side,0)|(1<<v)
    common={i:{s for s,n in d.items() if n==16383} for i,d in support.items()}
    common={i:s for i,s in common.items() if s}
    selected=defaultdict(dict)
    af=defaultdict(set)
    sequences=defaultdict(set)
    mapping={}
    with gzip.open(OUT/"candidate-proteins.tsv.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            i=int(r["profile"])
            if i not in common:
                continue
            alt=int(r["mafft"])
            require(mapping.setdefault(alt,i)==i,"Family ID")
            name=r["taxon_id"]+"_"+r["protein_id"].translate(str.maketrans(":,()","____"))
            selected[i][name]=bits[r["taxon_id"]]
            sequences[i].add(r["sequence_sha256"])
            if r["afdb_model_id"]:
                af[i].add(name)
    keep={fid:set(edges) for fid,edges in common.items()}
    for guide in GUIDES:
        source=BASE/"expanded-reconciliation-execution-20260923-v3"/guide/f"Results_expanded_{guide}/Resolved_Gene_Trees/Resolved_Gene_Trees.txt"
        pinned(source,lca["pins"][str(source)],pins)
        remaining={i:i for i in common} if guide=="profile" else mapping.copy()
        with source.open() as f:
            for row in f:
                tag,text=row.split(": ",1)
                i=remaining.pop(int(tag[2:]),None)
                if i is None:
                    continue
                if keep[i]:
                    tree=treeswift.read_tree_newick(text.strip())
                    keep[i] &= local(tree,selected[i],bits,models)
        require(not remaining, guide)
        print(guide,"remaining family-branch combinations",sum(map(len,keep.values())),flush=True)
    per=defaultdict(set)
    initial=defaultdict(set)
    for fid,sides in common.items():
        for side in sides:
            initial[side].add(fid)
        for side in keep[fid]:
            per[side].add(fid)
    distinct={i for i in common if len(sequences[i])==len(selected[i])}
    all_af={i for i in common if len(af[i])==len(selected[i])}
    path=OUT/"local-branch-families.tsv.gz"
    with TABLE.open() as f, COUNTS.open("x") as g, gzip.open(path,"wt") as h:
        g.write("fungi\tbefore_local\tlocal\tlocal_distinct\tlocal_distinct_all_af_available\tfungal_taxon_ids\n")
        h.write("fungal_side_mask_hex\tprofile\tall_distinct\tall_af_available\n")
        counts=[]
        for r in csv.DictReader(f,delimiter="\t"):
            side=sum(bits[t] for t in r["fungal_taxon_ids"].split(","))
            before=int(r["any_model"])
            require(before==len(initial[side]),"Family count")
            ids=per[side]
            numbers=[len(ids),len(ids&distinct),len(ids&distinct&all_af)]
            counts.append(numbers)
            g.write("\t".join(map(str,[r["fungi"],before,*numbers,r["fungal_taxon_ids"]]))+"\n")
            for i in sorted(ids):
                h.write(f"{hex(side)}\t{i}\t{int(i in distinct)}\t{int(i in all_af)}\n")
    pinned(path,sha(path),pins)
    pinned(COUNTS,sha(COUNTS),pins)
    metrics={k:{str(t):sum(n[j]>=t for n in counts) for t in [1,5,10,25,50,100]}
             for j,k in enumerate(("local","local_distinct","local_distinct_all_af_available"))}
    write(FINAL,dict(status="complete_local_LCA_structural_coverage_sensitivity",pins=pins,
          shared_fungal_splits=len(counts),families_screened=len(common),families_with_local_edge=sum(bool(x) for x in keep.values()),
          combinations_before=sum(map(len,common.values())),combinations_after=sum(map(len,keep.values())),
          branches=metrics,scientific_eligibility=False,scope="Matching unrooted candidate splits in all 14 views. Adjacent local speciations in both resolved gene trees against all three rootable PMSF ML trees. Assumes gene roots, permits discordance elsewhere. Availability before structural QC."))
    print(metrics)


if __name__=="__main__":
    main()
