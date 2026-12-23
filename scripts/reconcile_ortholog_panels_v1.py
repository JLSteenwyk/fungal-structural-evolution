#!/usr/bin/env python3
"""Conditional LCA reconciliation of both OrthoFinder rooted genealogies with PMSF ML trees."""
import csv
import gzip
from pathlib import Path
from functools import reduce

import numpy as np
import treeswift

from index_ortholog_structures_v1 import (
    GUIDES, BASE, OUT, META, MAPPING, SEQ, N, read, write, require, sha, pinned)
from project_ortholog_structures_v1 import load_trees, CLOSED

RESOLVED = META/"expanded_resolved_tree_completed_receipt_20260923.json"


class Hierarchy:
    """Root only on the declared ingroup/outgroup split. Masks index descendant leaves."""
    def __init__(self, edges, n, fungi):
        full = (1<<n)-1
        outside = full^fungi
        require(fungi in edges or outside in edges, "Missing designated root edge")
        groups = {full, fungi, outside} | {1<<i for i in range(n)}
        for part in edges:
            if part in (fungi,outside):
                continue
            if part & fungi and part & outside:
                part = full^part
            require(part and (not part & fungi or not part & outside), "Incompatible root")
            groups.add(part)
        require(len(groups)==2*n-1, "Binary tree required")
        self.up = {}
        self.cache = {}
        active = [1<<i for i in range(n)]
        for mask in sorted(groups, key=int.bit_count):
            if mask.bit_count()==1:
                continue
            children = {active[i] for i in range(n) if mask & (1<<i)}
            require(len(children)==2 and sum(children)==mask, "Hierarchy overlap")
            for child in children:
                self.up[child]=mask
            for i in range(n):
                if mask & (1<<i):
                    active[i] = mask

    def join(self, x, y):
        key = (x,y)
        if key not in self.cache:
            u=x
            while y & ~u:
                u=self.up[u]
            self.cache[key]=u
        return self.cache[key]


def reconcile(tree, selected, bits, models):
    """Report counts on the full family and at nodes separating retained modeled genes."""
    store = {}
    totals = [[0,0] for _ in models]
    tips = seen = joins = unresolved = uncertain = 0
    for node in tree.traverse_postorder():
        if node.is_leaf():
            bit=bits[node.label.split("_",1)[0]]
            tips += 1
            kept = node.label in selected
            seen += kept
            store[node]=([bit]*len(models),kept)
        else:
            if len(node.children)!=2:
                # Leave multifurcations unresolved, preserving ancestry for parent mapping.
                children=[store.pop(c) for c in node.children]
                n=sum(int(kept) for _,kept in children)
                joins+=max(n-1,0)
                unresolved+=1
                uncertain+=int(n>1)
                store[node]=([reduce(model.join,(a[t] for a,_ in children))
                              for t,model in enumerate(models)],n>0)
                continue
            a,ka=store.pop(node.children[0])
            b,kb=store.pop(node.children[1])
            joins += ka and kb
            states=[]
            for t,model in enumerate(models):
                state=model.join(a[t],b[t])
                states.append(state)
                if state==a[t] or state==b[t]:
                    totals[t][0]+=1
                    totals[t][1]+=int(ka and kb)
            store[node]=(states,ka or kb)
    require(seen==len(selected) and joins==seen-1, "Incomplete modeled tip set")
    return tips, totals, unresolved, uncertain, int(len(tree.root.children)!=2)


def main():
    rc = OUT/"lca.json"
    require(not rc.exists(), "Already reconciled")
    pins={str(p):sha(p) for p in (Path(__file__),Path("scripts/project_ortholog_structures_v1.py"),
          CLOSED,RESOLVED,OUT/"families.json",OUT/"index-readback.json")}
    check=read(OUT/"index-readback.json")
    require(check["status"]=="passed_all_protein_structure_and_family_index_checks","Index readback required")
    fam=read(OUT/"families.json")
    pinned(OUT/"index.json",fam["pins"][str(OUT/"index.json")],pins)
    pinned(OUT/"proteins.u32",check["pins"][str(OUT/"proteins.u32")],pins)
    pinned(SEQ,check["pins"][str(SEQ)],pins)
    pinned(OUT/"panel.u8",fam["artifacts"]["panel.u8"],pins)
    idx=read(OUT/"index.json")
    pinned(MAPPING,idx["pins"][str(MAPPING)],pins)
    pos,views,_=load_trees(pins)
    with MAPPING.open() as f:
        fungal=sum(1<<pos[r["taxon_id"]] for r in csv.DictReader(f,delimiter="\t") if r["study_role"]=="ingroup")
    bits={t:1<<j for t,j in pos.items()}
    models={}
    skipped=[]
    for v,edges in views.items():
        if v.startswith("concat:") and v.endswith(":ml"):
            if ((1<<526)-1)^fungal in edges:
                models[v]=Hierarchy(edges,526,fungal)
            else:
                skipped.append(v)
    require(len(models)==3 and len(skipped)==1, "PMSF ML census")
    data=np.memmap(OUT/"proteins.u32",dtype="<u4",mode="r",shape=(N,8))
    panel=np.fromfile(OUT/"panel.u8",dtype="u1")
    represented=(panel>0)&(data[:,3]>0)
    sizes=np.bincount(data[:,1])
    count=np.bincount(data[represented,1],minlength=len(sizes))
    wanted=set(np.flatnonzero(count>=4).tolist())
    selected={fid:set() for fid in wanted}
    lookup=[{},{}]
    with SEQ.open() as f:
        for i,line in enumerate(f):
            if not represented[i]:
                continue
            fid=int(data[i,1])
            if fid not in wanted:
                continue
            s,protein=line.rstrip().split(": ",1)
            name=idx["species"][s.split("_")[0]]+"_"+protein.translate(str.maketrans(":,()","____"))
            selected[fid].add(name)
            for k in range(2):
                alt=int(data[i,k+1])
                require(lookup[k].setdefault(alt,fid)==fid, "Family crosswalk")
    require(all(len(selected[f])==count[f] for f in wanted), "Selected count")
    output=OUT/"conditional-lca-v2.tsv.gz"
    clean={}
    nonbinary=set()
    uncertain_families=set()
    with gzip.open(output,"wt",compresslevel=2) as f:
        f.write("profile\tgene_tree_source\tpmsf_ml\tfull_genes\tmodeled_genes\tfull_lca_duplications\tmodeled_join_lca_duplications\tnonbinary_nodes\tnonbinary_modeled_joins\tnonbinary_root\n")
        for k,guide in enumerate(GUIDES):
            audit=META/f"expanded_resolved_tree_{guide}_completed_readback_20260923.json"
            pinned(audit,read(RESOLVED)["guides"][k]["receipt_sha256"],pins)
            source=BASE/"expanded-reconciliation-execution-20260923-v3"/guide/f"Results_expanded_{guide}/Resolved_Gene_Trees/Resolved_Gene_Trees.txt"
            pinned(source,read(audit)["resolved_tree_file_sha256"],pins)
            remaining=lookup[k].copy()
            with source.open() as inp:
                for line in inp:
                    key, newick=line.split(": ",1)
                    alt=int(key[2:])
                    if alt not in remaining:
                        continue
                    fid=remaining.pop(alt)
                    tips,stats,unresolved,uncertain,root_issue=reconcile(treeswift.read_tree_newick(newick.strip()),selected[fid],bits,list(models.values()))
                    require(tips==sizes[fid], "Gene count")
                    if unresolved:
                        nonbinary.add(fid)
                    if uncertain or root_issue:
                        uncertain_families.add(fid)
                    for v,(total,conditional) in zip(models,stats):
                        f.write(f"{fid}\t{guide}\t{v}\t{tips}\t{count[fid]}\t{total}\t{conditional}\t{unresolved}\t{uncertain}\t{root_issue}\n")
                        if not (conditional or uncertain or root_issue):
                            clean.setdefault((guide,v),set()).add(fid)
            require(not remaining, "Missing resolved tree")
            print("Completed conditional reconciliation",guide,len(wanted),flush=True)
    require(len(clean)==6, "Missing alternatives")
    common=set.intersection(*clean.values())
    summary={str(k):sum(int(count[i]>=k) for i in common) for k in [4,10,25,50,100,200]}
    write(rc,dict(status="complete_conditional_rooted_gene_tree_lca_sensitivity",pins=pins,
        artifacts={output.name:sha(output)},families=len(wanted),fits=6*len(wanted),
        nonbinary_families=len(nonbinary),ambiguous_modeled_join_or_root=len(uncertain_families),
        no_modeled_join_duplication_all_six=summary,skipped_missing_root_split=skipped,
        views=list(models),scientific_eligibility=False,
        scope="Fixed OrthoFinder roots and resolutions, LCA mapping to rooted PMSF ML species trees. Discordance can mimic duplication. Missing structural data do not prune the reconciliation trees."))
    print(summary)


if __name__=="__main__":
    main()
