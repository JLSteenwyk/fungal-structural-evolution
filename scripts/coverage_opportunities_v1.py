"""Exact, single-tip counterfactuals on the frozen gene and species trees, before structural QC."""
from collections import defaultdict
import csv
from functools import reduce
import gzip
import json
from pathlib import Path
import numpy as np
import treeswift
from coverage_plan_v1 import OUT, stage, ORTH, IX, PANEL, FAM, PUBLIC, read, verify, sha, require
from matched_screen_v1 import AXES, BR, LABELS
from matched_comparisons_v1 import MANIFEST,TREES
from index_ortholog_structures_v1 import SEQ
from reconcile_ortholog_panels_v1 import Hierarchy
from seagate_project import LOCAL,MATCH

BASE=1<<526
FULL=BASE-1


def bits(mask):
    while mask:
        bit=mask&-mask
        yield bit
        mask ^= bit


def incident(edges,side,full):
    """Two maximal proper groups on each side of an unrooted binary split."""
    arms=[]
    for part in (side,side^full):
        children=[e for e in edges if e!=part and (e&part)==e]
        first=max(children,key=int.bit_count,default=part&-part)
        second=part^first
        require(first and second and (first in edges or first.bit_count()==1)
                and (second in edges or second.bit_count()==1),"Nonbinary split")
        arms.extend([first,second])
    return arms


def constrain(allowed,observed,groups):
    """BASE encodes no addition. Every other allowed bit is one possible new tip."""
    for group in groups:
        if not group&observed:
            allowed &= group
            if not allowed: break
    return allowed


def local_options(tree,tips,observed,species,models,arms):
    full=sum(tips.values())
    choices=(full^observed)|BASE
    if len(tree.root.children)!=2: return {}
    store={}
    possible=defaultdict(int)
    for node in tree.traverse_postorder():
        if node.is_leaf():
            store[node]=([species[node.label.split("_",1)[0]]]*len(models),tips.get(node.label,0),0)
            continue
        children=[store.pop(c) for c in node.children]
        states=[reduce(h.join,(ch[0][i] for ch in children)) for i,h in enumerate(models)]
        ok=0
        if len(children)==2 and all(s not in (children[0][0][i],children[1][0][i]) for i,s in enumerate(states)):
            ok=constrain(choices,observed,[ch[1] for ch in children])
        if ok:
            for child,(below,mask,good) in zip(node.children,children):
                side=below[0]
                if not good or not child.edge_length or child.edge_length<=0 or side not in arms: continue
                if not all(m==side and h.up.get(m)==p for h,p,m in zip(models,states,below)): continue
                if (mask^side)&observed: continue
                add=constrain(ok&good&~(mask^side),observed,arms[side])
                if add: possible[side]|=add
        store[node]=(states,sum(ch[1] for ch in children),ok)
    require(store[tree.root][1]==full,"Resolved tips")
    return dict(possible)


def positive_options(tree,tips,observed,possible):
    """Retain only unique positive gene edges. Preserve support for prospective filtering."""
    full=sum(tips.values())
    store={}
    genes=defaultdict(list)
    low=observed&-observed
    for u in tree.traverse_postorder():
        m=tips.get(u.label,0) if u.is_leaf() else sum(store.pop(c) for c in u.children)
        store[u]=m
        if u.parent is None: continue
        if m&low: m^=full
        if not m or not (m&observed): continue
        genes[m&observed].append((m,u))
    require(store[tree.root]==full,"Native tips")
    for side,allow in possible.items():
        target=(side if not side&low else FULL^side)&full
        seen=twice=0
        matches=[]
        for m,u in genes[target&observed]:
            matches_here=allow&~(m^target)
            twice |= matches_here&seen
            seen |= matches_here
            if u.edge_length and u.edge_length>0 and not u.is_leaf():
                matches.append((matches_here,float(u.label) if u.label else -1.))
        for choices,support in matches:
            allowed=choices&~twice
            if allowed: yield side,allowed,support


def main():
    lca=ORTH/"lca.json"
    paths=[PUBLIC,LOCAL,IX,PANEL,FAM,BR,MATCH,LABELS,AXES,lca,MANIFEST,SEQ,
           Path("scripts/reconcile_ortholog_panels_v1.py")]
    finish=stage("opportunities",paths)
    pins=read(LOCAL)["pins"]
    verify({p:pins[str(p)] for p in (AXES,LABELS,MATCH,lca)})
    verify({p:read(PUBLIC)["pins"][str(p)] for p in (BR,IX,FAM)})
    verify({SEQ:read(lca)["pins"][str(SEQ)],PANEL:read(FAM)["artifacts"][PANEL.name],
            MANIFEST:read(BR)["pins"][str(MANIFEST)]})
    axes=read(AXES)
    positions={t:1<<i for t,i in axes["positions"].items()}
    require(len(positions)==526 and sum(positions.values())==FULL,"Taxon axis")
    names=read(ORTH/"index.json")["species"]
    verify({ORTH/"index.json":read(FAM)["pins"][str(ORTH/"index.json")]})
    fungal=sum(positions[t] for t in positions if t.startswith("F"))
    require(fungal.bit_count()==501,"Ingroup")
    arms={sum(positions[t] for t in r["fungal_taxon_ids"].split(",")):set()
          for r in csv.DictReader(LABELS.open(),delimiter="\t")}
    views={v["view"]:[int(b["split_mask_hex"],16) for b in v["branches"]]
           for v in axes["views"] if v["cohort"]=="full_primary"}
    require(len(views)==14 and len(arms)==388,"Panel")
    for edges in views.values():
        all_edges=set(edges)|{e^FULL for e in edges}
        for side in arms:
            require(side in all_edges,side)
            arms[side].update(incident(all_edges,side,FULL))
    models=[Hierarchy(views[v],526,fungal) for v in read(lca)["views"]]
    a=np.memmap(IX,dtype="<u4",mode="r",shape=(5815847,8))
    core=np.fromfile(PANEL,dtype="u1")>0
    count=np.bincount(a[core&(a[:,3]>0),1],minlength=658183)
    select=core&(count[a[:,1]]>=3)
    expected=defaultdict(set)
    with gzip.open(MATCH,"rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            expected[int(r["profile"])].add(int(r["fungal_side_mask_hex"],16))
    observed=defaultdict(int)
    labels=defaultdict(dict)
    native=defaultdict(dict)
    ordinal=defaultdict(dict)
    cross={}
    with SEQ.open() as f:
        for i,line in enumerate(f):
            if not select[i]: continue
            key,gene=line.rstrip().split(": ",1)
            s,fid,alt,state,_,_,idx,num=map(int,a[i])
            require(key==f"{s}_{num}" and cross.setdefault(alt,fid)==fid,"Gene index")
            tax=names[str(s)]
            bit=positions[tax]
            label=tax+"_"+gene.translate(str.maketrans(":,()","____"))
            labels[fid][label]=native[fid][key]=bit
            ordinal[fid][bit]=idx
            if state: observed[fid]|=bit
    require(len(native)==22999 and all(len(native[k])==len(labels[k])==len(ordinal[k])
            and observed[k].bit_count()==count[k] for k in native),"Core crosswalk")
    # Three-member groups have no internal unrooted split or resolved tree.
    eligible={k for k,v in native.items() if len(v)>=4}
    require(set(expected)<=eligible,"Baseline families")
    common={}
    for guide in ["profile","mafft"]:
        path=next(Path(p) for p in pins if f"/{guide}/Results_expanded_" in p and p.endswith("/Resolved_Gene_Trees.txt"))
        verify({path:pins[str(path)]})
        pending=eligible.copy()
        with path.open() as f:
            for line in f:
                key,raw=line.split(": ",1)
                fid=int(key[2:])
                if guide=="mafft": fid=cross.get(fid)
                if fid not in pending: continue
                pending.remove(fid)
                if guide=="mafft" and not common[fid]: continue
                opts=local_options(treeswift.read_tree_newick(raw.strip()),labels[fid],observed[fid],positions,models,arms)
                if guide=="profile": common[fid]=opts
                else: common[fid]={s:m&opts[s] for s,m in common[fid].items() if m&opts.get(s,0)}
        require(not pending,"Missing resolved trees")
        print("Reconciled",guide,sum(map(bool,common.values())),flush=True)

    with MANIFEST.open() as f:
        tree_hash={r["relative_path"]:r["sha256"] for r in csv.DictReader(f,delimiter="\t")}
    path=OUT/"projected.tsv.gz"
    generated=checked=0
    with gzip.open(path,"wt",compresslevel=2) as out:
        print("atlas_index","profile","side","support","existing","modeled","core",sep="\t",file=out)
        for fid,potential in sorted(common.items()):
            before=set()
            if potential:
                rel=f"Source/WorkingDirectory/Trees_ids/OG{fid:07d}.txt"
                verify({TREES/rel:tree_hash[rel]})
                tree=treeswift.read_tree_newick((TREES/rel).read_text().strip())
                for side,choices,support in positive_options(tree,native[fid],observed[fid],potential):
                    if choices&BASE: before.add(side)
                    for bit in bits(choices&FULL):
                        print(ordinal[fid][bit],fid,hex(side),support,int(side in expected[fid]),
                              int(count[fid]),len(labels[fid]),sep="\t",file=out)
                        generated+=1
            require(before==expected[fid],(fid,"Baseline disagreement",before,expected[fid]))
            checked+=len(before)
    require(checked==41092,"Reference matches")
    finish([path],families=len(eligible),too_small=len(native)-len(eligible),baseline=checked,
           counterfactual_rows=generated,views=len(views))


if __name__=="__main__":
    main()
