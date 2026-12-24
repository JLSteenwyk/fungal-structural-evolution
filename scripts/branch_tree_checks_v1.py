"""Check branch identity across taxon subsets and reconcile with alternative gene roots."""
from collections import defaultdict, Counter
import csv
import gzip
import json
from pathlib import Path
import pandas as pd
import treeswift

from branch_validation_storage_v1 import OUT,stage
from seagate_project import ROOT,ORTH,LOCAL,MATCH,CAND,verify,read,require
from ortholog_local_reconciliation_v1 import local
from reconcile_ortholog_panels_v1 import Hierarchy
from matched_screen_v1 import AXES,BR

SUBSETS=Path("metadata/native_subset_tree_comparisons_completed_20261223_v1.json")
MEMBERS=Path("results/phylogeny/native-taxon-refit-inputs-20261001-v1/taxon_membership.tsv")


def midpoint(tree):
    """Return whether a unique midpoint edge exists, leaving the tree rerooted if so."""
    tree.root.edge_length=None
    def longest(start):
        parents={start:None}
        dist={start:0.}
        todo=[start]
        while todo:
            u=todo.pop()
            for v in list(u.children)+([u.parent] if u.parent is not None else []):
                if v in parents:
                    continue
                length=(u if u.parent==v else v).edge_length
                require(length is not None and length>=0,"Branch length")
                parents[v]=u
                dist[v]=dist[u]+length
                todo.append(v)
        return max(tree.traverse_leaves(),key=lambda u:(dist[u],u.label)),parents,dist
    a=longest(next(tree.traverse_leaves()))[0]
    b,previous,dist=longest(a)
    mid=dist[b]/2
    u=b
    while dist[u]>mid+1e-10:
        v=previous[u]
        if dist[v]<mid-1e-10:
            child=u if u.parent==v else v
            tree.reroot(child,length=child.edge_length/2)
            tree.suppress_unifurcations()
            return True
        u=v
    # The original binary root has degree two when unrooted.
    return u==tree.root and len(u.children)==2 and all(c.edge_length>0 for c in u.children)


def subsets():
    receipt=Path(read(SUBSETS)["producer_receipt"])
    table=receipt.parent/"split_presence.tsv.gz"
    verify({receipt:read(SUBSETS)["producer_receipt_sha256"],table:read(receipt)["artifacts"][table.name],
            MEMBERS:read(receipt)["source_hashes"][str(MEMBERS)]})
    presence=pd.read_table(table)
    members=pd.read_table(MEMBERS)
    branches=pd.read_table(ROOT/"branches.tsv")
    counts=[]
    for cohort,frame in presence.groupby("cohort"):
        tips=set(members[(members.policy==cohort)&(members.retained==1)].taxon_id)
        expect=next(r["taxa"] for r in read(SUBSETS)["cohort_summaries"] if r["cohort"]==cohort)
        require(len(tips)==expect and frame.view.nunique()==22,cohort)
        def canon(s):
            return min(tuple(sorted(s)),tuple(sorted(tips-s)),key=lambda x:(len(x),x))
        available={}
        for label,g in frame.groupby("split_taxa_json"):
            require(len(g)==22 and g.view.nunique()==22,label)
            available[canon(set(json.loads(label)))]=(int(g.present.sum()),int(g.support_rule_met.eq(True).sum()))
        groups=[canon(set(t.split(","))&tips) for t in branches.fungal_taxon_ids]
        duplicate=Counter(groups)
        for r,group in zip(branches.itertuples(),groups):
            observed,passed=available.get(group,(0,0))
            counts.append(dict(side=r.side,cohort=cohort,present=observed,supported=passed,
                               retained_fungi=len(set(r.fungal_taxon_ids.split(","))&tips),
                               unique=len(group)>=2 and duplicate[group]==1))
    return pd.DataFrame(counts)


def main():
    lca=ORTH/"lca.json"
    finish=stage("trees",[SUBSETS,LOCAL,MATCH,CAND,AXES,BR,lca,ROOT/"screen.json",
        Path("scripts/ortholog_local_reconciliation_v1.py"),Path("scripts/reconcile_ortholog_panels_v1.py")])
    verify(read(ROOT/"screen.json")["outputs"])
    verify({p:read(LOCAL)["pins"][str(p)] for p in [MATCH,CAND,lca]})
    verify({AXES:read(BR)["pins"][str(AXES)]})
    df=subsets()
    require(len(df)==388*4,"Tree subsets")
    df.to_csv(OUT/"subsets.tsv",index=False,sep="\t")
    axes=read(AXES)
    bits={t:1<<i for t,i in axes["positions"].items()}
    taxa=pd.read_table(ROOT/"taxon.tsv")
    fungi=sum(bits[t] for t in taxa[taxa.study_role=="ingroup"].taxon_id)
    models=[Hierarchy([int(e["split_mask_hex"],16) for e in view["branches"]],526,fungi)
            for view in axes["views"] if view["cohort"]=="full_primary" and view["view"] in read(lca)["views"]]
    require(len(models)==3,"ML views")
    targets=defaultdict(set)
    for r in pd.read_table(MATCH).itertuples():
        targets[r.profile].add(int(r.fungal_side_mask_hex,16))
    select=defaultdict(dict)
    mafft={}
    with gzip.open(CAND,"rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            fid=int(r["profile"])
            if fid in targets:
                key=r["taxon_id"]+"_"+r["protein_id"].translate(str.maketrans(":,()","____"))
                select[fid][key]=bits[r["taxon_id"]]
                mafft[int(r["mafft"])]=fid
    results=[]
    for guide in ("profile","mafft"):
        path=next(Path(p) for p in read(LOCAL)["pins"] if "/"+guide+"/Results_expanded_" in p and p.endswith("/Resolved_Gene_Trees.txt"))
        verify({path:read(LOCAL)["pins"][str(path)]})
        remaining=set(targets)
        with path.open() as f:
            for line in f:
                tag,text=line.split(": ",1)
                code=int(tag[2:])
                fid=code if guide=="profile" else mafft.get(code)
                if fid not in remaining:
                    continue
                remaining.remove(fid)
                tree=treeswift.read_tree_newick(text.strip())
                require(targets[fid]<=local(tree,select[fid],bits,models),(fid,"Original reconciliation"))
                labels={u.label for u in tree.traverse_leaves()}
                resolved=midpoint(tree)
                require(labels=={u.label for u in tree.traverse_leaves()},"Lost leaves")
                matched=local(tree,select[fid],bits,models) if resolved else set()
                for side in sorted(targets[fid]):
                    results.append(dict(profile=fid,side=hex(side),guide=guide,midpoint_resolved=resolved,
                                        retained=side in matched))
        require(not remaining,guide)
        print("Midpoint screen",guide,len(results),flush=True)
    out=pd.DataFrame(results)
    require(len(out)==82184 and not out.duplicated(["profile","side","guide"]).any(),"Root keys")
    grouped=out.groupby(["profile","side"])[["midpoint_resolved","retained"]].all()
    grouped.to_csv(OUT/"roots.tsv",sep="\t")
    finish([OUT/"roots.tsv",OUT/"subsets.tsv"],resolved=int(grouped.midpoint_resolved.sum()),
           retained=int(grouped.retained.sum()),views=88)


if __name__=="__main__":
    main()
