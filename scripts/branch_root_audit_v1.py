"""Confirm midpoint rooting retains all unrooted splits and patristic distances."""
import math
from pathlib import Path
import pandas as pd
import treeswift
from branch_validation_storage_v1 import OUT,stage
from branch_tree_checks_v1 import midpoint
from seagate_project import ROOT,LOCAL,verify,read,require


def ledger(tree,ids):
    """Collapse the two root arcs to one unrooted edge. Include terminal edges."""
    full=(1<<len(ids))-1
    masks={}
    splits={}
    for node in tree.traverse_postorder():
        m=ids[node.label] if node.is_leaf() else sum(masks.pop(c) for c in node.children)
        masks[node]=m
        if node is not tree.root:
            key=min(m,full^m)
            splits[key]=splits.get(key,0.)+node.edge_length
    require(masks[tree.root]==full,"Unrooted tree lost a leaf")
    return splits


def audit_one(tree):
    names=[t.label for t in tree.traverse_leaves()]
    ids={t:1<<i for i,t in enumerate(names)}
    require(len(ids)==len(names),"Ambiguous leaf labels")
    first=ledger(tree,ids)
    require(midpoint(tree),"Ambiguous midpoint")
    second=ledger(tree,ids)
    require(first.keys()==second.keys() and all(math.isclose(x,second[k],rel_tol=1e-10,abs_tol=1e-12)
                                               for k,x in first.items()),"Unrooted split or length changed")
    # Verify the midpoint of a diameter lies inside the root edge using subtree heights.
    heights=[]
    for child in tree.root.children:
        dist={child:0.}
        for node in child.traverse_preorder():
            for sub in node.children: dist[sub]=dist[node]+sub.edge_length
        heights.append(max(dist.values()))
    require(len(heights)==2 and abs(heights[0]-heights[1])<=sum(c.edge_length for c in tree.root.children)+1e-9,
            "Midpoint outside root edge")
    return len(first)


def main():
    proof=OUT/"trees.json"
    finish=stage("root-audit",[proof,ROOT/"coverage.json",LOCAL,Path("scripts/branch_tree_checks_v1.py")])
    verify(read(proof)["outputs"])
    verify(read(ROOT/"coverage.json")["outputs"])
    ids=set(pd.read_table(OUT/"roots.tsv").profile)
    panel=pd.read_table(ROOT/"panel.tsv",usecols=["profile","native_id"])
    from seagate_project import CAND
    verify({CAND:read(LOCAL)["pins"][str(CAND)]})
    cross=pd.read_table(CAND,usecols=["profile","mafft"]).drop_duplicates()
    cross=cross[cross.profile.isin(ids)]
    require(len(cross)==len(ids)==6986 and panel.profile.isin(ids).any(),"Crosswalk")
    result={}
    for guide in ["profile","mafft"]:
        source=next(Path(k) for k in read(LOCAL)["pins"] if f"/{guide}/Results_expanded_" in k and k.endswith("/Resolved_Gene_Trees.txt"))
        verify({source:read(LOCAL)["pins"][str(source)]})
        wanted=set(cross[guide])
        edges=0
        with source.open() as f:
            for line in f:
                name,text=line.split(": ",1)
                fid=int(name[2:])
                if fid in wanted:
                    wanted.remove(fid)
                    edges+=audit_one(treeswift.read_tree_newick(text.strip()))
        require(not wanted,guide)
        result[guide]=edges
    finish([],trees=2*len(ids),unrooted_edges=result)


if __name__=="__main__":
    main()
