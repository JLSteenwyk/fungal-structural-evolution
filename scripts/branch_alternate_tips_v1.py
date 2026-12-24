"""Resample tips for every frozen family-edge without reference to structural divergence."""
from concurrent.futures import ProcessPoolExecutor,as_completed
from functools import lru_cache
import hashlib
import multiprocessing
from pathlib import Path
import sys
import pandas as pd
import treeswift

import matched_comparisons_v1 as old
from branch_validation_storage_v1 import OUT, stage, primary
from seagate_project import ROOT, sha, hashes, read, save, require, verify

BATCHES = OUT/"tips-replay"
PIN = {}
EXPECTED = {}


def alternate(tree,tips,sides):
    """Select the second nearest modeled tip in each arm that has a choice."""
    full = sum(tips.values())
    masks,edges = {},{}
    for u in tree.traverse_postorder():
        m = tips.get(u.label,0) if u.is_leaf() else sum(masks[c] for c in u.children)
        masks[u] = m
        if u.parent and min(m.bit_count(),(full^m).bit_count())>=2:
            key = min(m,full^m)
            edges[key] = None if key in edges else u
    require(masks[tree.root]==full and full.bit_count()==len(tips),"Taxon census")

    def arms(u,previous):
        for v in u.children:
            if v is not previous and masks[v]:
                yield v,v.edge_length
        if u.parent is not None and u.parent is not previous and masks[u]!=full:
            yield u.parent,u.edge_length

    @lru_cache(None)
    def closest(u,p):
        if u.is_leaf():
            return [(0.,u.label)]
        # Merge ordered child lists. A shared parent edge can round different
        # child distances to the same float. Preserve each child's winner.
        children=[[(d+length,name) for d,name in closest(v,u)] for v,length in arms(u,p)]
        first=min(x[0] for x in children)
        other=[x[1] if x[0]==first else x[0] for x in children if x[0]!=first or len(x)>1]
        return [first,min(other)] if other else [first]

    for side in sides:
        part = side & full
        u = edges[min(part,full^part)]
        require(u is not None and u.edge_length>0,hex(side))
        v = u.parent
        a,b = (u,v) if masks[u]==part else (v,u)
        first,second = [],[]
        for here,other in ((a,b),(b,a)):
            options = [closest(child,here) for child,_ in arms(here,other)]
            require(len(options)==2,"Invalid incident groups")
            first.extend(sorted(o[0][1] for o in options))
            second.extend(sorted(o[-1][1] for o in options))
        require(len(set(second))==4 and all(bool(side&tips[t])==(i<2) for i,t in enumerate(second)),side)
        yield side,u,first,second
    closest.cache_clear()


def work(job):
    i,ids=job
    table = BATCHES/f"choices-{i:03d}.tsv"
    proof = table.with_suffix(".json")
    if proof.exists():
        saved = read(proof)
        require(saved["binding"]==PIN and saved["ids"]==ids and sha(table)==saved["sha256"],proof)
        return saved["rows"]
    rows=[]
    for fid in ids:
        path = f"Source/WorkingDirectory/Trees_ids/OG{fid:07d}.txt"
        raw = (old.TREES/path).read_bytes()
        require(hashlib.sha256(raw).hexdigest()==old.TREE_HASHES[path],path)
        tree = treeswift.read_tree_newick(raw.decode().strip())
        tips = {t:old.BITS[next(iter(opts.values()))["taxon_id"]] for t,opts in old.FAMILIES[fid].items()}
        for side,node,initial,names in alternate(tree,tips,old.EDGES[fid]):
            require(",".join(initial)==EXPECTED[fid,hex(side)],(fid,side))
            changed = len(set(names)-set(initial))
            if changed:
                row = old.compare(fid,names,side,node,"second")
            else:
                row = dict(profile=fid,side=hex(side),tips=",".join(names),status="unchanged")
            rows.append(dict(row,changed=changed))
    pd.DataFrame(rows).to_csv(table,sep="\t",index=False)
    save(proof,dict(binding=PIN,ids=ids,sha256=sha(table),rows=len(rows)))
    print("Batch",i,len(rows),flush=True)
    return len(rows)


def main():
    sys.setrecursionlimit(20000)
    paths = [ROOT/"comparisons.json",ROOT/"profiles.json",ROOT/"coverage.json",old.BR,old.REPORT,
             old.MANIFEST,old.MATCH,old.LOCAL,old.DBRC,old.AUDIT,Path(old.__file__),
             Path("scripts/matched_geometry_v1.py"),Path("scripts/matched_profiles_v1.py")]
    finish = stage("tips",paths)
    PIN.update(hashes(paths+[Path(__file__),Path("scripts/branch_validation_storage_v1.py")]))
    BATCHES.mkdir(exist_ok=True)
    data = primary()
    EXPECTED.update({(r.profile,r.side):r.tips for r in data.itertuples()})
    for name in ("profiles","coverage"):
        verify(read(ROOT/f"{name}.json")["outputs"])
    old.load()
    ids = sorted(old.EDGES)
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context("fork")) as pool:
        tasks=[pool.submit(work,(i,ids[i::64])) for i in range(64)]
        n=sum(f.result() for f in as_completed(tasks))
    require(n==len(EXPECTED),"Edge count")
    finish(sorted(BATCHES.glob("choices-*")),rows=n,families=len(ids))


if __name__=="__main__":
    main()
