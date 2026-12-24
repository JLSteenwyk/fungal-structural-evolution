"""Deterministic family and reconciled quartet comparisons, independent of RepeatModeler."""
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import gzip
import hashlib
import multiprocessing
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import parasail
import treeswift
from matched_geometry_v1 import measure, METRICS
from matched_profiles_v1 import DT,PARTS
from matched_quartets_v1 import quartets
from seagate_project import (begin, read, save, sha, verify, hashes, require, ROOT, LOCAL, MATCH, ORTH)

PANEL = ROOT/"panel.tsv"
BLOCKS = ROOT/"comparisons"
DB = Path("results/structural_clusters/full-prediction-atlas-database-20261006-v2")
DBRC = Path("metadata/full_atlas_foldseek_database_20261006_v2.json")
AUDIT = Path("metadata/full_atlas_foldseek_readback_20261006_v3.json")
TREES = Path("results/orthology/expanded-reconciliation-inputs-complete-v2/profile")
MANIFEST = TREES/"copied_files.tsv"
BR = ORTH/"branches.json"
REPORT = Path("metadata/ortholog_structure_coverage_20261223_v1.json")
FAMILIES = defaultdict(dict)
EDGES = defaultdict(list)
SS = {}
CACHE = {}
TREE_HASHES = {}
BIND = {}
BITS = {}


def load():
    verify({MATCH:read(LOCAL)["pins"][str(MATCH)],BR:read(REPORT)["pins"][str(BR)],
            MANIFEST:read(BR)["pins"][str(MANIFEST)],DBRC:read(AUDIT)["producer_receipt_sha256"]})
    BITS.update({t:1<<i for t,i in read(BR)["positions"].items()})
    with gzip.open(MATCH,"rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            EDGES[int(r["profile"])].append(int(r["fungal_side_mask_hex"],16))
    require(len(EDGES)==6986 and sum(map(len,EDGES.values()))==41092, "Local edge census")
    with MANIFEST.open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            TREE_HASHES[r["relative_path"]] = r["sha256"]
    with PANEL.open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            fid = int(r["profile"])
            opts = FAMILIES[fid].setdefault(r["native_id"],{})
            require(r["source"] not in opts, "Duplicate predictor")
            opts[r["source"]] = r
            SS[r["model_id"]+"-v"+r["version"]] = None
    require(len(FAMILIES)==15866 and EDGES.keys()<=FAMILIES.keys(), "Families")
    for path in sorted(PARTS.glob("*.bin")):
        CACHE[int(path.stem)] = np.fromfile(path,dtype=DT)
    bind = DB/"source-and-output-bindings.json"
    verify({bind:read(DBRC)["source_and_output_bindings_sha256"]})
    files = [DB/name for name in ("structures.lookup","structures_ss.index","structures_ss")]
    known = read(bind)
    verify({p:known[str(p)] for p in files})
    with files[0].open() as f,files[1].open() as g,files[2].open("rb") as h:
        for link,index in zip(f,g,strict=True):
            key,name,_ = link.split()
            idx,offset,length = index.split()
            require(key==idx,"3Di index")
            if name in SS:
                h.seek(int(offset))
                val = h.read(int(length))
                require(SS[name] is None and val.endswith(b"\n\0"),name)
                SS[name] = np.frombuffer(val[:-2],dtype="u1")
    require(all(x is not None for x in SS.values()),"Missing 3Di")
    print("Coordinates and 3Di linked",len(SS),flush=True)


def compare(fid,names,side,node,variant):
    base = dict(profile=fid,side=hex(side),variant=variant,tips=",".join(names))
    if not names:
        return dict(base,status="unresolved_arms")
    opts = [FAMILIES[fid][name] for name in names]
    rows = [(r.get("ESMFold") if variant=="alternate" else r.get("AFDB")) or next(iter(r.values())) for r in opts]
    arrays,tri = [],[]
    for r in rows:
        start,n = int(r["pos"]),int(r["n"])
        a = CACHE[int(r["blk"])][start:start+n]
        t = SS[r["model_id"]+"-v"+r["version"]]
        require(len(a)==len(t)==n and hashlib.sha256(a["aa"].tobytes()).hexdigest()==r["digest"], r["native_id"])
        arrays.append(a)
        tri.append(t)
    frac = [int(r["reliable"])/int(r["pairs"]) if int(r["pairs"]) else 0 for r in rows]
    base.update(taxa=",".join(r["taxon_id"] for r in rows),strict_panel=int(rows[0]["strict_panel"]),
                distinct=len({r["digest"] for r in rows}),esm=sum(r["source"]=="ESMFold" for r in rows),
                min_reliable=min(frac),max_mean_pae=max(float(r["pae"]) for r in rows),
                gene_edge=node.edge_length if node else None,
                support=float(node.label) if node and node.label else None)
    stats,pairs = measure(arrays,tri,opening=15 if variant=="gap15" else 11)
    if pairs is not None and side:
        for p,dist in zip(("AB","AC","AD","BC","BD","CD"),pairs):
            base.update({k+"_"+p:v for k,v in zip(METRICS,dist)})
    return {**base,**stats}


def family(fid):
    panel = FAMILIES[fid]
    # Pair sampling is fixed by identity before observing any quality or distance.
    pair = sorted(panel,key=lambda x:hashlib.sha256(f"pair-v1/{fid}/{x}".encode()).digest())[:2]
    yield compare(fid,pair,0,None,"pair")
    if fid not in EDGES:
        return
    rel = f"Source/WorkingDirectory/Trees_ids/OG{fid:07d}.txt"
    raw = (TREES/rel).read_bytes()
    require(hashlib.sha256(raw).hexdigest()==TREE_HASHES[rel],rel)
    tree = treeswift.read_tree_newick(raw.decode().strip())
    tips = {nm:BITS[next(iter(opts.values()))["taxon_id"]] for nm,opts in panel.items()}
    for side,names,node in quartets(tree,tips,EDGES[fid]):
        for variant in ("primary","gap15"):
            yield compare(fid,names,side,node,variant)
        if any(len(panel[t])>1 for t in names):
            yield compare(fid,names,side,node,"alternate")


def process(job):
    i,fids = job
    path = BLOCKS/f"batch-{i:03d}.tsv"
    proof = path.with_suffix(".json")
    if proof.exists():
        prior = read(proof)
        require(prior["binding"]==BIND and prior["families"]==fids and prior["sha256"]==sha(path),path)
        return prior["counts"]
    rows = [r for fid in fids for r in family(fid)]
    df = pd.DataFrame(rows)
    df.to_csv(path,sep="\t",index=False)
    counts = Counter(df.variant)
    save(proof,dict(binding=BIND,families=fids,counts=counts,sha256=sha(path)))
    print("Batch",i,dict(counts),flush=True)
    return counts


def main():
    sys.setrecursionlimit(20000)
    paths = [ROOT/"coverage.json",ROOT/"profiles.json",PANEL,LOCAL,MATCH,REPORT,BR,MANIFEST,DBRC,AUDIT,
             Path("scripts/matched_quartets_v1.py"),Path("scripts/matched_geometry_v1.py"),
             Path("scripts/matched_profiles_v1.py")]
    finish = begin("comparisons",paths)
    verify(read(ROOT/"profiles.json")["outputs"])
    verify(read(ROOT/"coverage.json")["outputs"])
    BIND.update(hashes(paths+[Path(__file__)]))
    BIND["parasail"] = parasail.__version__
    BLOCKS.mkdir(exist_ok=True)
    load()
    counts = Counter()
    ids = sorted(FAMILIES)
    jobs = [(i,ids[i::80]) for i in range(80)]
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context("fork")) as pool:
        for task in as_completed([pool.submit(process,j) for j in jobs]):
            counts.update(task.result())
    require(counts["pair"]==15866 and counts["primary"]==counts["gap15"]==41092,counts)
    finish(sorted(BLOCKS.glob("batch-*")),**counts,parasail=parasail.__version__)


if __name__=="__main__":
    main()
