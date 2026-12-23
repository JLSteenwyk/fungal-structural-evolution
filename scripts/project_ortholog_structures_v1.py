#!/usr/bin/env python3
"""Project model-available single-copy subsets onto all 14 full-panel species trees."""
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np
import treeswift
from index_ortholog_structures_v1 import (BASE, OUT, N, GUIDES, META, MAPPING, SIZES,
                                          read, require, write, sha, pinned)

PHYLO = Path("results/phylogeny/structural-marker-tree-projections-20261003-v1")
CLOSED = META/"structural_marker_tree_projection_completed_20261003_v1.json"
TREES = BASE/"expanded-reconciliation-inputs-complete-v2"
LABELS = ("any", "af", "esm")
METRICS = ["distinct_species_edge","both_gene_trees","unique_gene_edge_both",
           "positive_gene_edge_both","strict_positive","all_sequences_distinct_positive"]


def orient(part, group):
    # Keep the side that lacks the first observed taxon, invariant to rooting.
    return group ^ part if part & (group & -group) else part


def project(edges, group):
    """Internal edges that survive pruning without merging with another edge."""
    maximum = group.bit_count()-2
    low = group & -group
    table = {}
    for i, edge in enumerate(edges):
        mask = edge & group
        if 2 <= mask.bit_count() <= maximum:
            if mask & low:
                mask ^= group
            table[mask] = -1 if mask in table else i
    return {mask:i for mask,i in table.items() if i>=0}


def gene_splits(tree, tips, group):
    """Return 0 for a merged path, 1 for a single zero edge, 2 for a positive edge."""
    masks = {}
    splits = {}
    seen = set()
    for node in tree.traverse_postorder():
        if node.is_leaf():
            require(node.label not in seen, node.label)
            seen.add(node.label)
            mask = tips.get(node.label,0) & group
        else:
            mask = 0
            for child in node.children:
                mask |= masks.pop(child)
        masks[node] = mask
        if 2 <= mask.bit_count() <= group.bit_count()-2:
            key = orient(mask,group)
            require(node.edge_length is not None and node.edge_length>=0, "Gene edge length")
            splits[key] = 0 if key in splits else 1+int(node.edge_length>0)
    require(masks[tree.root]==group and set(tips)<=seen, "Missing gene tree tips")
    return splits


def load_trees(pins):
    archive = PHYLO/"completion_archive.json"
    pinned(archive,read(CLOSED)["full_hash_archive_sha256"],pins)
    hashes = read(archive)["source_hashes"]
    path = PHYLO/"input_axes.json"
    pinned(path,hashes[str(path)],pins)
    axes = read(path)
    positions = axes["positions"]
    require(set(positions.values())==set(range(526)), "Species axis")
    views = {}
    for view in axes["views"]:
        if view["cohort"] != "full_primary":
            continue
        source = view["source_tree"]
        pinned(source,hashes[source],pins)
        splits = [int(b["split_mask_hex"],16) for b in view["branches"]]
        require(set(view["taxa"])==set(positions) and len(set(splits))==len(splits)==523, source)
        views[view["view"]] = splits
    require(len(views)==14, "Full species views")
    rc = TREES/"receipt.json"
    check = TREES/"readback.json"
    require(read(check)["status"]=="passed_complete_expanded_input_readback", "Unverified tree inputs")
    pins[str(check)] = sha(check)
    pinned(rc,read(check)["input_receipt_sha256"],pins)
    manifests = []
    for guide, info in zip(GUIDES,read(rc)["guides"],strict=True):
        require(guide==info["guide"], guide)
        file = TREES/guide/"copied_files.tsv"
        pinned(file,info["manifest_sha256"],pins)
        with file.open() as f:
            manifests.append({r["relative_path"]:r["sha256"] for r in csv.DictReader(f,delimiter="\t")})
    return positions, views, manifests


def decode_trees(ids, manifests, expected):
    cache = {}
    trees = []
    for guide, num, hashes in zip(GUIDES,ids,manifests):
        rel = f"Source/WorkingDirectory/Trees_ids/OG{num:07d}.txt"
        text = (TREES/guide/rel).read_bytes()
        digest = sha256(text).hexdigest()
        require(digest==hashes[rel], rel)
        if digest not in cache:
            tree = treeswift.read_tree_newick(text.decode().strip())
            leaves = [leaf.label for leaf in tree.traverse_leaves()]
            require(len(leaves)==len(expected) and set(leaves)==expected, rel)
            cache[digest] = tree
        trees.append(cache[digest])
    return trees


def cohort_rows(data, panel):
    order = np.argsort(data[:,1],kind="stable")
    sizes = np.bincount(data[:,1],minlength=SIZES[0])
    ends = np.cumsum(sizes)
    keep = (panel>0) & (data[:,3]>0)
    candidates = np.bincount(data[keep,1],minlength=len(sizes))
    for fid in np.flatnonzero(candidates>=4):
        rows = order[ends[fid]-sizes[fid]:ends[fid]]
        yield int(fid), rows, rows[keep[rows]]


def main():
    receipt = OUT/"branches.json"
    require(not receipt.exists(),"Already projected")
    idx = read(OUT/"index.json")
    pins = {str(p):sha(p) for p in (Path(__file__),CLOSED,OUT/"families.json")}
    rc = read(OUT/"families.json")
    pinned(OUT/"index.json",rc["pins"][str(OUT/"index.json")],pins)
    pinned(MAPPING,idx["pins"][str(MAPPING)],pins)
    for path in ("proteins.u32","sequence.u32","panel.u8"):
        pinned(OUT/path,rc["pins"].get(str(OUT/path),rc["artifacts"].get(path)),pins)
    data = np.memmap(OUT/"proteins.u32",dtype="<u4",mode="r",shape=(N,8))
    seq = np.fromfile(OUT/"sequence.u32",dtype="<u4")
    panel = np.fromfile(OUT/"panel.u8",dtype="u1")
    pos, views, manifests = load_trees(pins)
    names = idx["species"]
    bit = {int(s):1<<pos[t] for s,t in names.items()}
    with MAPPING.open() as f:
        fungal = sum(1<<pos[r["taxon_id"]] for r in csv.DictReader(f,delimiter="\t") if r["study_role"]=="ingroup")
    full = (1<<526)-1
    require(fungal.bit_count()==501,"Fungal axis")
    results = {v:np.zeros((len(LABELS),523,len(METRICS)),dtype=np.int64) for v in views}
    family_counts = Counter()
    # Compact records retain actual family identities per edge for the next QC stage.
    target = OUT/"edge-families.tsv.gz"
    with gzip.open(target,"wt",compresslevel=1) as out:
        out.write("profile\tmafft\tview_index\tsource\tunique_species_edges\tmatching_gene_splits\tunique_gene_edges\tpositive_gene_edges\n")
        for fid,rows,modeled in cohort_rows(data,panel):
            alt = int(data[rows[0],2])
            require(np.all(data[rows,2]==alt) and np.all(data[rows,5]), "Different membership")
            strict = bool(panel[modeled[0]]==2)
            tips = {f"{s}_{g}":bit[int(s)] for s,g in data[modeled][:,[0,7]]}
            all_tips = {f"{s}_{g}" for s,g in data[rows][:,[0,7]]}
            require(len(set(tips.values()))==len(modeled),"Multiple candidate tips per species")
            trees = decode_trees((fid,alt),manifests,all_tips)
            family_counts["different_tree_files"] += trees[0] is not trees[1]
            memo = {}
            for li, label in enumerate(LABELS):
                selected = modeled if not li else modeled[(data[modeled,3]&li)!=0]
                if len(selected)<4:
                    continue
                family_counts[label] += 1
                group = sum(bit[int(s)] for s in data[selected,0])
                if group not in memo:
                    a = gene_splits(trees[0],tips,group)
                    b = a if trees[0] is trees[1] else gene_splits(trees[1],tips,group)
                    shared = {k:min(a[k],b[k]) for k in a.keys() & b.keys()}
                    match = []
                    for edges in views.values():
                        visible = project(edges,group)
                        levels = [[],[],[],[]]
                        for split, i in visible.items():
                            levels[0].append(i)
                            if split in shared:
                                levels[1].append(i)
                                if shared[split]>=1:
                                    levels[2].append(i)
                                    if shared[split]==2:
                                        levels[3].append(i)
                        match.append(levels)
                    memo[group] = match
                different = len(set(seq[selected]))==len(selected)
                for vi,(v,levels) in enumerate(zip(views,memo[group])):
                    values = results[v][li]
                    for j, edges in enumerate(levels):
                        if edges:
                            values[edges,j] += 1
                    if levels[3]:
                        if strict:
                            values[levels[3],4] += 1
                        if different:
                            values[levels[3],5] += 1
                    out.write(f"{fid}\t{alt}\t{vi}\t{label}\t"+"\t".join(",".join(map(str,l)) for l in levels)+"\n")
            if family_counts["any"]%1000==0:
                print("Families checked",dict(family_counts),flush=True)
    for label,k in zip(LABELS,("core_modeled","core_af","core_esm")):
        require(family_counts[label]==rc["summaries"]["profile"]["thresholds"][k]["4"], label)
    all_views = set.intersection(*(set(x) for x in views.values()))
    branch = OUT/"branches.tsv"
    summaries = {}
    with branch.open("w") as f:
        f.write("view_index\tview\tedge_index\tsplit_mask_hex\tfungal_side_mask_hex\tin_all_14\tsource\t"+"\t".join(METRICS)+"\n")
        for vi,(v,splits) in enumerate(views.items()):
            stats = {}
            for li,label in enumerate(LABELS):
                fungal_rows = []
                for j,part in enumerate(splits):
                    side = next((s for s in (part,full^part) if s!=fungal and not (s&~fungal)),0)
                    vals = results[v][li,j]
                    if side:
                        fungal_rows.append(vals)
                    f.write(f"{vi}\t{v}\t{j}\t{hex(part)}\t{hex(side)}\t{int(part in all_views)}\t{label}\t"+"\t".join(map(str,vals))+"\n")
                arr = np.array(fungal_rows)
                stats[label] = dict(fungal_edges=len(arr),**{k:{str(n):int((arr[:,j]>=n).sum())
                    for n in (1,5,10,25,50,100)} for j,k in enumerate(METRICS)})
            summaries[v] = stats
    write(receipt,dict(status="completed_structural_availability_and_gene_split_projection",
          pins=pins,treeswift=version("treeswift"),artifacts={p.name:sha(p) for p in (branch,target)},
          positions=pos, views=list(views), metrics=METRICS, family_counts=dict(family_counts),
          summaries=summaries, scientific_eligibility=False,
          scope="Distinct unrooted projections on the full 526-taxon views, with pre-reconciliation FastTree split comparisons. Availability only, not rate estimates or formal reconciliation."))
    print("Projection complete",dict(family_counts))


if __name__=="__main__":
    main()
