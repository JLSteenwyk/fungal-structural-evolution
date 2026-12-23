#!/usr/bin/env python3
"""Full protein crosswalk between both native partitions and the frozen model atlas."""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys

import numpy as np

BASE = Path("results/orthology")
OUT = BASE / "ortholog-structure-coverage-20261223-v1"
MERGE = BASE / "guide-discovery-merge-v1"
GUIDES = ("profile", "mafft")
N = 5815847
SIZES = (658183, 658522)
META = Path("metadata")
OVERLAP = META / "ortholog_pair_guide_overlap_completed_20260926.json"
NATIVE = BASE / "expanded-reconciliation-execution-20260923-v3/profile/Source/WorkingDirectory"
SEQ = NATIVE / "SequenceIDs.txt"
SPEC = NATIVE / "SpeciesIDs.txt"
UNION = META / "full_prediction_atlas_union_completed_20261005_v1.json"
SOURCE = META / "full_atlas_cluster_identity_map_20261007_v1.json"
MAPPING = META / "orthology_input_manifest.tsv"
COLUMNS = ["species", "profile_family", "mafft_family", "models", "unique_copy_both",
           "same_membership", "atlas_row", "gene_number"]


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for block in iter(lambda: f.read(4194304), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def require(test, label):
    if not test:
        raise ValueError(label)


def write(path, obj):
    tmp = path.with_suffix(".partial")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
    path.hardlink_to(tmp)
    tmp.unlink()


def pinned(path, expected, pins):
    require(sha(path) == expected, str(path))
    pins[str(path)] = expected


def index():
    require(sys.byteorder == "little" and shutil.disk_usage(BASE).free > 100*2**30, "Host requirements")
    require(not (OUT/"index.json").exists(), "Already indexed")
    OUT.mkdir(exist_ok=True)
    merged = META / "guide_discovery_merge_completed_readback.json"
    inputs = META / "orthology_input_receipt.json"
    identity = META / "full_atlas_cluster_identity_map_readback_20261007_v1.json"
    pins = {str(p): sha(p) for p in (Path(__file__), UNION, OVERLAP, merged, inputs, identity)}
    pinned(MAPPING, read(inputs)["input_manifest_sha256"], pins)
    pinned(SOURCE, read(identity)["producer_receipt_sha256"], pins)
    links = Path(read(SOURCE)["links"])
    pinned(links, read(SOURCE)["links_sha256"], pins)
    pinned(MERGE/"receipt.json", read(merged)["merge_receipt_sha256"], pins)
    original = read(OVERLAP)["receipt"]["source_pins"]
    for p in (SPEC, SEQ):
        require({v for k,v in original.items() if k.endswith("/"+p.name)} == {original[str(p)]}, p)
        pinned(p, original[str(p)], pins)
    with MAPPING.open() as f:
        manifest = {r["taxon_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    species = {}
    for line in SPEC.read_text().splitlines():
        s, name = line.split(": ")
        species[int(s)] = name.removesuffix(".faa")
    require(set(species) == set(range(526)) and set(species.values()) == set(manifest)
            and len(manifest) == 526, "Taxon mapping")
    data = np.zeros((N, len(COLUMNS)), dtype="<u4")
    lookup = [{} for _ in species]
    native = [[] for _ in species]
    with SEQ.open("rb") as f:
        for i, raw in enumerate(f):
            key, label = raw.rstrip(b"\r\n").split(b": ", 1)
            s, gene = map(int, key.split(b"_"))
            require(gene == len(native[s]) and label not in lookup[s], key)
            lookup[s][label] = i
            native[s].append(i)
            data[i,0], data[i,7] = s, gene
    require(i+1 == N and all(len(native[s]) == int(manifest[t]["proteins"]) for s,t in species.items()),
            "Protein counts")
    print("Native IDs checked", N, flush=True)
    # Both inputs were independently audited against the representative FASTAs.
    # Join on taxon and accession, preserving the atlas row with sequence and model identifiers.
    status = {b"neither":0, b"afdb_only":1, b"esmfold_only":2, b"both":3}
    maps = {t.encode(): lookup[s] for s,t in species.items()}
    with links.open("rb") as f:
        require(f.readline().startswith(b"taxon_id\tprotein_id\tsequence_sha256\tlength\tavailability\t"), "Schema")
        for j, raw in enumerate(f):
            t, protein, digest, length, state, rest = raw.split(b"\t",5)
            idx = maps[t].pop(protein)
            data[idx,3], data[idx,6] = status[state], j
    require(j+1 == N and not any(lookup), "Incomplete atlas join")
    del maps, lookup
    counts = np.bincount(data[:,3])
    require({k.decode():int(counts[v]) for k,v in status.items()} == read(UNION)["availability"], "Atlas totals")
    print("All representative atlas rows mapped", counts.tolist(), flush=True)
    single = np.ones(N, dtype=bool)
    for col, guide in enumerate(GUIDES, 1):
        path = MERGE / guide / "clusters_id_pairs.txt"
        record = read(MERGE/"receipt.json")["guides"][col-1]
        require(guide == record["guide"], guide)
        pinned(path, record["artifacts"][guide+"/"+path.name], pins)
        ids = np.full(N, -1, dtype=np.int32)
        with path.open("rb") as f:
            require(f.readline().strip() == b"(mclmatrix" and f.readline().strip() == b"begin", guide)
            for fid in range(SIZES[col-1]):
                tokens = f.readline().split()
                require(len(tokens)>=3 and int(tokens[0]) == fid and tokens[-1] == b"$", fid)
                for token in tokens[1:-1]:
                    s, gene = map(int, token.split(b"_"))
                    ids[native[s][gene]] = fid
            require(f.read().strip() == b")" and ids.min()>=0, guide)
        data[:,col] = ids
        key = ids.astype(np.int64)*526 + data[:,0]
        _, inv, freq = np.unique(key, return_inverse=True, return_counts=True)
        single &= freq[inv] == 1
        del key, inv, freq, _
        print("Mapped complete partition", guide, flush=True)
    data[:,4] = single
    # Exact set equality by bidirectional containment, independent of OG numbering.
    unanimous = np.ones(N, bool)
    for col, size in enumerate(SIZES, 1):
        low = np.full(size, N, dtype="<u4")
        high = np.zeros(size, dtype="<u4")
        np.minimum.at(low, data[:,col], data[:,3-col])
        np.maximum.at(high, data[:,col], data[:,3-col])
        require(np.all(low<N), "Empty family")
        unanimous &= (low == high)[data[:,col]]
    data[:,5] = unanimous
    output = OUT/"proteins.u32"
    data.tofile(output)
    require(all(sha(p) == digest for p,digest in pins.items()), "Source changed")
    result = dict(status="complete_representative_orthology_atlas_index", pins=pins,
                  proteins=N, species=species, columns=COLUMNS, dtype="<u4", shape=data.shape,
                  sha256=sha(output), identical_membership_proteins=int(unanimous.sum()),
                  unique_copy_both_proteins=int(single.sum()), proteins_with_model=int(counts[1:].sum()),
                  identical_single_with_model=int((unanimous & single & (data[:,3]>0)).sum()),
                  scientific_eligibility=False)
    write(OUT/"index.json", result)
    print({k:v for k,v in result.items() if not isinstance(v,dict)})


if __name__ == "__main__":
    index()
