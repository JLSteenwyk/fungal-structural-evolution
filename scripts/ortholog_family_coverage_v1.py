#!/usr/bin/env python3
"""Retain complete partitions and derive nested orthology screens before using models."""
import csv
import gzip
from pathlib import Path
import numpy as np
from index_ortholog_structures_v1 import (OUT, N, GUIDES, SIZES, META, MAPPING,
                                          read, require, write, sha, pinned)


def candidates(data, degree):
    family = data[:,1]
    single = data[:,4].astype(bool)
    stable = data[:,5].astype(bool)
    n = np.bincount(family)
    counts = np.bincount(family[single], minlength=len(n))
    require(len(degree)==len(data) and not np.any(degree[~single]) and
            np.all(degree[single]<counts[family[single]]), "Unexpected single-copy degree")
    # All candidates must connect to every other nonduplicated taxon in both streams.
    core = single & stable & (degree+1 == counts[family])
    retained = np.bincount(family[core], minlength=len(n))
    strict = core & (retained[family] == n[family])
    return np.where(strict, 2, core.astype(np.uint8))


def at_least(n):
    return {str(k):int((n>=k).sum()) for k in [1,4,10,25,50,100,200,300,400,500]}


def main():
    file = OUT/"families.json"
    require(not file.exists(), "Already summarized")
    idx, raw = read(OUT/"index.json"), read(OUT/"pairs.json")
    pins = {str(p):sha(p) for p in (Path(__file__), OUT/"pairs.json")}
    pinned(OUT/"index.json",raw["pins"][str(OUT/"index.json")],pins)
    pinned(OUT/"proteins.u32",idx["sha256"],pins)
    pinned(MAPPING,idx["pins"][str(MAPPING)],pins)
    for key, digest in raw["artifacts"].items():
        pinned(OUT/key,digest,pins)
    data = np.memmap(OUT/"proteins.u32",dtype="<u4",mode="r",shape=(N,8))
    degree = np.fromfile(OUT/"pairs-degree.u32",dtype="<u4")
    seq = np.fromfile(OUT/"sequence.u32",dtype="<u4")
    panel = candidates(data,degree)
    panel.tofile(OUT/"panel.u8")
    source = data[:,3]
    with MAPPING.open() as f:
        roles = {r["taxon_id"]:r["study_role"] for r in csv.DictReader(f,delimiter="\t")}
    fungal = np.array([roles[idx["species"][str(i)]]=="ingroup" for i in range(526)])
    require(fungal.sum()==501, "Ingroup")
    artifacts = {"panel.u8":sha(OUT/"panel.u8")}
    summaries = {}
    for col, (guide, size) in enumerate(zip(GUIDES,SIZES),1):
        fam = data[:,col]
        def count(mask):
            return np.bincount(fam[mask],minlength=size)
        def distinct(mask, values, base):
            packed = fam[mask].astype(np.int64)*base + values[mask]
            return np.bincount(np.unique(packed)//base, minlength=size)
        def taxa(mask):
            return distinct(mask, data[:,0], 526)
        all_rows = np.ones(N,dtype=bool)
        modeled = source>0
        core = panel>0
        stable_id = np.full(size,-1,dtype=np.int64)
        stable = data[:,5]>0
        stable_id[fam[stable]] = data[stable,3-col]
        columns = dict(other_guide_exact_index=stable_id, proteins=count(all_rows), taxa=taxa(all_rows),
                       modeled_proteins=count(modeled), modeled_taxa=taxa(modeled),
                       af_taxa=taxa((source&1)>0), esm_taxa=taxa((source&2)>0),
                       distinct_modeled_sequences=distinct(modeled, seq, N),
                       single_copy_in_both=count(data[:,4]>0), core=count(core),
                       core_modeled=count(core & modeled), core_fungal_modeled=count(core & modeled & fungal[data[:,0]]),
                       core_af=count(core & ((source&1)>0)), core_esm=count(core & ((source&2)>0)),
                       core_distinct_modeled_sequences=distinct(core & modeled,seq,N),
                       strict_modeled=count((panel==2)&modeled))
        pairs = np.fromfile(OUT/f"pairs-{guide}.u64",dtype="<u8").reshape(size,-1)
        columns.update(dict(zip(raw["fields"],pairs.T)))
        require(np.all(columns["core_modeled"]<=columns["modeled_taxa"]) and
                np.all(columns["core"]*(columns["core"]-1)//2<=columns["shared_single"]) and
                np.all(columns["core_modeled"]*(columns["core_modeled"]-1)//2<=columns["shared_single_modeled"]),
                "Inconsistent complete subset")
        summaries[guide] = dict(families=size, exact_membership=int(sum(stable_id>=0)),
            thresholds={k:at_least(columns[k]) for k in ("modeled_taxa","core","core_modeled",
            "core_fungal_modeled","core_af","core_esm","core_distinct_modeled_sequences","strict_modeled")})
        print(guide,summaries[guide],flush=True)
        path = OUT/f"families-{guide}.tsv.gz"
        with gzip.open(path,"wt",compresslevel=2) as f:
            f.write("family_index\t"+"\t".join(columns)+"\n")
            for i, values in enumerate(zip(*columns.values())):
                f.write(str(i)+"\t"+"\t".join(map(str,map(int,values)))+"\n")
        artifacts[path.name] = sha(path)
    require(all(summaries["profile"]["thresholds"][k]==summaries["mafft"]["thresholds"][k]
                for k in summaries["profile"]["thresholds"] if k!="modeled_taxa"), "Panel mismatch")
    write(file,dict(status="complete_ortholog_family_structure_coverage", pins=pins, artifacts=artifacts,
                    summaries=summaries, scientific_eligibility=False,
                    scope="Core includes strict. Candidates use all single-copy taxa before assessing structural availability. Native pairs only."))


if __name__ == "__main__":
    main()
