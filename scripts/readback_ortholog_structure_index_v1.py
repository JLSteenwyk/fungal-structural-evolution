#!/usr/bin/env python3
"""Replay every protein, native ID, family fingerprint and model link from frozen files."""
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np
from index_ortholog_structures_v1 import (
    OUT, META, SEQ, SPEC, SOURCE, MERGE, GUIDES, N, SIZES, read, sha, pinned, write, require)


def main():
    rc = OUT/"index-readback.json"
    require(not rc.exists(), "Existing readback")
    pins = {str(p):sha(p) for p in (Path(__file__), OUT/"index.json")}
    index = read(OUT/"index.json")
    pinned(OUT/"proteins.u32",index["sha256"],pins)
    for p in (SEQ, SPEC, SOURCE, META/"orthology_input_receipt.json"):
        pinned(p,index["pins"][str(p)],pins)
    reps = META/"gene_representatives_receipt.json"
    pinned(reps,read(META/"orthology_input_receipt.json")["representative_receipt_sha256"],pins)
    links = Path(read(SOURCE)["links"])
    pinned(links,index["pins"][str(links)],pins)
    a = np.fromfile(OUT/"proteins.u32",dtype="<u4").reshape(N,8)
    names = {int(line.split(":")[0]):line.split(": ")[1][:-4] for line in SPEC.read_text().splitlines()}
    require({str(i):name for i,name in names.items()}==index["species"],"Species IDs")
    atlas = [None]*N
    with SEQ.open("rb") as f:
        for i,row in enumerate(f):
            key,label = row.strip().split(b": ")
            s, g = int(a[i,0]),int(a[i,7])
            j = int(a[i,6])
            require(key==f"{s}_{g}".encode() and atlas[j] is None,key)
            atlas[j]=(names[s].encode(),label,int(a[i,3]))
    require(i+1==N and None not in atlas,"Incomplete crosswalk")
    j = 0
    with links.open("rb") as f:
        next(f)
        for entry in read(reps)["taxa"]:
            raw = Path(entry["path"]).read_bytes()
            require(sha256(raw).hexdigest()==entry["sha256"],entry["path"])
            taxon = entry["taxon_id"].encode()
            start = j
            for record in raw.split(b">")[1:]:
                header, seq = record.split(b"\n",1)
                seq = b"".join(seq.split())
                row = next(f).rstrip(b"\r\n").split(b"\t")
                protein = header.split()[0]
                require(len(row)==12 and row[:4]==[taxon,protein,sha256(seq).hexdigest().encode(),
                        str(len(seq)).encode()] and atlas[j]==(taxon,protein,int(bool(row[5]))+2*bool(row[8])), j)
                j += 1
            require(j-start==entry["selected_proteins"],taxon)
        require(j==N and next(f,None) is None,"Protein census")
    del atlas
    print("All representative FASTAs and links replayed",j,flush=True)
    single = np.ones(N,dtype=bool)
    matches = np.ones(N,dtype=bool)
    fingerprints = []
    for col, guide in enumerate(GUIDES,1):
        path = MERGE/guide/"family_sources.tsv"
        pinned(path,read(MERGE/"receipt.json")["guides"][col-1]["artifacts"][guide+"/"+path.name],pins)
        order = np.argsort(a[:,col],kind="stable")
        sizes = np.bincount(a[:,col])
        require(len(sizes)==SIZES[col-1], guide)
        keys = []
        off = 0
        with path.open() as f:
            for fid,row in enumerate(csv.DictReader(f,delimiter="\t")):
                n = int(row["proteins"])
                require(n==sizes[fid] and row["new_family"]==f"OG{fid:07d}",fid)
                ids=order[off:off+n]
                off += n
                species = a[ids,0].tolist()
                genes = a[ids,7].tolist()
                text = "".join(sorted(f"{s}_{g}\n" for s,g in zip(species,genes)))
                fingerprint = sha256(text.encode()).digest()
                require(fingerprint.hex()==row["membership_sha256"],fid)
                keys.append(fingerprint)
                if n>1:
                    counts = Counter(species)
                    for i,s in zip(ids,species):
                        if counts[s]>1:
                            single[i]=False
        require(off==N,guide)
        fingerprints.append(np.array(keys,dtype="V32")[a[:,col]])
        print("Verified family memberships",guide,flush=True)
    require(np.array_equal(single,a[:,4]) and np.array_equal(fingerprints[0]==fingerprints[1],a[:,5]),
            "Copy or membership disagreement")
    write(rc,dict(status="passed_all_protein_structure_and_family_index_checks",pins=pins,proteins=N,
          families=SIZES,scientific_eligibility=False))


if __name__=="__main__":
    main()
