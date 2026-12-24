"""Compare every uncovered representative sequence to archived records, without network requests."""
import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
import numpy as np
from Bio.SeqIO.FastaIO import SimpleFastaParser
from coverage_plan_v1 import stage, OUT, LINKS, UNION, read, verify, require, sha

PROVENANCE=Path("metadata/uniprot_inventory_completion.json")
EMS=Path("metadata/esmfold_all_completed_inventory_receipt.json")
INV=Path("results/structures/esmfold-all-completed-20260922-v1/inventory.jsonl")
AA=re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")


def timings():
    verify({INV:read(EMS)["artifacts"]["inventory.jsonl"]})
    values=[]
    for raw in INV.open():
        for m in json.loads(raw)["models"]:
            rc=Path(m["prediction_receipt_path"])
            npz=Path(m["local_pae_npz_path"])
            cif=Path(m["path"])
            require(sha(rc)==m["prediction_receipt_sha256"],rc)
            r=read(rc)
            require(r["sequence_sha256"]==m["sequence_sha256"] and r["status"]=="verified_prediction",rc)
            files=(rc,npz,cif,rc.with_suffix(".pdb"))
            values.append((r["length"],r["inference_seconds"],sum(x.stat().st_size for x in files),
                           r["peak_gpu_allocated_bytes"]))
    require(len(values)==25322,"Inference census")
    return values


def main():
    snap=Path(read(PROVENANCE)["raw_inventory_path"])
    finish=stage("inventory",[UNION,LINKS,PROVENANCE,snap,EMS,INV])
    verify({snap:read(PROVENANCE)["raw_inventory_sha256"],LINKS:read(UNION)["source_hashes"][str(LINKS)]})
    hist=OUT/"inference.tsv"
    observed=timings()
    with hist.open("w") as f:
        print("length","seconds","bytes","peak_gpu_bytes",sep="\t",file=f)
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows(observed)
    print("Verified inference receipts",len(observed),flush=True)
    latest={x["taxon_id"]:x for x in map(json.loads,snap.open())}
    require(all(x["status"]=="matched" for x in latest.values()),"Incomplete UniProt snapshot")
    refs={t:x["source"] for t,x in latest.items()}
    pins=read(UNION)["source_hashes"]
    require(len(refs)==526,"Taxon queries")
    missing={}
    covered=set()
    count=0
    current=None
    checked=set()
    with LINKS.open("rb") as inp:
        next(inp)
        for line in inp:
            tax,protein,hexkey,n,status,_=line.split(b"\t",5)
            k=bytes.fromhex(hexkey.decode())
            if status!=b"neither":
                covered.add(k)
                continue
            if tax!=current:
                current=tax
                path=Path("results/gene_representatives/full-v2")/(tax.decode()+".faa")
                verify({path:pins[str(path)]})
                with path.open() as f:
                    seqs={label.split()[0].encode():s for label,s in SimpleFastaParser(f)}
                checked.add(tax)
            seq=seqs[protein]
            require(len(seq)==int(n) and hashlib.sha256(seq.encode()).digest()==k,protein)
            count+=1
            if k not in missing:
                missing[k]=[len(seq),int(bool(AA.fullmatch(seq))),0]
            missing[k][2]+=1
    require(count==2796178 and not covered.intersection(missing),"Availability overlap")
    del covered
    print("Unique missing sequences",len(missing),flush=True)
    lengths=OUT/"missing.tsv.gz"
    with gzip.open(lengths,"wt",compresslevel=1) as out:
        out.write("digest\tlength\tcanonical\tproteins\n")
        for k,(n,c,m) in missing.items():
            out.write(f"{k.hex()}\t{n}\t{c}\t{m}\n")
    hits=set()
    separators=Counter()
    for t,source in sorted(refs.items()):
        file=Path(f"data/uniprot/{t}.tsv.gz")
        verify({file:source["sha256"]})
        with gzip.open(file,"rb") as f:
            require(next(f).rstrip()==b"Entry\tOrganism (ID)\tSequence\tAlphaFoldDB",file)
            for row in f:
                if row.strip()==b",":
                    separators[t]+=1
                    continue
                acc,org,seq,xref=row.rstrip(b"\r\n").split(b"\t")
                key=hashlib.sha256(seq).digest()
                if key in missing:
                    hits.add((key.hex(),acc.decode(),int(bool(xref))))
    path=OUT/"accessions.tsv"
    with path.open("w") as f:
        f.write("digest\taccession\txref\n")
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows(sorted(hits))
    finish([lengths,hist,path],timings=len(observed),missing=count,unique=len(missing),source_taxa=len(checked),
           comma_only_lines=dict(separators),uniprot_release=sorted({v["uniprot_release"] for v in refs.values()}),
           uniprot_digests=len({d for d,_,_ in hits}),afdb_crossrefs=len({d for d,_,x in hits if x}))


if __name__=="__main__":
    main()
