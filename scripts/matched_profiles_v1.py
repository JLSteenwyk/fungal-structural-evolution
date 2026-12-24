"""Validate the full QC census and cache modeled panel coordinates for matched comparisons."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import hashlib
import io
import json
import multiprocessing
from pathlib import Path
import tarfile

import numpy as np
import check_atlas_confidence_shards_v1 as qc
from seagate_project import (ROOT, CAND, LOCAL, FINAL, begin, hashes, read, require, save, sha, verify)

PARTS = ROOT/"profiles"
DT = np.dtype([("aa","u1"),("p","<f8"),("xyz","<f8",(3,))])
HEADER = "source model_id version digest config n confident eligible low_pae mean_pae block start".split()
wanted = set()


def block(job):
    i, proofs, binding = job
    summary = PARTS/f"{i:03d}.json"
    if summary.exists():
        prev = read(summary)
        require(prev["binding"] == binding, "Stale profile block")
        verify(prev["files"])
        return prev
    binfile = summary.with_suffix(".bin")
    tsv = summary.with_suffix(".tsv")
    models = cached = 0
    with binfile.open("wb") as b, tsv.open("w") as out:
        print(*HEADER, sep="\t", file=out)
        for rec, ref in proofs:
            stem = rec["shard"]
            table = qc.COORD/"shards"/(stem+".jsonl")
            arc = table.with_suffix(".tar")
            results = qc.OUT/(stem+".jsonl.gz")
            verify({table:ref["artifacts"][table.name],arc:ref["artifacts"][arc.name],results:rec["sha256"]})
            require(rec["input"] == ref["job_sha256"], stem)
            seen = Counter()
            with table.open() as f, gzip.open(results, "rt") as g, tarfile.open(arc) as tar:
                for raw, source, member in zip(g, f, tar, strict=True):
                    row, profile = json.loads(raw), json.loads(source)
                    qc.validate(row, profile)
                    require(member.name == profile["member"], member.name)
                    src, mid, digest = row["source"], row["model_id"], row["sequence_sha256"]
                    n = row["residues"]
                    start = -1
                    if (src,mid,digest) in wanted:
                        blob = tar.extractfile(member).read()
                        require(hashlib.sha256(blob).hexdigest() == profile["npz_sha256"], mid)
                        a = np.empty(n, dtype=DT)
                        with np.load(io.BytesIO(blob), allow_pickle=False) as data:
                            a["aa"],a["p"],a["xyz"] = data["sequence_ascii"],data["ca_plddt"],data["ca_xyz"]
                        require(hashlib.sha256(a["aa"].tobytes()).hexdigest() == digest
                                and int((a["p"]>=70).sum()) == row["plddt_ge70"], mid)
                        start = b.tell()//DT.itemsize
                        b.write(a.tobytes())
                        cached += 1
                    print(src,mid,row["version"],digest,row["prediction_config_sha256"] or "-",
                          n,row["plddt_ge70"],row["both_ge70_pairs"],row["both_ge70_pae_le10"],
                          row["mean_pae"],i,start,sep="\t",file=out)
                    seen[src] += 1
                    seen[row["pae_origin"]] += 1
                    for key, value in row.items():
                        if type(value) is int and key != "version":
                            seen[src+"."+key] += value
                    models += 1
            require(seen == Counter(rec["counts"]), stem)
    info = dict(files=hashes([binfile,tsv]), cached=cached, models=models, binding=binding)
    save(summary,info)
    print("Verified block",i,models,cached,flush=True)
    return info


def main():
    coord = qc.COORD/"receipt.json"
    plan = qc.OUT/"plan.json"
    paths = [LOCAL,CAND,FINAL,coord,plan,qc.PRODUCER,Path(qc.__file__)]
    finish = begin("profiles",paths)
    verify({CAND:read(LOCAL)["pins"][str(CAND)], coord:read(qc.PRODUCER)["raw_receipt_sha256"],
            plan:read(FINAL)["plan_sha256"],qc.PRODUCER:read(plan)["pins"][str(qc.PRODUCER)]})
    PARTS.mkdir(exist_ok=True)
    with gzip.open(CAND,"rt") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            for source in ("AFDB","ESMFold"):
                mid = row[source.lower()+"_model_id"]
                if mid:
                    wanted.add((source,mid,row["sequence_sha256"]))
    refs = {Path(p["job"]).stem:p["receipt"] for p in read(coord)["proofs"]}
    final = read(FINAL)
    proofs = [(r,refs[r["shard"]]) for r in final["proofs"]]
    counts = Counter()
    for r,_ in proofs:
        counts.update(r["counts"])
    require(counts == Counter(final["counts"]) and len(proofs)==len(refs)==1481
            and {r["shard"] for r,_ in proofs} == set(refs), "Census")
    binding = hashes(paths+[Path(__file__)])
    jobs = [(i//32,proofs[i:i+32],binding) for i in range(0,len(proofs),32)]
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context("fork")) as pool:
        info = list(pool.map(block,jobs))
    models = sum(x["models"] for x in info)
    cached = sum(x["cached"] for x in info)
    require(models == 2961055 and cached == len(wanted), (models,cached,len(wanted)))
    files = [p for x in info for p in x["files"]]
    finish(files+sorted(PARTS.glob("*.json")),models=models,cached=cached,shards=len(proofs))


if __name__ == "__main__":
    main()
