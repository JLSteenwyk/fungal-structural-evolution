"""Recompute quartet contrasts after masking actual residue pairs by PAE and shared annotations."""
import csv
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor,as_completed
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations
import json
import multiprocessing
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from branch_validation_storage_v1 import OUT, primary, stage
from matched_geometry_v1 import CANONICAL,common_sites,contrast
from matched_profiles_v1 import PARTS,DT
from matched_screen_v1 import eligible
from seagate_project import ROOT, FINAL, read, require, save, verify, sha, hashes

ANNOTATION = Path("metadata/completed_domain_manifest_readback_20261005_v1.json")
DB = Path("results/domains/whole-proteome-structure-domain-registry-20261005-v1/structure_domains.sqlite")
CONF = Path("results/structures/full-atlas-confidence-20261223-v1")
COORD = Path("results/structures/full-atlas-coordinate-profiles-20261005-v1")
BLOCKS = OUT/"masks"
CACHE,MODELS,EXPECTED,LOCAL,BIND = {},{},{},{},{}
DOMAINS = defaultdict(dict)


def setup(data):
    needed = {t for names in data.tips for t in names.split(",")}
    with (ROOT/"panel.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            t = r["native_id"]
            if t in needed and (t not in MODELS or r["source"]=="AFDB"):
                MODELS[t] = (r["model_id"]+"-v"+r["version"],int(r["blk"]),int(r["pos"]),int(r["n"]),r["digest"])
    require(needed==MODELS.keys(),"Missing models")
    wanted = {m[0] for m in MODELS.values()}
    print("Quartets and unique models",len(data),len(wanted),flush=True)
    for path in sorted(PARTS.glob("*.bin")):
        CACHE[int(path.stem)] = np.fromfile(path,dtype=DT)
    for row in read(FINAL)["proofs"]:
        path = CONF/(row["shard"]+".jsonl.gz")
        require(sha(path)==row["sha256"],path)
        with gzip.open(path,"rb") as f:
            for line in f:
                a = json.loads(line)
                k = a["model_id"]+"-v"+str(a["version"])
                if k in wanted:
                    EXPECTED[k]=(a["pae_sha256"],a["sequence_sha256"],a["residues"],a["pae_origin"])
    require(wanted==EXPECTED.keys(),"Missing PAE")
    for proof in read(COORD/"receipt.json")["proofs"]:
        if proof["receipt"]["counts"]["ESMFold"]["valid_models"]:
            p=Path(proof["job"])
            require(sha(p)==proof["receipt"]["job_sha256"],p)
            for raw in p.read_bytes().splitlines():
                m=json.loads(raw)["model"]
                if m["model_id"].startswith("ESM-"):
                    LOCAL[m["model_id"]+"-v"+str(m["version"])]=m["local_pae_npz_path"]
    print("Verified matrix index",len(EXPECTED),flush=True)
    db=sqlite3.connect("file:"+str(DB)+"?mode=ro&immutable=1",uri=True)
    # One unique candidate hit per model and Pfam accession, inclusive 1-based coordinates.
    for model in sorted(wanted):
        for pf,lo,hi,count in db.execute("""SELECT s.pfam_accession,min(s.alignment_start),
                max(s.alignment_end),count(*) FROM segments s WHERE s.model_key=?
                AND EXISTS(SELECT 1 FROM policy_hits p WHERE p.model_key=s.model_key AND
                p.hit_id=s.hit_id AND p.domain_interval_candidate=1) GROUP BY s.pfam_accession""",(model,)):
            if count==1:
                DOMAINS[model][pf]=(lo-1,hi)
    db.close()
    print("Models with usable domain annotations",len(DOMAINS),flush=True)


@lru_cache(64)
def reliable(k):
    expected,digest,n,origin = EXPECTED[k]
    if origin=="local":
        path=Path(LOCAL[k])
        require(sha(path)==expected,k)
        with np.load(path,allow_pickle=False) as f:
            values=f["pae"]
    else:
        folder=Path("data/structures/pae") if origin=="original" else Path("data/structures/pae-completed-source-20261005-v2")/digest[:2]
        raw=gzip.decompress((folder/(k+".json.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==expected,k)
        values=np.array(json.loads(raw)[0]["predicted_aligned_error"],dtype=np.float32)
    require(values.shape==(n,n) and np.isfinite(values).all(),k)
    return (values<=10)&(values.T<=10)


def geom(d):
    return float(contrast(np.array([sum(np.count_nonzero(np.abs(d[i]-d[j])>s)
            for s in (.5,1.,2.,4.))/(4*d.shape[1]) for i,j in combinations(range(4),2)])))


def calculate(row):
    arrays,keys=[],[]
    for t in row.tips.split(","):
        key,b,start,n,digest=MODELS[t]
        require(EXPECTED[key][1:3]==(digest,n),key)
        arrays.append(CACHE[b][start:start+n])
        keys.append(key)
    ix=common_sites([a["aa"].tobytes().decode() for a in arrays])
    ix=ix[:,np.stack([CANONICAL[a["aa"][u]] & (a["p"][u]>=70) for a,u in zip(arrays,ix)]).all(0)]
    k=ix.shape[1]
    require(k==row.sites,row.profile)
    sub=np.stack([a[u] for a,u in zip(arrays,ix)])
    xyz=sub["xyz"]
    pairs=[cKDTree(x).query_pairs(15.,output_type="ndarray") for x in xyz]
    left,right=np.divmod(np.unique(np.concatenate([p[:,0]*k+p[:,1] for p in pairs])),k)
    valid=((ix[:,right]-ix[:,left])>=3).all(0)
    left,right=left[valid],right[valid]
    d=np.linalg.norm(xyz[:,left]-xyz[:,right],axis=2)
    require(len(left)==row.neighbors and abs(geom(d)-row.geometry)<1e-12,"Primary replay")
    keep=np.ones(len(left),bool)
    for key,u in zip(keys,ix):
        keep &= reliable(key)[u[left],u[right]]
    shared=set.intersection(*(set(DOMAINS.get(key,{})) for key in keys))
    within=np.zeros_like(keep)
    for pf in sorted(shared):
        inside=np.ones(k,bool)
        for key,u in zip(keys,ix):
            lo,hi=DOMAINS[key][pf]
            inside &= (u>=lo)&(u<hi)
        within |= inside[left]&inside[right]
    result=dict(profile=row.profile,side=row.side,total=len(keep),shared=len(shared))
    for label,mask in [("local",keep),("domain",within&keep)]:
        sites=np.unique(np.r_[left[mask],right[mask]])
        result[label+"_pairs"]=int(mask.sum())
        result[label+"_sites"]=len(sites)
        if mask.sum()>=30 and len(sites)>=30:
            aa=sub["aa"][:,sites]
            result[label+"_geometry"]=geom(d[:,mask])
            result[label+"_aa"]=float(contrast(np.array([np.mean(aa[i]!=aa[j]) for i,j in combinations(range(4),2)])))
    return result


def work(i):
    path=BLOCKS/f"pairs-{i:03d}.tsv"
    rc=path.with_suffix(".json")
    if rc.exists():
        r=read(rc)
        require(r["binding"]==BIND and sha(path)==r["sha256"],rc)
        return r["count"]
    rows=[calculate(row) for row in DATA[DATA.profile%80==i].itertuples()]
    pd.DataFrame(rows).to_csv(path,sep="\t",index=False)
    save(rc,dict(binding=BIND,count=len(rows),sha256=sha(path)))
    print("Masked batch",i,len(rows),flush=True)
    return len(rows)


def main():
    global DATA
    sources=[ROOT/"profiles.json",ROOT/"coverage.json",ROOT/"comparisons.json",ANNOTATION,
             FINAL,COORD/"receipt.json",Path("scripts/matched_geometry_v1.py"),
             Path("scripts/matched_screen_v1.py"),Path("scripts/matched_profiles_v1.py")]
    finish=stage("masks",sources)
    BIND.update(hashes(sources+[Path(__file__),Path("scripts/branch_validation_storage_v1.py")]))
    BLOCKS.mkdir(exist_ok=True)
    verify({DB:read(ANNOTATION)["source_hashes"][str(DB)]})
    for key in ("profiles","coverage"):
        verify(read(ROOT/f"{key}.json")["outputs"])
    pins=read(ROOT/"profiles.json")["inputs"]
    verify({p:pins[str(p)] for p in [FINAL,COORD/"receipt.json"]})
    x=primary()
    DATA=x[eligible(x)].sort_values(["profile","side"])
    require(len(DATA)==20653,"Frozen eligible panel")
    setup(DATA)
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context("fork")) as pool:
        n=sum(t.result() for t in as_completed([pool.submit(work,i) for i in range(80)]))
    require(n==len(DATA),"Incomplete replay")
    finish(sorted(BLOCKS.glob("pairs-*")),rows=n,models=len(EXPECTED),domain_models=sum(bool(d) for d in DOMAINS.values()))


if __name__=="__main__":
    main()
