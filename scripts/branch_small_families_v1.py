"""Supplementary pairwise geometry for all families with two or three modeled core members."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import io
import json
from itertools import combinations
import multiprocessing
from pathlib import Path
import tarfile
import gzip
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from branch_validation_storage_v1 import OUT,stage
from branch_census_v1 import REPORT,CENSUS
from matched_profiles_v1 import DT
from matched_geometry_v1 import measure
from matched_coverage_v1 import LINKS
from seagate_project import ROOT,ORTH,verify,read,require

COORD=Path("results/structures/full-atlas-coordinate-profiles-20261005-v1")
FAMILIES=defaultdict(list)
WANTED=set()
CACHE={}


def extract(proof):
    ref=proof["receipt"]
    stem=Path(proof["job"]).stem
    table=COORD/"shards"/(stem+".jsonl")
    archive=table.with_suffix(".tar")
    verify({table:ref["artifacts"][table.name],archive:ref["artifacts"][archive.name]})
    found={}
    with table.open("rb") as f,tarfile.open(archive) as tar:
        for raw,member in zip(f,tar,strict=True):
            r=json.loads(raw)
            key=r["model_id"]+"-v"+str(r["version"])
            if key not in WANTED: continue
            require(member.name==r["member"],key)
            blob=tar.extractfile(member).read()
            require(hashlib.sha256(blob).hexdigest()==r["npz_sha256"],key)
            a=np.empty(r["length"],dtype=DT)
            with np.load(io.BytesIO(blob),allow_pickle=False) as z:
                a["aa"],a["p"],a["xyz"]=z["sequence_ascii"],z["ca_plddt"],z["ca_xyz"]
            require(hashlib.sha256(a["aa"].tobytes()).hexdigest()==r["sequence_sha256"],key)
            found[key]=(r["sequence_sha256"],a)
    return found


def compare(fid):
    out=[]
    proteins=sorted(FAMILIES[fid],key=lambda x:hashlib.sha256(f"pair-v1/{fid}/{x[0]}".encode()).digest())
    for i,(a,b) in enumerate(combinations(proteins,2)):
        arrays=[CACHE[x[2]][1] for x in (a,b)]
        require(all(CACHE[x[2]][0]==x[3] and len(CACHE[x[2]][1])==x[4] for x in (a,b)),fid)
        # No 3Di metric is needed in this extension. Leave its alphabet entirely masked.
        stats,_=measure(arrays,[np.zeros(len(x),np.uint8) for x in arrays])
        for field in ["three_di","three_di_sites"]:
            stats.pop(field,None)
        passes=bool(stats["status"]=="ok" and a[3]!=b[3] and stats["sites"]>=50 and stats["coverage"]>=.25)
        out.append(dict(profile=fid,modeled_core=len(proteins),fixed_pair=i==0,a=a[0],b=b[0],
                        taxon_a=a[1],taxon_b=b[1],model_a=a[2],model_b=b[2],distinct=a[3]!=b[3],
                        passes=passes,**stats))
    return out


def main():
    fam=ORTH/"families.json"
    panel=ORTH/"panel.u8"
    proteins=ORTH/"proteins.u32"
    idx=ORTH/"index.json"
    coord=COORD/"receipt.json"
    finish=stage("small",[REPORT,CENSUS,fam,panel,proteins,idx,coord,LINKS,ROOT/"profiles.json",
                          Path("scripts/matched_profiles_v1.py"),Path("scripts/matched_geometry_v1.py")])
    verify({fam:read(REPORT)["pins"][str(fam)],proteins:read(REPORT)["pins"][str(proteins)],
            idx:read(fam)["pins"][str(idx)],panel:read(fam)["artifacts"][panel.name],
            CENSUS:read(fam)["artifacts"][CENSUS.name],LINKS:read(idx)["pins"][str(LINKS)],
            coord:read(ROOT/"profiles.json")["inputs"][str(coord)]})
    a=np.memmap(proteins,mode="r",dtype="<u4",shape=(5815847,8))
    keep=(np.fromfile(panel,dtype="u1")>0)&(a[:,3]>0)
    counts=np.bincount(a[keep,1],minlength=658183)
    census=pd.read_table(CENSUS,usecols=["family_index","core_modeled"]).sort_values("family_index")
    np.testing.assert_array_equal(counts,census.core_modeled)
    mask=keep&np.isin(counts[a[:,1]],[2,3])
    positions={v:i for i,v in zip(np.flatnonzero(mask),a[mask,6].tolist())}
    species=read(idx)["species"]
    with LINKS.open("rb") as f:
        header=f.readline().decode().strip().split("\t")
        for j,line in enumerate(f):
            if j not in positions: continue
            i=positions.pop(j)
            s,fid,_,state,_,_,_,gene=map(int,a[i])
            row=dict(zip(header,line.decode().rstrip("\r\n").split("\t"),strict=True))
            require(row["taxon_id"]==species[str(s)],i)
            source="afdb" if state&1 else "esmfold"
            key=row[source+"_model_id"]+"-v"+row[source+"_version"]
            WANTED.add(key)
            FAMILIES[fid].append((f"{s}_{gene}",row["taxon_id"],key,row["sequence_sha256"],int(row["length"])))
    require(not positions and len(FAMILIES)==17114 and all(len(x)==len({y[1] for y in x})==counts[k]
            for k,x in FAMILIES.items()),"Small panel")
    print("Small families, models",len(FAMILIES),len(WANTED),flush=True)
    opts=dict(max_workers=3,mp_context=multiprocessing.get_context("fork"))
    with ProcessPoolExecutor(**opts) as pool:
        for n,values in enumerate(pool.map(extract,read(coord)["proofs"]),1):
            CACHE.update(values)
            if n%250==0: print("Shards",n,flush=True)
    require(CACHE.keys()==WANTED,"Missing coordinates")
    with ProcessPoolExecutor(**opts) as pool:
        df=pd.DataFrame([row for group in pool.map(compare,sorted(FAMILIES),chunksize=32) for row in group])
    require(len(df)==31380 and df.fixed_pair.sum()==17114,"Pair census")
    path=OUT/"small-pairs.tsv"
    df.to_csv(path,sep="\t",index=False)
    ok=df[df.passes]
    one=ok[ok.fixed_pair]
    finish([path],families=len(FAMILIES),pairs=len(df),passing_pairs=len(ok),families_any=ok.profile.nunique(),
           passing_fixed=len(one),fixed_spearman=float(spearmanr(one.aa,one.geometry).statistic))


if __name__=="__main__":
    main()
