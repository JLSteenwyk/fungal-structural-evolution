"""Sensitivity fits use the same primary eligibility set before applying pair-level masks."""
from pathlib import Path
import numpy as np
import pandas as pd
from branch_validation_storage_v1 import stage,OUT,KEY
from branch_validation_fits_v1 import baseline,method,MODEL
from matched_screen_v1 import eligible
from seagate_project import ROOT,verify,read,require


def main():
    deps=[OUT/"masks.json",OUT/"validation.json",ROOT/"screen.json",ROOT/"coverage.json",ROOT/"comparisons.json"]
    finish=stage("mask-fits",deps+[Path("scripts/branch_validation_fits_v1.py"),MODEL])
    for p in deps: verify(read(p)["outputs"])
    files=sorted((OUT/"masks").glob("pairs-*.tsv"))
    require(len(files)==80,"Mask ledger")
    masks=pd.concat([pd.read_table(p) for p in files],ignore_index=True)
    original,taxa,branches=baseline()
    x=original[eligible(original)].merge(masks,on=KEY,validate="one_to_one")
    require(len(x)==len(masks)==20653 and x.neighbors.eq(x.total).all() and
            (x.domain_pairs<=x.local_pairs).all() and (x.local_pairs<=x.total).all() and
            (x.domain_sites<=x.local_sites).all() and (x.local_sites<=x.sites).all(),"Pair counts")
    fits=[]
    stats=[]
    for label in ("local","domain"):
        mask=(x[label+"_sites"]>=30)&(x[label+"_pairs"]>=30)
        require(x[label+"_geometry"].notna().equals(mask) and x[label+"_aa"].notna().equals(mask),label)
        sub=x[mask].copy()
        # Compare the unmasked and masked fits on identical family-branch sets.
        est,summary,_=method(sub,label+"_matched_original")
        fits.append(est)
        stats.append(summary)
        sub["coverage"]=sub.coverage*sub[label+"_sites"]/sub.sites
        for k in ("aa","geometry","sites"):
            sub[k]=sub[label+"_"+k]
        est,summary,_=method(sub,label)
        fits.append(est)
        stats.append(summary)
    paths=[OUT/"mask-models.tsv",OUT/"mask-fits.tsv"]
    pd.DataFrame(stats).to_csv(paths[0],sep="\t",index=False)
    pd.concat(fits).to_csv(paths[1],sep="\t",index=False)
    finish(paths,eligible=len(x),local=int(x.local_geometry.count()),domain=int(x.domain_geometry.count()),
           pairs=int(x.total.sum()),reliable=int(x.local_pairs.sum()),within_domain=int(x.domain_pairs.sum()))


if __name__=="__main__":
    main()
