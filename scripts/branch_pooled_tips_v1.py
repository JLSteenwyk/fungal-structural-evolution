"""Average qualifying tip selections and fit a separate within/between family sensitivity."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

from branch_validation_storage_v1 import OUT,stage,KEY
from branch_validation_fits_v1 import attach,baseline,method,MODEL
from matched_screen_v1 import PCS,center,eligible,MIN_FAMILIES,SEED,DRAWS
from seagate_project import ROOT,verify,read,require


def within_between(data):
    """Separate within and between family associations. Keep single-observation families."""
    f,families=pd.factorize(data.profile,sort=True)
    b,branches=pd.factorize(data.side,sort=True)
    size=np.bincount(b)
    z=sparse.csr_matrix((np.ones(len(data)),(np.arange(len(data)),f)))
    h=sparse.csr_matrix((1./size[b],(b,np.arange(len(data)))))
    raw=np.column_stack([data.aa,data.aa**2,np.log(data.sites),data.coverage,data.min_plddt,
        data.min_reliable,data.max_mean_pae,data.esm,data.support,data.min_taxon_coverage,
        np.log(data.species_aa),data.species_aa_range,data[PCS].values])
    w=center(raw,z)
    X=np.column_stack([w,raw-w,np.ones(len(data))])
    inverse=np.linalg.pinv(X)
    y=data.geometry.to_numpy()
    beta=inverse@y
    error=y-X@beta
    contrib=(h@z.multiply(error[:,None])).toarray()-(h@X)@(z.T@(error[:,None]*inverse.T)).T
    effects=h@error
    np.testing.assert_allclose(contrib.sum(1),effects,atol=1e-10)
    scale=np.linalg.norm(contrib,axis=1)
    use=(size>=MIN_FAMILIES)&(scale>1e-12)
    scores=effects[use]/scale[use]
    weights=contrib[use]/scale[use,None]
    rng=np.random.default_rng(SEED)
    larger=np.zeros(len(scores),int)
    for i in range(0,DRAWS,256):
        signs=2*rng.integers(2,size=(len(families),min(256,DRAWS-i)))-1
        larger+=((weights@signs).max(0)>=scores[:,None]-1e-12).sum(1)
    out=pd.DataFrame(dict(side=branches,n=size,residual=effects))
    out.loc[use,"p_maxT"]=(1+larger)/(DRAWS+1)
    return out,float(beta[0]+2*data.aa.mean()*beta[1])


def main():
    deps=[OUT/"validation.json",OUT/"tips.json",ROOT/"comparisons.json",ROOT/"screen.json",
          ROOT/"coverage.json"]
    finish=stage("pooled",deps+[MODEL,Path("scripts/branch_validation_fits_v1.py")])
    for p in deps: verify(read(p)["outputs"])
    d,taxa,branches=baseline()
    other=pd.concat([pd.read_table(t) for t in sorted((OUT/"tips-replay").glob("choices-*.tsv"))])
    changed=attach(other[other.changed>0],taxa,branches)
    choices=pd.concat([d[eligible(d)],changed[eligible(changed)]],ignore_index=True)
    require(not choices.duplicated(KEY+["tips"]).any(),"Repeated tip set")
    cols=["aa","geometry","sites","coverage","min_plddt","min_reliable","max_mean_pae",
          "esm","support","min_taxon_coverage","species_aa","species_aa_range"]+PCS
    pooled=choices.groupby(KEY,as_index=False)[cols].mean()
    expect=pd.read_table(OUT/"extended.tsv")
    require(len(pooled)==len(expect)==len(pooled.merge(expect[KEY],on=KEY,validate="one_to_one")),
            "Merged observations")
    single=~pooled.profile.duplicated(keep=False)
    within,stats,fit=method(pooled,"average")
    both,slope=within_between(pooled)
    # Check slope using a fixed average of AA over the within-family sample.
    _,check=within_between(pooled[~single])
    np.testing.assert_allclose(check,stats["slope"],atol=1e-9)
    outputs=[OUT/"pooled.tsv",OUT/"pooled-observations.tsv"]
    results=within[["side","n","residual","p_maxT"]].merge(both,how="outer",on="side",
                suffixes=("_within","_between_included"),validate="one_to_one")
    results.to_csv(outputs[0],sep="\t",index=False)
    pooled.drop(columns=PCS).to_csv(outputs[1],sep="\t",index=False)
    finish(outputs,observations=len(pooled),families=pooled.profile.nunique(),single_edge=int(single.sum()),
           within_families=stats["families"],within_slope=stats["slope"],tested_within=stats["tested"],
           tested_inclusive=int(both.p_maxT.notna().sum()),inclusive_within_slope=slope)


if __name__=="__main__":
    main()
