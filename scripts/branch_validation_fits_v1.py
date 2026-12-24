"""Re-fit matched branch models on fixed alternate panels, always testing the full eligible set."""
import numpy as np
import pandas as pd
from scipy import sparse
from pathlib import Path
from branch_validation_storage_v1 import OUT,KEY,stage,primary
from matched_screen_v1 import AXES,PCS,BR,LABELS,phylogeny,eligible,estimate,center,MIN_FAMILIES
from seagate_project import ROOT,read,require,verify

MODEL=Path("scripts/matched_screen_v1.py")


def attach(df,taxa,branches):
    frac=dict(zip(taxa.taxon_id,taxa.modeled/taxa.proteins))
    frame=df.merge(branches[["side","species_aa","species_aa_range"]+PCS],on="side",validate="many_to_one",how="left")
    frame["min_taxon_coverage"]=frame.taxa.map(lambda s:min(frac[t] for t in s.split(",")))
    return frame


def method(df,name):
    estimates,stats,fit=estimate(df,simulate=True)
    stats.update(method=name,eligible=len(df),eligible_families=int(df.profile.nunique()),
                 tested=int(estimates.p_maxT.notna().sum()),flags=int(estimates.p_maxT.le(.05).sum()))
    print(stats,flush=True)
    return estimates.assign(method=name),stats,fit


def covariance(taxa,sides):
    """Unit variance shared evolutionary path kernel, including focal branch."""
    axes=read(AXES)
    bits={t:1<<i for t,i in axes["positions"].items()}
    fungi=sum(bits[t] for t in taxa.loc[taxa.study_role=="ingroup","taxon_id"])
    full=(1<<526)-1
    nodes=[int(s,16) for s in sides]
    kernels=[]
    for view in axes["views"]:
        if view["cohort"]!="full_primary" or not view["view"].startswith("concat:") or not view["view"].endswith(":ml"):
            continue
        edges={int(b["split_mask_hex"],16):b["branch_length"] for b in view["branches"]}
        if full^fungi not in edges and fungi not in edges: continue
        lengths={}
        for e,length in edges.items():
            if e&~fungi: e^=full
            if e!=fungi and not e&~fungi: lengths[e]=length
        z=np.array([[(s&e)==s for e in lengths] for s in nodes],float)
        k=(z*np.array(list(lengths.values()))) @ z.T
        scale=np.sqrt(np.diag(k))
        kernels.append(k/np.outer(scale,scale))
    require(len(kernels)==3,"PMSF count")
    return np.mean(kernels,axis=0)


def stress(x,taxa,baseline):
    """Keep missingness and fitted design. Add shared Brownian shocks to the family wild null."""
    f,labels=pd.factorize(x.profile,sort=True)
    b,sides=pd.factorize(x.side,sort=True)
    z=sparse.csr_matrix((np.ones(len(x)),(np.arange(len(x)),f)))
    size=np.bincount(b)
    g=sparse.csr_matrix((np.ones(len(x)),(np.arange(len(x)),b)))
    h=sparse.diags(1./size)@g.T
    design=np.column_stack([x.aa,x.aa**2,np.log(x.sites),x.coverage,x.min_plddt,
        x.min_reliable,x.max_mean_pae,x.esm,x.support,x.min_taxon_coverage,np.log(x.species_aa),
        x.species_aa_range,x[PCS].values])
    X=center(design,z)
    inv=np.linalg.pinv(X)
    residual=x.residual.to_numpy()
    c=(h@z.multiply(residual[:,None])).toarray()-(h@X)@(z.T@(residual[:,None]*inv.T)).T
    se=np.linalg.norm(c,axis=1)
    valid=(size>=MIN_FAMILIES)&(se>1e-12)
    base=baseline.set_index("side").loc[sides[valid]]
    np.testing.assert_allclose(base.cluster_se,se[valid],rtol=1e-8)
    # Project a shock constant within a branch through both family and covariate fits.
    projected=center(g.toarray(),z)
    transform=(h@projected)-(h@X)@(inv@projected)
    noise=transform@np.linalg.cholesky(covariance(taxa,sides))*residual.std()
    require(np.isfinite(noise).all(),"Phylogenetic null")
    seed=518043
    rng=np.random.default_rng(seed)
    draws=9999
    score=base.score.to_numpy()
    levels=[0.,.01,.05]
    exceed=np.zeros((len(levels),len(score)),int)
    for start in range(0,draws,200):
        n=min(200,draws-start)
        family=c[valid]@(2*rng.integers(2,size=(len(labels),n))-1)
        shared=noise[valid]@rng.normal(size=(len(sides),n))
        for j,level in enumerate(levels):
            sim=(np.sqrt(1-level)*family+np.sqrt(level)*shared)/se[valid,None]
            exceed[j]+=(sim.max(0)>=score[:,None]-1e-12).sum(1)
    return pd.DataFrame(dict(side=sides[valid],**{f"stress_{int(v*100)}pct":(exceed[i]+1)/(draws+1)
                                                for i,v in enumerate(levels)}))


def baseline():
    taxa=pd.read_table(ROOT/"taxon.tsv")
    branches=phylogeny(taxa)
    return attach(primary(),taxa,branches),taxa,branches


def main():
    deps=[OUT/"tips.json",OUT/"trees.json",ROOT/"coverage.json",ROOT/"screen.json"]
    finish=stage("validation",deps+[AXES,BR,LABELS,MODEL,ROOT/"comparisons.json"])
    for p in deps: verify(read(p)["outputs"])
    d,taxa,branches=baseline()
    first=d[eligible(d)].copy()
    frozen=pd.read_table(ROOT/"branches.tsv")
    est,stats,fit=method(first,"baseline")
    orig=frozen.set_index("side").loc[est.side]
    np.testing.assert_allclose(orig.residual,est.residual,atol=1e-12)
    np.testing.assert_allclose(orig.p_maxT,est.p_maxT,atol=1e-12,equal_nan=True)
    null=stress(fit,taxa,est)
    null.to_csv(OUT/"stress.tsv",sep="\t",index=False)
    methods=[est]
    summaries=[stats]
    def compare(frame,name):
        result,counts,rows=method(frame,name)
        methods.append(result)
        summaries.append(counts)
        return rows
    rerooted=first.merge(pd.read_table(OUT/"roots.tsv"),on=KEY,validate="one_to_one")
    compare(rerooted[rerooted.retained],"midpoint")
    # Leave out ultra-low taxon coverage, then use only the strongest local gene support.
    compare(first[(first.min_taxon_coverage>=.1)&(first.support>=.95)],"support95")
    tables=sorted((OUT/"tips-replay").glob("choices-*.tsv"))
    alt=pd.concat([pd.read_table(t) for t in tables],ignore_index=True)
    require(len(tables)==64 and len(alt)==len(d)==len(alt.merge(d[KEY],on=KEY,validate="one_to_one")),"Tip matches")
    require(((alt.changed==0)==(alt.status=="unchanged")).all(),"Unchanged records")
    changed=attach(alt[alt.changed>0],taxa,branches)
    static=d.merge(alt[alt.changed==0][KEY],on=KEY,validate="one_to_one")
    second=pd.concat([changed,static],ignore_index=True).sort_values(KEY)
    other=second[eligible(second)].copy()
    compare(other,"second_tip")
    compare(changed[eligible(changed)],"changed_only")
    matched=first.merge(changed[eligible(changed)][KEY],on=KEY,validate="one_to_one")
    compare(matched,"paired_original")
    compare(changed.merge(matched[KEY],on=KEY,validate="one_to_one"),"paired_second")
    # Add a backup only where the first quartet was unusable, one observation per key.
    backup=other.merge(first[KEY],on=KEY,how="left",indicator=True,validate="one_to_one")
    extra=backup[backup._merge=="left_only"].drop(columns="_merge")
    combined=pd.concat([first,extra],ignore_index=True).sort_values(KEY)
    recovered=compare(combined,"fallback")
    keys=combined[KEY+["tips","taxa","aa","geometry","sites","coverage"]].copy()
    keys["backup"]=~pd.MultiIndex.from_frame(keys[KEY]).isin(pd.MultiIndex.from_frame(first[KEY]))
    keys["within_fit"]=keys.profile.duplicated(keep=False)
    keys.to_csv(OUT/"extended.tsv",index=False,sep="\t")
    estimates=pd.concat(methods,ignore_index=True)
    estimates.to_csv(OUT/"validation-fits.tsv",index=False,sep="\t")
    pd.DataFrame(summaries).to_csv(OUT/"validation-models.tsv",index=False,sep="\t")
    candidates=frozen[frozen.flag][["side","fungi","fungal_taxon_ids"]].copy()
    for result in methods:
        name=result.method.iloc[0]
        candidates=candidates.merge(result[["side","n","residual","p_maxT"]].rename(
            columns={k:name+"_"+k for k in ["n","residual","p_maxT"]}),on="side",how="left",validate="one_to_one")
    sub=pd.read_table(OUT/"subsets.tsv").groupby("side").agg(
        supported=("supported","sum"),present=("present","sum"),unique_subsets=("unique","sum"))
    candidates=candidates.join(sub,on="side").merge(null,on="side",validate="one_to_one")
    require(len(candidates)==5,"Original candidates")
    candidates.sort_values("baseline_p_maxT").to_csv(OUT/"validation-candidates.tsv",sep="\t",index=False)
    finish([OUT/name for name in ("stress.tsv","validation-fits.tsv","validation-models.tsv",
        "validation-candidates.tsv","extended.tsv")],changed=len(changed),extra=len(extra),
        added_eligible_families=len(set(extra.profile)-set(first.profile)),
        extra_fit_families=len(set(recovered.profile)-set(fit.profile)),fit_rows=len(recovered),
        shared_changed_matches=len(matched),tested_extended=int(methods[-1].p_maxT.notna().sum()))


if __name__=="__main__":
    main()
