"""Exploratory relative divergence. Family fixed effects, ancestry covariates and wild null draws."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr
from seagate_project import ROOT, ORTH, LOCAL, MATCH, begin, read, verify, require

AXES = Path("results/phylogeny/structural-marker-tree-projections-20261003-v1/input_axes.json")
LABELS = Path("metadata/ortholog_structure_local_branches_20261223_v1.tsv")
BR = ORTH/"branches.json"
SEED = 20261223
DRAWS = 9999
MIN_FAMILIES = 20
PCS = [f"ancestry{i}" for i in range(8)]


def phylogeny(taxa):
    axes = read(AXES)
    pos = axes["positions"]
    require(pos==read(BR)["positions"],"Taxon axis")
    def mask(labels):
        return sum(1<<pos[t] for t in labels)
    fungi = mask(taxa.loc[taxa.study_role=="ingroup","taxon_id"])
    full = (1<<526)-1
    frame = pd.read_table(LABELS)
    sides = [mask(s.split(",")) for s in frame.fungal_taxon_ids]
    frame["side"] = list(map(hex,sides))
    require(len(set(sides))==388,"Species branches")
    lengths, kernels = [], []
    for v in axes["views"]:
        if v["cohort"]!="full_primary" or not (v["view"].startswith("concat:") and v["view"].endswith(":ml")):
            continue
        edges = {int(b["split_mask_hex"],16):b["branch_length"] for b in v["branches"]}
        if full^fungi not in edges and fungi not in edges:
            continue
        internal = {}
        for e,dist in edges.items():
            if e & ~fungi:
                e ^= full
            if e and e!=fungi and not e & ~fungi:
                internal[e]=dist
        lengths.append([internal[s] for s in sides])
        # Shared AA path to each branch's parent. Exclude the focal edge itself.
        z = np.array([[s!=e and (s&e)==s for e in internal] for s in sides],float)
        kernels.append((z*np.array(list(internal.values()))) @ z.T)
    require(len(lengths)==3,"Rooted PMSF species trees")
    frame["species_aa"] = np.median(lengths,axis=0)
    frame["species_aa_range"] = np.ptp(lengths,axis=0)
    k = np.mean(kernels,axis=0)
    k = k - k.mean(0) - k.mean(1)[:,None] + k.mean()
    frame[PCS] = np.linalg.eigh(k)[1][:,-len(PCS):]
    return frame


def eligible(d):
    return ((d.status=="ok") & (d.distinct==4) & (d.sites>=50) &
            (d.coverage>=.25) & (d.support>=.90) & (d.contacts>=10))


def center(values,group):
    """Project out the intercept for each family."""
    sums = group.T @ values
    return values - group @ (sums/np.asarray(group.sum(0)).T)


def estimate(d,metric="geometry",simulate=False):
    x = d.dropna(subset=[metric]).copy()
    x = x[x.groupby("profile").profile.transform("size")>=2].copy()
    require(not x.duplicated(["side","profile"]).any(),"Repeated family on a branch")
    f, families = pd.factorize(x.profile,sort=True)
    b, sides = pd.factorize(x.side,sort=True)
    z = sparse.csr_matrix((np.ones(len(x)),(np.arange(len(x)),f)))
    size = np.bincount(b)
    h = sparse.csr_matrix((1./size[b],(b,np.arange(len(x)))))
    design = np.column_stack([x.aa,x.aa**2,np.log(x.sites),x.coverage,x.min_plddt,
        x.min_reliable,x.max_mean_pae,x.esm,x.support,x.min_taxon_coverage,np.log(x.species_aa),
        x.species_aa_range,x[PCS].values])
    require(np.isfinite(design).all(),"Nonfinite covariates")
    X = center(design,z)
    y = center(x[[metric]].values,z).ravel()
    inv = np.linalg.pinv(X)
    beta = inv @ y
    res = y-X@beta
    # Fit-adjusted family contributions to branch means. Account for the nuisance refit.
    contributions = (h @ z.multiply(res[:,None])).toarray() - (h@X) @ (z.T @ (res[:,None]*inv.T)).T
    effect = h @ res
    se = np.linalg.norm(contributions,axis=1)
    require(np.allclose(contributions.sum(1),effect,atol=1e-9),"Incomplete family contributions")
    score = np.divide(effect,se,out=np.zeros_like(se),where=se>0)
    branch = pd.DataFrame(dict(side=sides,n=size,mean_aa=h@x.aa.to_numpy(),mean_distance=h@x[metric].to_numpy(),
                               residual=effect,cluster_se=se,score=score))
    if simulate:
        use = (size>=MIN_FAMILIES)&(se>1e-12)
        require(use.sum()>0,"No testable branches")
        c = contributions[use]/se[use,None]
        rng = np.random.default_rng(SEED)
        exceed, maxima = np.zeros((2,len(c)),dtype=int)
        for i in range(0,DRAWS,256):
            signs = 2*rng.integers(2,size=(len(families),min(256,DRAWS-i)))-1
            draws = c @ signs
            exceed += (draws>=score[use,None]-1e-12).sum(1)
            maxima += (draws.max(0)>=score[use,None]-1e-12).sum(1)
        branch.loc[use,"p_positive"] = (exceed+1)/(DRAWS+1)
        branch.loc[use,"p_maxT"] = (maxima+1)/(DRAWS+1)
    # Average derivative of quadratic AA term. Uncertainty clustered on family.
    v = inv[0] + 2*x.aa.mean()*inv[1]
    slope = v@y
    slope_se = np.linalg.norm(z.T @ (v*res))
    report = dict(observations=len(x),families=len(families),branches=len(branch),
                  design_rank=int(np.linalg.matrix_rank(X)),slope=float(slope),family_se=float(slope_se))
    x["residual"] = res
    return branch,report,x


def rho(frame,first,second):
    pair = frame[[first,second]].dropna()
    return float(spearmanr(pair[first],pair[second]).statistic)


def main():
    paths = [ROOT/"comparisons.json",ROOT/"coverage.json",MATCH,LABELS,LOCAL,BR,AXES]
    finish = begin("screen",paths)
    for p in paths[:2]:
        verify(read(p)["outputs"])
    verify({MATCH:read(LOCAL)["pins"][str(MATCH)],LABELS:read(LOCAL)["pins"][str(LABELS)],
            AXES:read(BR)["pins"][str(AXES)]})
    taxa = pd.read_table(ROOT/"taxon.tsv")
    branches = phylogeny(taxa)
    proportions = dict(zip(taxa.taxon_id,taxa.modeled/taxa.proteins))
    batch_files = sorted((ROOT/"comparisons").glob("batch-*.tsv"))
    require(len(batch_files)==80,"Incomplete comparisons")
    df = pd.concat([pd.read_table(p) for p in batch_files],ignore_index=True)
    require(not df.duplicated(["side","profile","variant"]).any(),"Duplicated records")
    expected = set(pd.read_table(MATCH)[["fungal_side_mask_hex","profile"]].itertuples(index=False,name=None))
    for variant in ("primary","gap15"):
        s = df[df.variant==variant]
        require(set(zip(s.side,s.profile))==expected and len(s)==41092,variant)
    pairs = df[df.variant=="pair"]
    require(pairs.profile.nunique()==len(pairs)==15866,"Family sample")
    valid = pairs[(pairs.status=="ok")&(pairs.distinct==2)&(pairs.sites>=50)&(pairs.coverage>=.25)]
    metrics = dict(family_pairs=len(valid),pair_aa_geometry_rho=rho(valid,"aa","geometry"),
        pair_3di_geometry_rho=rho(valid,"three_di","geometry"),
        pair_3di_contact_rho=rho(valid,"three_di","contact"))
    frame = df[df.variant!="pair"].merge(branches[["side","species_aa","species_aa_range"]+PCS],
                                        on="side",validate="many_to_one",how="left")
    frame["min_taxon_coverage"] = frame.taxa.fillna("").map(
        lambda s:min(proportions[t] for t in s.split(",")) if s else np.nan)
    main = frame[frame.variant=="primary"]
    main_ok = main[eligible(main)]
    gap = frame[(frame.variant=="gap15")&eligible(frame)]
    alt = frame[frame.variant=="alternate"]
    keys = ["profile","side"]
    stable = main_ok.merge(gap,on=keys,suffixes=("","_gap"),validate="one_to_one")
    change = main_ok.merge(alt[eligible(alt)],on=keys,suffixes=("","_alt"),validate="one_to_one")
    metrics.update(screened=len(main),measurable=int((main.status=="ok").sum()),eligible=len(main_ok),
        eligible_families=int(main_ok.profile.nunique()),eligible_branches=int(main_ok.side.nunique()),
        aligned_both=len(stable),gap_rho=rho(stable,"geometry","geometry_gap"),
        alternate_tested=len(alt),alternate_eligible=len(change),alternate_median_abs_change=(
            float((change.geometry-change.geometry_alt).abs().median()) if len(change) else None))
    for label,data in (("measurable",main[main.status=="ok"]),("eligible",main_ok)):
        branches[label] = branches.side.map(data.groupby("side").size()).fillna(0).astype(int)
    results = {}
    outputs = []
    def export(label,frame):
        path = ROOT/(label+".tsv")
        frame.to_csv(path,sep="\t",index=False)
        outputs.append(path)
    for name,subset,metric in [
            ("primary",main_ok,"geometry"),("gap15",gap,"geometry"),
            ("all_af",main_ok[main_ok.esm==0],"geometry"),
            ("pae",main_ok[main_ok.min_reliable>=.5],"geometry"),
            ("observed",main_ok[main_ok.min_taxon_coverage>=.1],"geometry"),
            ("contact",main_ok,"contact"),("three_di",main_ok[main_ok.three_di_sites>=50],"three_di")]:
        est,stats,rows = estimate(subset,metric,simulate=name=="primary")
        results[name] = stats
        print(name,stats,flush=True)
        if name=="primary":
            export("fitted",rows[["side","profile","tips","taxa","aa","geometry","residual"]])
            branches = branches.merge(est,on="side",how="left",validate="one_to_one")
        else:
            comp = est[["side","n","residual"]].rename(columns={"n":name+"_n","residual":name+"_residual"})
            branches = branches.merge(comp,on="side",how="left",validate="one_to_one")
    branches["tested"] = branches.p_maxT.notna()
    branches["flag"] = branches.p_maxT.le(.05) & branches.residual.gt(0)
    branches["positive_in_checks"] = (branches.flag &
        (branches[[k+"_residual" for k in ("gap15","all_af","pae","observed","contact")]]>0).all(axis=1))
    metrics.update(tested=int(branches.tested.sum()),flags=int(branches.flag.sum()),
                   same_direction=int(branches.positive_in_checks.sum()))
    export("branches",branches.drop(columns=PCS))
    export("cost_of_filters",main.assign(eligible=eligible(main)).groupby(
        ["status","eligible","esm"],dropna=False).size().reset_index(name="matches"))
    export("models",pd.DataFrame.from_dict(results,orient="index").rename_axis("model").reset_index())
    finish(outputs,**metrics,seed=SEED,draws=DRAWS,minimum_families=MIN_FAMILIES,
           inference="Exploratory relative contrasts only. Family wild signs conditional on species-tree covariates.")


if __name__=="__main__":
    main()
