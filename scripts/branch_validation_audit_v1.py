"""Read-only checks on all input stages. Publish compact tables and an audit receipt."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
from branch_validation_storage_v1 import OUT,KEY,stage,primary
from matched_screen_v1 import eligible
from seagate_project import ROOT,verify,read,require,save,sha

STAGES=("census","tips","trees","root-audit","validation","pooled","small","masks","mask-fits")


def main():
    receipts={}
    for s in STAGES:
        path=OUT/(s+".json")
        rec=read(path)
        require(rec["stage"]==s and rec["finished"],s)
        verify(rec["inputs"])
        verify(rec["outputs"])
        receipts[s]=dict(receipt_sha256=sha(path),summary=rec["summary"],command=rec["argv"],
                         started=rec["started"],finished=rec["finished"])
    finish=stage("final",[OUT/(s+".json") for s in STAGES]+[Path("scripts/matched_screen_v1.py")])
    frozen=pd.read_table(ROOT/"branches.tsv")
    original=primary()
    panel=original[eligible(original)]
    small=pd.read_table(OUT/"small-pairs.tsv")
    require(len(small)==31380 and small.profile.nunique()==17114 and not small.duplicated(["profile","a","b"]).any()
            and (small.taxon_a!=small.taxon_b).all(), "Pair identities")
    require((small.groupby("profile").fixed_pair.sum()==1).all(),"Fixed pair counts")
    counts=small.groupby("profile").size()
    n=small.groupby("profile").modeled_core.first()
    require(counts.equals((n*(n-1))//2),"Missing or extra pairs")
    require(not set(small.profile)&set(pd.read_table(ROOT/"panel.tsv",usecols=["profile"]).profile),"Panel overlap")
    passing=(small.status=="ok") & small.distinct & (small.sites>=50) & (small.coverage>=.25)
    require(passing.equals(small.passes) and small[passing].profile.nunique()==receipts["small"]["summary"]["families_any"],"Pair eligibility")
    one=small[passing&small.fixed_pair]
    np.testing.assert_allclose(spearmanr(one.aa,one.geometry).statistic,receipts["small"]["summary"]["fixed_spearman"],atol=1e-9)
    files=sorted((OUT/"tips-replay").glob("choices-*.tsv"))
    alt=pd.concat([pd.read_table(p) for p in files],ignore_index=True)
    merged=original.merge(alt,on=KEY,validate="one_to_one",suffixes=("","_alt"))
    require(len(merged)==41092 and all(len(set(r.tips_alt.split(","))-set(r.tips.split(",")))==r.changed
            for r in merged.itertuples()),"Tip identity")
    ext=pd.read_table(OUT/"extended.tsv")
    available=pd.concat([panel,alt[eligible(alt)]],ignore_index=True).drop_duplicates(KEY,keep="first")
    compare=ext.merge(available,on=KEY,validate="one_to_one",suffixes=("","_expected"))
    require(len(compare)==len(available)==len(ext)==21319 and (compare.tips==compare.tips_expected).all() and
            ext.within_fit.equals(ext.profile.duplicated(keep=False)),"Fallback selection")
    np.testing.assert_allclose(compare.geometry,compare.geometry_expected,atol=1e-12)
    mask=pd.concat([pd.read_table(p) for p in sorted((OUT/"masks").glob("pairs-*.tsv"))],ignore_index=True)
    require(len(mask.merge(panel[KEY],on=KEY,validate="one_to_one"))==len(panel)==len(mask),"Mask key census")
    fits=pd.concat([pd.read_table(OUT/f"{name}-fits.tsv") for name in ["validation","mask"]])
    stats=pd.concat([pd.read_table(OUT/f"{name}-models.tsv") for name in ["validation","mask"]])
    require(stats.method.nunique()==len(stats)==12,"Method census")
    for r in stats.itertuples():
        b=fits[fits.method==r.method]
        require(b.side.nunique()==r.branches==len(b) and b.n.sum()==r.observations and
                r.tested==b.p_maxT.notna().sum() and b.p_maxT.le(.05).sum()==r.flags and
                (b.loc[b.p_maxT.notna(),"n"]>=20).all() and
                b.p_maxT.dropna().between(.0001,1.).all(),"Method totals "+r.method)
    candidates=pd.read_table(OUT/"validation-candidates.tsv")
    require(set(candidates.side)==set(frozen[frozen.flag].side) and len(candidates)==5,"Original candidates")
    for name in ["local","domain","local_matched_original","domain_matched_original"]:
        b=fits[fits.method==name]
        candidates=candidates.merge(b[["side","n","residual","p_maxT"]].rename(
            columns={k:name+"_"+k for k in ("n","residual","p_maxT")}),how="left",on="side",validate="one_to_one")
    for path in ["pooled","experimental"]:
        candidates=candidates.merge(pd.read_table(OUT/(path+".tsv")),on="side",validate="one_to_one")
    require(len(candidates)==5 and (candidates.baseline_n==candidates.fit_rows).all(),"Row loss")
    for name in ("baseline","midpoint","second_tip","paired_second","fallback"):
        subset=fits[fits.method==name].set_index("side").loc[candidates.side]
        np.testing.assert_allclose(candidates[name+"_p_maxT"],subset.p_maxT,equal_nan=True,atol=1e-12)
    summary={}
    for k in candidates:
        if "p_maxT" in k or k.startswith("stress_"):
            summary[k]=dict(tested=int(candidates[k].notna().sum()),passed=int(candidates[k].le(.05).sum()))
    candidates.to_csv(OUT/"candidates.tsv",sep="\t",index=False)
    path=OUT/"summary.json"
    save(path,dict(scope="Sensitivity checks on five exploratory contrasts with predicted structures. Not dated rates.",
        root=str(OUT),receipts=receipts,versions=read(OUT/"trees.json")["versions"],
        candidate_counts=summary,files={name:sha(OUT/name) for name in ["attrition.tsv","candidates.tsv"]},
        models=stats.to_dict("records")))
    finish([OUT/"candidates.tsv",path],original=len(candidates),quartet_keys=len(merged),
           eligible=len(panel),all_pair_checks=len(small),checked_models=len(stats),
           alternate_pass=summary["second_tip_p_maxT"]["passed"],stress_pass=summary["stress_1pct"]["passed"])


if __name__=="__main__":
    main()
