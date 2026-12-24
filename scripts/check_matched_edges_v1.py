"""Check frozen stage hashes, all branch contrasts, filter membership and regression exports."""
import numpy as np
import pandas as pd
from seagate_project import ROOT, MATCH, storage, begin, read, verify, require


def main():
    storage()
    stages = ["profiles","coverage","comparisons","screen"]
    receipts = [ROOT/(s+".json") for s in stages]
    for stage,p in zip(stages,receipts):
        r = read(p)
        require(stage==r["stage"] and r.get("finished"),p)
        verify(r["inputs"])
        verify(r["outputs"])
    finish = begin("audit",receipts)
    for group,count in [("taxon",526),("profile",658183),("mafft",658522),("length_bin",5)]:
        d = pd.read_table(ROOT/(group+".tsv"))
        require(len(d)==count and d.proteins.sum()==5815847 and d.modeled.sum()==3019669 and
                (d.proteins==d.modeled+d.missing).all() and
                (d.modeled==d.af_available+d.esm_available-d.both_predictors).all(),group)
    expected = pd.read_table(MATCH).rename(columns={"fungal_side_mask_hex":"side"})
    frame = pd.concat([pd.read_table(p) for p in sorted((ROOT/"comparisons").glob("batch-*.tsv"))])
    keys = ["profile","side"]
    quartets = frame[frame.variant!="pair"]
    eligible = quartets[quartets.status=="ok"].copy()
    for col in ["aa","geometry","contact","three_di"]:
        def values(names):
            return eligible[[col+"_"+nm for nm in names.split()]].to_numpy()
        v = np.column_stack([values("AB CD"),values("AC AD BC BD")])
        require(((v[np.isfinite(v)]>=0)&(v[np.isfinite(v)]<=1)).all(),col)
        inferred = v @ np.array([-.5,-.5,.25,.25,.25,.25])
        np.testing.assert_allclose(inferred,eligible[col],equal_nan=True,atol=1e-12)
    base = quartets[quartets.variant=="primary"]
    require(len(expected.merge(base,on=keys,validate="one_to_one"))==len(base)==len(expected)==41092,"Family keys")
    ok = base.query("status=='ok' and sites>=50 and coverage>=.25 and distinct==4 and support>=.9 and contacts>=10")
    retained = ok[ok.profile.duplicated(keep=False)]
    # The fit saved the floats parsed by the original pandas reader. Recover
    # those exact floats from its decimal export without a second rounding.
    fit = pd.read_table(ROOT/"fitted.tsv",float_precision="round_trip")
    check = fit.merge(retained,on=keys,validate="one_to_one",suffixes=("","_source"))
    require(len(check)==len(fit)==len(retained),"Fitted identities")
    for col in ["aa","geometry","tips","taxa"]:
        require((check[col]==check[col+"_source"]).all(),col)
    require(fit.groupby("profile").residual.sum().abs().max()<1e-8,"Family centering")
    br = pd.read_table(ROOT/"branches.tsv").set_index("side")
    require(len(br)==388 and br.index.is_unique,"Branch census")
    for label,df in [("local",base),("eligible",ok),("n",fit)]:
        grouped = df.groupby("side").size()
        np.testing.assert_equal(grouped.reindex(br.index,fill_value=0).to_numpy(),br[label].fillna(0).to_numpy())
    np.testing.assert_allclose(fit.groupby("side").residual.mean().reindex(br.index),
                               br.residual,atol=1e-10,equal_nan=True)
    tested = br[br.tested]
    require((tested.n>=20).all() and (tested.p_maxT>=tested.p_positive).all() and
            tested.p_maxT.between(.0001,1).all() and
            (br.flag==((br.p_maxT<=.05)&(br.residual>0))).all(),"Branch screen")
    finish([],stages=stages,checked_contrasts=len(eligible),matched_rows=len(fit),
           tested=len(tested),flags=int(br.flag.sum()),
           scope="File integrity, census, distance arithmetic, inclusion and residual checks. No independent coordinate refit.")


if __name__=="__main__":
    main()
