"""Separate family counts, mapped observations, model requirements and validation coverage."""
from pathlib import Path
import pandas as pd
from branch_validation_storage_v1 import stage,OUT,primary
from matched_screen_v1 import eligible
from seagate_project import ROOT,LOCAL,ORTH,require,read,verify

CENSUS=ORTH/"families-profile.tsv.gz"
REPORT=Path("metadata/ortholog_structure_coverage_20261223_v1.json")
EXP=Path("results/experimental_structures/prediction-agreement-full-v1")


def main():
    paths=[ROOT/f"{s}.json" for s in ("coverage","comparisons","screen")]
    finish=stage("census",paths+[CENSUS,REPORT,LOCAL,EXP/"receipt.json",Path("scripts/matched_screen_v1.py")])
    verify({CENSUS:read(REPORT)["pins"][str(CENSUS)],EXP/"comparisons.tsv":read(EXP/"receipt.json")["artifacts"]["comparisons.tsv"]})
    for p in (paths[0],paths[2]):
        verify(read(p)["outputs"])
    full=pd.read_table(CENSUS)
    require(len(full)==658183 and full.proteins.sum()==5815847,"Profile census")
    funnel=[]
    def step(label,n,edges=None):
        funnel.append(dict(step=label,families=n,lost_here=funnel[-1]["families"]-n if funnel else 0,
                           family_branch_rows=edges))
    cuts=[("profile_groups",full.proteins>=1),("multiple_proteins",full.proteins>=2),
          ("four_taxa",full.taxa>=4),("four_modeled_taxa",full.modeled_taxa>=4),
          ("exact_membership",full.other_guide_exact_index>=0),
          ("four_reciprocal_single_copy",full.core>=4),
          ("four_modeled_reciprocal_single_copy",full.core_modeled>=4)]
    keep=full.proteins>0
    for name,mask in cuts:
        keep=keep&mask
        step(name,int(keep.sum()))
    require(keep.sum()==15866,"Core groups")
    report=read(LOCAL)
    step("mapped_in_14",report["families_screened"],report["combinations_before"])
    d=primary()
    for name,ok in [("locally_reconciled",d.profile>=0),("measurable",d.status=="ok"),
                    ("four_distinct",d.distinct==4),("at_least_50_sites",d.sites>=50),
                    ("quarter_length",d.coverage>=.25),("at_least_10_contacts",d.contacts>=10),
                    ("gene_edge_support_090",d.support>=.9)]:
        if name=="locally_reconciled": mask=ok
        else: mask &= ok
        step(name,d[mask].profile.nunique(),int(mask.sum()))
    require(mask.equals(eligible(d)),"Filters")
    fit=d[mask].copy()
    fit=fit[fit.profile.duplicated(keep=False)]
    step("within_family_fit",fit.profile.nunique(),len(fit))
    require(len(fit)==19483 and fit.profile.nunique()==1905,"Fit")
    pd.DataFrame(funnel).to_csv(OUT/"attrition.tsv",index=False,sep="\t")
    potential={str(i):int((full.core_modeled>=i).sum()) for i in (2,3,4,10,50)}
    # The frozen agreement set contains experimental C-alpha matches at several pLDDT cutoffs.
    exp=pd.read_table(EXP/"comparisons.tsv")
    exp=exp[exp.predicted_plddt_cutoff==70]
    refs=exp.groupby(["predicted_model_id","sequence_sha256"]).ca_superposition_rmsd_angstrom.median()
    panel=pd.read_table(ROOT/"panel.tsv")
    lookup={r.native_id:refs[(r.model_id,r.digest)] for r in panel.itertuples()
            if r.source=="AFDB" and (r.model_id,r.digest) in refs}
    def overlap(names):
        return sum(t in lookup for t in names.split(","))
    fit["matched_experimental_tips"]=fit.tips.map(overlap)
    candidates=pd.read_table(ROOT/"branches.tsv")
    candidates=candidates[candidates.flag]
    screening=[]
    for side in candidates.side:
        group=fit[fit.side==side]
        hits={t for tips in group.tips for t in tips.split(",") if t in lookup}
        screening.append(dict(side=side,fit_rows=len(group),exact_reference_tips=len(hits),
            rows_with_any=int((group.matched_experimental_tips>0).sum()),
            complete_quartets=int((group.matched_experimental_tips==4).sum())))
    pd.DataFrame(screening).to_csv(OUT/"experimental.tsv",index=False,sep="\t")
    finish([OUT/"attrition.tsv",OUT/"experimental.tsv"],modeled_core_at_least=potential,
           inputs=len(full),reference_models=len(refs),matched_panel_representatives=len(lookup),
           complete_experimental_quartets=int((fit.matched_experimental_tips==4).sum()))


if __name__=="__main__":
    main()
