"""Print compact public run evidence after checking the five local stage receipts."""
import json
from pathlib import Path
import pandas as pd
from seagate_project import ROOT, read, sha, storage, verify, require


def main():
    storage()
    records = {}
    for stage in ["profiles","coverage","comparisons","screen","audit"]:
        p = ROOT/(stage+".json")
        r = read(p)
        require(r["stage"]==stage and "finished" in r,p)
        verify(r["inputs"])
        verify(r["outputs"])
        records[stage] = dict(sha256=sha(p),started=r["started"],finished=r["finished"],
                              command=r["command"],summary=r["summary"])
    study = pd.read_table(ROOT/"taxon.tsv")
    coverage = {}
    for role,x in study.groupby("study_role"):
        f = x.modeled/x.proteins
        coverage[role] = dict(taxa=len(x),modeled=int(x.modeled.sum()),proteins=int(x.proteins.sum()),
                              below_10pct=int((f<.1).sum()),at_least_90pct=int((f>=.9).sum()))
    versions = read(ROOT/"profiles.json")["versions"]
    versions["parasail"] = records["comparisons"]["summary"]["parasail"]
    print(json.dumps(dict(status="audited_exploratory_matched_edge_screen",root=str(ROOT),
        records=records, coverage=coverage,versions=versions,python=read(ROOT/"screen.json")["python"],
        models=pd.read_table(ROOT/"models.tsv").to_dict("records"),
        outputs=read(ROOT/"screen.json")["outputs"],
        scope="Relative predicted structural divergence conditional on sampling and alignment. No dated rates."),
        indent=2,allow_nan=False))


if __name__=="__main__":
    main()
