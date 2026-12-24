"""Empirical costs for one prediction per distinct sequence, excluding downstream analysis."""
from importlib.metadata import version
import numpy as np
import pandas as pd
from coverage_plan_v1 import OUT, stage, read, require, verify


def category(d):
    return np.select([d.canonical.eq(0),d.length.lt(70),d.length.gt(1024)],
                     ["noncanonical","short","long"],default="in_range")


def bins(hist):
    require((hist.length.min(),hist.length.max())==(70,1024),"Timing range")
    group=hist.groupby((hist.length-1)//64)
    stats=group.seconds.quantile([.1,.5,.9]).unstack()
    stats.columns=["fast","median","slow"]
    stats["bytes"]=group.bytes.median()
    stats["observations"]=group.size()
    require(len(stats)==15 and stats.observations.min()>300,"Sparse timing bin")
    return stats


def budget(d,table):
    selected=d.drop_duplicates("digest")
    counts=((selected.length-1)//64).value_counts().reindex(table.index,fill_value=0)
    require(counts.sum()==len(selected) and (category(selected)=="in_range").all(),"Budget domain")
    totals=table.mul(counts,axis=0).sum()
    return dict(distinct=len(selected),gpu_hours={k:round(float(totals[k]/3600),4)
                for k in ["fast","median","slow"]},GiB=round(float(totals["bytes"]/2**30),5))


def main():
    receipt=OUT/"inventory.json"
    finish=stage("budget",[receipt])
    verify(read(receipt)["outputs"])
    table=bins(pd.read_table(OUT/"inference.tsv"))
    path=OUT/"timing-bins.tsv"
    table.to_csv(path,index_label="bin",sep="\t")
    d=pd.read_table(OUT/"missing.tsv.gz")
    require(d.digest.is_unique and len(d)==2753228 and d.proteins.sum()==2796178,"Inventory")
    d["scope"]=category(d)
    by_scope={key:dict(distinct=len(g),links=int(g.proteins.sum())) for key,g in d.groupby("scope")}
    supported=d[d.scope=="in_range"]
    refs=pd.read_table(OUT/"accessions.tsv")
    finish([path],by_scope=by_scope,all_in_range=budget(supported,table),
           in_range_with_xref=budget(supported[supported.digest.isin(refs[refs.xref==1].digest)],table),
           software={p:version(p) for p in ("pandas","numpy","treeswift","biopython")})


if __name__=="__main__":
    main()
