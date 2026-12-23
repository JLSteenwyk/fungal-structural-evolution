#!/usr/bin/env python3
"""Check output identities, export candidate links and count the same families across all views."""
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import numpy as np

from index_ortholog_structures_v1 import (
    OUT, GUIDES, N, META, SOURCE, read, write, sha, pinned, require)

PUBLIC = META/"ortholog_structure_coverage_20261223_v1.json"
TABLE = META/"ortholog_structure_shared_branches_20261223_v1.tsv"


def select(data, panel, sequence):
    retained = (panel>0) & (data[:,3]>0)
    sizes = np.bincount(data[retained,1],minlength=int(data[:,1].max())+1)
    rows = np.flatnonzero(retained & (sizes[data[:,1]]>=4))
    rows = rows[np.argsort(data[rows,6])]
    order = iter(rows)
    i = next(order)
    families = defaultdict(dict)
    path = OUT/"candidate-proteins.tsv.gz"
    with Path(read(SOURCE)["links"]).open() as f, gzip.open(path,"wt",compresslevel=2) as out:
        out.write("ordinal\tprofile\tmafft\tstrict\tnative_id\t"+f.readline())
        for j,line in enumerate(f):
            if i is None or data[i,6]!=j:
                continue
            species, fid, other, models, single, stable, _, gene = map(int,data[i])
            require(single and stable and species not in families[fid],"Candidate uniqueness")
            families[fid][species] = (other, models, int(sequence[i]), int(panel[i]))
            out.write(f"{i}\t{fid}\t{other}\t{int(panel[i]==2)}\t{species}_{gene}\t"+line)
            i = next(order,None)
    require(i is None and all(len(group)==sizes[fid] for fid,group in families.items()),"Candidate join")
    return families, len(rows), path


def main():
    require(not PUBLIC.exists() and not TABLE.exists(), "Output already published")
    stages={k:read(OUT/(k+".json")) for k in ("index","index-readback","pairs","families","branches","lca")}
    pins={str(OUT/(k+".json")):sha(OUT/(k+".json")) for k in stages}
    pins[str(Path(__file__))]=sha(__file__)
    for stage in stages.values():
        for name,digest in stage.get("artifacts",{}).items():
            pinned(OUT/name,digest,pins)
        for name,digest in stage["pins"].items():
            if name in pins:
                require(digest==pins[name],name)
    idx=stages["index"]
    pinned(SOURCE,idx["pins"][str(SOURCE)],pins)
    links=read(SOURCE)["links"]
    pinned(links,idx["pins"][links],pins)
    pinned(OUT/"proteins.u32",idx["sha256"],pins)
    data=np.memmap(OUT/"proteins.u32",dtype="<u4",mode="r",shape=(N,8))
    panel=np.fromfile(OUT/"panel.u8",dtype="u1")
    seq=np.fromfile(OUT/"sequence.u32",dtype="<u4")
    groups,eligible,source=select(data,panel,seq)
    pins[str(source)]=sha(source)
    strict=set()
    distinct=defaultdict(set)
    expected=set()
    for fid,group in groups.items():
        records=list(group.values())
        require(len({(r[0],r[3]) for r in records})==1,fid)
        if records[0][3]==2:
            strict.add(fid)
        for bit,label in enumerate(("any","af","esm")):
            hashes=[r[2] for r in records if not bit or bit&r[1]]
            if len(hashes)>=4:
                expected.add((fid,label))
                if len(hashes)==len(set(hashes)):
                    distinct[label].add(fid)
    lca=stages["lca"]
    clean=set(groups)
    remaining={(i,g,v) for i in groups for g in GUIDES for v in lca["views"]}
    with gzip.open(OUT/"conditional-lca-v2.tsv.gz","rt") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            fid=int(row["profile"])
            remaining.remove((fid,row["gene_tree_source"],row["pmsf_ml"]))
            require(len(groups[fid])==int(row["modeled_genes"]),fid)
            if any(int(row[k]) for k in ("modeled_join_lca_duplications","nonbinary_modeled_joins","nonbinary_root")):
                clean.discard(fid)
    require(not remaining and len(clean)==lca["no_modeled_join_duplication_all_six"]["4"],"LCA counts")
    audit=stages["branches"]
    labels=("any","af","esm")
    sides={}
    reports={}
    arrays=np.zeros((14,3,523,6),dtype=np.int64)
    with (OUT/"branches.tsv").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            v,li,j=int(row["view_index"]),labels.index(row["source"]),int(row["edge_index"])
            require(audit["views"][v]==row["view"] and (v,li,j) not in reports,"Branch key")
            reports[v,li,j]=[int(row[k]) for k in audit["metrics"]]
            side=int(row["fungal_side_mask_hex"],16)
            if side and int(row["in_all_14"]):
                require(sides.setdefault((v,j),side)==side,"Branch identity")
    require(len(reports)==14*3*523 and set(Counter(sides.values()).values())=={14},"Missing branches")
    intersections=defaultdict(dict)
    combinations=defaultdict(set)
    with gzip.open(OUT/"edge-families.tsv.gz","rt") as f:
        next(f)
        for line in f:
            fid,other,view,label,*columns=line.rstrip("\n").split("\t")
            fid,other,view=int(fid),int(other),int(view)
            key=(fid,label)
            require(key in expected and view not in combinations[key] and 0<=view<14 and
                    other==next(iter(groups[fid].values()))[0],key)
            combinations[key].add(view)
            li=labels.index(label)
            parts=[set(map(int,s.split(","))) if s else set() for s in columns]
            require(len(parts)==4 and parts[3]<=parts[2]<=parts[1]<=parts[0],"Branch disposition")
            for level,edges in enumerate(parts):
                for j in edges:
                    arrays[view,li,j,level]+=1
            for j in parts[3]:
                arrays[view,li,j,4]+=int(fid in strict)
                arrays[view,li,j,5]+=int(fid in distinct[label])
                if (view,j) in sides:
                    d=intersections[sides[view,j],label]
                    d[fid]=d.get(fid,0)|(1<<view)
    require(set(combinations)==expected and all(len(v)==14 for v in combinations.values()),"Missing panels")
    require(all(arrays[k].tolist()==row for k,row in reports.items()), "Branch table disagreement")
    ids=sorted(audit["positions"],key=audit["positions"].get)
    rows=[]
    for side in sorted(set(sides.values()),key=lambda s:(s.bit_count(),s)):
        def common(label):
            return {k for k,mask in intersections[side,label].items() if mask==16383}
        any_set=common("any")
        members=",".join(t for i,t in enumerate(ids) if side&(1<<i))
        rows.append(dict(fungi=side.bit_count(),any_model=len(any_set),af_only_analysis=len(common("af")),
                         esm_only_analysis=len(common("esm")),strict=len(any_set&strict),
                         all_sequences_distinct=len(any_set&distinct["any"]),
                         no_modeled_join_lca_flag=len(any_set&clean),fungal_taxon_ids=members))
    with TABLE.open("x") as out:
        writer=csv.DictWriter(out,list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    pins[str(TABLE)]=sha(TABLE)
    public=dict(status="checked_ortholog_structure_availability_across_14_views",pins=pins,
        proteins=N,representatives_with_models=idx["proteins_with_model"],candidate_proteins=eligible,
        candidate_families=len(groups),strict_families=len(strict),thresholds=stages["families"]["summaries"],
        pairs=stages["pairs"]["totals"],shared_fungal_splits=len(rows),
        same_families_across_14={k:{str(n):sum(r[k]>=n for r in rows) for n in (1,5,10,25,50,100)}
            for k in list(rows[0])[1:-1]},gene_tree_input_differences=audit["family_counts"]["different_tree_files"],
        rooted_lca={k:v for k,v in lca.items() if k not in ("pins","artifacts")},
        scientific_eligibility=False,scope="Checks of output joins and counts. Only structurally represented taxa, before residue-level QC. Not independent phylogenetic replication, support, rates or acceleration.")
    write(PUBLIC,public)
    print(public["same_families_across_14"])


if __name__=="__main__":
    main()
