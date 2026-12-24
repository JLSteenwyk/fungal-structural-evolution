"""Representative-protein missingness with predictor-specific confidence and family denominators."""
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd
from seagate_project import ROOT,ORTH,CAND,LOCAL,begin,require,read,verify

LINKS = Path("results/structures/full-prediction-atlas-union-20261005-v1/protein_source_links.tsv")
TAXA = Path("metadata/orthology_input_manifest.tsv")
INDEX = ORTH/"index.json"
PROTEINS = ORTH/"proteins.u32"


def tsv(path):
    return f"read_csv('{path}', delim='\t', header=true, quote='', all_varchar=true)"


def main():
    profile = ROOT/"profiles.json"
    finish = begin("coverage",[profile,LINKS,TAXA,INDEX,PROTEINS,CAND,LOCAL])
    verify(read(profile)["outputs"])
    idx = read(INDEX)
    verify({LINKS:idx["pins"][str(LINKS)],TAXA:idx["pins"][str(TAXA)],
            PROTEINS:idx["sha256"],CAND:read(LOCAL)["pins"][str(CAND)]})
    a = np.memmap(PROTEINS,mode="r",dtype="<u4",shape=tuple(idx["shape"]))
    order = np.argsort(a[:,6])
    require(np.array_equal(a[order,6],np.arange(len(a))),"Atlas order")
    db = duckdb.connect(config={"threads":3,"memory_limit":"12GB","temp_directory":str(ROOT/"spill")})
    db.register("ix",pd.DataFrame(dict(ordinality=np.arange(1,len(a)+1),profile=a[order,1],
                                      mafft=a[order,2],sp=a[order,0],state=a[order,3])))
    db.register("species",pd.DataFrame([(int(i),t) for i,t in idx["species"].items()],columns=["sp","taxon_id"]))
    db.execute(f"""create table models as select source,model_id,version,digest,config,n::int n,
        confident::int good, eligible::bigint pairs,low_pae::bigint reliable,mean_pae::double pae,
        block::int blk,start::int pos from {tsv(ROOT/'profiles/*.tsv')}""")
    db.execute(f"""create table proteins as select profile,mafft,l.taxon_id,protein_id,
        sequence_sha256 as digest,l.length::int n,afdb_model_id af,afdb_version av,
        esmfold_model_id es,esmfold_version ev, esmfold_prediction_config_sha256 ec,
        state, species.taxon_id=l.taxon_id and state::int=(af is not null)::int+2*(es is not null)::int ok
        from {tsv(LINKS)} with ordinality l join ix using(ordinality) join species using(sp)""")
    require(db.sql("select count(*),bool_and(ok) from proteins").fetchone()==(5815847,True),"Index")
    print("Verified all representatives",flush=True)
    db.execute("""create table joined as select p.profile,p.mafft,p.taxon_id,p.protein_id,p.digest,p.n,p.state,
        m.source,m.model_id,m.version,m.blk,m.pos,m.config,m.good,m.pairs,m.reliable,m.pae
        from (select *, 'AFDB' predictor,af mid,av ver,'-' cfg from proteins where af is not null
              union all select *, 'ESMFold',es,ev,ec from proteins where es is not null) p
        join models m on p.mid=m.model_id and p.ver=m.version and p.digest=m.digest and
        p.n=m.n and p.predictor=m.source and p.cfg=m.config""")
    require(db.sql("select count(*),count(distinct (taxon_id,protein_id,source)) from joined").fetchone()
            == (3020391,3020391),"Model linkage")
    db.execute("""create view primary_qc as select * from joined where state!=3 or source='AFDB'""")
    db.execute("""create table census as select p.taxon_id,p.profile,p.mafft,p.n,p.state,
        case when p.n<100 then '1-99' when p.n<250 then '100-249' when p.n<500 then '250-499'
        when p.n<1000 then '500-999' else '1000+' end length_bin,
        q.good,q.pairs,q.reliable,q.pae from proteins p left join primary_qc q using(taxon_id,protein_id)""")
    db.execute(f"""create table candidates as select c.profile::int profile,c.strict::int strict_panel,
        c.native_id,c.taxon_id,c.protein_id,j.digest,j.n,j.source,j.model_id,j.version,j.blk,j.pos,j.good,
        j.pairs,j.reliable,j.pae from {tsv(CAND)} c join joined j using(taxon_id,protein_id)
        where c.profile::int=j.profile and c.mafft::int=j.mafft and j.digest=c.sequence_sha256
        and j.n=c.length::int and j.pos>=0 and j.model_id=if(j.source='AFDB',c.afdb_model_id,c.esmfold_model_id)""")
    nc = db.sql("select count(*),count(distinct native_id),count(distinct profile) from candidates").fetchone()
    require(nc[1:]==(329098,15866) and nc[0]==db.sql(f"select count(*)+countif(availability='both') from {tsv(CAND)}").fetchone()[0],nc)
    files = []
    def emit(name,sql):
        path = ROOT/(name+".tsv")
        db.execute(f"copy ({sql}) to '{path}' (header, delimiter '\t', format csv, null '')")
        files.append(path)
    measures = """count(*) proteins,countif(state=0) missing,countif(state>0) modeled,
        countif(state in (1,3)) af_available,countif(state in (2,3)) esm_available,countif(state=3) both_predictors,
        sum(good)/sum(n) filter(where state>0) confident_residue_fraction,
        sum(reliable)/nullif(sum(pairs),0) reliable_pair_fraction,avg(pae) mean_model_pae"""
    emit("taxon",f"""select taxon_id,species_name,study_role,lineage,{measures} from census
        join {tsv(TAXA)} using(taxon_id) group by all order by taxon_id""")
    for key in ("profile","mafft","length_bin"):
        emit(key,f"select {key},{measures} from census group by {key} order by {key}")
    emit("predictors","""select taxon_id,source,count(*) links,sum(good)/sum(n) confident_residue_fraction,
        sum(reliable)/nullif(sum(pairs),0) reliable_pair_fraction,avg(pae) mean_model_pae
        from joined group by all order by taxon_id,source""")
    emit("paired_predictors","""select a.taxon_id,a.protein_id,a.digest,a.n,a.model_id af_model,e.model_id esm_model,
        a.good/a.n af_confident,e.good/e.n esm_confident,a.pae af_pae,e.pae esm_pae
        from joined a join joined e using(taxon_id,protein_id) where a.source='AFDB' and e.source='ESMFold'
        order by 1,2""")
    emit("panel","select * from candidates order by profile,native_id,source")
    total = db.sql("select count(*),countif(state=0),count(distinct taxon_id),countif(state=3) from census").fetchone()
    require(total==(5815847,2796178,526,722),total)
    db.close()
    finish(files,representatives=total[0],missing=total[1],taxa=total[2],both=total[3],panel_proteins=nc[1],
           panel_links=nc[0],families=nc[2])


if __name__=="__main__":
    main()
