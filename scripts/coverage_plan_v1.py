"""Frozen atlas planning utilities. No inference and no change to current model status."""
import fcntl
import sys
import subprocess
from pathlib import Path
from seagate_project import ROOT, ORTH, read, storage, save, sha, hashes, now, require, verify

OUT=ROOT.parent/"coverage-plan-v1"
V=ROOT.parent/"branch-validation-v1"
LINKS=Path("results/structures/full-prediction-atlas-union-20261005-v1/protein_source_links.tsv")
UNION=Path("metadata/full_prediction_atlas_union_completed_20261005_v1.json")
FAM=ORTH/"families.json"
IX=ORTH/"proteins.u32"
PANEL=ORTH/"panel.u8"
PUBLIC=Path("metadata/ortholog_structure_coverage_20261223_v1.json")


def stage(name,paths):
    require(OUT.resolve().is_relative_to(storage()),OUT)
    OUT.mkdir(exist_ok=True)
    lock=(OUT/f"{name}.lock").open("a")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    rc=OUT/f"{name}.json"
    pins=hashes([Path(__file__),Path(sys.argv[0]),*paths])
    if rc.exists():
        saved=read(rc)
        require(saved["inputs"]==pins,rc)
        verify(saved["outputs"])
        print(name,"verified prior completion",flush=True)
        sys.exit(0)
    run=dict(started=now(),inputs=pins,python=sys.version,command=sys.argv,
             revision=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip())
    save(OUT/f"{name}.started.json",run)
    def finish(outputs,**summary):
        require(not lock.closed,name)
        storage()
        verify(pins)
        save(rc,dict(run,finished=now(),outputs=hashes(outputs),summary=summary))
        print(name,summary,flush=True)
    return finish
