"""Separate, resumable Seagate run for validation of the frozen matched screen."""
import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from importlib.metadata import version

from seagate_project import ROOT, storage, sha, read, save, hashes, verify, require, now

OUT = ROOT.parent/"branch-validation-v1"
ORIGINAL = Path("metadata/matched_edges_v1.json")
KEY = ["profile","side"]


def stage(name, paths):
    storage()
    require(OUT.resolve().is_relative_to(storage()) and shutil.disk_usage(ROOT).free>25*2**30,OUT)
    OUT.mkdir(exist_ok=True)
    lock = (OUT/f"{name}.lock").open("a")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    proof = OUT/(name+".json")
    pins = hashes([Path(__file__),Path(sys.argv[0]),ORIGINAL,*paths])
    verify({ROOT/(k+".json"):v["sha256"] for k,v in read(ORIGINAL)["records"].items()})
    if proof.exists():
        prior = read(proof)
        require(prior["inputs"]==pins, "Completed stage differs, use a new version")
        verify(prior["outputs"])
        print(name,"verified prior completion",flush=True)
        sys.exit(0)
    record = dict(stage=name,started=now(),inputs=pins,python=sys.version,argv=sys.argv,
                  git=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
                  versions={k:version(k) for k in ["pandas","scipy","numpy","treeswift","parasail"]})
    save(OUT/(name+".started.json"),record)
    def finish(files, **summary):
        require(not lock.closed,name)
        storage()
        verify(pins)
        save(proof,dict(record,finished=now(),summary=summary,outputs=hashes(files)))
        print(name,summary,flush=True)
    return finish


def primary():
    import pandas as pd
    verify(read(ROOT/"comparisons.json")["outputs"])
    df = pd.concat([pd.read_table(p) for p in sorted((ROOT/"comparisons").glob("batch-*.tsv"))],ignore_index=True)
    data = df[df.variant=="primary"].copy()
    require(len(data)==41092 and not data.duplicated(KEY).any(),"Primary panel")
    return data
