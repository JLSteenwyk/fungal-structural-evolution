"""Local project bulk storage and integrity records. Run from the repository root."""
import fcntl
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
import shutil
import subprocess
import sys
from importlib.metadata import version

LINK = Path("results/seagate")
UUID = "85740f55-8e9a-4214-9500-be446866627e"
ROOT = LINK / "structural_comparisons" / "matched-edges-v1"
ORTH = Path("results/orthology/ortholog-structure-coverage-20261223-v1")
LOCAL = Path("metadata/ortholog_structure_local_reconciliation_20261223_v1.json")
CAND = ORTH/"candidate-proteins.tsv.gz"
MATCH = ORTH/"local-branch-families.tsv.gz"
FINAL = Path("metadata/full_atlas_confidence_20261223_v1.json")


def require(test, label):
    if not test:
        raise ValueError(str(label))


def storage():
    target = LINK.resolve(strict=True)
    mount = Path("/mnt") / UUID
    require(target == mount / "STRUCTURAL_GENOMICS/results" and mount.is_mount()
            and target.stat().st_dev == (Path("/dev/disk/by-uuid")/UUID).stat().st_rdev
            and target.stat().st_dev != Path(".").stat().st_dev, "Seagate mount or link mismatch")
    require(ROOT.resolve().is_relative_to(target), "Output escaped Seagate")
    return target


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(4194304), b""):
            h.update(b)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_bytes())


def save(path, data):
    tmp = path.with_suffix(".partial")
    with tmp.open("w") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)


def now():
    return datetime.now(timezone.utc).isoformat()


def hashes(paths):
    return {str(p): sha(p) for p in paths}


def verify(items):
    for p, digest in items.items():
        require(sha(p) == digest, f"Changed input {p}")


def begin(stage, paths):
    storage()
    ROOT.mkdir(parents=True, exist_ok=True)
    lock = (ROOT/f"{stage}.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    require(shutil.disk_usage(ROOT).free > 25*2**30, "Less than 25 GiB free")
    paths = list(paths) + [Path(__file__), Path(sys.argv[0])]
    pins = hashes(paths)
    proof = ROOT/f"{stage}.json"
    if proof.exists():
        record = read(proof)
        require(record["inputs"] == pins and record["stage"] == stage, "Incompatible completed stage")
        verify(record["outputs"])
        print(stage, "verified prior completion", flush=True)
        sys.exit(0)
    run = dict(stage=stage, inputs=pins, started=now(), command=sys.argv, python=sys.version,
               git=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
               versions={k: version(k) for k in ("numpy","scipy","pandas","treeswift","biopython","duckdb")})
    save(ROOT/f"{stage}.started.json", run)

    def finish(outputs, **summary):
        require(not lock.closed, "Stage lock lost")
        storage()
        verify(pins)
        run.update(finished=now(), outputs=hashes(outputs), summary=summary)
        save(proof, run)
        print(stage, summary, flush=True)
    return finish


if __name__ == "__main__":
    path = storage()
    print("Storage", path, "free GiB", round(shutil.disk_usage(path).free/2**30, 1))
    for stage in ("profiles","coverage","comparisons","screen"):
        receipt = ROOT/f"{stage}.json"
        print(stage, read(receipt)["summary"] if receipt.exists() else "no completed receipt")
