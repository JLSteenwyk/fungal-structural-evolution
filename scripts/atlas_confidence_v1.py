#!/usr/bin/env python3
"""Offline, resumable confidence and geometry summaries on all source models."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import gzip
import hashlib
import io
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import sys
import tarfile

import numpy as np

import close_atlas_pae_retries_v1 as final
import readback_full_atlas_pae_matrix_statistics_v1 as original
from readback_full_atlas_missing_pae_recovery_v3 import rows, digest, model_key
from close_atlas_pae_retries_v1 import require, publish

ROOT = final.ROOT
OUT = ROOT / "full-atlas-confidence-20261223-v1"
COORD = ROOT / "full-atlas-coordinate-profiles-20261005-v1"
PRODUCER = Path("metadata/full_atlas_coordinate_profiles_20261005_v1.json")
COORD_AUDIT = Path("metadata/full_atlas_coordinate_profiles_readback_20261006_v1.json")
ORIGINAL = Path("metadata/full_atlas_pae_statistics_readback_20261005_v1.json")
INV = Path("metadata/full_atlas_pae_inventory_20261005_v1.json")
PLAN = Path("metadata/full_atlas_missing_pae_recovery_readback_wait_plan_20261202_v3.json")
RECEIPT = Path("metadata/full_atlas_confidence_20261223_v1.json")
CACHE = Path("data/structures/pae-completed-source-20261005-v2")
COUNTS = {"AFDB": 2935733, "ESMFold": 25322}
# Forked workers share this read-only index of producer receipt digests.
HASHES = {}


def read(path):
    return json.loads(path.read_bytes())


def source_plan():
    require(__debug__, "Assertions required for original decoder")
    pins = {str(p): digest(p) for p in (final.RECEIPT, final.LINEAGE, COORD_AUDIT, PRODUCER,
            ORIGINAL, INV, PLAN, final.CLOSURE, Path(__file__), Path(original.__file__),
            Path(final.__file__), Path(final.reader.__file__), Path(sys.modules[rows.__module__].__file__))}
    ledger = read(final.RECEIPT)
    lineage = read(final.LINEAGE)
    require(ledger["status"] == "passed_final_atlas_pae_retry_readback" and
            lineage["status"] == "completed_final_atlas_pae_recovery_lineage" and
            lineage["readback_sha256"] == pins[str(final.RECEIPT)] and
            ledger["final_explicit_failures"] == 0 and ledger["expected_models"] == 2905096 and
            ledger["ledger_sha256"] == digest(ledger["ledger"]), "Unverified final ledger")
    require(pins[str(final.CLOSURE)] == ledger["source_hashes"][str(final.CLOSURE)], "Base changed")
    require(pins[str(PLAN)] == "12d295b45a70618111d7aa49111e18329c6355cf3a17fcd540503a434c3f6beb" and
            pins[str(INV)] == "a16a73405ce05791c8ddb2c789e3ae9f9a445705b8865e4d51125fc90230b045",
            "Unexpected source inventory")
    previous = read(ORIGINAL)
    require(previous["status"] == "passed_full_independent_available_pae_decode_and_statistic_reconstruction"
            and previous["matrices"] == {"AFDB": 30637, "ESMFold": 25322}, "Initial PAE audit")
    coord = read(COORD_AUDIT)
    require(coord["status"] == "passed_full_atlas_original_coordinate_profile_and_rejection_readback"
            and coord["source_hashes"][str(PRODUCER)] == pins[str(PRODUCER)], "Coordinate audit")
    raw = COORD / "receipt.json"
    require(digest(raw) == read(PRODUCER)["raw_receipt_sha256"], "Coordinate proof changed")
    jobs = read(raw)["proofs"]
    require(len(jobs) == len({p["job"] for p in jobs}) == 1481, "Coordinate shards")
    return jobs, dict(pins=pins, ledger_sha256=ledger["ledger_sha256"], numpy=np.__version__,
                      python=sys.version, scope="Source model QC only. Preserve both directional entries and predictor identity.")


def load_hashes():
    old = ROOT / "full-atlas-missing-pae-retrieval-20261005-v2/retrieval_dispositions.jsonl.gz"
    recovery = ROOT / "full-atlas-missing-pae-recovery-20261021-v1/recovery_dispositions.jsonl.gz"
    pins = read(PLAN)["pins"]
    checkpoint = read(final.CLOSURE)["source_hashes"]
    last = read(final.RECEIPT)["source_hashes"]
    sources = [(old, pins, 1889103), (recovery, pins, 973544),
               (ROOT / "full-atlas-checkpoint-missing-pae-recovery-20261219-v3/dispositions.jsonl.gz", checkpoint, 185848),
               (ROOT / "full-atlas-checkpoint-pae-http-retry-20261220-v1/retry_dispositions.jsonl.gz", checkpoint, 145),
               (final.FIRST, last, 6933), (final.PACED, last, 26612)]
    for path, source, count in sources:
        require(digest(path) == source[str(path)], f"Changed manifest {path}")
        seen = 0
        for row in rows(path, tolerate_unfinalized=path == old):
            if row["status"] == "retrieval_failed":
                continue
            k = model_key(row["model"])
            sha = bytes.fromhex(row["receipt_sha256"])
            require(row["status"] == "retrieval_verified" and HASHES.setdefault(k, sha) == sha,
                    f"Conflicting receipt {k}")
            seen += 1
        require(seen == count, f"Manifest census {path}")
        print(path.name, seen, len(HASHES), flush=True)
    require(len(HASHES) == 2905096, "Incomplete reconciled index")
    for path, sha in read(INV)["source_hashes"].items():
        if path.startswith("data/structures/pae/") and path.endswith(".receipt.json"):
            k = Path(path).name.removesuffix(".receipt.json")
            require(k not in HASHES, "Original/recovered collision")
            HASHES[k] = bytes.fromhex(sha)


def matrix(entry):
    m = entry["model"]
    if entry["source"] == "ESMFold":
        return original.decode(entry)[0], m["local_pae_npz_sha256"], "local"
    require(entry["source"] == "AFDB", "Unknown predictor")
    k = model_key(m)
    directory = CACHE / m["sequence_sha256"][:2]
    path = directory / (k + ".receipt.json")
    origin = "recovered"
    if not path.is_file():
        path = Path("data/structures/pae") / path.name
        origin = "original"
    raw = path.read_bytes()
    require(hashlib.sha256(raw).digest() == HASHES[k], f"Changed receipt {path}")
    r = json.loads(raw)
    require(r["status"] == "verified" and r["url"] == m["pae_url"] and
            all(r[field] == m[field] for field in ("length", "model_id", "sequence_sha256", "version")),
            f"Wrong PAE identity {k}")
    data = Path(r["path"]).read_bytes()
    require(len(data) == r["compressed_bytes"] and hashlib.sha256(data).hexdigest() == r["gzip_sha256"], k)
    body = gzip.decompress(data)
    require(len(body) == r["json_bytes"] and hashlib.sha256(body).hexdigest() == r["json_sha256"], k)
    payload = json.loads(body)
    require(isinstance(payload, list) and len(payload) == 1, k)
    values = np.asarray(payload[0]["predicted_aligned_error"], dtype=np.float64)
    bound = payload[0]["max_predicted_aligned_error"]
    require(values.shape == (m["length"], m["length"]) and np.isfinite(bound) and bound > 0 and
            np.isfinite(values).all() and values.min() >= 0 and values.max() <= bound + .51, k)
    return values, r["json_sha256"], origin

def describe(pae, confidence, xyz):
    """Count directed, off-diagonal pairs. Thresholds are descriptive sensitivity masks."""
    n = len(confidence)
    require(pae.shape == (n, n) and xyz.shape == (n, 3) and n > 0, "Profile shape")
    result = dict(residues=n, directional_entries=n*n, off_diagonal=n*(n-1),
                  mean_pae=float(pae.mean(dtype=np.float64)),
                  ca_radius_gyration_angstrom=float(np.sqrt(((xyz - xyz.mean(axis=0))**2).sum() / n)))
    for level in (50, 70, 90):
        result[f"plddt_ge{level}"] = int(np.count_nonzero(confidence >= level))
    keep = confidence >= 70
    result["both_ge70_pairs"] = int(keep.sum()) * (int(keep.sum()) - 1)
    for cutoff in (5, 10, 20):
        ok = pae <= cutoff
        np.fill_diagonal(ok, False)
        result[f"pae_le{cutoff}"] = int(np.count_nonzero(ok))
        ok[~keep, :] = False
        ok[:, ~keep] = False
        result[f"both_ge70_pae_le{cutoff}"] = int(np.count_nonzero(ok))
    return result


def shard(proof):
    job = Path(proof["job"])
    stem = job.stem
    output = OUT / (stem + ".jsonl.gz")
    marker = OUT / (stem + ".json")
    ref = proof["receipt"]
    if marker.exists():
        saved = read(marker)
        require(saved["sha256"] == digest(output) and saved["input"] == ref["job_sha256"], stem)
        return saved
    require(shutil.disk_usage(OUT).free > 100 * 2**30, "Insufficient free space")
    tar, table = [COORD / "shards" / (stem + suffix) for suffix in (".tar", ".jsonl")]
    require(digest(job) == ref["job_sha256"] and
            all(digest(p) == ref["artifacts"][p.name] for p in (tar, table)), stem)
    totals = Counter()
    tmp = OUT / (stem + f".{os.getpid()}.partial")
    with tarfile.open(tar) as archive, table.open() as profiles, job.open() as jobs, gzip.open(tmp, "wt") as handle:
        for raw, info, item in zip(jobs, profiles, archive, strict=True):
            entry, row = json.loads(raw), json.loads(info)
            m, source = entry["model"], entry["source"]
            require(row["source"] == source and row["member"] == item.name and item.isfile()
                    and all(m[k] == row[k] for k in ("model_id", "version", "sequence_sha256", "length")), stem)
            blob = archive.extractfile(item).read()
            require(hashlib.sha256(blob).hexdigest() == row["npz_sha256"], item.name)
            with np.load(io.BytesIO(blob), allow_pickle=False) as arrays:
                confidence, xyz = arrays["ca_plddt"], arrays["ca_xyz"]
                require(hashlib.sha256(arrays["sequence_ascii"].tobytes()).hexdigest() == m["sequence_sha256"]
                        and len(confidence) == m["length"], item.name)
            values, sha, origin = matrix(entry)
            metrics = describe(values, confidence, xyz)
            require(all(metrics[f"plddt_ge{x}"] == row[f"plddt_ge{x}"] for x in (50, 70, 90)), item.name)
            data = {k: row[k] for k in ("source", "model_id", "version", "sequence_sha256", "prediction_config_sha256")}
            data.update(metrics, pae_sha256=sha, pae_origin=origin)
            handle.write(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n")
            totals[source] += 1
            totals[origin] += 1
            for k, v in metrics.items():
                if isinstance(v, int):
                    totals[source + "." + k] += v
    require(all(totals[s] == ref["counts"][s]["valid_models"] for s in COUNTS), stem)
    tmp.replace(output)
    result = dict(shard=stem, input=ref["job_sha256"], sha256=digest(output), counts=dict(totals))
    publish(marker, result)
    return result


def run(workers):
    jobs, plan = source_plan()
    if (OUT / "plan.json").exists():
        require(read(OUT / "plan.json") == plan, "Resume sources changed")
    else:
        publish(OUT / "plan.json", plan)
    print("Checking source manifests", flush=True)
    load_hashes()
    counts, proofs = Counter(), []
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
        futures = [pool.submit(shard, proof) for proof in jobs]
        try:
            for future in as_completed(futures):
                proof = future.result()
                proofs.append(proof)
                counts.update(proof["counts"])
                state = dict(shards=len(proofs), total_shards=len(jobs), models=sum(counts[s] for s in COUNTS))
                tmp = OUT / "progress.tmp"
                tmp.write_text(json.dumps(state) + "\n")
                tmp.replace(OUT / "progress.json")
                if len(proofs) < 5 or len(proofs) % 20 == 0:
                    print(state, flush=True)
        except BaseException:
            for f in futures:
                f.cancel()
            raise
    require(source_plan()[1] == plan, "Source change during execution")
    require(all(counts[s] == n for s, n in COUNTS.items()) and counts["original"] == 30637 and
            counts["recovered"] == 2905096 and counts["local"] == 25322 and
            sum(counts[s + ".directional_entries"] for s in COUNTS) == 660513175860, "Atlas census")
    publish(RECEIPT, dict(status="completed_atlas_confidence_pending_independent_readback",
            counts=dict(counts), plan_sha256=digest(OUT / "plan.json"), scientific_eligibility=False,
            proofs=sorted(proofs, key=lambda p: p["shard"])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 9))
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    with (OUT / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        require(not RECEIPT.exists(), "Completed output exists")
        run(args.workers)
