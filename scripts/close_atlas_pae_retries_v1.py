#!/usr/bin/env python3
"""Close both December retries against the frozen AFDB recovery ledger, offline."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from itertools import islice
import json
from pathlib import Path
import shutil
import sqlite3

import readback_checkpoint_pae_closure_v1 as reader

ROOT = Path("results/structures")
BASE = ROOT / "full-atlas-checkpoint-pae-closure-readback-20261220-v1/source-key-index.sqlite3"
FIRST = ROOT / "full-atlas-pae-closure-failure-retry-20261221-v1/retry_dispositions.jsonl.gz"
PACED = ROOT / "full-atlas-paced-pae-transport-retry-20261222-v1/retry_dispositions.jsonl.gz"
CLOSURE = Path("metadata/full_atlas_checkpoint_pae_closure_readback_20261220_v1.json")
RETRY = Path("metadata/full_atlas_pae_closure_failure_retry_20261221_v1.json")
LAST = Path("metadata/full_atlas_paced_pae_transport_retry_20261222_v1.json")
OUTPUT = ROOT / "full-atlas-pae-final-20261223-v1"
RECEIPT = Path("metadata/full_atlas_pae_final_readback_20261223_v1.json")
LINEAGE = Path("metadata/full_atlas_pae_final_lineage_20261223_v1.json")
FILES = (BASE, FIRST, PACED, CLOSURE, RETRY, LAST, Path(__file__), Path(reader.__file__))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def publish(path, obj):
    tmp = path.with_suffix(".tmp")
    with tmp.open("x") as handle:
        json.dump(obj, handle, indent=2, allow_nan=False)
        handle.write("\n")
    path.hardlink_to(tmp)
    tmp.unlink()


def pins():
    return {str(p): reader.sha(p) for p in FILES}


def check_inputs(hashes):
    base, first, last = [json.loads(p.read_text()) for p in (CLOSURE, RETRY, LAST)]
    require(base["status"] == "passed_checkpoint_pae_recovery_retry_closure" and
            base["expected_models"] == 2905096, "Unexpected base receipt")
    require(first["status"] == "completed_pae_closure_failure_retry_pending_readback" and
            last["status"] == "completed_paced_pae_transport_retry_pending_readback", "Retry status")
    for obj, field, path in [(first, "ledger_sha256", BASE), (first, "closure_receipt_sha256", CLOSURE),
                             (first, "retry_manifest_sha256", FIRST), (last, "source_receipt_sha256", RETRY),
                             (last, "source_manifest_sha256", FIRST), (last, "retry_manifest_sha256", PACED)]:
        require(hashes[str(path)] == obj[field], f"Input hash mismatch for {path}")
    require(first["expected_models"] == base["final_states"]["recovery_failed"] == 33545 and
            last["expected_models"] == first["counts"]["failed"] == 26612, "Unexpected retry sizes")
    return base, first, last


def checked_rows(db, path, source_state, target_state, counts, errors):
    for row in reader.rows(path):
        model = row["model"]
        k = reader.key(model)
        found = db.execute("SELECT model,state FROM source WHERE k=?", (k,)).fetchone()
        require(found and found[1] == source_state and json.loads(found[0]) == model,
                f"Unexpected, duplicate or mismatched retry {k}")
        counts["attempted"] += 1
        if row["status"] == "retrieval_verified":
            state = target_state
            counts["verified"] += 1
        else:
            require(source_state == "recovery_failed" and row["status"] == "retrieval_failed" and
                    row["error_type"] in {"HTTPError", "URLError"}, f"Unresolved retry {k}")
            errors[row["error_type"]] += 1
            counts["failed"] += 1
            state = "awaiting_paced"
        db.execute("UPDATE source SET state=? WHERE k=?", (state, k))
        if state == target_state:
            yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=4)
    args = parser.parse_args()
    require(not any(x.exists() for x in (OUTPUT, RECEIPT, LINEAGE)), "Fresh paths required")
    require(shutil.disk_usage(ROOT).free > 16 * 2**30, "Low disk space")
    hashes = pins()
    base, first, last = check_inputs(hashes)
    OUTPUT.mkdir()
    ledger = OUTPUT / BASE.name
    shutil.copyfile(BASE, ledger)
    require(reader.sha(ledger) == hashes[str(BASE)], "Copy mismatch")
    total = cells = compressed = decoded = 0
    db = sqlite3.connect(ledger)
    try:
        def census():
            return dict(db.execute("SELECT state,count(*) FROM source GROUP BY state"))
        require(census() == base["final_states"], "Input ledger census")
        with ProcessPoolExecutor(args.workers) as pool:
            for path, receipt, before, after in [
                (FIRST, first, "recovery_failed", "closure_retry_verified"),
                (PACED, last, "awaiting_paced", "paced_verified"),
            ]:
                counts, errors = Counter(), Counter()
                stream = checked_rows(db, path, before, after, counts, errors)
                while batch := list(islice(stream, 500)):
                    for size, raw, n in pool.map(reader.verify, batch, chunksize=5):
                        total += 1
                        compressed += size
                        decoded += raw
                        cells += n
                    db.commit()
                    print(json.dumps(dict(verified=total, expected=33545, cells=cells)), flush=True)
                db.commit()
                require(counts == Counter(receipt["counts"]) and errors == Counter(receipt["error_types"]),
                        "Manifest count mismatch")
        states = census()
        expected = dict(base["final_states"])
        del expected["recovery_failed"]
        expected.update(closure_retry_verified=6933, paced_verified=26612)
        require(states == expected and total == 33545 and sum(states.values()) == base["expected_models"]
                and all(k.endswith("_verified") for k in states), "Residual or unexpected ledger state")
        require(db.execute("PRAGMA quick_check").fetchall() == [("ok",)], "SQLite check failed")
    finally:
        db.close()
    require(hashes == pins(), "An input changed during readback")
    result = dict(status="passed_final_atlas_pae_retry_readback", checked_utc=datetime.now(timezone.utc).isoformat(),
                  expected_models=sum(states.values()), final_states=states, final_explicit_failures=0,
                  rechecked_matrices=total, rechecked_directional_entries=cells, compressed_bytes=compressed,
                  json_bytes=decoded, ledger=str(ledger), ledger_sha256=reader.sha(ledger),
                  source_hashes=hashes, scientific_eligibility=False,
                  scope="All retry matrices independently checked. Earlier verified states inherited from the frozen ledger.")
    publish(RECEIPT, result)
    publish(LINEAGE, dict(status="completed_final_atlas_pae_recovery_lineage", expected_models=sum(states.values()),
                         base_states=base["final_states"], first_retry=first["counts"], paced_retry=last["counts"],
                         final_states=states, final_explicit_failures=0, readback_sha256=reader.sha(RECEIPT),
                         scientific_eligibility=False))
    print(json.dumps(result))


if __name__ == "__main__":
    main()
