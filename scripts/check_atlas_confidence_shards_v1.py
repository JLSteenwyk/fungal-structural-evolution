#!/usr/bin/env python3
"""Check completed confidence output against audited profile rows, including during runs."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path

COORD = Path("results/structures/full-atlas-coordinate-profiles-20261005-v1")
OUT = Path("results/structures/full-atlas-confidence-20261223-v1")
PRODUCER = Path("metadata/full_atlas_coordinate_profiles_20261005_v1.json")
IDENTITY = ("source", "model_id", "sequence_sha256", "prediction_config_sha256", "version",
            "plddt_ge50", "plddt_ge70", "plddt_ge90")


def check(condition, context):
    if not condition:
        raise ValueError(context)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate(row, profile):
    label = profile["model_id"]
    check(all(row[k] == profile[k] for k in IDENTITY), label)
    n, k = profile["length"], profile["plddt_ge70"]
    check(n == row["residues"] and n*n == row["directional_entries"] and
          n*(n-1) == row["off_diagonal"] and k*(k-1) == row["both_ge70_pairs"], label)
    for field in ("mean_pae", "ca_radius_gyration_angstrom"):
        check(math.isfinite(row[field]) and row[field] >= 0, label)
    origins = {"AFDB": ("original", "recovered"), "ESMFold": ("local",)}
    check(row["pae_origin"] in origins[row["source"]] and len(bytes.fromhex(row["pae_sha256"])) == 32, label)
    previous = (0, 0)
    for cutoff in (5, 10, 20):
        all_pairs = row[f"pae_le{cutoff}"]
        eligible = row[f"both_ge70_pae_le{cutoff}"]
        other = all_pairs - eligible
        check(type(eligible) is int and type(all_pairs) is int and
              previous[0] <= eligible <= k*(k-1) and
              previous[1] <= other <= n*(n-1)-k*(k-1), label)
        previous = eligible, other


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-complete", action="store_true")
    args = parser.parse_args()
    source = COORD / "receipt.json"
    plan = json.loads((OUT / "plan.json").read_text())
    check(digest(PRODUCER) == plan["pins"][str(PRODUCER)] and
          digest(source) == json.loads(PRODUCER.read_text())["raw_receipt_sha256"], "Changed input")
    inputs = {Path(p["job"]).stem: p["receipt"] for p in json.loads(source.read_text())["proofs"]}
    done = sorted(OUT.glob("shard_*.json"))
    check(len(inputs) == 1481 and done, "No completed shards or unexpected plan size")
    counts = Counter()
    for marker in done:
        stem = marker.stem
        ref = inputs[stem]
        proof = json.loads(marker.read_text())
        table = COORD / "shards" / (stem + ".jsonl")
        shard = OUT / (stem + ".jsonl.gz")
        check(proof["shard"] == stem and proof["input"] == ref["job_sha256"] and
              digest(table) == ref["artifacts"][table.name] and digest(shard) == proof["sha256"], stem)
        observed = Counter()
        with table.open() as profiles, gzip.open(shard, "rt") as results:
            for profile, raw in zip(profiles, results, strict=True):
                row = json.loads(raw)
                validate(row, json.loads(profile))
                observed[row["source"]] += 1
                observed[row["pae_origin"]] += 1
                for key, value in row.items():
                    if type(value) is int and key != "version":
                        observed[row["source"] + "." + key] += value
        check(observed == Counter(proof["counts"]), stem)
        check(all(observed[s] == c["valid_models"] for s, c in ref["counts"].items()), stem)
        counts.update(observed)
    if args.require_complete:
        final = json.loads(Path("metadata/full_atlas_confidence_20261223_v1.json").read_text())
        check(len(done) == len(inputs) and counts == Counter(final["counts"]) and
              final["plan_sha256"] == digest(OUT / "plan.json") and
              final["proofs"] == [json.loads(path.read_text()) for path in done], "Final census")
    print(json.dumps(dict(checked_shards=len(done), total_shards=len(inputs),
                          models=counts["AFDB"] + counts["ESMFold"],
                          directional_entries=sum(counts[s+".directional_entries"] for s in ("AFDB", "ESMFold")),
                          scope="Output integrity and profile joins only. No independent matrix decoding.")))


if __name__ == "__main__":
    main()
