"""Distinguish new database leads, old retrieval errors and sequence mismatches."""

from pathlib import Path
from collections import Counter
import json
import pandas as pd
from coverage_plan_v1 import OUT, read, require, stage, verify

FREEZE = Path("metadata/completed_afdb_inventory_freeze_20261005_v2.json")


def main():
    rc = read(FREEZE)
    path = Path(rc["inventory"])
    finish = stage(
        "accessions", [FREEZE, path, OUT / "inventory.json", OUT / "rank.json"]
    )
    verify({path: rc["inventory_sha256"]})
    for name in ["inventory", "rank"]:
        verify(read(OUT / (name + ".json"))["outputs"])
    refs = pd.read_table(OUT / "accessions.tsv")
    wanted = set(refs.accession)
    last = {}
    with path.open() as f:
        for i, line in enumerate(f, 1):
            raw = json.loads(line)
            acc = raw["uniprot_accession"]
            if acc in wanted:
                last[acc] = raw
    require(i == rc["complete_records"], "Inventory records")

    def status(a, d):
        if a not in last:
            return "unseen"
        r = last[a]
        if r["status"] != "verified":
            return r["status"]
        if any(m["sequence_sha256"] == d for m in r["models"]):
            return "check_exact"
        return "different_sequence"

    refs["prior"] = [status(a, d) for a, d in zip(refs.accession, refs.digest)]
    panel = pd.read_table(OUT / "priority.tsv")
    refs["priority"] = refs.digest.isin(panel.digest)
    file = OUT / "lookup.tsv.gz"
    refs.to_csv(file, sep="\t", index=False)

    # Count distinct sequences, giving unresolved accessions priority over old mismatches.
    def counts(frame):
        order = [
            "check_exact",
            "error",
            "unseen",
            "different_sequence",
            "no_exact_full_length_model",
        ]
        require(set(frame.prior) <= set(order), "Unknown AFDB status")
        unique = (
            frame.assign(rank=frame.prior.map(dict(zip(order, range(len(order))))))
            .sort_values("rank")
            .drop_duplicates("digest")
        )
        return dict(Counter(unique.prior))

    finish(
        [file],
        all_refs=counts(refs),
        xref=counts(refs[refs.xref == 1]),
        priority=counts(refs[refs.priority]),
        priority_xref=counts(refs[refs.priority & (refs.xref == 1)]),
    )


if __name__ == "__main__":
    main()
