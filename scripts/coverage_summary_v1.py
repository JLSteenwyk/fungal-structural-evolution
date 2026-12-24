"""Verify all stage receipts and prepare only compact summaries for Git."""

from pathlib import Path
import pandas as pd
from coverage_plan_v1 import OUT, UNION, read, verify, sha, require
from seagate_project import storage, save


def main():
    require(OUT.resolve().is_relative_to(storage()), OUT)
    records = {}
    for name in (
        "inventory",
        "budget",
        "opportunities",
        "rank",
        "accessions",
        "readback",
        "lookup",
        "verify",
    ):
        path = OUT / (name + ".json")
        rc = read(path)
        verify(rc["inputs"])
        verify(rc["outputs"])
        records[name] = dict(
            receipt_sha256=sha(path),
            **{
                k: rc[k]
                for k in ["command", "started", "finished", "python", "summary"]
            },
        )
    atlas = read(UNION)
    panels = records["readback"]["summary"]["panels"]
    plan = pd.read_table(OUT / "plan.tsv")
    require(
        plan.profile.is_unique
        and plan.digest.is_unique
        and all(
            (plan.postcheck <= int(k)).sum() == g["distinct"] for k, g in panels.items()
        ),
        "Target sets",
    )
    require(
        set(plan[plan.postcheck == 1].digest)
        == set(pd.read_table(OUT / "priority.tsv").digest),
        "Priority mismatch",
    )
    coverage = pd.read_table(OUT / "coverage.tsv")
    near = coverage[coverage.current.between(10, 19)]
    require(len(near) == 51, "Near threshold")
    compact = dict(
        scope="Single-addition planning before structural QC. Frozen atlas unchanged.",
        root=str(OUT),
        atlas={
            k: atlas[k]
            for k in [
                "taxa",
                "representative_proteins",
                "proteins_with_any_model",
                "model_counts",
            ]
        },
        receipts=records,
        outputs=read(OUT / "verify.json")["outputs"],
        near=dict(branches=len(near), potential_added=int(near.postcheck_new.sum())),
    )
    save(OUT / "summary.json", compact)
    save(Path("metadata/coverage_plan_v1.json"), compact)
    print(
        "Verified", len(records), "receipts. Summary SHA256", sha(OUT / "summary.json")
    )


if __name__ == "__main__":
    main()
