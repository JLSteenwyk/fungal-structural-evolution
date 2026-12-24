"""Keep newly verified coordinates and confidence matrices separate from the frozen study."""

import hashlib
import io
import json
import re
import time
from pathlib import Path
import requests
import pandas as pd
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from retrieve_matched_models import decode_http_payload, polymer_sequences
from coverage_plan_v1 import OUT, stage, read, verify, require
from coverage_budget_v1 import budget


def get_file(session, url):
    require(
        re.fullmatch(
            r"https://alphafold\.ebi\.ac\.uk/files/AF-[A-Z0-9-]+[a-z_0-9.-]*", url
        ),
        url,
    )
    time.sleep(0.4)
    r = session.get(url, timeout=(8, 40))
    if r.status_code in (403, 429):
        raise RuntimeError("Server declined further queries")
    r.raise_for_status()
    return decode_http_payload(r.content)[0]


def check(seq, cif_bytes, pae_bytes):
    n = len(seq)
    cif = MMCIF2Dict(io.StringIO(cif_bytes.decode()))
    require(polymer_sequences(cif) == [seq], "Sequence mismatch")
    columns = [
        cif["_atom_site." + k]
        for k in [
            "label_atom_id",
            "label_seq_id",
            "B_iso_or_equiv",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
        ]
    ]
    values = [
        (int(i), float(b), float(x), float(y), float(z))
        for a, i, b, x, y, z in zip(*columns, strict=True)
        if a == "CA"
    ]
    require(
        sorted(t[0] for t in values) == list(range(1, n + 1))
        and np.isfinite(values).all()
        and all(0 <= t[1] <= 100 for t in values),
        "Coordinate coverage",
    )
    (record,) = json.loads(pae_bytes)
    pae = np.array(record["predicted_aligned_error"], dtype=float)
    require(
        pae.shape == (n, n)
        and np.isfinite(pae).all()
        and pae.min() >= 0
        and pae.max() <= float(record["max_predicted_aligned_error"]) + 0.5,
        "Invalid PAE",
    )


def main():
    rc = OUT / "lookup.json"
    finish = stage(
        "verify",
        [
            rc,
            OUT / "readback.json",
            OUT / "budget.json",
            Path("scripts/retrieve_matched_models.py"),
            Path("scripts/coverage_budget_v1.py"),
        ],
    )
    for p in [rc, OUT / "readback.json", OUT / "budget.json"]:
        verify(read(p)["outputs"])
    table = pd.read_table(OUT / "api.tsv")
    todo = table[table.status == "exact_metadata"].drop_duplicates("digest")
    require(len(todo) <= 25, "Unexpected volume, review before retrieval")
    cache = OUT / "models"
    cache.mkdir(exist_ok=True)
    files = []
    results = []
    with requests.Session() as session:
        for row in todo.itertuples():
            name = row.models.split(",")[0]
            require(re.fullmatch(r"AF-[A-Z0-9]+-F1-v[0-9]+", name), name)
            raw = json.loads(read(OUT / "api" / (row.accession + ".json"))["body"])
            (entry,) = [
                m for m in raw if m["entryId"] + "-v" + str(m["latestVersion"]) == name
            ]
            seq = entry["sequence"]
            require(hashlib.sha256(seq.encode()).hexdigest() == row.digest, name)
            try:
                paths = [cache / (name + s) for s in [".cif", ".pae.json"]]
                contents = [
                    path.read_bytes()
                    if path.exists()
                    else get_file(session, entry[key])
                    for path, key in zip(paths, ["cifUrl", "paeDocUrl"])
                ]
                check(seq, *contents)
                for path, content in zip(paths, contents):
                    if not path.exists():
                        tmp = path.with_suffix(".partial")
                        tmp.write_bytes(content)
                        tmp.replace(path)
                files.extend(paths)
                status = "verified"
            except (ValueError, KeyError, requests.RequestException) as exc:
                status = str(exc)
            results.append((row.digest, name, status))
    models = pd.DataFrame(results, columns=["digest", "model", "status"])
    after = pd.read_table(OUT / "checked.tsv").merge(
        models, on="digest", how="left", validate="m:1"
    )
    after["action"] = np.where(after.status.eq("verified"), "cached", "unfilled")
    require((after.action.eq("cached") & after.postcheck.ne(1)).sum() == 0, "Scope")
    target = OUT / "plan.tsv"
    after.to_csv(target, sep="\t", index=False)
    bins = pd.read_table(OUT / "timing-bins.tsv", index_col="bin")
    missing = after[after.action == "unfilled"]
    finish(
        [target, *files],
        verified=int((models.status == "verified").sum()),
        attempted=len(todo),
        bytes=sum(p.stat().st_size for p in files),
        remaining={
            str(k): budget(missing[missing.postcheck <= k], bins) for k in [1, 2, 3]
        },
    )


if __name__ == "__main__":
    main()
