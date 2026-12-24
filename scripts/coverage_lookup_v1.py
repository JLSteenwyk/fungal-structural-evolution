"""Bounded public AFDB metadata check. Send accession IDs only. Cache responses on Seagate."""

import hashlib
import re
import time
import requests
import pandas as pd
from coverage_plan_v1 import OUT, stage, read, require, verify, now, save

API = "https://alphafold.ebi.ac.uk/api/prediction/"


def fetch(session, acc):
    require(re.fullmatch("[A-Z0-9]+", acc), acc)
    time.sleep(0.2)
    try:
        r = session.get(API + acc, timeout=(5, 12))
        return dict(time=now(), code=r.status_code, body=r.text)
    except requests.RequestException as exc:
        return dict(time=now(), code=0, body=type(exc).__name__)


def main():
    import json

    rc = OUT / "readback.json"
    prev = OUT / "accessions.json"
    finish = stage("lookup", [rc, prev])
    verify(read(rc)["outputs"])
    verify(read(prev)["outputs"])
    panel = pd.read_table(OUT / "checked.tsv")
    primary = panel[panel.postcheck == 1]
    data = pd.read_table(OUT / "lookup.tsv.gz")
    data = data[data.digest.isin(primary.digest)].sort_values(
        ["xref", "accession"], ascending=[False, True]
    )
    require(0 < len(data) <= 500, "Bounded accession census")
    cache = OUT / "api"
    cache.mkdir(exist_ok=True)
    files = []
    rows = []
    with requests.Session() as session:
        for item in data.itertuples():
            acc = item.accession
            path = cache / (acc + ".json")
            if not path.exists():
                save(path, fetch(session, acc))
            response = read(path)
            files.append(path)
            code = response["code"]
            if code in (403, 429):
                raise RuntimeError("Server declined further queries")
            status = "unresolved"
            ids = []
            if code == 404:
                status = "http404"
            if code == 200:
                try:
                    payload = json.loads(response["body"])
                except ValueError:
                    payload = None
                if isinstance(payload, list):
                    status = "no_verified_metadata_match"
                    for model in payload:
                        seq = model.get("sequence", "")
                        if (
                            model.get("uniprotAccession") == acc
                            and model.get("providerId") == "GDM"
                            and not model.get("isComplex", True)
                            and seq == model.get("uniprotSequence")
                            and hashlib.sha256(seq.encode()).hexdigest() == item.digest
                            and model.get("uniprotStart") == 1
                            and model.get("uniprotEnd") == len(seq)
                            and model.get("cifUrl")
                            and model.get("paeDocUrl")
                        ):
                            status = "exact_metadata"
                            ids.append(
                                model["entryId"] + "-v" + str(model["latestVersion"])
                            )
            rows.append((item.digest, acc, item.xref, code, status, ",".join(ids)))
            if len(rows) % 50 == 0:
                print("Accession checks", len(rows), flush=True)
    frame = pd.DataFrame(
        rows, columns=["digest", "accession", "xref", "code", "status", "models"]
    )
    table = OUT / "api.tsv"
    frame.to_csv(table, index=False, sep="\t")
    matched = frame[frame.status == "exact_metadata"]
    finish(
        [table, *sorted(set(files))],
        accessions=frame.accession.nunique(),
        queries=frame.digest.nunique(),
        status=frame.status.value_counts().to_dict(),
        codes=frame.code.value_counts().to_dict(),
        matched=matched.digest.nunique(),
        crossref_matched=matched[matched.xref == 1].digest.nunique(),
        requests_version=requests.__version__,
    )


if __name__ == "__main__":
    main()
