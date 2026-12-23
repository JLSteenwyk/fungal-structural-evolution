#!/usr/bin/env python3
"""Exact structure availability on both native reciprocal orthology streams."""
import csv
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
from index_ortholog_structures_v1 import (
    BASE, OUT, OVERLAP, GUIDES, N, SIZES, SOURCE, sha, pinned, read, write, require)

FIELDS = ("native_pairs shared_pairs shared_modeled shared_af shared_esm shared_modeled_same_sequence "
          "shared_single shared_single_modeled shared_single_af shared_single_esm shared_single_modeled_same_sequence").split()
READER = Path("scripts/compare_ortholog_pair_streams.cpp")
SOURCE_CPP = Path("scripts/count_ortholog_structure_pairs_v1.cpp")


def build(work):
    # Reuse the archived parser without editing its pinned source or taking its main().
    reader, sep, _ = READER.read_text().partition("int main(")
    require(sep and "struct Stream" in reader, "No reciprocal parser")
    (work/"reciprocal_stream.hpp").write_text(reader)
    exe = work/"count"
    subprocess.run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic",
                    "-I", str(work), str(SOURCE_CPP), "-o", str(exe)], check=True)
    return exe


def main():
    require(not (OUT/"pairs.json").exists() and shutil.disk_usage(OUT).free>100*2**30, "Output guard")
    idx = read(OUT/"index.json")
    pins = {str(p):sha(p) for p in (Path(__file__), SOURCE_CPP, OUT/"index.json")}
    for p in [OVERLAP, SOURCE]:
        pinned(p, idx["pins"][str(p)], pins)
    proteins = OUT/"proteins.u32"
    pinned(proteins, idx["sha256"], pins)
    data = np.memmap(proteins, dtype="<u4", mode="r", shape=(N,8))
    expected = read(OVERLAP)["receipt"]
    history = expected["source_pins"]
    pinned(READER, history[str(READER)], pins)
    links = Path(read(SOURCE)["links"])
    pinned(links, idx["pins"][str(links)], pins)
    seq = np.empty(N, dtype="<u4")
    labels = {}
    with links.open("rb") as f:
        next(f)
        for i,line in enumerate(f):
            key = bytes.fromhex(line.split(b"\t",3)[2].decode())
            require(len(key)==32, i)
            seq[i] = labels.setdefault(key, len(labels))
    require(i+1 == N, "Atlas count")
    print("Sequence hashes indexed", len(labels), flush=True)
    del labels
    unique = OUT/"sequence.u32"
    seq[data[:,6]].tofile(unique)
    streams, stats, family_totals = [], {}, []
    for guide, size in zip(GUIDES,SIZES):
        folder = BASE / f"ortholog-pair-reciprocity-{guide}-20260926-v1"
        rc = folder/"receipt.json"
        pinned(rc, history[str(rc)], pins)
        stream = folder/"sorted_pairs.hex"
        stats[stream] = stream.stat()
        pinned(stream, read(rc)["sorted_pairs_sha256"], pins)
        streams.append(stream)
        grouped = BASE/f"grouped-ortholog-identities-{guide}-20260926-v2"
        pinned(grouped/"receipt.json",history[str(grouped/"receipt.json")],pins)
        table = grouped/"family_counts.tsv"
        pinned(table,read(grouped/"receipt.json")["artifacts"][table.name],pins)
        totals = np.zeros(size, dtype="<u8")
        with table.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                totals[int(row["family"][2:])] = int(row["directed_incidences"])
        family_totals.append(totals)
        print("Verified stream",guide,flush=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        tool = build(Path(tmp))
        command = [tool, proteins, unique, *streams, str(N), *map(str,SIZES), OUT/"pairs-"]
        got = list(map(int,subprocess.check_output(command, text=True).split()))
    require(got == [expected[x] for x in ("left_pairs","right_pairs","shared_pairs")], "Pair census")
    for path, st in stats.items():
        now = path.stat()
        require((now.st_ino,now.st_size,now.st_mtime_ns)==(st.st_ino,st.st_size,st.st_mtime_ns),path)
    artifacts = {unique.name:sha(unique)}
    totals = {}
    for i,guide in enumerate(GUIDES):
        path = OUT/f"pairs-{guide}.u64"
        table = np.fromfile(path,dtype="<u8").reshape(SIZES[i],len(FIELDS))
        require(np.array_equal(2*table[:,0],family_totals[i]),"Family pair census "+guide)
        artifacts[path.name] = sha(path)
        totals[guide] = dict(zip(FIELDS, map(int,table.sum(axis=0))))
    require(all(totals["mafft"][k]==totals["profile"][k] for k in FIELDS[1:]),"Shared totals")
    degree = OUT/"pairs-degree.u32"
    d = np.fromfile(degree,dtype="<u4")
    require(len(d)==N and d.max()<526 and int(d.sum())==2*totals["profile"]["shared_single"], "Degree")
    artifacts[degree.name] = sha(degree)
    result = dict(status="complete_native_pair_structure_coverage", pins=pins, artifacts=artifacts,
                  fields=FIELDS, totals=totals, compiler=subprocess.check_output(["g++","--version"],text=True).splitlines()[0],
                  scientific_eligibility=False, scope="Native reciprocal pairs only, prior to confidence or tree screening. Counts include shared models. Small-family supplements remain separate.")
    write(OUT/"pairs.json", result)
    print(totals, flush=True)


if __name__ == "__main__":
    main()
