#!/usr/bin/env python3
"""Create one verified RepeatMasker library from de-novo and Dfam consensus."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile


def sha256(path: Path) -> str:
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            hasher.update(block)
    return hasher.hexdigest()


def copy_fasta(source: Path, destination, prefix: str) -> int:
    records = 0
    with source.open() as handle:
        for line in handle:
            if line.startswith(">"):
                records += 1
                destination.write(">" + prefix + line[1:])
            else:
                destination.write(line)
    if records == 0:
        raise ValueError(f"empty FASTA library: {source}")
    return records


def build_library(de_novo: dict, dfam_fasta: Path, dfam_sha256: str, output: Path, receipt: Path) -> dict:
    """Build a Dfam-only library when discovery explicitly found no families."""
    if output.exists() or receipt.exists():
        raise FileExistsError("refusing to overwrite a combined library or receipt")
    status = de_novo.get("status")
    if status == "completed":
        library = Path(de_novo.get("classified_library", ""))
        if not library.is_file() or sha256(library) != de_novo.get("classified_library_sha256"):
            raise ValueError("RepeatModeler classified-library checksum mismatch")
        de_novo_records = None
    elif status == "completed_no_families":
        if de_novo.get("classified_library") is not None:
            raise ValueError("no-family RepeatModeler receipt unexpectedly names a library")
        library = None
        de_novo_records = 0
    else:
        raise ValueError("RepeatModeler receipt is neither a completed library nor a verified no-family outcome")
    if not dfam_fasta.is_file() or sha256(dfam_fasta) != dfam_sha256:
        raise ValueError("Dfam consensus checksum mismatch")
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(output.suffix + ".tmp")
    with temporary.open("w") as handle:
        if library is not None:
            de_novo_records = copy_fasta(library, handle, "RM2__")
        dfam_records = copy_fasta(dfam_fasta, handle, "DFAM40__")
    os.replace(temporary, output)
    result = {
        "schema_version": 1,
        "status": "completed_verified_repeatmasker_library",
        "taxon_id": de_novo["taxon_id"],
        "repeatmodeler_status": status,
        "repeatmodeler_library": str(library) if library is not None else None,
        "repeatmodeler_library_sha256": de_novo.get("classified_library_sha256") if library is not None else None,
        "repeatmodeler_records": de_novo_records,
        "dfam_consensus": str(dfam_fasta),
        "dfam_consensus_sha256": dfam_sha256,
        "dfam_records": dfam_records,
        "combined_library": str(output),
        "combined_library_sha256": sha256(output),
        "combined_library_bytes": output.stat().st_size,
        "scope": ("Custom RepeatMasker search library only. A completed_no_families discovery "
                  "outcome emits a Dfam-only library and retains its explicit provenance; no repeat-instance "
                  "annotation or biological inference is made here."),
    }
    receipt.parent.mkdir(parents=True, exist_ok=True)
    receipt.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


def self_test() -> None:
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        dfam = root / "dfam.fasta"
        dfam.write_text(">dfam\\nACGT\\n")
        result = build_library(
            {"status": "completed_no_families", "taxon_id": "T0", "classified_library": None},
            dfam, sha256(dfam), root / "combined.fasta", root / "receipt.json")
        assert result["repeatmodeler_status"] == "completed_no_families"
        assert result["repeatmodeler_records"] == 0 and result["dfam_records"] == 1
        assert (root / "combined.fasta").read_text() == ">DFAM40__dfam\\nACGT\\n"
        de_novo = root / "repeatmodeler.fasta"
        de_novo.write_text(">repeatmodeler\\nTGCA\\n")
        regular = build_library(
            {"status": "completed", "taxon_id": "T1", "classified_library": str(de_novo),
             "classified_library_sha256": sha256(de_novo)},
            dfam, sha256(dfam), root / "combined-regular.fasta", root / "regular-receipt.json")
        assert regular["repeatmodeler_records"] == 1 and regular["dfam_records"] == 1


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeatmodeler-receipt", type=Path, required=True)
    parser.add_argument("--dfam-fasta", type=Path, required=True)
    parser.add_argument("--dfam-sha256", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        print("passed_repeatmasker_library_no_family_control")
        return
    de_novo = json.loads(args.repeatmodeler_receipt.read_text())
    build_library(de_novo, args.dfam_fasta, args.dfam_sha256, args.output, args.receipt)


if __name__ == "__main__":
    main()
