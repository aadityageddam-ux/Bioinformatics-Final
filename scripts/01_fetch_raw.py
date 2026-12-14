#!/usr/bin/env python3
"""Ensure input files exist and record the actual downloads separately."""

from __future__ import annotations

import sys

from sox17 import fetch
from sox17.paths import DATA_RAW, LOCAL_MANIFEST, MANIFEST, SUPPLEMENT, ensure_dirs, load_config


def main() -> int:
    ensure_dirs()
    sources = load_config()["sources"]
    refseq = (sources["sox17_refseq_mrna"], sources["sox2_refseq_mrna"])
    uniprot = (sources["sox17_uniprot"], sources["sox2_uniprot"])
    supplement_sha256 = sources["hu2023_supplement_sha256"]
    filenames = {
        *(f"{accession}.gb" for accession in refseq),
        *(f"{accession}.txt" for accession in uniprot),
        SUPPLEMENT.name,
    }
    if fetch.cache_matches(filenames, DATA_RAW, LOCAL_MANIFEST):
        print("Verified cached raw inputs against the local manifest.")
    else:
        rows: list[list[str]] = []
        for accession in refseq:
            print(f"RefSeq   {accession}", flush=True)
            fetch.fetch_refseq(accession, rows)
        for accession in uniprot:
            print(f"UniProt  {accession}", flush=True)
            fetch.fetch_uniprot(accession, rows)
        print(f"PubMed Central {sources['hu2023_pmcid']} supplementary archive", flush=True)
        fetch.fetch_supplementary(sources["hu2023_supplement_url"], supplement_sha256, rows)
        fetch.write_manifest(rows)
        print(f"Wrote {LOCAL_MANIFEST} with {len(rows)} files.")

    observed = fetch.read_manifest(LOCAL_MANIFEST)
    if observed[SUPPLEMENT.name]["sha256"] != supplement_sha256:
        print(f"SHA-256 mismatch for cached {SUPPLEMENT.name}. Remove it and rerun.", file=sys.stderr)
        return 1
    reference = {name: row["sha256"] for name, row in fetch.read_manifest(MANIFEST).items()}
    reference[SUPPLEMENT.name] = supplement_sha256
    changed = [
        name for name in sorted(filenames)
        if reference.get(name) != observed[name]["sha256"]
    ]
    if changed:
        print(
            "Warning: differs from the original input manifest: " + ", ".join(changed),
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
