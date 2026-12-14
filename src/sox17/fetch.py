"""Retrieve every raw input from its public source, and record what was got.

The checked-in manifest records the original inputs. Each fresh retrieval
gets its own local manifest so researchers can compare upstream files against
the original record and the workflow can verify its cached files.

Sources
    NCBI E-utilities   reference mRNA and protein (RefSeq)
    UniProt REST       curated domain boundaries, in flat-file format
    PubMed Central     versioned publisher supplement for Hu et al. (2023)
"""

from __future__ import annotations

import csv
import hashlib
import ssl
import time
from datetime import datetime, timezone
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlencode
from urllib.request import urlopen

from .paths import DATA_RAW, LOCAL_MANIFEST, SUPPLEMENT

# NCBI asks automated clients to identify the tool making the request. No
# contact address is sent: it is not needed for this volume of requests and
# would publish a personal detail to a third party.
NCBI_TOOL = "sox17-tail-analysis"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
UNIPROT = "https://rest.uniprot.org/uniprotkb/{acc}.txt"
TIMEOUT = 120
MANIFEST_HEADER = ["filename", "sha256", "bytes", "source_url", "retrieved_utc"]


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _record(filename: str, path: Path, url: str, rows: list[list[str]]) -> None:
    rows.append(
        [
            filename,
            sha256_of(path),
            str(path.stat().st_size),
            url,
            datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        ]
    )


def _download(
    url: str,
    dest: Path,
    params: dict[str, str] | None = None,
    *,
    expected_sha256: str | None = None,
) -> str:
    """Download to a temporary file using the operating system's trusted CAs."""
    if params:
        url = f"{url}?{urlencode(params)}"
    temporary = None
    try:
        with urlopen(url, timeout=TIMEOUT, context=ssl.create_default_context()) as response:
            with NamedTemporaryFile(dir=dest.parent, delete=False) as handle:
                temporary = Path(handle.name)
                for chunk in iter(lambda: response.read(1 << 16), b""):
                    handle.write(chunk)
            length = response.headers.get("Content-Length")
            if length is not None and temporary.stat().st_size != int(length):
                raise OSError(f"Incomplete download of {dest.name}")
            if expected_sha256 is not None and sha256_of(temporary) != expected_sha256:
                raise ValueError(f"SHA-256 mismatch for {dest.name}")
            temporary.replace(dest)
            return response.geturl()
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def fetch_refseq(accession: str, rows: list[list[str]]) -> Path:
    """Fetch a RefSeq nucleotide record in GenBank flat-file format.

    GenBank rather than FASTA, because the flat file carries the CDS feature
    and its conceptual translation. That lets a later step take the coding
    sequence and the protein from one record and check they agree, instead of
    fetching two files and trusting that they correspond.
    """
    dest = DATA_RAW / f"{accession}.gb"
    params = {
        "db": "nuccore",
        "id": accession,
        "rettype": "gb",
        "retmode": "text",
        "tool": NCBI_TOOL,
    }
    url = _download(EUTILS, dest, params=params)
    _record(dest.name, dest, url, rows)
    time.sleep(0.4)  # stay under the NCBI rate limit for unauthenticated use
    return dest


def fetch_uniprot(accession: str, rows: list[list[str]]) -> Path:
    """Fetch a UniProt record as a flat file.

    Flat-file rather than FASTA or JSON, because the FT (feature table) lines
    carry the curated domain boundaries. The HMG-box range from this file is
    the independent annotation used to check boundaries derived from primers.
    """
    dest = DATA_RAW / f"{accession}.txt"
    url = _download(UNIPROT.format(acc=accession), dest)
    _record(dest.name, dest, url, rows)
    return dest


def fetch_supplementary(url: str, expected_sha256: str, rows: list[list[str]]) -> Path:
    """Fetch and verify the publisher's versioned supplement archive."""
    url = _download(url, SUPPLEMENT, expected_sha256=expected_sha256)
    _record(SUPPLEMENT.name, SUPPLEMENT, url, rows)
    return SUPPLEMENT


def read_manifest(path: Path) -> dict[str, dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return {row["filename"]: row for row in csv.DictReader(handle, delimiter="\t")}


def cache_matches(files: set[str], raw_dir: Path, manifest: Path) -> bool:
    if not manifest.is_file():
        return False
    try:
        rows = read_manifest(manifest)
        return rows.keys() == files and all(
            (raw_dir / name).stat().st_size == int(row["bytes"])
            and sha256_of(raw_dir / name) == row["sha256"]
            for name, row in rows.items()
        )
    except (FileNotFoundError, KeyError, ValueError):
        return False


def write_manifest(rows: list[list[str]]) -> None:
    lines = ["\t".join(MANIFEST_HEADER)]
    lines += ["\t".join(row) for row in sorted(rows)]
    LOCAL_MANIFEST.write_text("\n".join(lines) + "\n", encoding="utf-8")
