"""Map the published deletion panel to one-based mouse SOX17 reference coordinates."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

MIN_INTERNAL_ARM = 9
MIN_TERMINAL_ARM = 12
STOP_CODONS = {"TAA", "TAG", "TGA"}
CLONING_BLOCK = "For cloning of SOX variants into the pHAGE2 backbone"


def read_reference_cds(genbank: Path, uniprot: Path, protein_id: str) -> str:
    """Check that the RefSeq coding region and independent UniProt protein agree."""
    record = SeqIO.read(genbank, "genbank")
    feature, = (
        feature
        for feature in record.features
        if feature.type == "CDS" and feature.qualifiers.get("protein_id") == [protein_id]
    )
    cds = feature.extract(record.seq)
    refseq_protein = feature.qualifiers["translation"][0]
    uniprot_protein = str(SeqIO.read(uniprot, "swiss").seq)
    if str(cds.translate(cds=True)) != refseq_protein or refseq_protein != uniprot_protein:
        raise ValueError("The CDS translation, RefSeq protein, and UniProt sequence disagree.")
    return str(cds)


def unique_offset(sequence: str, segment: str) -> int | None:
    start = sequence.find(segment)
    if start < 0 or sequence.find(segment, start + 1) >= 0:
        return None
    return start


def recover_internal(cds: str, primer: str) -> tuple[int, int]:
    """Recover a deletion from unique primer arms joined at codon boundaries."""
    candidates = set()
    for split in range(MIN_INTERNAL_ARM, len(primer) - MIN_INTERNAL_ARM + 1):
        left = unique_offset(cds, primer[:split])
        right = unique_offset(cds, primer[split:])
        if left is None or right is None:
            continue
        end_left = left + split
        if end_left < right and end_left % 3 == right % 3 == 0:
            candidates.add((end_left // 3 + 1, right // 3))
    if len(candidates) != 1:
        raise ValueError(f"Expected one in-frame primer junction, found {sorted(candidates)}.")
    return candidates.pop()


def recover_stop(cds: str, primer: str, reference_length: int) -> tuple[int, int]:
    """Recover the first deleted residue from the stop in a sense-oriented primer."""
    candidates = set()
    for split in range(MIN_TERMINAL_ARM, len(primer) - 2):
        start = unique_offset(cds, primer[:split])
        if start is None or primer[split:split + 3] not in STOP_CODONS:
            continue
        end = start + split
        if end % 3 == 0 and end < 3 * reference_length:
            candidates.add((end // 3 + 1, reference_length))
    if len(candidates) != 1:
        raise ValueError(f"Expected one truncation stop, found {sorted(candidates)}.")
    return candidates.pop()


def recover_new_start(cds: str, primer: str) -> tuple[int, int]:
    """Locate the new start codon followed by an exact anchored RefSeq match."""
    candidates = set()
    for split in range(3, len(primer) - MIN_TERMINAL_ARM + 1):
        start = unique_offset(cds, primer[split:])
        if start is None or primer[split - 3:split] != "ATG":
            continue
        if start % 3 == 0 and start > 3:
            # The engineered start occupies the codon immediately before the match.
            candidates.add((1, start // 3 - 1))
    if len(candidates) != 1:
        raise ValueError(f"Expected one truncation start, found {sorted(candidates)}.")
    return candidates.pop()


def recover_boundaries(cds: str, primers: pd.DataFrame, tail_start: int) -> pd.DataFrame:
    """Report boundary evidence for all constructs, distinguishing direct and inferred maps."""
    block = primers.loc[primers["block"].eq(CLONING_BLOCK)].set_index("primer_name")["sequence"]
    reference_length = len(cds) // 3 - 1
    internal_names = ("ΔC1", "ΔC2", "Δcentral", "Δcentral*")
    deletions = {}
    for name in internal_names:
        forward = recover_internal(cds, block[f"mSox17-{name}-F"])
        reverse = recover_internal(cds, str(Seq(block[f"mSox17-{name}-R"]).reverse_complement()))
        if forward != reverse:
            raise ValueError(f"The two {name} primers imply different junctions.")
        deletions[name] = forward

    stop_names = {"ΔC": "mSox17-ΔC-R", "ΔC3": "mSox17-ΔC3-SalI-R", "ΔTAD": "mSox17-TAD-R"}
    for name, primer_name in stop_names.items():
        primer = str(Seq(block[primer_name]).reverse_complement())
        deletions[name] = recover_stop(cds, primer, reference_length)
    n_terminal = recover_new_start(cds, block["mSox17-ΔN-AgeI-F"])

    c, c1, c2, c3 = (deletions[name] for name in ("ΔC", "ΔC1", "ΔC2", "ΔC3"))
    c2_addback = (c[0], c2[0] - 1)
    records = [
        ("SOX17FNV", (), "full_length_reference", "The full-length control has no deletion."),
        ("SOX17FNV_ΔC", (c,), "primer_mapped", stop_names["ΔC"]),
        ("SOX17FNV_ΔC+C2", (c2_addback, c3), "inferred_from_schematic", "Figure 6C shows C2 added to ΔC."),
        ("SOX17FNV_ΔC+C2+C3", (c2_addback,), "inferred_from_schematic", "Figure 6C shows C2 and C3 added to ΔC."),
        ("SOX17FNV_ΔCentral*", (deletions["Δcentral*"],), "primer_mapped", "mSox17-Δcentral*-F and -R"),
        ("SOX17FNV_ΔCentral", (deletions["Δcentral"],), "primer_mapped", "mSox17-Δcentral-F and -R"),
        ("SOX17FNV_ΔC1ΔC2ΔC3", (c1, c2, c3), "inferred_from_schematic", "Figure 6C shows the three mapped deletions combined."),
        ("SOX17FNV_ΔN", (n_terminal,), "primer_mapped", "mSox17-ΔN-AgeI-F places a new start at reference position 65."),
        ("miniSOX", (n_terminal, c1, c3), "inferred_from_schematic", "The article defines miniSOX as ΔNΔC1ΔC3 and Figure 6D reports 293 aa."),
        ("SOX17FNV_ΔC1ΔC3", (c1, c3), "inferred_from_schematic", "Figure 6C shows the two mapped deletions combined."),
        ("SOX17FNV_ΔC1ΔC2", (c1, c2), "inferred_from_schematic", "Figure 6C shows the two mapped deletions combined."),
        ("SOX17FNV_ΔC1", (c1,), "primer_mapped", "mSox17-ΔC1-F and -R"),
        ("SOX17FNV_ΔTA", None, "unresolved", "The S1 ΔTA primers did not give a unique in-frame junction on the mouse reference."),
        ("SOX17FNV_ΔC2", (c2,), "primer_mapped", "mSox17-ΔC2-F and -R"),
        ("SOX17FNV_ΔC3", (c3,), "primer_mapped", stop_names["ΔC3"]),
        ("SOX17FNV_ΔC3*", None, "unresolved", "S1 lists the plasmid but no corresponding stop primer was identified."),
        ("SOX17FNV_ΔTAD", (deletions["ΔTAD"],), "primer_mapped", stop_names["ΔTAD"]),
    ]
    tail_positions = set(range(tail_start, reference_length + 1))
    rows = []
    for variant, ranges, evidence, note in records:
        removed = {position for first, last in (ranges or ()) for position in range(first, last + 1)}
        rows.append(
            {
                "variant": variant,
                "deleted_reference_residues": "; ".join(f"{first}-{last}" for first, last in (ranges or ())),
                "retained_tail_length_aa": len(tail_positions - removed) if ranges is not None else None,
                "retained_protein_length_aa": reference_length - len(removed) if ranges is not None else None,
                "n_terminus_deleted": variant in {"SOX17FNV_ΔN", "miniSOX"},
                "boundary_evidence": evidence,
                "source_note": note,
            }
        )
    frame = pd.DataFrame(rows)
    lengths = ["retained_tail_length_aa", "retained_protein_length_aa"]
    frame[lengths] = frame[lengths].astype("Int64")
    return frame
