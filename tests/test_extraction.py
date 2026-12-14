"""Tests for the published-supplement parser.

These run against the real downloaded archive, so they are also a check that
the fetch step produced what the rest of the pipeline expects.
"""

from __future__ import annotations

import pytest

from sox17 import colony_yield, tables
from sox17.paths import DATA_RAW, SUPPLEMENT, load_config
from sox17.tail_boundaries import read_reference_cds, recover_boundaries

CFG = load_config()


@pytest.fixture(scope="module")
def workbook():
    if not SUPPLEMENT.is_file():
        pytest.fail("Supplement archive is missing. Run `make data` before pytest.")
    return tables.open_workbook(SUPPLEMENT)


def test_s6_has_the_published_number_of_rows(workbook):
    s6 = tables.extract_s6(workbook)
    assert len(s6) == CFG["expected"]["s6_colony_count_rows"]


def test_s6_colony_counts_are_non_negative_integers(workbook):
    s6 = tables.extract_s6(workbook)
    assert s6["colony_count"].dtype.kind == "i"
    assert (s6["colony_count"] >= 0).all()


def test_s1_recovers_the_cloning_primer_block(workbook):
    s1 = tables.extract_s1(workbook)
    cloning = s1[s1["section"] == "Primers for cloning"]
    assert len(cloning) > 50
    assert cloning["sequence"].str.fullmatch(r"[ACGT]+").all()


def test_s1_contains_the_deletion_panel_primers(workbook):
    """The constructs this study rebuilds must have their primers present.

    If any of these disappear, the boundary recovery in Phase 1 has no source
    and the project cannot proceed, so it is worth failing loudly here.
    """
    s1 = tables.extract_s1(workbook)
    names = set(s1["primer_name"])
    for required in (
        "mSox17-ΔC1-F",
        "mSox17-ΔC2-F",
        "mSox17-ΔC3-SalI-R",
        "mSox17-ΔN-AgeI-F",
        "mSox17-ΔTA-F",
        "mSox17-TAD-R",
    ):
        assert required in names, f"primer {required!r} not recovered from S1"


def test_matches_published_colony_counts_and_preliminary_comparison(workbook):
    s6 = tables.extract_s6(workbook)
    panel, assay_rows = colony_yield.select_figure_6c(
        s6, CFG["measurement_filters"], CFG["figure_6c_variants"]
    )
    assert assay_rows == 384
    assert len(panel) == 246
    assert panel["biological_replicate"].nunique() == 11
    assert panel["variant"].nunique() == 17
    assert panel["variant"].eq("SOX17FNV").sum() == 33

    normalized = colony_yield.normalize_colony_yield(panel, "SOX17FNV")
    assert normalized["n_technical_replicates"].sum() == len(panel)
    is_control = normalized["variant"].eq("SOX17FNV")
    assert normalized.loc[is_control, "normalized_yield_percent"].eq(100).all()
    matched = colony_yield.compare_delta_c1_c2(normalized)
    assert matched["biological_replicate"].tolist() == [9, 10]
    assert matched["delta_c1_yield_percent"].tolist() == pytest.approx([100 * 782 / 704, 100])
    assert matched["delta_c2_yield_percent"].tolist() == pytest.approx([100 * 180 / 704, 100 * 96 / 740])


def test_primer_boundaries_and_mini_sox_length(workbook):
    sources = CFG["sources"]
    cds = read_reference_cds(
        DATA_RAW / f"{sources['sox17_refseq_mrna']}.gb",
        DATA_RAW / f"{sources['sox17_uniprot']}.txt",
        CFG["tail_reference"]["protein_id"],
    )
    boundaries = recover_boundaries(cds, tables.extract_s1(workbook), 139).set_index("variant")
    assert boundaries.loc["SOX17FNV_ΔC1", "deleted_reference_residues"] == "322-357"
    assert boundaries.loc["SOX17FNV_ΔC2", "deleted_reference_residues"] == "358-393"
    assert boundaries.loc["SOX17FNV_ΔC3", "deleted_reference_residues"] == "394-419"
    assert boundaries.loc["SOX17FNV_ΔC1", "retained_tail_length_aa"] == 245
    assert boundaries.loc["miniSOX", "retained_protein_length_aa"] == 293
    assert boundaries.loc["miniSOX", "retained_tail_length_aa"] == 219
    assert boundaries["retained_tail_length_aa"].isna().sum() == 2
