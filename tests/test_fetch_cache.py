"""Check that a cached manifest cannot hide a missing or modified input."""

import pytest

from sox17 import fetch


@pytest.mark.parametrize("alteration", ["missing", "same_size_change"])
def test_cache_requires_original_bytes(tmp_path, alteration):
    raw = tmp_path / "input"
    raw.write_bytes(b"original")
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text(
        "\t".join(fetch.MANIFEST_HEADER)
        + f"\ninput\t{fetch.sha256_of(raw)}\t8\thttps://example.org/input\t2026-12-14\n",
        encoding="utf-8",
    )
    assert fetch.cache_matches({"input"}, tmp_path, manifest)
    if alteration == "missing":
        raw.unlink()
    else:
        raw.write_bytes(b"modified")
    assert not fetch.cache_matches({"input"}, tmp_path, manifest)
