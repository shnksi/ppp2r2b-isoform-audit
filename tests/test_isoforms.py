"""Offline unit and empirical invariant tests for PPP2R2B isoform & Ensembl audit."""

from __future__ import annotations

from pathlib import Path

import pytest

from ppp2r2b_audit.fetch import DataFetcher
from ppp2r2b_audit.isoforms import (
    INVARIANT_CORE_ANCHOR,
    VELCRO_MOTIF,
    longest_common_suffix,
    parse_fasta_sequence,
    run_isoform_audit,
)


def test_longest_common_suffix_basic() -> None:
    assert longest_common_suffix(["AAAADIIST", "BBADIIST", "ADIIST"]) == "ADIIST"
    assert longest_common_suffix(["ABC", "XYZ"]) == ""
    assert longest_common_suffix([]) == ""


def test_parse_fasta_sequence() -> None:
    raw = ">sp|Q00005-1|2ABB_HUMAN\nMEEDIDTRK\nINNSFLRDH\n"
    assert parse_fasta_sequence(raw) == "MEEDIDTRKINNSFLRDH"


def test_offline_fetcher_refuses_uncached_file(tmp_path: Path) -> None:
    with (
        DataFetcher(cache_dir=tmp_path / "empty_cache", offline=True) as fetcher,
        pytest.raises(FileNotFoundError),
    ):
        fetcher.fetch_text("missing.txt", "https://example.org/missing.txt")


def test_isoform_audit_offline_invariants() -> None:
    with DataFetcher(offline=True) as fetcher:
        res = run_isoform_audit(fetcher)

    assert res.gene_symbol == "PPP2R2B"
    assert res.ensembl_gene_id == "ENSG00000156475"
    assert len(res.isoforms) == 7
    assert res.invariant_core_length == 420
    assert res.canonical_core_start_1based == 24
    assert res.invariant_core_sequence.startswith(INVARIANT_CORE_ANCHOR)
    assert len(res.ensembl_transcripts) == 37
    assert len(res.wd_repeats) == 7

    by_id = {iso.isoform_id: iso for iso in res.isoforms}
    # Every isoform must end with the exact 420-aa invariant WD40 core
    for iso in res.isoforms:
        assert iso.sequence.endswith(res.invariant_core_sequence)
        assert iso.nterm_length_aa + iso.core_length_aa == iso.length_aa

    # Only Q00005-3 retains the WCFSQVKG Blade-7 Velcro motif
    velcro_isos = [iso.isoform_id for iso in res.isoforms if iso.retains_velcro_motif]
    assert velcro_isos == ["Q00005-3"]
    assert VELCRO_MOTIF in by_id["Q00005-3"].sequence

    # Variant-2 transcript ENST00000394414.6 / NM_181674.3 maps to Q00005-5 (509 aa)
    assert "ENST00000394414.6" in by_id["Q00005-5"].matched_ensembl_transcripts
    assert "NM_181674.3" in by_id["Q00005-5"].matched_refseq_ids
    assert by_id["Q00005-5"].length_aa == 509

    # Q00005-6 uniquely replaces the canonical TE junction (E23 -> K12)
    assert not by_id["Q00005-6"].retains_canonical_te_junction
    assert all(
        iso.retains_canonical_te_junction for iso in res.isoforms if iso.isoform_id != "Q00005-6"
    )
    # Q00005-7 carries the poly-Ser tract and has no current GRCh38 Ensembl match
    assert by_id["Q00005-7"].has_poly_ser_tract
    assert by_id["Q00005-7"].matched_ensembl_transcripts == ()
