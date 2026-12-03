"""Offline tests for AlphaFold DB v6 pLDDT, PAE, and 9C6B superposition audit."""

from __future__ import annotations

from pathlib import Path

from ppp2r2b_audit.alphafold import _extract_ca_positions, run_alphafold_audit
from ppp2r2b_audit.config import DEFAULT_CACHE_DIR
from ppp2r2b_audit.fetch import DataFetcher


def test_extract_ca_positions_copies_coordinates_by_value() -> None:
    """Regression test ensuring gemmi.Position objects remain valid after Structure GC."""
    ca = _extract_ca_positions(Path(DEFAULT_CACHE_DIR / "pdb/9C6B.cif"), chain_name="B")
    assert len(ca) >= 430
    # Coordinates must be non-zero real atomic coordinates after function return
    sample = ca[28]
    assert abs(sample.x) + abs(sample.y) + abs(sample.z) > 10.0


def test_alphafold_audit_offline_invariants() -> None:
    with DataFetcher(offline=True) as fetcher:
        af_res = run_alphafold_audit(fetcher)

    assert len(af_res.q00005_isoforms) == 7
    by_acc = {m.uniprot_accession: m for m in af_res.q00005_isoforms}

    # All 7 isoforms share an ultra-confident WD40 core superposing tightly onto 9C6B
    for m in af_res.q00005_isoforms:
        assert m.core_length_aa == 420
        assert m.core_plddt_mean > 92.0
        assert m.intra_core_pae_mean < 7.0
        assert 0.5 <= m.core_ca_rmsd_vs_9c6b <= 2.0
        assert m.pae_matrix_shape == (m.length_aa, m.length_aa)
        assert len(m.plddt_per_residue) == m.length_aa

    # Velcro-bearing Q00005-3 has the lowest inter-region PAE and sub-angstrom Velcro RMSD
    q3 = by_acc["Q00005-3"]
    assert q3.velcro_ca_rmsd_vs_9c6b is not None
    assert q3.velcro_ca_rmsd_vs_9c6b < 1.0
    assert q3.inter_nterm_core_pae_mean == min(
        m.inter_nterm_core_pae_mean for m in af_res.q00005_isoforms
    )

    # Canonical Bbeta1 (Q00005) and variant-2 family (Q00005-5) have disordered unanchored N-termini
    assert by_acc["Q00005"].nterm_plddt_mean < 45.0
    assert by_acc["Q00005"].inter_nterm_core_pae_mean > 22.0
    assert by_acc["Q00005-5"].nterm_plddt_mean < 45.0
    assert by_acc["Q00005-5"].inter_nterm_core_pae_mean > 22.0

    # P63151 paralog control reproduces experimental Velcro motif at <0.5 A RMSD
    assert af_res.b55a_reference.velcro_ca_rmsd_vs_9c6b is not None
    assert af_res.b55a_reference.velcro_ca_rmsd_vs_9c6b < 0.5
