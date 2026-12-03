"""Offline tests for RCSB PDB inventory and gemmi 3D PP2A-B55 holoenzyme contact audit."""

from __future__ import annotations

from ppp2r2b_audit.fetch import DataFetcher
from ppp2r2b_audit.isoforms import run_isoform_audit
from ppp2r2b_audit.structure import align_b55a_to_b55b, run_structure_audit


def test_structure_audit_offline_invariants() -> None:
    with DataFetcher(offline=True) as fetcher:
        iso_res = run_isoform_audit(fetcher)
        st_res = run_structure_audit(
            fetcher,
            b55a_seq=iso_res.paralog_sequences["PPP2R2A"],
            b55b_seq=iso_res.canonical_sequence,
        )

    # Explicit negative finding: zero experimental structures of PPP2R2B/C/D
    assert st_res.paralog_pdb_counts["PPP2R2B"] == 0
    assert st_res.paralog_pdb_counts["PPP2R2C"] == 0
    assert st_res.paralog_pdb_counts["PPP2R2D"] == 0
    assert st_res.paralog_pdb_counts["PPP2R2A"] == 10
    assert st_res.q00005_seqsearch_90_count == 0
    assert st_res.q00005_seqsearch_80_count == 10

    # Gapless 1-to-1 alignment over entire 420-aa invariant WD40 core (offset -4)
    aln, full_id = align_b55a_to_b55b(
        iso_res.paralog_sequences["PPP2R2A"],
        iso_res.canonical_sequence,
    )
    assert full_id == st_res.full_length_identity_pct
    for pos_a in range(28, 448):
        assert aln[pos_a].b55b_pos == pos_a - 4

    # Zero alternative N-terminal contacts in ALL analyzed holoenzymes
    assert len(st_res.holoenzyme_audits) == 5
    for aud in st_res.holoenzyme_audits:
        assert aud.contacts_in_alt_nterm_count == 0
        assert len(aud.contacts_a_b55a) >= 35
        assert len(aud.velcro_core_contacts_b55a) >= 20

    # X-ray 3DW8 lacks PPP2CA C-tail (<=293), Cryo-EM structures resolve it (309)
    by_key = {f"{a.pdb_id}:{a.chain_b}": a for a in st_res.holoenzyme_audits}
    assert not by_key["3DW8:B"].pp2a_c_tail_resolved
    assert len(by_key["3DW8:B"].contacts_c_b55a) == 2
    assert by_key["9C6B:B"].pp2a_c_tail_resolved
    assert len(by_key["9C6B:B"].contacts_c_b55a) >= 20

    # Substrate (p107) and inhibitor (FAM122A) contact pockets are 100% conserved
    assert by_key["9C6B:B"].contacts_d_identity_pct == 100.0
    assert by_key["8SO0:B"].contacts_d_identity_pct == 100.0
    assert len(st_res.union_contacts_d_b55a) == 28

    # N-terminal 3D separation in 9C6B exceeds 15 A from every intermolecular partner
    nterm_only = [row for row in st_res.nterm_distance_profile if row.in_alt_nterm_zone]
    assert len(nterm_only) == 20  # observed B55a residues 8..27
    assert min(row.min_dist_pp2a_a for row in nterm_only) > 24.0
    assert min(row.min_dist_pp2a_c for row in nterm_only) > 20.0
    assert min(row.min_dist_p107_d for row in nterm_only) > 15.0
    # Velcro motif (12..19) packs tightly (<4.0 A) against WD40 Blade-7 core
    velcro_rows = [row for row in nterm_only if row.in_velcro_motif]
    assert len(velcro_rows) == 8
    assert max(row.min_dist_core_ge35 for row in velcro_rows) < 4.0
