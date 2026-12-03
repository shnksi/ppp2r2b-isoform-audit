"""Offline tests for gnomAD constraint, UniProt natural variants, and ClinVar audit."""

from __future__ import annotations

from ppp2r2b_audit.fetch import DataFetcher
from ppp2r2b_audit.isoforms import run_isoform_audit
from ppp2r2b_audit.structure import run_structure_audit
from ppp2r2b_audit.variants import run_variant_audit


def test_variant_audit_offline_invariants() -> None:
    with DataFetcher(offline=True) as fetcher:
        iso_res = run_isoform_audit(fetcher)
        st_res = run_structure_audit(
            fetcher,
            b55a_seq=iso_res.paralog_sequences["PPP2R2A"],
            b55b_seq=iso_res.canonical_sequence,
        )
        var_res = run_variant_audit(fetcher, st_res)

    # Strong LoF & missense constraint in gnomAD with neutral synonymous control
    gb = var_res.gnomad_ppp2r2b
    assert gb.pli > 0.99
    assert gb.oe_lof_upper_loeuf < 0.30
    assert gb.mis_z > 3.0
    assert abs(gb.syn_z) < 1.0

    # Paralog control PPP2R2A also strongly constrained
    assert var_res.gnomad_ppp2r2a_control.oe_lof_upper_loeuf < 0.35

    # UniProt disease annotation and natural variants
    assert var_res.uniprot_disease_acronym == "SCA12"
    uv_pos = {v.position_q00005 for v in var_res.uniprot_natural_variants}
    assert uv_pos == {36, 138}

    # ClinVar honest negative finding: zero single-gene Pathogenic/LP coding variants
    assert var_res.clinvar_total_count == 138
    assert len(var_res.clinvar_records) == 138
    assert var_res.clinvar_single_gene_pathogenic_count == 0
    assert var_res.clinvar_multigene_cnv_pathogenic_count == 12
    assert var_res.clinvar_coding_nm181675_total == 85
    assert sum(var_res.clinvar_coding_by_zone.values()) == var_res.clinvar_coding_nm181675_total
