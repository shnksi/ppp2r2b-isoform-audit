"""End-to-end reproducible analysis pipeline orchestrating fetches, tables, and figures."""

from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

from ppp2r2b_audit.alphafold import AlphaFoldAuditResult, run_alphafold_audit
from ppp2r2b_audit.config import DEFAULT_CACHE_DIR, DEFAULT_RESULTS_DIR
from ppp2r2b_audit.fetch import DataFetcher
from ppp2r2b_audit.isoforms import IsoformAuditResult, run_isoform_audit
from ppp2r2b_audit.plotting import (
    plot_genetic_constraint_and_clinvar,
    plot_holoenzyme_interface_conservation,
    plot_isoform_architecture_and_alphafold,
)
from ppp2r2b_audit.structure import StructureAuditResult, run_structure_audit
from ppp2r2b_audit.variants import VariantAuditResult, run_variant_audit


def _write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _format_ranges(ranges: tuple[tuple[int, int], ...]) -> str:
    return "; ".join(f"{s}-{e}" if s != e else str(s) for s, e in ranges)


def export_tables_and_summary(
    iso_res: IsoformAuditResult,
    struct_res: StructureAuditResult,
    af_res: AlphaFoldAuditResult,
    var_res: VariantAuditResult,
    results_dir: Path,
) -> dict[str, Any]:
    """Write machine-readable TSV tables and consolidated JSON summary."""
    results_dir.mkdir(parents=True, exist_ok=True)

    # 1. UniProtKB Q00005 curated isoforms table
    _write_tsv(
        results_dir / "isoforms_catalog.tsv",
        [
            "isoform_id",
            "isoform_name",
            "synonyms",
            "length_aa",
            "nterm_length_aa",
            "core_start_1based",
            "core_length_aa",
            "divergence_class",
            "canonical_replaced_range",
            "retains_velcro_motif",
            "velcro_start_1based",
            "retains_canonical_te_junction",
            "has_poly_ser_tract",
            "matched_ensembl_transcripts",
            "matched_refseq_ids",
            "nterm_sequence",
        ],
        [
            {
                "isoform_id": iso.isoform_id,
                "isoform_name": iso.isoform_name,
                "synonyms": ";".join(iso.synonyms),
                "length_aa": iso.length_aa,
                "nterm_length_aa": iso.nterm_length_aa,
                "core_start_1based": iso.core_start_1based,
                "core_length_aa": iso.core_length_aa,
                "divergence_class": iso.divergence_class,
                "canonical_replaced_range": iso.canonical_replaced_range,
                "retains_velcro_motif": iso.retains_velcro_motif,
                "velcro_start_1based": iso.velcro_start_1based or "",
                "retains_canonical_te_junction": iso.retains_canonical_te_junction,
                "has_poly_ser_tract": iso.has_poly_ser_tract,
                "matched_ensembl_transcripts": ";".join(iso.matched_ensembl_transcripts),
                "matched_refseq_ids": ";".join(iso.matched_refseq_ids),
                "nterm_sequence": iso.nterm_sequence,
            }
            for iso in iso_res.isoforms
        ],
    )

    # 2. Ensembl ENSG00000156475 transcripts table
    _write_tsv(
        results_dir / "ensembl_transcripts.tsv",
        [
            "transcript_id",
            "version",
            "biotype",
            "is_canonical",
            "transcript_length_bp",
            "exon_count",
            "genomic_start",
            "genomic_end",
            "first_exon_start",
            "first_exon_end",
            "ensp_id",
            "protein_length_aa",
            "matched_uniprot_isoform",
            "refseq_ids",
        ],
        [
            {
                "transcript_id": tx.transcript_id,
                "version": tx.version,
                "biotype": tx.biotype,
                "is_canonical": tx.is_canonical,
                "transcript_length_bp": tx.transcript_length_bp,
                "exon_count": tx.exon_count,
                "genomic_start": tx.genomic_start,
                "genomic_end": tx.genomic_end,
                "first_exon_start": tx.first_exon_start,
                "first_exon_end": tx.first_exon_end,
                "ensp_id": tx.ensp_id or "",
                "protein_length_aa": tx.protein_length_aa or "",
                "matched_uniprot_isoform": tx.matched_uniprot_isoform or "",
                "refseq_ids": ";".join(tx.refseq_ids),
            }
            for tx in iso_res.ensembl_transcripts
        ],
    )

    # 3. Paralog pairwise comparison table
    _write_tsv(
        results_dir / "b55_paralog_identity.tsv",
        [
            "gene_a",
            "uniprot_a",
            "len_a",
            "gene_b",
            "uniprot_b",
            "len_b",
            "identity_pct",
            "core_identity_pct",
            "retains_velcro_a",
            "retains_velcro_b",
        ],
        [asdict(pc) for pc in iso_res.paralog_comparisons],
    )

    # 4. RCSB PDB B55 family catalog
    _write_tsv(
        results_dir / "pdb_catalog.tsv",
        [
            "pdb_id",
            "resolution_angstrom",
            "method",
            "release_date",
            "year",
            "journal",
            "pubmed_id",
            "partner_uniprot_ids",
            "title",
        ],
        [
            {
                "pdb_id": e.pdb_id,
                "resolution_angstrom": e.resolution_angstrom or "",
                "method": e.method,
                "release_date": e.release_date,
                "year": e.year or "",
                "journal": e.journal,
                "pubmed_id": e.pubmed_id or "",
                "partner_uniprot_ids": ";".join(e.partner_uniprot_ids),
                "title": e.title,
            }
            for e in struct_res.pdb_catalog
        ],
    )

    # 5. Per-structure 3D holoenzyme interface contacts & disorder audit
    _write_tsv(
        results_dir / "holoenzyme_interfaces.tsv",
        [
            "pdb_id",
            "assembly_label",
            "chain_a",
            "chain_b",
            "chain_c",
            "chain_d",
            "partner_d_label",
            "b55a_observed_count",
            "b55a_full_length",
            "b55a_missing_ranges",
            "pp2a_c_max_observed_res",
            "pp2a_c_tail_resolved",
            "n_contacts_a",
            "contacts_a_identical",
            "contacts_a_identity_pct",
            "n_contacts_c",
            "contacts_c_identical",
            "contacts_c_identity_pct",
            "n_contacts_d",
            "contacts_d_identical",
            "contacts_d_identity_pct",
            "contacts_in_alt_nterm_count",
            "n_velcro_core_contacts",
        ],
        [
            {
                "pdb_id": a.pdb_id,
                "assembly_label": a.assembly_label,
                "chain_a": a.chain_a,
                "chain_b": a.chain_b,
                "chain_c": a.chain_c,
                "chain_d": a.chain_d or "",
                "partner_d_label": a.partner_d_label,
                "b55a_observed_count": a.b55a_observed_count,
                "b55a_full_length": a.b55a_full_length,
                "b55a_missing_ranges": _format_ranges(a.b55a_missing_ranges),
                "pp2a_c_max_observed_res": a.pp2a_c_max_observed_res,
                "pp2a_c_tail_resolved": a.pp2a_c_tail_resolved,
                "n_contacts_a": len(a.contacts_a_b55a),
                "contacts_a_identical": a.contacts_a_identical,
                "contacts_a_identity_pct": a.contacts_a_identity_pct,
                "n_contacts_c": len(a.contacts_c_b55a),
                "contacts_c_identical": a.contacts_c_identical,
                "contacts_c_identity_pct": a.contacts_c_identity_pct,
                "n_contacts_d": len(a.contacts_d_b55a),
                "contacts_d_identical": a.contacts_d_identical,
                "contacts_d_identity_pct": (
                    a.contacts_d_identity_pct if a.contacts_d_identity_pct is not None else ""
                ),
                "contacts_in_alt_nterm_count": a.contacts_in_alt_nterm_count,
                "n_velcro_core_contacts": len(a.velcro_core_contacts_b55a),
            }
            for a in struct_res.holoenzyme_audits
        ],
    )

    # 6. Zone-stratified B55a vs B55b conservation table
    _write_tsv(
        results_dir / "interface_zone_conservation.tsv",
        [
            "zone_name",
            "b55a_residue_count",
            "aligned_pair_count",
            "identical_count",
            "identity_pct",
            "overlap_with_alt_nterm",
            "notes",
        ],
        [asdict(z) for z in struct_res.zone_conservation],
    )

    # 7. B55a vs B55b interface substitution table
    _write_tsv(
        results_dir / "interface_substitutions.tsv",
        ["b55a_pos", "b55a_aa", "b55b_pos", "b55b_aa", "interfaces"],
        [
            {
                "b55a_pos": m.b55a_pos,
                "b55a_aa": m.b55a_aa,
                "b55b_pos": m.b55b_pos,
                "b55b_aa": m.b55b_aa,
                "interfaces": "; ".join(m.interfaces),
            }
            for m in struct_res.interface_mismatches
        ],
    )

    # 8. N-terminal 3D distance profile (9C6B)
    _write_tsv(
        results_dir / "nterm_distance_profile.tsv",
        [
            "b55a_pos",
            "b55a_aa",
            "b55b_pos",
            "b55b_aa",
            "b_factor_9c6b",
            "b_factor_3dw8",
            "min_dist_core_ge35",
            "min_dist_pp2a_a",
            "min_dist_pp2a_c",
            "min_dist_p107_d",
            "in_velcro_motif",
            "in_alt_nterm_zone",
        ],
        [
            {
                **asdict(r),
                "b55b_pos": r.b55b_pos if r.b55b_pos is not None else "",
                "b55b_aa": r.b55b_aa if r.b55b_aa is not None else "",
                "b_factor_3dw8": r.b_factor_3dw8 if r.b_factor_3dw8 is not None else "",
            }
            for r in struct_res.nterm_distance_profile
        ],
    )

    # 9. AlphaFold DB v6 isoform pLDDT & PAE summary table
    af_all = [*af_res.q00005_isoforms, af_res.b55a_reference]
    _write_tsv(
        results_dir / "alphafold_isoform_metrics.tsv",
        [
            "uniprot_accession",
            "entry_id",
            "model_version",
            "length_aa",
            "nterm_length_aa",
            "core_start_1based",
            "core_length_aa",
            "global_plddt_api",
            "nterm_plddt_mean",
            "nterm_plddt_median",
            "nterm_plddt_min",
            "nterm_plddt_max",
            "nterm_frac_very_low_lt50",
            "nterm_frac_confident_ge70",
            "core_plddt_mean",
            "core_plddt_median",
            "core_frac_very_high_ge90",
            "intra_core_pae_mean",
            "intra_nterm_pae_mean",
            "inter_nterm_core_pae_mean",
            "inter_nterm_core_pae_median",
            "nterm_residues_contacting_core",
            "core_ca_rmsd_vs_9c6b",
            "core_ca_aligned_count",
            "velcro_ca_rmsd_vs_9c6b",
        ],
        [
            {
                "uniprot_accession": m.uniprot_accession,
                "entry_id": m.entry_id,
                "model_version": m.model_version,
                "length_aa": m.length_aa,
                "nterm_length_aa": m.nterm_length_aa,
                "core_start_1based": m.core_start_1based,
                "core_length_aa": m.core_length_aa,
                "global_plddt_api": m.global_plddt_api,
                "nterm_plddt_mean": m.nterm_plddt_mean,
                "nterm_plddt_median": m.nterm_plddt_median,
                "nterm_plddt_min": m.nterm_plddt_min,
                "nterm_plddt_max": m.nterm_plddt_max,
                "nterm_frac_very_low_lt50": m.nterm_frac_very_low_lt50,
                "nterm_frac_confident_ge70": m.nterm_frac_confident_ge70,
                "core_plddt_mean": m.core_plddt_mean,
                "core_plddt_median": m.core_plddt_median,
                "core_frac_very_high_ge90": m.core_frac_very_high_ge90,
                "intra_core_pae_mean": m.intra_core_pae_mean,
                "intra_nterm_pae_mean": m.intra_nterm_pae_mean,
                "inter_nterm_core_pae_mean": m.inter_nterm_core_pae_mean,
                "inter_nterm_core_pae_median": m.inter_nterm_core_pae_median,
                "nterm_residues_contacting_core": m.nterm_residues_contacting_core,
                "core_ca_rmsd_vs_9c6b": m.core_ca_rmsd_vs_9c6b,
                "core_ca_aligned_count": m.core_ca_aligned_count,
                "velcro_ca_rmsd_vs_9c6b": (
                    m.velcro_ca_rmsd_vs_9c6b if m.velcro_ca_rmsd_vs_9c6b is not None else ""
                ),
            }
            for m in af_all
        ],
    )

    # 10. ClinVar variants + gnomAD constraint tables
    _write_tsv(
        results_dir / "clinvar_variants.tsv",
        [
            "clinvar_id",
            "accession",
            "clinical_significance",
            "review_status",
            "variant_type",
            "molecular_consequences",
            "grch38_location",
            "transcript_ref",
            "protein_pos_q00005",
            "protein_change",
            "structural_zone",
            "is_multigene_cnv",
            "title",
        ],
        [
            {
                "clinvar_id": r.clinvar_id,
                "accession": r.accession,
                "clinical_significance": r.clinical_significance,
                "review_status": r.review_status,
                "variant_type": r.variant_type,
                "molecular_consequences": ";".join(r.molecular_consequences),
                "grch38_location": r.grch38_location,
                "transcript_ref": r.transcript_ref,
                "protein_pos_q00005": r.protein_pos_q00005
                if r.protein_pos_q00005 is not None
                else "",
                "protein_change": r.protein_change,
                "structural_zone": r.structural_zone,
                "is_multigene_cnv": r.is_multigene_cnv,
                "title": r.title,
            }
            for r in var_res.clinvar_records
        ],
    )

    _write_tsv(
        results_dir / "gnomad_constraint.tsv",
        list(asdict(var_res.gnomad_ppp2r2b).keys()),
        [asdict(var_res.gnomad_ppp2r2b), asdict(var_res.gnomad_ppp2r2a_control)],
    )

    strand_sign = "-" if iso_res.strand == -1 else "+"
    # Consolidated machine-readable JSON summary
    summary: dict[str, Any] = {
        "isoforms": {
            "gene_symbol": iso_res.gene_symbol,
            "ensembl_gene_id": iso_res.ensembl_gene_id,
            "locus_grch38": (
                f"chr{iso_res.chromosome}:{iso_res.genomic_start}-{iso_res.genomic_end} "
                f"({strand_sign})"
            ),
            "uniprot_isoform_count": len(iso_res.isoforms),
            "ensembl_transcript_count": len(iso_res.ensembl_transcripts),
            "ensembl_biotype_counts": iso_res.biotype_counts,
            "invariant_core_length_aa": iso_res.invariant_core_length,
            "canonical_core_start_1based": iso_res.canonical_core_start_1based,
            "invariant_core_anchor": iso_res.invariant_core_sequence[:12],
            "isoform_summaries": [
                {
                    "isoform_id": iso.isoform_id,
                    "length_aa": iso.length_aa,
                    "nterm_length_aa": iso.nterm_length_aa,
                    "divergence_class": iso.divergence_class,
                    "retains_velcro_motif": iso.retains_velcro_motif,
                    "matched_ensembl_transcripts": list(iso.matched_ensembl_transcripts),
                    "matched_refseq_ids": list(iso.matched_refseq_ids),
                }
                for iso in iso_res.isoforms
            ],
        },
        "structure": {
            "contact_cutoff_angstrom": struct_res.cutoff_angstrom,
            "paralog_pdb_counts": struct_res.paralog_pdb_counts,
            "q00005_seqsearch_90_count": struct_res.q00005_seqsearch_90_count,
            "q00005_seqsearch_80_count": struct_res.q00005_seqsearch_80_count,
            "full_length_b55a_b55b_identity_pct": struct_res.full_length_identity_pct,
            "union_contacts_a_count": len(struct_res.union_contacts_a_b55a),
            "union_contacts_c_cryoem_count": len(struct_res.union_contacts_c_cryoem_b55a),
            "union_contacts_d_count": len(struct_res.union_contacts_d_b55a),
            "zone_conservation": [asdict(z) for z in struct_res.zone_conservation],
            "interface_mismatches": [asdict(m) for m in struct_res.interface_mismatches],
        },
        "alphafold": {
            "q00005_isoform_count": len(af_res.q00005_isoforms),
            "models": [
                {
                    "uniprot_accession": m.uniprot_accession,
                    "entry_id": m.entry_id,
                    "model_version": m.model_version,
                    "length_aa": m.length_aa,
                    "nterm_length_aa": m.nterm_length_aa,
                    "global_plddt_api": m.global_plddt_api,
                    "nterm_plddt_mean": m.nterm_plddt_mean,
                    "nterm_plddt_median": m.nterm_plddt_median,
                    "core_plddt_mean": m.core_plddt_mean,
                    "intra_core_pae_mean": m.intra_core_pae_mean,
                    "intra_nterm_pae_mean": m.intra_nterm_pae_mean,
                    "inter_nterm_core_pae_mean": m.inter_nterm_core_pae_mean,
                    "nterm_residues_contacting_core": m.nterm_residues_contacting_core,
                    "core_ca_rmsd_vs_9c6b": m.core_ca_rmsd_vs_9c6b,
                    "velcro_ca_rmsd_vs_9c6b": m.velcro_ca_rmsd_vs_9c6b,
                }
                for m in af_all
            ],
        },
        "variants": {
            "gnomad_ppp2r2b": asdict(var_res.gnomad_ppp2r2b),
            "gnomad_ppp2r2a_control": asdict(var_res.gnomad_ppp2r2a_control),
            "uniprot_disease_acronym": var_res.uniprot_disease_acronym,
            "uniprot_natural_variants": [asdict(v) for v in var_res.uniprot_natural_variants],
            "clinvar_total_count": var_res.clinvar_total_count,
            "clinvar_single_gene_pathogenic_count": var_res.clinvar_single_gene_pathogenic_count,
            "clinvar_multigene_cnv_pathogenic_count": (
                var_res.clinvar_multigene_cnv_pathogenic_count
            ),
            "clinvar_by_significance": var_res.clinvar_by_significance,
            "clinvar_by_type": var_res.clinvar_by_type,
            "clinvar_coding_nm181675_total": var_res.clinvar_coding_nm181675_total,
            "clinvar_coding_by_zone": var_res.clinvar_coding_by_zone,
        },
    }
    (results_dir / "audit_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    return summary


def run_full_pipeline(
    *,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    results_dir: Path = DEFAULT_RESULTS_DIR,
    offline: bool = False,
    refresh_cache: bool = False,
    skip_figures: bool = False,
) -> dict[str, Any]:
    """Execute the full reproducible PPP2R2B structural biology audit pipeline."""
    with DataFetcher(cache_dir=cache_dir, offline=offline, refresh_cache=refresh_cache) as fetcher:
        iso_res = run_isoform_audit(fetcher)
        struct_res = run_structure_audit(
            fetcher,
            b55a_seq=iso_res.paralog_sequences["PPP2R2A"],
            b55b_seq=iso_res.canonical_sequence,
        )
        af_res = run_alphafold_audit(fetcher)
        var_res = run_variant_audit(fetcher, struct_res)

    summary = export_tables_and_summary(iso_res, struct_res, af_res, var_res, results_dir)

    if not skip_figures:
        plot_isoform_architecture_and_alphafold(
            iso_res, af_res, results_dir / "fig1_isoform_architecture_alphafold.png"
        )
        plot_holoenzyme_interface_conservation(
            iso_res, struct_res, results_dir / "fig2_holoenzyme_interface_conservation.png"
        )
        plot_genetic_constraint_and_clinvar(
            var_res, struct_res, results_dir / "fig3_genetic_constraint_clinvar.png"
        )

    return summary
