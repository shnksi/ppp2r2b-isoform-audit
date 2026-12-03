"""Human genetic constraint (gnomAD), ClinVar, and UniProt natural variant audit for PPP2R2B."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

import gemmi

from ppp2r2b_audit.config import (
    GNOMAD_GRAPHQL_URL,
    NCBI_EUTILS_BASE,
    TARGET_GENE_SYMBOL,
    TARGET_UNIPROT_B55B,
    UNIPROT_REST_BASE,
)
from ppp2r2b_audit.fetch import DataFetcher
from ppp2r2b_audit.structure import StructureAuditResult

PROTEIN_POS_RE = re.compile(r"\(p\.([A-Za-z]{3})(\d+)([^)]*)\)")


@dataclass(frozen=True)
class GnomadConstraintRecord:
    """gnomAD v4 gene-level purifying selection constraint metrics."""

    gene_symbol: str
    ensembl_gene_id: str
    canonical_transcript: str
    mane_select_ensembl: str | None
    mane_select_refseq: str | None
    pli: float
    exp_lof: float
    obs_lof: int
    oe_lof: float
    oe_lof_lower: float
    oe_lof_upper_loeuf: float
    lof_z: float
    exp_mis: float
    obs_mis: int
    oe_mis: float
    oe_mis_lower: float
    oe_mis_upper: float
    mis_z: float
    exp_syn: float
    obs_syn: int
    oe_syn: float
    syn_z: float


@dataclass(frozen=True)
class UniProtVariantRecord:
    """Curated UniProtKB natural variant mapped to 3D holoenzyme distances."""

    position_q00005: int
    ref_aa: str
    alt_aa: str
    description: str
    mapped_b55a_pos: int | None
    structural_zone: str
    min_dist_pp2a_a: float | None
    min_dist_pp2a_c: float | None
    min_dist_p107_d: float | None


@dataclass(frozen=True)
class ClinVarVariantRecord:
    """ClinVar variant record for PPP2R2B with structural-zone mapping when coding."""

    clinvar_id: str
    accession: str
    title: str
    clinical_significance: str
    review_status: str
    variant_type: str
    molecular_consequences: tuple[str, ...]
    grch38_location: str
    transcript_ref: str
    protein_pos_q00005: int | None
    protein_change: str
    structural_zone: str
    is_multigene_cnv: bool


@dataclass(frozen=True)
class VariantAuditResult:
    """Combined gnomAD, ClinVar, and UniProt variant structural audit."""

    gnomad_ppp2r2b: GnomadConstraintRecord
    gnomad_ppp2r2a_control: GnomadConstraintRecord
    uniprot_disease_acronym: str
    uniprot_disease_description: str
    uniprot_natural_variants: tuple[UniProtVariantRecord, ...]
    clinvar_total_count: int
    clinvar_records: tuple[ClinVarVariantRecord, ...]
    clinvar_by_significance: dict[str, int]
    clinvar_by_type: dict[str, int]
    clinvar_single_gene_pathogenic_count: int
    clinvar_multigene_cnv_pathogenic_count: int
    clinvar_coding_nm181675_total: int
    clinvar_coding_by_zone: dict[str, int]


def _fetch_gnomad_constraint(fetcher: DataFetcher, gene_symbol: str) -> GnomadConstraintRecord:
    query = """
    query($geneSymbol: String!, $referenceGenome: ReferenceGenomeId!) {
      gene(gene_symbol: $geneSymbol, reference_genome: $referenceGenome) {
        gene_id
        symbol
        canonical_transcript_id
        mane_select_transcript {
          ensembl_id
          refseq_id
        }
        gnomad_constraint {
          exp_lof
          obs_lof
          oe_lof
          oe_lof_lower
          oe_lof_upper
          lof_z
          pli
          exp_mis
          obs_mis
          oe_mis
          oe_mis_lower
          oe_mis_upper
          mis_z
          exp_syn
          obs_syn
          oe_syn
          syn_z
          flags
        }
      }
    }
    """
    payload = fetcher.fetch_json(
        f"gnomad/constraint_{gene_symbol}.json",
        GNOMAD_GRAPHQL_URL,
        method="POST",
        json_body={
            "query": query,
            "variables": {"geneSymbol": gene_symbol, "referenceGenome": "GRCh38"},
        },
    )
    gene = payload["data"]["gene"]
    c = gene["gnomad_constraint"]
    mane = gene.get("mane_select_transcript") or {}
    return GnomadConstraintRecord(
        gene_symbol=str(gene["symbol"]),
        ensembl_gene_id=str(gene["gene_id"]),
        canonical_transcript=str(gene["canonical_transcript_id"]),
        mane_select_ensembl=str(mane["ensembl_id"]) if mane.get("ensembl_id") else None,
        mane_select_refseq=str(mane["refseq_id"]) if mane.get("refseq_id") else None,
        pli=round(float(c["pli"]), 6),
        exp_lof=round(float(c["exp_lof"]), 2),
        obs_lof=int(c["obs_lof"]),
        oe_lof=round(float(c["oe_lof"]), 4),
        oe_lof_lower=round(float(c["oe_lof_lower"]), 4),
        oe_lof_upper_loeuf=round(float(c["oe_lof_upper"]), 4),
        lof_z=round(float(c["lof_z"]), 2),
        exp_mis=round(float(c["exp_mis"]), 2),
        obs_mis=int(c["obs_mis"]),
        oe_mis=round(float(c["oe_mis"]), 4),
        oe_mis_lower=round(float(c["oe_mis_lower"]), 4),
        oe_mis_upper=round(float(c["oe_mis_upper"]), 4),
        mis_z=round(float(c["mis_z"]), 2),
        exp_syn=round(float(c["exp_syn"]), 2),
        obs_syn=int(c["obs_syn"]),
        oe_syn=round(float(c["oe_syn"]), 4),
        syn_z=round(float(c["syn_z"]), 2),
    )


def _classify_q00005_zone(
    pos_q5: int,
    q5_to_b55a: dict[int, int],
    union_a: set[int],
    union_c: set[int],
    union_d: set[int],
) -> str:
    if pos_q5 <= 23:
        return "Alt N-terminal exon (1-23)"
    b55a_pos = q5_to_b55a.get(pos_q5)
    if b55a_pos is None:
        return "Unmapped"
    tags: list[str] = []
    if b55a_pos in union_d:
        tags.append("Substrate/Inhibitor groove")
    if b55a_pos in union_a:
        tags.append("PP2A-A interface")
    if b55a_pos in union_c:
        tags.append("PP2A-C interface")
    if tags:
        return " + ".join(tags)
    return "WD40 core (non-interface)"


def _extract_grch38_location(rec: dict[str, Any]) -> str:
    for vset in rec.get("variation_set", []):
        for loc in vset.get("variation_loc", []):
            if loc.get("assembly_name") == "GRCh38":
                chrom = loc.get("chr", "")
                start = loc.get("start", "")
                stop = loc.get("stop", "")
                if chrom and start:
                    return (
                        f"chr{chrom}:{start}"
                        if start == stop or not stop
                        else f"chr{chrom}:{start}-{stop}"
                    )
    return ""


def _compute_9c6b_residue_distances(
    cif_9c6b: Any,
    b55a_pos: int,
) -> tuple[float | None, float | None, float | None]:
    st = gemmi.read_structure(str(cif_9c6b))
    model = st[0]
    res_b = next((r for r in model["B"].get_polymer() if r.seqid.num == b55a_pos), None)
    if res_b is None:
        return (None, None, None)
    atoms_b = [a.pos for a in res_b if not a.is_hydrogen()]
    dists: list[float | None] = []
    for ch in ("A", "C", "D"):
        ch_atoms = [a.pos for r in model[ch].get_polymer() for a in r if not a.is_hydrogen()]
        if ch_atoms and atoms_b:
            dists.append(round(min(p1.dist(p2) for p1 in atoms_b for p2 in ch_atoms), 2))
        else:
            dists.append(None)
    return (dists[0], dists[1], dists[2])


def run_variant_audit(
    fetcher: DataFetcher,
    structure_audit: StructureAuditResult,
) -> VariantAuditResult:
    """Fetch and analyze gnomAD constraint, UniProt natural variants, and ClinVar records."""
    gnomad_b = _fetch_gnomad_constraint(fetcher, TARGET_GENE_SYMBOL)
    gnomad_a = _fetch_gnomad_constraint(fetcher, "PPP2R2A")

    # Build Q00005-1 -> P63151 reverse residue lookup
    q5_to_b55a: dict[int, int] = {
        pair.b55b_pos: b55a_pos
        for b55a_pos, pair in structure_audit.b55a_to_b55b_alignment.items()
        if pair.b55b_pos is not None
    }
    union_a = set(structure_audit.union_contacts_a_b55a)
    union_c = set(structure_audit.union_contacts_c_cryoem_b55a)
    union_d = set(structure_audit.union_contacts_d_b55a)
    cif_9c6b = fetcher.cache_dir / "pdb/9C6B.cif"

    # Parse UniProtKB disease & natural variants
    q5_json: dict[str, Any] = fetcher.fetch_json(
        f"uniprot/{TARGET_UNIPROT_B55B}.json",
        f"{UNIPROT_REST_BASE}/{TARGET_UNIPROT_B55B}.json",
    )
    disease_acronym = ""
    disease_desc = ""
    for comment in q5_json.get("comments", []):
        if comment.get("commentType") == "DISEASE":
            disease = comment.get("disease", {})
            disease_acronym = str(disease.get("acronym", ""))
            disease_desc = str(disease.get("description", ""))
            break

    uniprot_variants: list[UniProtVariantRecord] = []
    for feat in q5_json.get("features", []):
        if feat.get("type") == "Natural variant":
            pos = int(feat["location"]["start"]["value"])
            alt_seq = feat.get("alternativeSequence", {})
            ref_aa = str(alt_seq.get("originalSequence", ""))
            alts = alt_seq.get("alternativeSequences", [])
            alt_aa = str(alts[0]) if alts else ""
            b55a_pos = q5_to_b55a.get(pos)
            d_a, d_c, d_d = (
                _compute_9c6b_residue_distances(cif_9c6b, b55a_pos)
                if b55a_pos is not None
                else (None, None, None)
            )
            uniprot_variants.append(
                UniProtVariantRecord(
                    position_q00005=pos,
                    ref_aa=ref_aa,
                    alt_aa=alt_aa,
                    description=str(feat.get("description", "")),
                    mapped_b55a_pos=b55a_pos,
                    structural_zone=_classify_q00005_zone(
                        pos, q5_to_b55a, union_a, union_c, union_d
                    ),
                    min_dist_pp2a_a=d_a,
                    min_dist_pp2a_c=d_c,
                    min_dist_p107_d=d_d,
                )
            )

    # Fetch ClinVar PPP2R2B[gene] via NCBI E-utilities
    esearch = fetcher.fetch_json(
        "clinvar/esearch_PPP2R2B.json",
        f"{NCBI_EUTILS_BASE}/esearch.fcgi",
        params={
            "db": "clinvar",
            "term": f"{TARGET_GENE_SYMBOL}[gene]",
            "retmax": 500,
            "retmode": "json",
        },
    )
    er = esearch["esearchresult"]
    total_count = int(er["count"])
    id_list: list[str] = [str(v) for v in er["idlist"]]

    esummary = fetcher.fetch_json(
        "clinvar/esummary_PPP2R2B.json",
        f"{NCBI_EUTILS_BASE}/esummary.fcgi",
        params={"db": "clinvar", "id": ",".join(id_list), "retmode": "json"},
    )
    res_map: dict[str, Any] = esummary["result"]

    records: list[ClinVarVariantRecord] = []
    by_sig: dict[str, int] = {}
    by_type: dict[str, int] = {}
    coding_by_zone: dict[str, int] = {}
    single_gene_pathogenic = 0
    multigene_cnv_pathogenic = 0
    coding_nm181675_total = 0

    for vid in id_list:
        rec = res_map.get(vid, {})
        gc = rec.get("germline_classification", {})
        sig = str(gc.get("description") or "").strip() or "Unclassified / blank"
        rev = str(gc.get("review_status") or "")
        vtype = str(rec.get("obj_type") or "Unknown")
        mols = tuple(str(m) for m in rec.get("molecular_consequence_list", []))
        title = str(rec.get("title") or "")
        acc = str(rec.get("accession") or "")
        grch38_loc = _extract_grch38_location(rec)

        genes = rec.get("genes", [])
        is_multigene_cnv = vtype in {
            "copy number loss",
            "copy number gain",
            "Deletion",
            "Duplication",
        } and (len(genes) > 1 or "5q" in title or "5p" in title or "NC_000005" in title)

        by_sig[sig] = by_sig.get(sig, 0) + 1
        by_type[vtype] = by_type.get(vtype, 0) + 1

        sig_lower = sig.lower()
        if sig_lower in {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}:
            if is_multigene_cnv:
                multigene_cnv_pathogenic += 1
            else:
                single_gene_pathogenic += 1

        # Parse transcript and canonical Q00005-1 (NM_181675) protein position
        tx_ref = title.split("(")[0] if "(" in title else ""
        match = PROTEIN_POS_RE.search(title)
        pos_q5: int | None = None
        prot_change = ""
        zone = "Non-coding / CNV / other transcript"
        if match:
            prot_change = f"p.{match.group(1)}{match.group(2)}{match.group(3)}"
            if tx_ref.startswith("NM_181675"):
                pos_q5 = int(match.group(2))
                coding_nm181675_total += 1
                zone = _classify_q00005_zone(pos_q5, q5_to_b55a, union_a, union_c, union_d)
                coding_by_zone[zone] = coding_by_zone.get(zone, 0) + 1
            else:
                zone = f"Alternative isoform coding ({tx_ref})"

        records.append(
            ClinVarVariantRecord(
                clinvar_id=vid,
                accession=acc,
                title=title,
                clinical_significance=sig,
                review_status=rev,
                variant_type=vtype,
                molecular_consequences=mols,
                grch38_location=grch38_loc,
                transcript_ref=tx_ref,
                protein_pos_q00005=pos_q5,
                protein_change=prot_change,
                structural_zone=zone,
                is_multigene_cnv=is_multigene_cnv,
            )
        )

    return VariantAuditResult(
        gnomad_ppp2r2b=gnomad_b,
        gnomad_ppp2r2a_control=gnomad_a,
        uniprot_disease_acronym=disease_acronym,
        uniprot_disease_description=disease_desc,
        uniprot_natural_variants=tuple(uniprot_variants),
        clinvar_total_count=total_count,
        clinvar_records=tuple(records),
        clinvar_by_significance=dict(sorted(by_sig.items(), key=lambda kv: (-kv[1], kv[0]))),
        clinvar_by_type=dict(sorted(by_type.items(), key=lambda kv: (-kv[1], kv[0]))),
        clinvar_single_gene_pathogenic_count=single_gene_pathogenic,
        clinvar_multigene_cnv_pathogenic_count=multigene_cnv_pathogenic,
        clinvar_coding_nm181675_total=coding_nm181675_total,
        clinvar_coding_by_zone=dict(sorted(coding_by_zone.items(), key=lambda kv: (-kv[1], kv[0]))),
    )
