"""UniProtKB Q00005 isoform catalog and Ensembl ENSG00000156475 exon/transcript mapping."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import gemmi

from ppp2r2b_audit.config import (
    B55_PARALOGS,
    ENSEMBL_REST_BASE,
    TARGET_ENSEMBL_GENE,
    TARGET_UNIPROT_B55B,
    UNIPROT_PP2A_A,
    UNIPROT_PP2A_C,
    UNIPROT_REST_BASE,
)
from ppp2r2b_audit.fetch import DataFetcher

VELCRO_MOTIF = "WCFSQVKG"
INVARIANT_CORE_ANCHOR = "ADIISTVEFNHT"


@dataclass(frozen=True)
class IsoformRecord:
    """Curated UniProtKB isoform record with exact N-terminal divergence audit."""

    isoform_id: str
    isoform_name: str
    synonyms: tuple[str, ...]
    sequence_status: str
    length_aa: int
    sequence: str
    core_start_1based: int
    core_length_aa: int
    nterm_length_aa: int
    nterm_sequence: str
    divergence_class: str
    canonical_replaced_range: str
    retains_velcro_motif: bool
    velcro_start_1based: int | None
    retains_canonical_te_junction: bool
    has_poly_ser_tract: bool
    matched_ensembl_transcripts: tuple[str, ...]
    matched_refseq_ids: tuple[str, ...]


@dataclass(frozen=True)
class EnsemblTranscriptRecord:
    """GRCh38 Ensembl transcript summary for ENSG00000156475."""

    transcript_id: str
    version: int
    biotype: str
    is_canonical: bool
    transcript_length_bp: int
    exon_count: int
    genomic_start: int
    genomic_end: int
    first_exon_start: int
    first_exon_end: int
    ensp_id: str | None
    protein_length_aa: int | None
    matched_uniprot_isoform: str | None
    refseq_ids: tuple[str, ...]


@dataclass(frozen=True)
class WDRepeatRecord:
    """UniProtKB annotated WD40 repeat coordinates on canonical Q00005-1."""

    label: str
    start_1based: int
    end_1based: int


@dataclass(frozen=True)
class ParalogComparison:
    """Pairwise global alignment identity between B55 family paralogs."""

    gene_a: str
    uniprot_a: str
    len_a: int
    gene_b: str
    uniprot_b: str
    len_b: int
    identity_pct: float
    core_identity_pct: float
    retains_velcro_a: bool
    retains_velcro_b: bool


@dataclass(frozen=True)
class IsoformAuditResult:
    """Complete UniProtKB + Ensembl isoform and paralog audit."""

    gene_symbol: str
    ensembl_gene_id: str
    chromosome: str
    genomic_start: int
    genomic_end: int
    strand: int
    assembly: str
    canonical_accession: str
    canonical_sequence: str
    invariant_core_sequence: str
    invariant_core_length: int
    canonical_core_start_1based: int
    isoforms: tuple[IsoformRecord, ...]
    wd_repeats: tuple[WDRepeatRecord, ...]
    ensembl_transcripts: tuple[EnsemblTranscriptRecord, ...]
    biotype_counts: dict[str, int]
    paralog_sequences: dict[str, str]
    paralog_comparisons: tuple[ParalogComparison, ...]


def parse_fasta_sequence(fasta_text: str) -> str:
    """Extract concatenated amino acid sequence from a single-entry FASTA string."""
    return "".join(
        line.strip()
        for line in fasta_text.splitlines()
        if line.strip() and not line.startswith(">")
    )


def longest_common_suffix(sequences: list[str]) -> str:
    """Compute the exact longest common suffix shared by all sequences."""
    if not sequences:
        return ""
    shortest = min(len(seq) for seq in sequences)
    matched = 0
    for offset in range(1, shortest + 1):
        char = sequences[0][-offset]
        if all(seq[-offset] == char for seq in sequences[1:]):
            matched = offset
        else:
            break
    return sequences[0][-matched:] if matched > 0 else ""


def pairwise_identity(seq_a: str, seq_b: str) -> float:
    """Compute BLOSUM62 global pairwise sequence identity (%) using gemmi."""
    scoring = gemmi.AlignmentScoring("b")
    aln = gemmi.align_string_sequences(list(seq_a), list(seq_b), [], scoring)
    return float(aln.calculate_identity())


def run_isoform_audit(fetcher: DataFetcher) -> IsoformAuditResult:
    """Fetch and audit human PPP2R2B isoforms, Ensembl transcripts, and B55 paralogs."""
    q5_json: dict[str, Any] = fetcher.fetch_json(
        f"uniprot/{TARGET_UNIPROT_B55B}.json",
        f"{UNIPROT_REST_BASE}/{TARGET_UNIPROT_B55B}.json",
    )
    canonical_seq: str = q5_json["sequence"]["value"]

    # Fetch B55 paralogs & holoenzyme partner entries for reference provenance
    paralog_seqs: dict[str, str] = {"PPP2R2B": canonical_seq}
    for gene_sym, acc in [
        *B55_PARALOGS.items(),
        ("PPP2R1A", UNIPROT_PP2A_A),
        ("PPP2CA", UNIPROT_PP2A_C),
    ]:
        if acc == TARGET_UNIPROT_B55B:
            continue
        entry = fetcher.fetch_json(f"uniprot/{acc}.json", f"{UNIPROT_REST_BASE}/{acc}.json")
        if gene_sym in B55_PARALOGS:
            paralog_seqs[gene_sym] = entry["sequence"]["value"]

    # Parse UniProtKB WD40 repeats and alternative sequence annotations
    wd_repeats: list[WDRepeatRecord] = []
    alt_ranges_by_isoform_num: dict[str, str] = {}
    for feat in q5_json.get("features", []):
        ftype = feat.get("type")
        loc = feat.get("location", {})
        start_val = loc.get("start", {}).get("value")
        end_val = loc.get("end", {}).get("value")
        if ftype == "Repeat" and isinstance(start_val, int) and isinstance(end_val, int):
            wd_repeats.append(
                WDRepeatRecord(
                    label=str(feat.get("description", "")),
                    start_1based=start_val,
                    end_1based=end_val,
                )
            )
        elif (
            ftype == "Alternative sequence"
            and isinstance(start_val, int)
            and isinstance(end_val, int)
        ):
            desc = str(feat.get("description", ""))
            # Format in UniProt: "in isoform 2"
            if desc.startswith("in isoform "):
                iso_num = desc.removeprefix("in isoform ").strip()
                alt_ranges_by_isoform_num[iso_num] = f"{start_val}..{end_val}"

    # Extract all curated isoform IDs from ALTERNATIVE PRODUCTS comment
    raw_isoforms: list[dict[str, Any]] = []
    for comment in q5_json.get("comments", []):
        if comment.get("commentType") == "ALTERNATIVE PRODUCTS":
            raw_isoforms.extend(comment.get("isoforms", []))

    iso_seqs: dict[str, str] = {}
    iso_meta: list[tuple[str, str, tuple[str, ...], str]] = []
    for iso in raw_isoforms:
        iso_ids = iso.get("isoformIds", [])
        if not iso_ids:
            continue
        iso_id = str(iso_ids[0])
        iso_name = str(iso.get("name", {}).get("value", ""))
        synonyms = tuple(str(s.get("value", "")) for s in iso.get("synonyms", []))
        status = str(iso.get("isoformSequenceStatus", ""))
        fasta_text = fetcher.fetch_text(
            f"uniprot/{iso_id}.fasta",
            f"{UNIPROT_REST_BASE}/{iso_id}.fasta",
        )
        iso_seqs[iso_id] = parse_fasta_sequence(fasta_text)
        iso_meta.append((iso_id, iso_name, synonyms, status))

    # Compute exact longest common C-terminal core across all curated isoforms
    common_core = longest_common_suffix(list(iso_seqs.values()))
    if not common_core.startswith(INVARIANT_CORE_ANCHOR):
        raise ValueError(
            f"Unexpected invariant core prefix: {common_core[:20]!r} "
            f"(expected {INVARIANT_CORE_ANCHOR!r})"
        )
    canonical_core_start_1based = len(canonical_seq) - len(common_core) + 1

    # Fetch Ensembl ENSG00000156475 gene & transcript catalog
    ens_json: dict[str, Any] = fetcher.fetch_json(
        f"ensembl/{TARGET_ENSEMBL_GENE}.json",
        f"{ENSEMBL_REST_BASE}/lookup/id/{TARGET_ENSEMBL_GENE}",
        params={"expand": "1"},
    )
    raw_txs: list[dict[str, Any]] = ens_json.get("Transcript", [])

    # Batch-fetch protein sequences for full-length coding transcripts (>=400 aa)
    full_length_ensp_ids = [
        str(tx["Translation"]["id"])
        for tx in raw_txs
        if tx.get("Translation") and int(tx["Translation"].get("length", 0)) >= 400
    ]
    protein_payload: list[dict[str, Any]] = fetcher.fetch_json(
        "ensembl/coding_proteins.json",
        f"{ENSEMBL_REST_BASE}/sequence/id",
        method="POST",
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        json_body={"ids": full_length_ensp_ids, "type": "protein"},
    )
    seq_by_ensp: dict[str, str] = {str(item["id"]): str(item["seq"]) for item in protein_payload}

    biotype_counts: dict[str, int] = {}
    tx_records: list[EnsemblTranscriptRecord] = []
    txs_by_isoform: dict[str, list[str]] = {iso_id: [] for iso_id in iso_seqs}
    refseqs_by_isoform: dict[str, set[str]] = {iso_id: set() for iso_id in iso_seqs}

    for tx in raw_txs:
        biotype = str(tx.get("biotype", "unknown"))
        biotype_counts[biotype] = biotype_counts.get(biotype, 0) + 1

        tx_id = str(tx["id"])
        version = int(tx.get("version", 0))
        tr = tx.get("Translation")
        ensp_id = str(tr["id"]) if tr else None
        aa_len = int(tr["length"]) if tr and tr.get("length") is not None else None

        matched_iso: str | None = None
        refseq_ids: tuple[str, ...] = ()
        if ensp_id and ensp_id in seq_by_ensp:
            prot_seq = seq_by_ensp[ensp_id]
            for iso_id, iso_seq in iso_seqs.items():
                if iso_seq == prot_seq:
                    matched_iso = iso_id
                    break
            xrefs: list[dict[str, Any]] = fetcher.fetch_json(
                f"ensembl/xrefs_{tx_id}.json",
                f"{ENSEMBL_REST_BASE}/xrefs/id/{tx_id}",
            )
            refseq_ids = tuple(
                sorted(
                    {
                        str(x["display_id"])
                        for x in xrefs
                        if "RefSeq" in str(x.get("dbname", ""))
                        and str(x.get("display_id", "")).startswith(("NM_", "XM_", "NR_"))
                    }
                )
            )
            if matched_iso is not None:
                txs_by_isoform[matched_iso].append(f"{tx_id}.{version}")
                refseqs_by_isoform[matched_iso].update(refseq_ids)

        exons = tx.get("Exon", [])
        first_exon_start = int(exons[0]["start"]) if exons else int(tx["start"])
        first_exon_end = int(exons[0]["end"]) if exons else int(tx["end"])

        tx_records.append(
            EnsemblTranscriptRecord(
                transcript_id=tx_id,
                version=version,
                biotype=biotype,
                is_canonical=bool(tx.get("is_canonical", 0)),
                transcript_length_bp=int(tx.get("length", 0)),
                exon_count=len(exons),
                genomic_start=int(tx["start"]),
                genomic_end=int(tx["end"]),
                first_exon_start=first_exon_start,
                first_exon_end=first_exon_end,
                ensp_id=ensp_id,
                protein_length_aa=aa_len,
                matched_uniprot_isoform=matched_iso,
                refseq_ids=refseq_ids,
            )
        )

    # Build final curated IsoformRecord list
    isoform_records: list[IsoformRecord] = []
    canonical_body_from_res2 = canonical_seq[1:]  # EEDIDTRK...

    for iso_id, iso_name, synonyms, status in iso_meta:
        seq = iso_seqs[iso_id]
        core_start_0 = len(seq) - len(common_core)
        nterm_seq = seq[:core_start_0]
        velcro_idx = seq.find(VELCRO_MOTIF)

        if iso_id == f"{TARGET_UNIPROT_B55B}-1":
            div_class = "Class A (canonical Bbeta1)"
            replaced = "canonical (1..23)"
        elif seq.endswith(canonical_body_from_res2):
            div_class = "Class B (upstream extension of Bbeta1)"
            replaced = alt_ranges_by_isoform_num.get(iso_name, "1..1")
        else:
            div_class = "Class A (alternative N-terminal exon replacement)"
            replaced = alt_ranges_by_isoform_num.get(
                iso_name, f"1..{canonical_core_start_1based - 1}"
            )

        isoform_records.append(
            IsoformRecord(
                isoform_id=iso_id,
                isoform_name=iso_name,
                synonyms=synonyms,
                sequence_status=status,
                length_aa=len(seq),
                sequence=seq,
                core_start_1based=core_start_0 + 1,
                core_length_aa=len(common_core),
                nterm_length_aa=len(nterm_seq),
                nterm_sequence=nterm_seq,
                divergence_class=div_class,
                canonical_replaced_range=replaced,
                retains_velcro_motif=(velcro_idx >= 0),
                velcro_start_1based=(velcro_idx + 1 if velcro_idx >= 0 else None),
                retains_canonical_te_junction=nterm_seq.endswith("TE"),
                has_poly_ser_tract=("SSSSSSSS" in nterm_seq),
                matched_ensembl_transcripts=tuple(sorted(txs_by_isoform[iso_id])),
                matched_refseq_ids=tuple(sorted(refseqs_by_isoform[iso_id])),
            )
        )

    # Pairwise comparison of all 4 human B55 paralogs (full-length & WD40 core from ADIIST)
    paralog_order = ["PPP2R2A", "PPP2R2B", "PPP2R2C", "PPP2R2D"]
    paralog_comparisons: list[ParalogComparison] = []
    for i, gene_a in enumerate(paralog_order):
        for gene_b in paralog_order[i + 1 :]:
            seq_a = paralog_seqs[gene_a]
            seq_b = paralog_seqs[gene_b]
            core_a = seq_a[seq_a.index("ADIIST") :]
            core_b = seq_b[seq_b.index("ADIIST") :]
            paralog_comparisons.append(
                ParalogComparison(
                    gene_a=gene_a,
                    uniprot_a=B55_PARALOGS[gene_a],
                    len_a=len(seq_a),
                    gene_b=gene_b,
                    uniprot_b=B55_PARALOGS[gene_b],
                    len_b=len(seq_b),
                    identity_pct=round(pairwise_identity(seq_a, seq_b), 2),
                    core_identity_pct=round(pairwise_identity(core_a, core_b), 2),
                    retains_velcro_a=(VELCRO_MOTIF in seq_a),
                    retains_velcro_b=(VELCRO_MOTIF in seq_b),
                )
            )

    return IsoformAuditResult(
        gene_symbol=str(ens_json.get("display_name", "PPP2R2B")),
        ensembl_gene_id=TARGET_ENSEMBL_GENE,
        chromosome=str(ens_json.get("seq_region_name", "5")),
        genomic_start=int(ens_json["start"]),
        genomic_end=int(ens_json["end"]),
        strand=int(ens_json["strand"]),
        assembly=str(ens_json.get("assembly_name", "GRCh38")),
        canonical_accession=TARGET_UNIPROT_B55B,
        canonical_sequence=canonical_seq,
        invariant_core_sequence=common_core,
        invariant_core_length=len(common_core),
        canonical_core_start_1based=canonical_core_start_1based,
        isoforms=tuple(isoform_records),
        wd_repeats=tuple(wd_repeats),
        ensembl_transcripts=tuple(tx_records),
        biotype_counts=dict(sorted(biotype_counts.items())),
        paralog_sequences=paralog_seqs,
        paralog_comparisons=tuple(paralog_comparisons),
    )
