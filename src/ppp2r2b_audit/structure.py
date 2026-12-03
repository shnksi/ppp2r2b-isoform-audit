"""Experimental RCSB PDB inventory and gemmi 3D PP2A-B55 holoenzyme interface audit."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import gemmi
import numpy as np

from ppp2r2b_audit.config import (
    B55_PARALOGS,
    CONTACT_CUTOFF_ANGSTROM,
    RCSB_FILES_BASE,
    RCSB_GRAPHQL_URL,
    RCSB_SEARCH_URL,
    SUBSTRATE_GROOVE_B55A_RESIDUES,
    TARGET_UNIPROT_B55B,
    UNIPROT_B55A,
)
from ppp2r2b_audit.fetch import DataFetcher

# Four complementary high-resolution experimental PP2A-B55alpha holoenzyme structures:
# (pdb_id, label, chain_a_scaffold, chain_b_b55, chain_c_catalytic, chain_d_partner, partner_label)
ANALYZED_HOLOENZYMES: tuple[tuple[str, str, str, str, str, str | None, str], ...] = (
    ("3DW8", "X-ray apo/MCLR (copy 1)", "A", "B", "C", None, "none"),
    ("3DW8", "X-ray apo/MCLR (copy 2, NCS)", "D", "E", "F", None, "none"),
    ("8SO0", "Cryo-EM +FAM122A inhibitor", "A", "B", "C", "D", "FAM122A (inhibitor)"),
    ("9C6B", "Cryo-EM +p107 substrate", "A", "B", "C", "D", "p107 / RBL1 (substrate)"),
    ("9MZW", "Cryo-EM apo holoenzyme", "A", "B", "C", None, "none"),
)


@dataclass(frozen=True)
class PdbCatalogEntry:
    """Metadata summary for an experimental PP2A-B55 family PDB entry."""

    pdb_id: str
    resolution_angstrom: float | None
    method: str
    release_date: str
    title: str
    pubmed_id: int | None
    journal: str
    year: int | None
    partner_uniprot_ids: tuple[str, ...]
    partner_descriptions: tuple[str, ...]


@dataclass(frozen=True)
class AlignedResiduePair:
    """1-to-1 residue alignment between B55alpha (P63151) and canonical B55beta (Q00005-1)."""

    b55a_pos: int
    b55a_aa: str
    b55b_pos: int | None
    b55b_aa: str | None
    is_identical: bool
    in_b55b_alt_nterm: bool


@dataclass(frozen=True)
class InterfaceMismatch:
    """Non-identical residue between B55alpha and B55beta at a direct 3D holoenzyme interface."""

    b55a_pos: int
    b55a_aa: str
    b55b_pos: int
    b55b_aa: str
    interfaces: tuple[str, ...]


@dataclass(frozen=True)
class StructureInterfaceAudit:
    """3D heavy-atom contact (<4.5 A) and disorder audit for one holoenzyme assembly."""

    pdb_id: str
    assembly_label: str
    chain_a: str
    chain_b: str
    chain_c: str
    chain_d: str | None
    partner_d_label: str
    b55a_observed_count: int
    b55a_full_length: int
    b55a_missing_ranges: tuple[tuple[int, int], ...]
    pp2a_c_max_observed_res: int
    pp2a_c_tail_resolved: bool
    contacts_a_b55a: tuple[int, ...]
    contacts_c_b55a: tuple[int, ...]
    contacts_d_b55a: tuple[int, ...]
    contacts_a_identity_pct: float
    contacts_a_identical: int
    contacts_c_identity_pct: float
    contacts_c_identical: int
    contacts_d_identity_pct: float | None
    contacts_d_identical: int
    contacts_in_alt_nterm_count: int
    velcro_core_contacts_b55a: tuple[int, ...]


@dataclass(frozen=True)
class ZoneConservationRow:
    """Sequence identity comparison between B55alpha and B55beta in a structural zone."""

    zone_name: str
    b55a_residue_count: int
    aligned_pair_count: int
    identical_count: int
    identity_pct: float
    overlap_with_alt_nterm: int
    notes: str


@dataclass(frozen=True)
class NtermDistanceRow:
    """Per-residue 3D distance of B55alpha N-terminal residues (8..40) in 9C6B."""

    b55a_pos: int
    b55a_aa: str
    b55b_pos: int | None
    b55b_aa: str | None
    b_factor_9c6b: float
    b_factor_3dw8: float | None
    min_dist_core_ge35: float
    min_dist_pp2a_a: float
    min_dist_pp2a_c: float
    min_dist_p107_d: float
    in_velcro_motif: bool
    in_alt_nterm_zone: bool


@dataclass(frozen=True)
class StructureAuditResult:
    """Complete RCSB PDB inventory, 3D holoenzyme interface, and conservation audit."""

    cutoff_angstrom: float
    paralog_pdb_counts: dict[str, int]
    q00005_seqsearch_90_count: int
    q00005_seqsearch_80_count: int
    pdb_catalog: tuple[PdbCatalogEntry, ...]
    b55a_to_b55b_alignment: dict[int, AlignedResiduePair]
    full_length_identity_pct: float
    holoenzyme_audits: tuple[StructureInterfaceAudit, ...]
    union_contacts_a_b55a: tuple[int, ...]
    union_contacts_c_cryoem_b55a: tuple[int, ...]
    union_contacts_d_b55a: tuple[int, ...]
    zone_conservation: tuple[ZoneConservationRow, ...]
    interface_mismatches: tuple[InterfaceMismatch, ...]
    nterm_distance_profile: tuple[NtermDistanceRow, ...]


def _group_consecutive(nums: list[int]) -> tuple[tuple[int, int], ...]:
    if not nums:
        return ()
    ranges: list[list[int]] = []
    for num in sorted(nums):
        if not ranges or num != ranges[-1][1] + 1:
            ranges.append([num, num])
        else:
            ranges[-1][1] = num
    return tuple((r[0], r[1]) for r in ranges)


def align_b55a_to_b55b(
    b55a_seq: str,
    b55b_seq: str,
    b55b_alt_nterm_end: int = 23,
) -> tuple[dict[int, AlignedResiduePair], float]:
    """Align human PPP2R2A (P63151) to canonical PPP2R2B (Q00005-1) using BLOSUM62."""
    scoring = gemmi.AlignmentScoring("b")
    aln = gemmi.align_string_sequences(list(b55a_seq), list(b55b_seq), [], scoring)
    gapped_a = aln.add_gaps(b55a_seq, 1)
    gapped_b = aln.add_gaps(b55b_seq, 2)

    mapping: dict[int, AlignedResiduePair] = {}
    pos_a = 0
    pos_b = 0
    for ca, cb in zip(gapped_a, gapped_b, strict=True):
        if ca != "-":
            pos_a += 1
        if cb != "-":
            pos_b += 1
        if ca != "-":
            mapped_b_pos = pos_b if cb != "-" else None
            mapped_b_aa = cb if cb != "-" else None
            # Positions preceding the conserved ADIIST anchor (P63151 1..27 <-> Q00005-1 1..23)
            in_alt = (pos_a <= 27) or (
                mapped_b_pos is not None and mapped_b_pos <= b55b_alt_nterm_end
            )
            mapping[pos_a] = AlignedResiduePair(
                b55a_pos=pos_a,
                b55a_aa=ca,
                b55b_pos=mapped_b_pos,
                b55b_aa=mapped_b_aa,
                is_identical=(cb != "-" and ca == cb),
                in_b55b_alt_nterm=in_alt,
            )

    return mapping, round(float(aln.calculate_identity()), 2)


def _query_rcsb_uniprot(fetcher: DataFetcher, acc: str) -> list[str]:
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": (
                            "rcsb_polymer_entity_container_identifiers."
                            "reference_sequence_identifiers.database_accession"
                        ),
                        "operator": "exact_match",
                        "value": acc,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": (
                            "rcsb_polymer_entity_container_identifiers."
                            "reference_sequence_identifiers.database_name"
                        ),
                        "operator": "exact_match",
                        "value": "UniProt",
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 100}},
    }
    res = fetcher.fetch_json(
        f"rcsb/search_{acc}.json",
        RCSB_SEARCH_URL,
        method="POST",
        json_body=query,
        empty_response_default={"total_count": 0, "result_set": []},
    )
    return [str(item["identifier"]) for item in res.get("result_set", [])]


def _query_rcsb_sequence(
    fetcher: DataFetcher,
    seq: str,
    identity_cutoff: float,
    cache_name: str,
) -> int:
    query = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "evalue_cutoff": 1e-5,
                "identity_cutoff": identity_cutoff,
                "sequence_type": "protein",
                "value": seq,
            },
        },
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 50}},
    }
    res = fetcher.fetch_json(
        cache_name,
        RCSB_SEARCH_URL,
        method="POST",
        json_body=query,
        empty_response_default={"total_count": 0, "result_set": []},
    )
    return int(res.get("total_count", 0))


def _fetch_pdb_catalog(fetcher: DataFetcher, pdb_ids: list[str]) -> tuple[PdbCatalogEntry, ...]:
    gql = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        struct { title }
        exptl { method }
        rcsb_entry_info {
          resolution_combined
        }
        rcsb_accession_info {
          initial_release_date
        }
        rcsb_primary_citation {
          pdbx_database_id_PubMed
          rcsb_journal_abbrev
          year
        }
        polymer_entities {
          rcsb_polymer_entity {
            pdbx_description
          }
          rcsb_polymer_entity_container_identifiers {
            uniprot_ids
          }
        }
      }
    }
    """
    payload = fetcher.fetch_json(
        "rcsb/metadata_P63151_entries.json",
        RCSB_GRAPHQL_URL,
        method="POST",
        json_body={"query": gql, "variables": {"ids": pdb_ids}},
    )
    entries: list[PdbCatalogEntry] = []
    for raw in payload["data"]["entries"]:
        res_list = raw.get("rcsb_entry_info", {}).get("resolution_combined") or []
        resolution = float(res_list[0]) if res_list else None
        methods = [str(m["method"]) for m in raw.get("exptl", [])]
        cit = raw.get("rcsb_primary_citation") or {}
        uniprots: list[str] = []
        descs: list[str] = []
        for pe in raw.get("polymer_entities", []):
            uids = pe.get("rcsb_polymer_entity_container_identifiers", {}).get("uniprot_ids") or []
            uniprots.extend(str(u) for u in uids)
            desc = pe.get("rcsb_polymer_entity", {}).get("pdbx_description")
            if desc:
                descs.append(str(desc))
        entries.append(
            PdbCatalogEntry(
                pdb_id=str(raw["rcsb_id"]),
                resolution_angstrom=round(resolution, 2) if resolution is not None else None,
                method="; ".join(methods),
                release_date=str(raw["rcsb_accession_info"]["initial_release_date"])[:10],
                title=str(raw["struct"]["title"]),
                pubmed_id=int(cit["pdbx_database_id_PubMed"])
                if cit.get("pdbx_database_id_PubMed")
                else None,
                journal=str(cit.get("rcsb_journal_abbrev") or ""),
                year=int(cit["year"]) if cit.get("year") else None,
                partner_uniprot_ids=tuple(sorted(set(uniprots))),
                partner_descriptions=tuple(descs),
            )
        )
    entries.sort(
        key=lambda e: (
            e.resolution_angstrom if e.resolution_angstrom is not None else 99.0,
            e.pdb_id,
        )
    )
    return tuple(entries)


def _identity_stats(
    residues_b55a: set[int] | tuple[int, ...],
    alignment: dict[int, AlignedResiduePair],
) -> tuple[int, int, float]:
    aligned = [
        alignment[r] for r in residues_b55a if r in alignment and alignment[r].b55b_pos is not None
    ]
    n_id = sum(1 for item in aligned if item.is_identical)
    pct = round(100.0 * n_id / len(aligned), 2) if aligned else 0.0
    return n_id, len(aligned), pct


def compute_holoenzyme_contacts(
    cif_path: Path,
    pdb_id: str,
    assembly_label: str,
    chain_a: str,
    chain_b: str,
    chain_c: str,
    chain_d: str | None,
    partner_d_label: str,
    alignment: dict[int, AlignedResiduePair],
    b55a_length: int = 447,
    cutoff: float = CONTACT_CUTOFF_ANGSTROM,
) -> StructureInterfaceAudit:
    """Compute exact <4.5 A heavy-atom contacts for a B55alpha chain via gemmi.NeighborSearch."""
    structure = gemmi.read_structure(str(cif_path))
    model = structure[0]
    ns = gemmi.NeighborSearch(model, structure.cell, cutoff + 1.0).populate(include_h=False)

    poly_b = model[chain_b].get_polymer()
    obs_b = sorted({res.seqid.num for res in poly_b if res.seqid.num is not None})
    missing_b = [pos for pos in range(1, b55a_length + 1) if pos not in obs_b]

    poly_c = model[chain_c].get_polymer()
    c_max_res = max(res.seqid.num for res in poly_c if res.seqid.num is not None)

    target_chains: dict[str, str] = {chain_a: "A", chain_c: "C"}
    if chain_d is not None:
        target_chains[chain_d] = "D"

    contacts: dict[str, set[int]] = {"A": set(), "C": set(), "D": set()}
    for res in poly_b:
        rnum = res.seqid.num
        if rnum is None:
            continue
        for atom in res:
            if atom.is_hydrogen():
                continue
            for mark in ns.find_atoms(atom.pos, "\0", radius=cutoff):
                cra = mark.to_cra(model)
                if (
                    cra.chain.name in target_chains
                    and not cra.atom.is_hydrogen()
                    and cra.residue.entity_type == gemmi.EntityType.Polymer
                ):
                    contacts[target_chains[cra.chain.name]].add(rnum)

    # Intramolecular contacts between N-terminal Velcro segment (8..20) and WD40 core (>=35)
    nt_residues = [res for res in poly_b if res.seqid.num is not None and 8 <= res.seqid.num <= 20]
    core_residues = [res for res in poly_b if res.seqid.num is not None and res.seqid.num >= 35]
    velcro_contacts: set[int] = set()
    for rn in nt_residues:
        for an in rn:
            if an.is_hydrogen():
                continue
            for rc in core_residues:
                rc_num = rc.seqid.num
                if rc_num is None:
                    continue
                for ac in rc:
                    if not ac.is_hydrogen() and an.pos.dist(ac.pos) < cutoff:
                        velcro_contacts.add(rc_num)
                        break

    a_id, _, a_pct = _identity_stats(contacts["A"], alignment)
    c_id, _, c_pct = _identity_stats(contacts["C"], alignment)
    if chain_d is not None:
        d_id, _, d_pct_val = _identity_stats(contacts["D"], alignment)
        d_pct: float | None = d_pct_val
    else:
        d_id, d_pct = 0, None

    all_inter_contacts = contacts["A"] | contacts["C"] | contacts["D"]
    alt_overlap = sum(
        1 for r in all_inter_contacts if r in alignment and alignment[r].in_b55b_alt_nterm
    )

    return StructureInterfaceAudit(
        pdb_id=pdb_id,
        assembly_label=assembly_label,
        chain_a=chain_a,
        chain_b=chain_b,
        chain_c=chain_c,
        chain_d=chain_d,
        partner_d_label=partner_d_label,
        b55a_observed_count=len(obs_b),
        b55a_full_length=b55a_length,
        b55a_missing_ranges=_group_consecutive(missing_b),
        pp2a_c_max_observed_res=c_max_res,
        pp2a_c_tail_resolved=(c_max_res >= 305),
        contacts_a_b55a=tuple(sorted(contacts["A"])),
        contacts_c_b55a=tuple(sorted(contacts["C"])),
        contacts_d_b55a=tuple(sorted(contacts["D"])),
        contacts_a_identity_pct=a_pct,
        contacts_a_identical=a_id,
        contacts_c_identity_pct=c_pct,
        contacts_c_identical=c_id,
        contacts_d_identity_pct=d_pct,
        contacts_d_identical=d_id,
        contacts_in_alt_nterm_count=alt_overlap,
        velcro_core_contacts_b55a=tuple(sorted(velcro_contacts)),
    )


def _compute_nterm_distance_profile(
    cif_9c6b: Path,
    cif_3dw8: Path,
    alignment: dict[int, AlignedResiduePair],
) -> tuple[NtermDistanceRow, ...]:
    st_9c6b = gemmi.read_structure(str(cif_9c6b))
    m_9c6b = st_9c6b[0]
    poly_b = m_9c6b["B"].get_polymer()

    st_3dw8 = gemmi.read_structure(str(cif_3dw8))
    bfac_3dw8_by_res: dict[int, float] = {}
    for res in st_3dw8[0]["B"].get_polymer():
        rnum_3dw8 = res.seqid.num
        if rnum_3dw8 is not None and rnum_3dw8 <= 40:
            heavy = [a.b_iso for a in res if not a.is_hydrogen()]
            if heavy:
                bfac_3dw8_by_res[rnum_3dw8] = round(float(np.mean(heavy)), 2)

    core_atoms = [
        a.pos
        for r in poly_b
        if r.seqid.num is not None and r.seqid.num >= 35
        for a in r
        if not a.is_hydrogen()
    ]
    chain_atoms = {
        ch: [a.pos for r in m_9c6b[ch].get_polymer() for a in r if not a.is_hydrogen()]
        for ch in ("A", "C", "D")
    }

    def _min_dist(res_atoms: list[gemmi.Position], target_atoms: list[gemmi.Position]) -> float:
        return round(min(p1.dist(p2) for p1 in res_atoms for p2 in target_atoms), 2)

    rows: list[NtermDistanceRow] = []
    for res in poly_b:
        rnum = res.seqid.num
        if rnum is None or rnum > 40:
            continue
        atoms = [a for a in res if not a.is_hydrogen()]
        positions = [a.pos for a in atoms]
        pair = alignment[rnum]
        rows.append(
            NtermDistanceRow(
                b55a_pos=rnum,
                b55a_aa=pair.b55a_aa,
                b55b_pos=pair.b55b_pos,
                b55b_aa=pair.b55b_aa,
                b_factor_9c6b=round(float(np.mean([a.b_iso for a in atoms])), 2),
                b_factor_3dw8=bfac_3dw8_by_res.get(rnum),
                min_dist_core_ge35=_min_dist(positions, core_atoms),
                min_dist_pp2a_a=_min_dist(positions, chain_atoms["A"]),
                min_dist_pp2a_c=_min_dist(positions, chain_atoms["C"]),
                min_dist_p107_d=_min_dist(positions, chain_atoms["D"]),
                in_velcro_motif=(12 <= rnum <= 19),
                in_alt_nterm_zone=(rnum <= 27),
            )
        )
    return tuple(rows)


def run_structure_audit(
    fetcher: DataFetcher,
    b55a_seq: str,
    b55b_seq: str,
    cutoff: float = CONTACT_CUTOFF_ANGSTROM,
) -> StructureAuditResult:
    """Run complete RCSB PDB survey and gemmi 3D PP2A-B55 holoenzyme interface analysis."""
    paralog_pdb_counts: dict[str, int] = {}
    p63151_ids: list[str] = []
    for sym, acc in B55_PARALOGS.items():
        ids = _query_rcsb_uniprot(fetcher, acc)
        paralog_pdb_counts[sym] = len(ids)
        if acc == UNIPROT_B55A:
            p63151_ids = ids

    seq90_count = _query_rcsb_sequence(
        fetcher, b55b_seq, 0.90, f"rcsb/seqsearch_{TARGET_UNIPROT_B55B}_id90.json"
    )
    seq80_count = _query_rcsb_sequence(
        fetcher, b55b_seq, 0.80, f"rcsb/seqsearch_{TARGET_UNIPROT_B55B}_id80.json"
    )
    pdb_catalog = _fetch_pdb_catalog(fetcher, p63151_ids)

    # Download mmCIF coordinate files for the 4 selected experimental structures
    unique_pdb_ids = sorted({item[0] for item in ANALYZED_HOLOENZYMES})
    cif_paths: dict[str, Path] = {}
    for pdb_id in unique_pdb_ids:
        relpath = f"pdb/{pdb_id}.cif"
        fetcher.fetch_bytes(relpath, f"{RCSB_FILES_BASE}/{pdb_id}.cif")
        cif_paths[pdb_id] = fetcher.cache_dir / relpath

    alignment, full_identity_pct = align_b55a_to_b55b(b55a_seq, b55b_seq)

    audits: list[StructureInterfaceAudit] = []
    for pdb_id, label, ch_a, ch_b, ch_c, ch_d, d_label in ANALYZED_HOLOENZYMES:
        audits.append(
            compute_holoenzyme_contacts(
                cif_path=cif_paths[pdb_id],
                pdb_id=pdb_id,
                assembly_label=label,
                chain_a=ch_a,
                chain_b=ch_b,
                chain_c=ch_c,
                chain_d=ch_d,
                partner_d_label=d_label,
                alignment=alignment,
                b55a_length=len(b55a_seq),
                cutoff=cutoff,
            )
        )

    # Compute unions across structures for zone-stratified conservation audit
    union_a: set[int] = set()
    union_c_cryoem: set[int] = set()
    union_d: set[int] = set()
    contacts_9c6b_d: set[int] = set()
    contacts_8so0_d: set[int] = set()
    for aud in audits:
        union_a.update(aud.contacts_a_b55a)
        if aud.pp2a_c_tail_resolved:
            union_c_cryoem.update(aud.contacts_c_b55a)
        union_d.update(aud.contacts_d_b55a)
        if aud.pdb_id == "9C6B":
            contacts_9c6b_d.update(aud.contacts_d_b55a)
        if aud.pdb_id == "8SO0":
            contacts_8so0_d.update(aud.contacts_d_b55a)

    alt_nterm_b55a = set(range(1, 28))  # P63151 1..27 <-> Q00005-1 1..23 (preceding ADIIST)
    core_all_b55a = set(range(28, len(b55a_seq) + 1))  # 420-aa invariant core
    all_interface_union = union_a | union_c_cryoem | union_d
    core_non_interface = core_all_b55a - all_interface_union
    acidic_groove_set = set(SUBSTRATE_GROOVE_B55A_RESIDUES)

    zone_defs: list[tuple[str, set[int], str]] = [
        (
            "Alternatively spliced N-terminal region (B55a 1-27 / B55b 1-23)",
            alt_nterm_b55a,
            (
                "Divergent N-terminal exon prior to invariant ADIIST core "
                "(27 aa in B55a, 23 aa in B55b-1; 4 aligned non-gap pairs, "
                "3 identical: M1/M1, A2/A21, E27/E23; 1 mismatch: G3/T22)"
            ),
        ),
        (
            "Invariant WD40 core (all 420 residues, B55a 28-447)",
            core_all_b55a,
            "100% shared across all 7 PPP2R2B isoforms",
        ),
        (
            "Non-interface WD40 core (excluding A/C/D contacts)",
            core_non_interface,
            "WD40 propeller residues outside <4.5 A contact with PP2A-A, PP2A-C, p107, or FAM122A",
        ),
        (
            "PP2A-A (PPP2R1A) scaffold interface (union across 4 PDBs)",
            union_a,
            "Direct <4.5 A heavy-atom contacts with PR65alpha scaffold subunit",
        ),
        (
            "PP2A-C (PPP2CA) catalytic interface (Cryo-EM union: 8SO0/9C6B/9MZW)",
            union_c_cryoem,
            "Includes methylated PPP2CA C-terminal tail (294-309) absent in X-ray 3DW8",
        ),
        (
            "p107 (RBL1) substrate interface (9C6B chain D)",
            contacts_9c6b_d,
            "Physiological substrate bound in B55 substrate groove (2.60 A Cryo-EM)",
        ),
        (
            "FAM122A inhibitor interface (8SO0 chain D)",
            contacts_8so0_d,
            "Physiological PP2A-B55 inhibitor peptide (2.80 A Cryo-EM)",
        ),
        (
            "Substrate/inhibitor contact union (9C6B D U 8SO0 D)",
            union_d,
            "Combined experimentally resolved B55 substrate/inhibitor pocket",
        ),
        (
            "Classical acidic substrate-binding groove (Xu et al. 2008)",
            acidic_groove_set,
            (
                "9 acidic residues (E27, E93, E94, D116, D197, E223, E283, E338, D340); "
                "note E27 maps to Q00005-1 E23 (replaced by K12 in Q00005-6)"
            ),
        ),
    ]

    zone_rows: list[ZoneConservationRow] = []
    for name, res_set, note in zone_defs:
        # For the N-terminal zone, compute identity over all 27 B55a residues.
        n_id, n_aligned, pct = _identity_stats(res_set, alignment)
        if name.startswith("Alternatively spliced"):
            pct = round(100.0 * n_id / len(res_set), 2)
        overlap_alt = sum(1 for r in res_set if r in alignment and alignment[r].in_b55b_alt_nterm)
        zone_rows.append(
            ZoneConservationRow(
                zone_name=name,
                b55a_residue_count=len(res_set),
                aligned_pair_count=n_aligned,
                identical_count=n_id,
                identity_pct=pct,
                overlap_with_alt_nterm=overlap_alt,
                notes=note,
            )
        )

    # Enumerate all B55a vs B55b non-identical residues at any A/C/D interface
    mismatches: list[InterfaceMismatch] = []
    for r in sorted(all_interface_union):
        pair = alignment[r]
        if not pair.is_identical and pair.b55b_pos is not None and pair.b55b_aa is not None:
            ifaces: list[str] = []
            if r in union_a:
                ifaces.append("PP2A-A")
            if r in union_c_cryoem:
                ifaces.append("PP2A-C")
            if r in union_d:
                ifaces.append("Substrate/Inhibitor")
            mismatches.append(
                InterfaceMismatch(
                    b55a_pos=r,
                    b55a_aa=pair.b55a_aa,
                    b55b_pos=pair.b55b_pos,
                    b55b_aa=pair.b55b_aa,
                    interfaces=tuple(ifaces),
                )
            )

    nterm_profile = _compute_nterm_distance_profile(
        cif_paths["9C6B"],
        cif_paths["3DW8"],
        alignment,
    )

    return StructureAuditResult(
        cutoff_angstrom=cutoff,
        paralog_pdb_counts=paralog_pdb_counts,
        q00005_seqsearch_90_count=seq90_count,
        q00005_seqsearch_80_count=seq80_count,
        pdb_catalog=pdb_catalog,
        b55a_to_b55b_alignment=alignment,
        full_length_identity_pct=full_identity_pct,
        holoenzyme_audits=tuple(audits),
        union_contacts_a_b55a=tuple(sorted(union_a)),
        union_contacts_c_cryoem_b55a=tuple(sorted(union_c_cryoem)),
        union_contacts_d_b55a=tuple(sorted(union_d)),
        zone_conservation=tuple(zone_rows),
        interface_mismatches=tuple(mismatches),
        nterm_distance_profile=nterm_profile,
    )
