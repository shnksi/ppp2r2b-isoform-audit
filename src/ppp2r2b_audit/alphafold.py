"""AlphaFold DB v6 per-residue pLDDT, domain-pair PAE, and 3D superposition audit."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

from ppp2r2b_audit.config import (
    ALPHAFOLD_API_BASE,
    CONTACT_CUTOFF_ANGSTROM,
    TARGET_UNIPROT_B55B,
    UNIPROT_B55A,
)
from ppp2r2b_audit.fetch import DataFetcher
from ppp2r2b_audit.isoforms import VELCRO_MOTIF


@dataclass(frozen=True)
class AlphaFoldIsoformMetrics:
    """AlphaFold DB v6 confidence, PAE, and experimental 9C6B superposition metrics."""

    uniprot_accession: str
    entry_id: str
    model_version: int
    length_aa: int
    nterm_length_aa: int
    core_start_1based: int
    core_length_aa: int
    global_plddt_api: float
    nterm_plddt_mean: float
    nterm_plddt_median: float
    nterm_plddt_min: float
    nterm_plddt_max: float
    nterm_frac_very_low_lt50: float
    nterm_frac_confident_ge70: float
    core_plddt_mean: float
    core_plddt_median: float
    core_frac_very_high_ge90: float
    intra_core_pae_mean: float
    intra_nterm_pae_mean: float
    inter_nterm_core_pae_mean: float
    inter_nterm_core_pae_median: float
    nterm_residues_contacting_core: int
    core_ca_rmsd_vs_9c6b: float
    core_ca_aligned_count: int
    velcro_ca_rmsd_vs_9c6b: float | None
    plddt_per_residue: tuple[float, ...]
    pae_matrix_shape: tuple[int, int]


@dataclass(frozen=True)
class AlphaFoldAuditResult:
    """AlphaFold DB v6 audit across all 7 PPP2R2B isoforms plus PPP2R2A reference."""

    q00005_isoforms: tuple[AlphaFoldIsoformMetrics, ...]
    b55a_reference: AlphaFoldIsoformMetrics
    pae_matrices: dict[str, np.ndarray]


def _extract_ca_positions(
    cif_path: Path, chain_name: str | None = None
) -> dict[int, gemmi.Position]:
    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    chain = model[chain_name] if chain_name is not None else model[0]
    # Explicitly copy gemmi.Position by value so coordinates outlive the C++ Structure handle.
    out: dict[int, gemmi.Position] = {}
    for res in chain.get_polymer():
        rnum = res.seqid.num
        if rnum is not None and "CA" in res:
            p = res["CA"][0].pos
            out[rnum] = gemmi.Position(p.x, p.y, p.z)
    return out


def _count_nterm_core_contacts(
    cif_path: Path,
    core_start_0based: int,
    cutoff: float = CONTACT_CUTOFF_ANGSTROM,
) -> int:
    st = gemmi.read_structure(str(cif_path))
    poly = list(st[0][0].get_polymer())
    nt_res = poly[:core_start_0based]
    # Exclude the immediate 10-residue covalent junction when measuring non-local core packing
    core_atoms = [a.pos for r in poly[core_start_0based + 10 :] for a in r if not a.is_hydrogen()]
    count = 0
    for r in nt_res:
        if any(a.pos.dist(cp) < cutoff for a in r if not a.is_hydrogen() for cp in core_atoms):
            count += 1
    return count


def _analyze_afdb_entry(
    fetcher: DataFetcher,
    entry: dict[str, Any],
    ref_9c6b_ca: dict[int, gemmi.Position],
) -> tuple[AlphaFoldIsoformMetrics, np.ndarray]:
    entry_id = str(entry["entryId"])
    acc = str(entry["uniprotAccession"])
    seq = str(entry["uniprotSequence"])
    version = int(entry.get("latestVersion", 6))

    cif_rel = f"alphafold/{entry_id}.cif"
    pae_rel = f"alphafold/{entry_id}_pae.json"
    plddt_rel = f"alphafold/{entry_id}_plddt.json"

    fetcher.fetch_bytes(cif_rel, str(entry["cifUrl"]))
    pae_raw = fetcher.fetch_json(pae_rel, str(entry["paeDocUrl"]))
    plddt_raw = fetcher.fetch_json(plddt_rel, str(entry["plddtDocUrl"]))

    cif_path = fetcher.cache_dir / cif_rel
    plddt = np.asarray(plddt_raw["confidenceScore"], dtype=float)
    pae = np.asarray(pae_raw[0]["predicted_aligned_error"], dtype=float)

    core_start_0 = seq.index("ADIIST")
    core_start_1 = core_start_0 + 1
    core_len = len(seq) - core_start_0

    nt_plddt = plddt[:core_start_0]
    core_plddt = plddt[core_start_0:]

    intra_core_pae = float(pae[core_start_0:, core_start_0:].mean())
    intra_nt_pae = float(pae[:core_start_0, :core_start_0].mean())
    inter_block = np.concatenate(
        [
            pae[:core_start_0, core_start_0:].ravel(),
            pae[core_start_0:, :core_start_0].ravel(),
        ]
    )
    inter_pae_mean = float(inter_block.mean())
    inter_pae_med = float(np.median(inter_block))

    nt_contacts = _count_nterm_core_contacts(cif_path, core_start_0)

    # Superpose invariant WD40 core onto experimental 9C6B chain B (B55a 28..446)
    af_ca = _extract_ca_positions(cif_path)
    pts_ref: list[gemmi.Position] = []
    pts_af: list[gemmi.Position] = []
    for offset in range(core_len):
        r_ref = 28 + offset
        r_af = core_start_1 + offset
        if r_ref in ref_9c6b_ca and r_af in af_ca:
            pts_ref.append(ref_9c6b_ca[r_ref])
            pts_af.append(af_ca[r_af])

    sup = gemmi.superpose_positions(pts_ref, pts_af)
    core_rmsd = round(float(sup.rmsd), 2)

    velcro_rmsd: float | None = None
    velcro_idx = seq.find(VELCRO_MOTIF)
    if velcro_idx >= 0:
        # B55alpha WCFSQVKG spans residues 12..19 in 9C6B chain B
        sq_dists = []
        for offset in range(len(VELCRO_MOTIF)):
            r_ref = 12 + offset
            r_af = velcro_idx + 1 + offset
            if r_ref in ref_9c6b_ca and r_af in af_ca:
                transformed = gemmi.Position(sup.transform.apply(af_ca[r_af]))
                sq_dists.append(ref_9c6b_ca[r_ref].dist(transformed) ** 2)
        if len(sq_dists) == len(VELCRO_MOTIF):
            velcro_rmsd = round(float(np.sqrt(np.mean(sq_dists))), 2)

    metrics = AlphaFoldIsoformMetrics(
        uniprot_accession=acc,
        entry_id=entry_id,
        model_version=version,
        length_aa=len(seq),
        nterm_length_aa=core_start_0,
        core_start_1based=core_start_1,
        core_length_aa=core_len,
        global_plddt_api=round(float(entry["globalMetricValue"]), 2),
        nterm_plddt_mean=round(float(nt_plddt.mean()), 2),
        nterm_plddt_median=round(float(np.median(nt_plddt)), 2),
        nterm_plddt_min=round(float(nt_plddt.min()), 2),
        nterm_plddt_max=round(float(nt_plddt.max()), 2),
        nterm_frac_very_low_lt50=round(float(np.mean(nt_plddt < 50.0)), 4),
        nterm_frac_confident_ge70=round(float(np.mean(nt_plddt >= 70.0)), 4),
        core_plddt_mean=round(float(core_plddt.mean()), 2),
        core_plddt_median=round(float(np.median(core_plddt)), 2),
        core_frac_very_high_ge90=round(float(np.mean(core_plddt >= 90.0)), 4),
        intra_core_pae_mean=round(intra_core_pae, 2),
        intra_nterm_pae_mean=round(intra_nt_pae, 2),
        inter_nterm_core_pae_mean=round(inter_pae_mean, 2),
        inter_nterm_core_pae_median=round(inter_pae_med, 2),
        nterm_residues_contacting_core=nt_contacts,
        core_ca_rmsd_vs_9c6b=core_rmsd,
        core_ca_aligned_count=len(pts_ref),
        velcro_ca_rmsd_vs_9c6b=velcro_rmsd,
        plddt_per_residue=tuple(round(float(v), 2) for v in plddt),
        pae_matrix_shape=(int(pae.shape[0]), int(pae.shape[1])),
    )
    return metrics, pae


def _isoform_sort_key(acc: str) -> tuple[str, int]:
    if "-" not in acc:
        return (acc, 1)
    base, suffix = acc.split("-", 1)
    return (base, int(suffix) if suffix.isdigit() else 99)


def run_alphafold_audit(fetcher: DataFetcher) -> AlphaFoldAuditResult:
    """Fetch and audit AlphaFold DB v6 models for all 7 Q00005 isoforms and P63151."""
    ref_9c6b_path = fetcher.cache_dir / "pdb/9C6B.cif"
    ref_9c6b_ca = _extract_ca_positions(ref_9c6b_path, chain_name="B")

    q5_entries: list[dict[str, Any]] = fetcher.fetch_json(
        f"alphafold/api_{TARGET_UNIPROT_B55B}.json",
        f"{ALPHAFOLD_API_BASE}/{TARGET_UNIPROT_B55B}",
    )
    p63_entries: list[dict[str, Any]] = fetcher.fetch_json(
        f"alphafold/api_{UNIPROT_B55A}.json",
        f"{ALPHAFOLD_API_BASE}/{UNIPROT_B55A}",
    )

    pae_matrices: dict[str, np.ndarray] = {}
    q5_metrics: list[AlphaFoldIsoformMetrics] = []
    for entry in sorted(q5_entries, key=lambda e: _isoform_sort_key(str(e["uniprotAccession"]))):
        metrics, pae = _analyze_afdb_entry(fetcher, entry, ref_9c6b_ca)
        q5_metrics.append(metrics)
        pae_matrices[metrics.uniprot_accession] = pae

    p63_canon = next(e for e in p63_entries if str(e["uniprotAccession"]) == UNIPROT_B55A)
    b55a_metrics, b55a_pae = _analyze_afdb_entry(fetcher, p63_canon, ref_9c6b_ca)
    pae_matrices[b55a_metrics.uniprot_accession] = b55a_pae

    return AlphaFoldAuditResult(
        q00005_isoforms=tuple(q5_metrics),
        b55a_reference=b55a_metrics,
        pae_matrices=pae_matrices,
    )
