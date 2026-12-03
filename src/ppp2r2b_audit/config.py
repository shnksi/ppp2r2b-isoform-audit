"""Configuration constants and canonical database identifiers for the PPP2R2B audit."""

from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CACHE_DIR = REPO_ROOT / "data" / "cache"
DEFAULT_RESULTS_DIR = REPO_ROOT / "results"

# Canonical human gene & protein identifiers
TARGET_GENE_SYMBOL = "PPP2R2B"
TARGET_ENSEMBL_GENE = "ENSG00000156475"
TARGET_UNIPROT_B55B = "Q00005"

# B55 family paralogs & PP2A holoenzyme partners (human, Swiss-Prot reviewed)
UNIPROT_B55A = "P63151"  # PPP2R2A (B55alpha)
UNIPROT_B55C = "Q9Y2T4"  # PPP2R2C (B55gamma)
UNIPROT_B55D = "Q66LE6"  # PPP2R2D (B55delta)
UNIPROT_PP2A_A = "P30153"  # PPP2R1A (PR65alpha scaffold)
UNIPROT_PP2A_C = "P67775"  # PPP2CA (Catalytic subunit alpha)

B55_PARALOGS: dict[str, str] = {
    "PPP2R2A": UNIPROT_B55A,
    "PPP2R2B": TARGET_UNIPROT_B55B,
    "PPP2R2C": UNIPROT_B55C,
    "PPP2R2D": UNIPROT_B55D,
}

# Structural interface parameters
CONTACT_CUTOFF_ANGSTROM = 4.5

# API base URLs
UNIPROT_REST_BASE = "https://rest.uniprot.org/uniprotkb"
ENSEMBL_REST_BASE = "https://rest.ensembl.org"
RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_GRAPHQL_URL = "https://data.rcsb.org/graphql"
RCSB_FILES_BASE = "https://files.rcsb.org/download"
ALPHAFOLD_API_BASE = "https://alphafold.ebi.ac.uk/api/prediction"
GNOMAD_GRAPHQL_URL = "https://gnomad.broadinstitute.org/api"
NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Literature-reported PP2A-B55alpha acidic substrate-binding groove residues (Xu et al. 2008,
# Mol Cell, PMID 18922469, PDB 3DW8; numbering in human PPP2R2A / P63151). Verified against
# PDB 3DW8/9C6B coordinates and mapped by pairwise alignment to Q00005.
SUBSTRATE_GROOVE_B55A_RESIDUES: tuple[int, ...] = (
    27,  # E27
    93,  # E93
    94,  # E94
    116,  # D116
    197,  # D197
    223,  # E223
    283,  # E283
    338,  # E338
    340,  # D340
)

USER_AGENT = "ppp2r2b-isoform-audit/0.1.0 (open computational structural biology study)"
