# ppp2r2b-isoform-audit

Reproducible computational structural biology audit of human ***PPP2R2B*** (UniProt `Q00005`, Ensembl `ENSG00000156475`, PP2A regulatory subunit B55β) alternative protein isoforms, 3D PP2A holoenzyme interfaces, AlphaFold DB v6 confidence/PAE geometry, and human population/clinical genetic variation.

This repository serves as the protein-structure and holoenzyme-interface companion to RNA-seq splicing analyses of the human *PPP2R2B* (SCA12) locus, quantifying exactly which structural domains and protein–protein interfaces are invariant versus alternatively spliced across all curated *PPP2R2B* isoforms.

See [**REPORT.md**](REPORT.md) for the complete scientific findings, tables, controls, explicit negative findings, and methodological limitations.

## Key Empirical Highlights

- **Exact splicing boundary (`Q00005-1` through `Q00005-7`):** All 7 UniProtKB isoforms share a **100% identical 420-aa WD40 β-propeller core** (`ADIISTVEFNHT…`, canonical `Q00005-1` residues `24–443`). `ENST00000394414.6` (`NM_181674.3`, variant-2 family) encodes `Q00005-5` (509 aa), prepending a 67-aa upstream extension onto intact canonical `Bβ1`.
- **RCSB PDB survey (negative finding):** **0** experimental structures exist for `PPP2R2B` (`Q00005`), `PPP2R2C`, or `PPP2R2D` (also **0** hits at `≥90%` sequence identity). All **10** experimental B55 structures are human `PPP2R2A` (`P63151`).
- **3D holoenzyme interfaces (`gemmi`, `<4.5 Å` across `3DW8`, `8SO0`, `9C6B`, `9MZW`):** **0** alternatively spliced N-terminal residues contact PP2A-A (`≥24.8 Å`), PP2A-C (`≥21.2 Å`), `p107` substrate (`≥15.2 Å`), or `FAM122A` inhibitor (`≥14.8 Å`). The `p107` (`23/23`) and `FAM122A` (`17/17`) pockets are **100.0% conserved** between B55α and B55β.
- **AlphaFold DB v6 Blade-7 Velcro dichotomy:** Only `Q00005-3` retains the `WCFSQVKG` Blade-7 closure motif (`0.69 Å` Cα RMSD vs. `9C6B`, N-term pLDDT `67.95`, inter-PAE `13.67 Å`). Canonical `Bβ1` (`Q00005-1`) and upstream extensions (`Q00005-4`, `Q00005-5`, `Q00005-7`) carry intrinsically disordered, unanchored N-termini (`mean pLDDT 38.3–41.2`, `inter-PAE 22.7–25.2 Å`).
- **Human genetics:** Strong gnomAD purifying selection (`pLI = 1.000`, `LOEUF = 0.228`, `mis_z = 3.70`) contrasts with **0** single-gene `Pathogenic`/`Likely pathogenic` coding variants in ClinVar (`12` `Pathogenic` entries are multi-megabase chr5 CNVs; `71` VUS across `n = 138` total entries).

## Quickstart & Offline Reproduction

Requires Python `>=3.11` and [`uv`](https://docs.astral.sh/uv/).

```bash
# 1. Install exact pinned environment
uv sync

# 2. Reproduce ALL tables and figures 100% offline from cached public payloads
uv run python scripts/run_analysis.py --offline

# 3. (Optional) Refresh all payloads live from UniProt, Ensembl, RCSB PDB, AlphaFold DB, gnomAD, ClinVar
uv run python scripts/run_analysis.py --refresh-cache

# 4. Run full verification suite (pytest, strict mypy, ruff)
uv run pytest
uv run mypy src tests scripts
uv run ruff check src tests scripts
```

## Repository Structure

```text
ppp2r2b-isoform-audit/
├── REPORT.md                    # Complete scientific report with figures, controls & limitations
├── README.md                    # Usage, reproduction instructions & data attributions
├── pyproject.toml               # uv / hatchling configuration + strict mypy/ruff/pytest settings
├── scripts/
│   └── run_analysis.py          # CLI entrypoint (--offline / --refresh-cache / --output-dir)
├── src/ppp2r2b_audit/
│   ├── config.py                # Accessions, API URLs, contact cutoff, literature groove control
│   ├── fetch.py                 # Rate-limited httpx client with SHA-256 provenance manifest & offline replay
│   ├── isoforms.py              # UniProtKB Q00005 isoforms, Ensembl ENSG00000156475 transcripts, B55 paralogs
│   ├── structure.py             # RCSB PDB survey + gemmi <4.5 Å 3D interface, disorder & distance audit
│   ├── alphafold.py             # AlphaFold DB v6 pLDDT, domain-pair PAE & 9C6B Cα superposition audit
│   ├── variants.py              # gnomAD v4 constraint, UniProt natural variants & ClinVar structural audit
│   ├── plotting.py              # 300-DPI publication matplotlib figures (Figures 1–3)
│   └── pipeline.py              # End-to-end orchestrator writing TSV, JSON & PNG outputs
├── data/cache/                  # Cached public API responses, mmCIFs & SHA-256 manifest.json
├── results/                     # Generated TSV/JSON tables & 300-DPI PNG figures
└── tests/                       # Offline unit, mathematical invariant & end-to-end regression tests
```

## Public Data Sources & Licenses

All source data are retrieved exclusively from open public biological databases; cached copies are retained solely for deterministic offline reproducibility. Please review upstream license and usage policies:

- **UniProtKB** (CC BY 4.0): https://www.uniprot.org/help/license · https://www.uniprot.org/help/api_queries
- **Ensembl REST API**: https://useast.ensembl.org/index.html · https://github.com/Ensembl/ensembl-rest/wiki
- **RCSB PDB** (CC0 1.0 / Usage Policy): https://www.rcsb.org/pages/usage-policy
- **AlphaFold Protein Structure Database** (CC BY 4.0): https://alphafold.ebi.ac.uk/
- **gnomAD** (ODbL): https://gnomad.broadinstitute.org/policies · https://gnomad.broadinstitute.org/data#api
- **NCBI ClinVar**: https://www.ncbi.nlm.nih.gov/clinvar/

Code in this repository is licensed under the [MIT License](LICENSE).
