#!/usr/bin/env python3
"""CLI entrypoint for reproducing the PPP2R2B isoform structural biology audit."""

from __future__ import annotations

import argparse
from pathlib import Path

from ppp2r2b_audit.config import DEFAULT_CACHE_DIR, DEFAULT_RESULTS_DIR
from ppp2r2b_audit.pipeline import run_full_pipeline


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Run the reproducible computational structural biology audit of human PPP2R2B "
            "(UniProt Q00005 / Ensembl ENSG00000156475)."
        )
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=DEFAULT_CACHE_DIR,
        help="Directory for cached public API payloads and mmCIF files.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_RESULTS_DIR,
        help="Directory for generated TSV/JSON tables and PNG figures.",
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Run strictly from local cache without any network requests.",
    )
    parser.add_argument(
        "--refresh-cache",
        action="store_true",
        help="Re-download all remote database payloads into the cache.",
    )
    parser.add_argument(
        "--skip-figures",
        action="store_true",
        help="Generate TSV/JSON tables only without rendering matplotlib PNGs.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    summary = run_full_pipeline(
        cache_dir=args.cache_dir,
        results_dir=args.output_dir,
        offline=args.offline,
        refresh_cache=args.refresh_cache,
        skip_figures=args.skip_figures,
    )
    iso = summary["isoforms"]
    st = summary["structure"]
    af = summary["alphafold"]
    va = summary["variants"]
    print(
        f"[OK] PPP2R2B audit complete -> {args.output_dir}\n"
        f"  Isoforms: {iso['uniprot_isoform_count']} UniProtKB isoforms | "
        f"{iso['ensembl_transcript_count']} Ensembl transcripts | "
        f"invariant core = {iso['invariant_core_length_aa']} aa "
        f"(from Q00005-1 pos {iso['canonical_core_start_1based']})\n"
        f"  RCSB PDB: PPP2R2B={st['paralog_pdb_counts']['PPP2R2B']} entries "
        f"(>=90% seq hits={st['q00005_seqsearch_90_count']}) | "
        f"PPP2R2A={st['paralog_pdb_counts']['PPP2R2A']} entries\n"
        f"  AlphaFold DB v6: {af['q00005_isoform_count']} Q00005 isoform models + P63151 control\n"
        f"  Variants: gnomAD LOEUF={va['gnomad_ppp2r2b']['oe_lof_upper_loeuf']} "
        f"(pLI={va['gnomad_ppp2r2b']['pli']}) | "
        f"ClinVar n={va['clinvar_total_count']} "
        f"(single-gene Pathogenic/LP={va['clinvar_single_gene_pathogenic_count']}, "
        f"multi-gene chr5 CNVs={va['clinvar_multigene_cnv_pathogenic_count']})"
    )


if __name__ == "__main__":
    main()
