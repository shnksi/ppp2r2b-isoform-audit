"""End-to-end offline reproducibility test verifying all TSV, JSON, and PNG deliverables."""

from __future__ import annotations

import json
from pathlib import Path

from ppp2r2b_audit.config import DEFAULT_CACHE_DIR, DEFAULT_RESULTS_DIR
from ppp2r2b_audit.pipeline import run_full_pipeline

EXPECTED_FILES = (
    "isoforms_catalog.tsv",
    "ensembl_transcripts.tsv",
    "b55_paralog_identity.tsv",
    "pdb_catalog.tsv",
    "holoenzyme_interfaces.tsv",
    "interface_zone_conservation.tsv",
    "interface_substitutions.tsv",
    "nterm_distance_profile.tsv",
    "alphafold_isoform_metrics.tsv",
    "clinvar_variants.tsv",
    "gnomad_constraint.tsv",
    "audit_summary.json",
    "fig1_isoform_architecture_alphafold.png",
    "fig2_holoenzyme_interface_conservation.png",
    "fig3_genetic_constraint_clinvar.png",
)


def test_full_pipeline_reproduces_offline_identically(tmp_path: Path) -> None:
    out_dir = tmp_path / "results"
    summary = run_full_pipeline(
        cache_dir=DEFAULT_CACHE_DIR,
        results_dir=out_dir,
        offline=True,
        skip_figures=False,
    )

    for filename in EXPECTED_FILES:
        generated = out_dir / filename
        assert generated.exists(), f"Missing generated output: {filename}"
        assert generated.stat().st_size > 100, f"Output unexpectedly small: {filename}"

    # Verify generated summary JSON matches the committed results/audit_summary.json identically
    generated_json = json.loads((out_dir / "audit_summary.json").read_text(encoding="utf-8"))
    committed = json.loads((DEFAULT_RESULTS_DIR / "audit_summary.json").read_text(encoding="utf-8"))
    assert generated_json == committed
    assert summary["isoforms"]["invariant_core_length_aa"] == 420
