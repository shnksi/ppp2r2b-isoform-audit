"""Publication-grade 300-DPI matplotlib figures for the PPP2R2B isoform structural audit."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

from ppp2r2b_audit.alphafold import AlphaFoldAuditResult
from ppp2r2b_audit.isoforms import IsoformAuditResult
from ppp2r2b_audit.structure import StructureAuditResult
from ppp2r2b_audit.variants import VariantAuditResult

# Colorblind-safe academic palette (Okabe-Ito inspired)
NAVY = "#1b4965"
TEAL = "#2a9d8f"
VERMILION = "#d55e00"
AMBER = "#e69f00"
SKY = "#56b4e9"
PLUM = "#882255"
SLATE = "#4a5568"
LIGHT_GRAY = "#edf2f7"
MID_GRAY = "#cbd5e0"


def _apply_pub_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.2,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#4a5568",
            "axes.linewidth": 0.8,
            "savefig.dpi": 300,
        }
    )


def plot_isoform_architecture_and_alphafold(
    iso_res: IsoformAuditResult,
    af_res: AlphaFoldAuditResult,
    out_path: Path,
) -> Path:
    """Figure 1: PPP2R2B isoform N-terminal architecture + AlphaFold v6 pLDDT & PAE audit."""
    _apply_pub_style()
    fig = plt.figure(figsize=(13.5, 9.6), constrained_layout=True)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.12, 1.0], width_ratios=[1.15, 1.0])

    # --- Panel A: Isoform N-terminal exon architecture aligned at ADIIST ---
    ax_a = fig.add_subplot(gs[0, 0])
    # Display all 7 Q00005 isoforms + PPP2R2A reference, aligned so ADIIST starts at x = 0
    rows_info: list[tuple[str, int, int, str, bool, bool, str]] = []
    for iso in iso_res.isoforms:
        short_note = ""
        if iso.isoform_id == "Q00005-1":
            short_note = "Bbeta1 (canonical, NM_181675.4)"
        elif iso.isoform_id == "Q00005-2":
            short_note = "Bbeta2 (mitochondrial, NM_181676.3)"
        elif iso.isoform_id == "Q00005-3":
            short_note = "WCFSQVKG Velcro (NM_001271899.1)"
        elif iso.isoform_id == "Q00005-4":
            short_note = "Upstream ext. (NM_001271900.2)"
        elif iso.isoform_id == "Q00005-5":
            short_note = "Variant-2 family (NM_181674.3)"
        elif iso.isoform_id == "Q00005-6":
            short_note = "E23->K12 alt exon (NM_181678.2)"
        elif iso.isoform_id == "Q00005-7":
            short_note = "Poly-Ser S10-S19 (no Ensembl GRCh38)"
        rows_info.append(
            (
                f"{iso.isoform_id} ({iso.length_aa} aa)",
                iso.nterm_length_aa,
                iso.core_length_aa,
                iso.divergence_class,
                iso.retains_velcro_motif,
                iso.has_poly_ser_tract,
                short_note,
            )
        )
    # Add PPP2R2A (P63151) reference at bottom
    rows_info.append(
        (
            "P63151 B55a (447 aa)",
            27,
            420,
            "Paralog template",
            True,
            False,
            "Experimental PDB template (3DW8/9C6B)",
        )
    )

    y_positions = np.arange(len(rows_info))[::-1]
    bar_h = 0.56
    for y, (label, n_len, c_len, dclass, has_velcro, has_poly_s, note) in zip(
        y_positions, rows_info, strict=True
    ):
        # Invariant 420-aa WD40 core bar [0, 420]
        core_color = "#b8d0e2" if dclass == "Paralog template" else NAVY
        ax_a.barh(y, c_len, left=0, height=bar_h, color=core_color, alpha=0.88, edgecolor="none")

        # N-terminal bar [-n_len, 0]
        if dclass == "Paralog template":
            nt_color = TEAL
        elif "Class B" in dclass:
            nt_color = VERMILION
        elif has_velcro:
            nt_color = TEAL
        elif "Q00005-2" in label:
            nt_color = AMBER
        elif "Q00005-6" in label:
            nt_color = PLUM
        else:
            nt_color = SKY

        ax_a.barh(y, n_len, left=-n_len, height=bar_h, color=nt_color, alpha=0.92, edgecolor="none")

        # For Class B, mark the embedded canonical Bbeta1 23-aa segment [-23, 0]
        if "Class B" in dclass:
            ax_a.barh(
                y,
                23,
                left=-23,
                height=bar_h,
                color=SKY,
                alpha=0.95,
                edgecolor="white",
                linewidth=0.6,
            )
        if has_poly_s:
            # Poly-Ser S10-S19 sits at 1-based 10..19 -> relative to core_start (130): -120..-111
            ax_a.barh(y, 10, left=-120, height=bar_h, color="#111111", alpha=0.85)

        ax_a.text(
            428,
            y,
            note,
            va="center",
            ha="left",
            fontsize=7.6,
            color="#2d3748",
        )

    # Overlay WD1-WD7 repeat ticks along the top of the invariant core
    for wd in iso_res.wd_repeats:
        # Convert canonical 1-based coords to ADIIST-anchored coordinates (pos - 24)
        w_start = max(0, wd.start_1based - 24)
        w_end = wd.end_1based - 24
        ax_a.axvspan(w_start, w_end, ymin=0.02, ymax=0.98, color=NAVY, alpha=0.06, zorder=0)
        ax_a.text(
            0.5 * (w_start + w_end),
            len(rows_info) - 0.18,
            wd.label.replace(" ", ""),
            ha="center",
            va="bottom",
            fontsize=7.2,
            color=NAVY,
            fontweight="bold",
        )

    ax_a.axvline(0, color="#1a202c", linestyle="--", linewidth=1.1, zorder=5)
    ax_a.text(
        -8,
        len(rows_info) - 0.18,
        "ADIIST ->",
        fontsize=7.3,
        color="#1a202c",
        fontweight="bold",
        ha="right",
        va="bottom",
    )
    ax_a.set_yticks(y_positions)
    ax_a.set_yticklabels([r[0] for r in rows_info], fontsize=8.3)
    ax_a.set_xlim(-142, 760)
    ax_a.set_ylim(-2.15, len(rows_info) + 0.35)
    ax_a.set_xlabel(
        "Residue coordinate anchored at invariant ADIIST core onset (0 = Q00005-1 Ala24)"
    )
    ax_a.set_title("A. PPP2R2B Isoform Architecture & N-Terminal Splicing Boundary")

    legend_handles_a = [
        mpatches.Patch(color=NAVY, label="Invariant WD40 core (420 aa)"),
        mpatches.Patch(color=SKY, label="Bbeta1 N-term (23 aa)"),
        mpatches.Patch(color=AMBER, label="Bbeta2 mito tail (26 aa)"),
        mpatches.Patch(color=TEAL, label="WCFSQVKG Velcro (iso3 / B55a)"),
        mpatches.Patch(color=PLUM, label="Iso6 alt exon (12 aa, E23->K)"),
        mpatches.Patch(color=VERMILION, label="Class B upstream extension"),
    ]
    ax_a.legend(
        handles=legend_handles_a,
        loc="lower center",
        frameon=True,
        facecolor="white",
        edgecolor=MID_GRAY,
        fontsize=7.2,
        ncol=3,
    )

    # --- Panel B: Aligned AlphaFold DB v6 per-residue pLDDT curves ---
    ax_b = fig.add_subplot(gs[0, 1])
    af_by_acc = {m.uniprot_accession: m for m in af_res.q00005_isoforms}
    af_by_acc[af_res.b55a_reference.uniprot_accession] = af_res.b55a_reference

    curves = [
        ("Q00005", "Q00005-1 (Bbeta1, 443 aa)", SKY, 2.0, "-"),
        ("Q00005-2", "Q00005-2 (Bbeta2 mito, 446 aa)", AMBER, 1.8, "-"),
        ("Q00005-3", "Q00005-3 (WCFSQVKG, 449 aa)", TEAL, 2.0, "-"),
        ("Q00005-5", "Q00005-5 (Var2/NM_181674, 509 aa)", VERMILION, 1.8, "-"),
        ("P63151", "P63151 (B55a ref, 447 aa)", SLATE, 1.4, "--"),
    ]
    ax_b.axhspan(0, 50, color="#fed7d7", alpha=0.28, zorder=0)
    ax_b.axhspan(70, 90, color="#ebf8ff", alpha=0.30, zorder=0)
    ax_b.axhspan(90, 100, color="#c6f6d5", alpha=0.25, zorder=0)

    for acc, lbl, col, lw, ls in curves:
        m = af_by_acc[acc]
        x = np.arange(1, m.length_aa + 1) - m.core_start_1based
        y = np.asarray(m.plddt_per_residue)
        ax_b.plot(x, y, label=lbl, color=col, linewidth=lw, linestyle=ls, alpha=0.92)

    ax_b.axvline(0, color="#1a202c", linestyle="--", linewidth=1.1)
    ax_b.axhline(50, color="#c53030", linestyle=":", linewidth=0.9, alpha=0.7)
    ax_b.axhline(70, color="#2b6cb0", linestyle=":", linewidth=0.9, alpha=0.7)
    ax_b.set_xlim(-95, 425)
    ax_b.set_ylim(18, 104)
    ax_b.set_xlabel("Residue coordinate anchored at ADIIST core onset (0)")
    ax_b.set_ylabel("AlphaFold DB v6 per-residue pLDDT")
    ax_b.set_title("B. AlphaFold v6 Confidence Cliff at the Splicing Boundary")
    ax_b.text(-91, 21, "Very low (<50:\ndisordered)", fontsize=7.4, color="#9b2c2c")
    ax_b.text(
        -91,
        96.5,
        "Very high (>=90)",
        fontsize=7.5,
        color="#22543d",
        fontweight="bold",
        bbox={
            "boxstyle": "round,pad=0.2",
            "facecolor": "#f0fff4",
            "edgecolor": "#9ae6b4",
            "alpha": 0.9,
        },
    )
    ax_b.legend(
        loc="lower right", frameon=True, facecolor="white", edgecolor=MID_GRAY, fontsize=7.5
    )

    # --- Panel C: Inter-region PAE vs N-term pLDDT across all 7 isoforms + P63151 ---
    ax_c = fig.add_subplot(gs[1, 0])
    all_models = [*af_res.q00005_isoforms, af_res.b55a_reference]
    labels_c = [
        ("Q00005-1" if m.uniprot_accession == "Q00005" else m.uniprot_accession) for m in all_models
    ]
    x_idx = np.arange(len(all_models))
    width = 0.27

    inter_pae = [m.inter_nterm_core_pae_mean for m in all_models]
    intra_nt_pae = [m.intra_nterm_pae_mean for m in all_models]
    intra_core_pae = [m.intra_core_pae_mean for m in all_models]

    b1 = ax_c.bar(
        x_idx - width, intra_core_pae, width=width, color=NAVY, label="Intra-WD40 core PAE (420 aa)"
    )
    ax_c.bar(x_idx, intra_nt_pae, width=width, color=AMBER, label="Intra-N-term PAE")
    b3 = ax_c.bar(
        x_idx + width,
        inter_pae,
        width=width,
        color=VERMILION,
        label="Inter-region PAE (N-term <-> Core)",
    )

    for bars in (b1, b3):
        for bar in bars:
            val = bar.get_height()
            ax_c.text(
                bar.get_x() + bar.get_width() / 2.0,
                val + 0.45,
                f"{val:.1f}",
                ha="center",
                va="bottom",
                fontsize=7.0,
                color="#2d3748",
            )

    ax_c.set_xticks(x_idx)
    ax_c.set_xticklabels(labels_c, rotation=22, ha="right", fontsize=8.3)
    ax_c.set_ylim(0, 30.5)
    ax_c.set_ylabel("Mean Predicted Aligned Error (PAE, Å)")
    ax_c.set_title("C. Domain-Pair PAE Across All 7 PPP2R2B Isoforms & B55a Control")
    ax_c.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=MID_GRAY, fontsize=7.6)

    # --- Panel D: Side-by-side PAE heatmaps for Q00005-3 (Velcro) vs Q00005-5 (Var2/NM_181674) ---
    gs_d = gs[1, 1].subgridspec(1, 2, wspace=0.22)
    for col_i, (acc, title_str, nt_end) in enumerate(
        [
            ("Q00005-3", "D1. Q00005-3 (WCFSQVKG)\nN-term 1-29 anchored (PAE 13.7 Å)", 29),
            ("Q00005-5", "D2. Q00005-5 (NM_181674.3)\nN-term 1-89 unanchored (PAE 23.4 Å)", 89),
        ]
    ):
        ax_h = fig.add_subplot(gs_d[0, col_i])
        mat = af_res.pae_matrices[acc]
        im = ax_h.imshow(mat, cmap="Greens_r", vmin=0.0, vmax=30.0, origin="upper", aspect="equal")
        ax_h.axvline(nt_end, color=VERMILION, linestyle="--", linewidth=1.0)
        ax_h.axhline(nt_end, color=VERMILION, linestyle="--", linewidth=1.0)
        ax_h.set_title(title_str, fontsize=8.8)
        ax_h.set_xlabel("Scored residue")
        if col_i == 0:
            ax_h.set_ylabel("Aligned residue")
        if col_i == 1:
            cbar = fig.colorbar(im, ax=ax_h, fraction=0.048, pad=0.04)
            cbar.set_label("PAE (Å)", fontsize=8.0)
            cbar.ax.tick_params(labelsize=7.5)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_holoenzyme_interface_conservation(
    iso_res: IsoformAuditResult,
    struct_res: StructureAuditResult,
    out_path: Path,
) -> Path:
    """Figure 2: 3D PP2A-B55 contact map, B55a-vs-B55b conservation, and N-term distances."""
    _apply_pub_style()
    fig = plt.figure(figsize=(13.5, 9.4), constrained_layout=True)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.12, 1.0], width_ratios=[1.15, 1.0])

    # --- Panel A: Sequence-coordinate holoenzyme contact & disorder map (full width top) ---
    ax_a = fig.add_subplot(gs[0, :])
    audit_by_id = {f"{a.pdb_id}:{a.chain_b}": a for a in struct_res.holoenzyme_audits}
    a_3dw8 = audit_by_id["3DW8:B"]
    a_8so0 = audit_by_id["8SO0:B"]
    a_9c6b = audit_by_id["9C6B:B"]
    a_9mzw = audit_by_id["9MZW:B"]

    # Shade alternatively spliced N-term region (B55a 1..27 <-> Q00005-1 1..23)
    ax_a.axvspan(1, 27.5, color=AMBER, alpha=0.18, zorder=0)
    ax_a.axvline(27.5, color=VERMILION, linestyle="--", linewidth=1.1, zorder=4)

    # Shade WD1-WD7 repeats (mapped from Q00005-1 + 4 -> B55a coordinates)
    for wd in iso_res.wd_repeats:
        w_s = wd.start_1based + 4
        w_e = wd.end_1based + 4
        ax_a.axvspan(w_s, w_e, color=NAVY, alpha=0.055, zorder=0)
        ax_a.text(
            0.5 * (w_s + w_e),
            7.55,
            wd.label,
            ha="center",
            va="bottom",
            fontsize=7.7,
            color=NAVY,
            fontweight="bold",
        )

    tracks: list[tuple[float, str, list[int], str]] = [
        (6.5, "PP2A-A (PPP2R1A) union <4.5 Å", list(struct_res.union_contacts_a_b55a), NAVY),
        (5.5, "PP2A-C (Cryo-EM w/ C-tail)", list(struct_res.union_contacts_c_cryoem_b55a), TEAL),
        (4.5, "PP2A-C (X-ray 3DW8, no C-tail)", list(a_3dw8.contacts_c_b55a), "#718096"),
        (3.5, "p107 substrate (9C6B chain D)", list(a_9c6b.contacts_d_b55a), VERMILION),
        (2.5, "FAM122A inhibitor (8SO0 chain D)", list(a_8so0.contacts_d_b55a), PLUM),
        (1.5, "Blade-7 Velcro contacts (B55a 8-20)", list(a_9c6b.velcro_core_contacts_b55a), AMBER),
    ]

    for y_val, _, res_list, col in tracks:
        ax_a.hlines(y_val, 1, 447, color=LIGHT_GRAY, linewidth=5.5, zorder=1)
        if res_list:
            ax_a.vlines(res_list, y_val - 0.30, y_val + 0.30, color=col, linewidth=2.0, zorder=3)

    # Track 0.5: B55a vs B55b sequence differences along core (28..447) + N-term (1..27)
    ax_a.hlines(0.5, 1, 447, color=LIGHT_GRAY, linewidth=5.5, zorder=1)
    diff_res = [
        pos for pos, pair in struct_res.b55a_to_b55b_alignment.items() if not pair.is_identical
    ]
    ax_a.vlines(diff_res, 0.22, 0.78, color="#2d3748", linewidth=1.3, alpha=0.85, zorder=3)

    # Track -0.5: Experimental missing/disordered residues across the 4 structures
    ax_a.hlines(-0.5, 1, 447, color=LIGHT_GRAY, linewidth=5.5, zorder=1)
    missing_union: set[int] = set()
    for aud in (a_3dw8, a_8so0, a_9c6b, a_9mzw):
        for s, e in aud.b55a_missing_ranges:
            missing_union.update(range(s, e + 1))
    ax_a.vlines(sorted(missing_union), -0.78, -0.22, color="#c53030", linewidth=2.0, zorder=3)

    yticks = [6.5, 5.5, 4.5, 3.5, 2.5, 1.5, 0.5, -0.5]
    ylabels = [
        "PP2A-A (PPP2R1A) <4.5 Å",
        "PP2A-C (Cryo-EM + C-tail)",
        "PP2A-C (3DW8 X-ray)",
        "p107 substrate (9C6B)",
        "FAM122A inhibitor (8SO0)",
        "Intramol. Velcro target (Blade 7)",
        "B55a vs B55b mismatches",
        "Unobserved/disordered (4 PDBs)",
    ]
    ax_a.set_yticks(yticks)
    ax_a.set_yticklabels(ylabels, fontsize=8.4)
    ax_a.set_xlim(1, 447)
    ax_a.set_ylim(-1.15, 8.2)
    ax_a.set_xlabel(
        "PPP2R2A (B55a, P63151) residue number (invariant core pos >= 28 maps to Q00005-1 pos - 4)"
    )
    ax_a.set_title(
        "A. Experimental 3D PP2A-B55 Holoenzyme Contact Footprints, "
        "Sequence Divergence & Structural Disorder"
    )
    ax_a.text(
        14,
        7.05,
        "Alt N-term\n(0 A/C/D\ncontacts)",
        ha="center",
        va="top",
        fontsize=7.4,
        color="#9c4221",
        fontweight="bold",
        bbox={
            "boxstyle": "round,pad=0.22",
            "facecolor": "#fffaf0",
            "edgecolor": AMBER,
            "alpha": 0.9,
        },
    )

    # --- Panel B: Zone-stratified B55a-vs-B55b sequence identity ---
    ax_b = fig.add_subplot(gs[1, 0])
    # Select 7 clean non-redundant bars in biological order
    short_labels = {
        "Alternatively spliced N-terminal region (B55a 1-27 / B55b 1-23)": (
            "Alt N-terminal exon\n(B55a 1-27 / B55b 1-23)"
        ),
        "Non-interface WD40 core (excluding A/C/D contacts)": "Non-interface WD40 core",
        "PP2A-C (PPP2CA) catalytic interface (Cryo-EM union: 8SO0/9C6B/9MZW)": (
            "PP2A-C catalytic interface\n(Cryo-EM union)"
        ),
        "PP2A-A (PPP2R1A) scaffold interface (union across 4 PDBs)": (
            "PP2A-A scaffold interface\n(4-PDB union)"
        ),
        "Classical acidic substrate-binding groove (Xu et al. 2008)": (
            "Acidic substrate groove\n(Xu et al. 2008)"
        ),
        "FAM122A inhibitor interface (8SO0 chain D)": "FAM122A inhibitor pocket\n(8SO0 chain D)",
        "p107 (RBL1) substrate interface (9C6B chain D)": "p107 substrate pocket\n(9C6B chain D)",
    }
    zone_map = {z.zone_name: z for z in struct_res.zone_conservation}
    chosen_keys = list(short_labels.keys())
    y_b = np.arange(len(chosen_keys))
    vals_b = [zone_map[k].identity_pct for k in chosen_keys]
    colors_b = [AMBER, SLATE, TEAL, NAVY, SKY, PLUM, VERMILION]

    bars = ax_b.barh(y_b, vals_b, height=0.62, color=colors_b, alpha=0.90)
    for bar, key in zip(bars, chosen_keys, strict=True):
        z = zone_map[key]
        denom = z.b55a_residue_count if key.startswith("Alternatively") else z.aligned_pair_count
        ax_b.text(
            min(z.identity_pct + 1.6, 102.5),
            bar.get_y() + bar.get_height() / 2.0,
            f"{z.identity_pct:.1f}% ({z.identical_count}/{denom})",
            va="center",
            ha="left",
            fontsize=8.0,
            color="#1a202c",
            fontweight="bold" if z.identity_pct == 100.0 or z.identity_pct < 20.0 else "normal",
        )

    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels([short_labels[k] for k in chosen_keys], fontsize=8.2)
    ax_b.set_xlim(0, 126)
    ax_b.set_xlabel("PPP2R2A (B55a) vs. canonical PPP2R2B (B55b1) amino acid identity (%)")
    ax_b.set_title("B. Paralog Conservation Across Holoenzyme Structural Zones")

    # --- Panel C: Minimum 3D heavy-atom distance of B55a N-term (8..40) in 9C6B ---
    ax_c = fig.add_subplot(gs[1, 1])
    prof = struct_res.nterm_distance_profile
    xs = [r.b55a_pos for r in prof]
    ax_c.axvspan(12, 19, color=TEAL, alpha=0.14, label="WCFSQVKG Velcro (12-19)")
    ax_c.axvline(27.5, color=VERMILION, linestyle="--", linewidth=1.0)
    ax_c.axhline(4.5, color="#1a202c", linestyle=":", linewidth=1.0, label="4.5 Å contact cutoff")

    ax_c.plot(
        xs,
        [r.min_dist_pp2a_a for r in prof],
        color=NAVY,
        marker="o",
        markersize=3.2,
        linewidth=1.7,
        label="Min dist to PP2A-A (PPP2R1A)",
    )
    ax_c.plot(
        xs,
        [r.min_dist_pp2a_c for r in prof],
        color=TEAL,
        marker="s",
        markersize=3.2,
        linewidth=1.7,
        label="Min dist to PP2A-C (PPP2CA)",
    )
    ax_c.plot(
        xs,
        [r.min_dist_p107_d for r in prof],
        color=VERMILION,
        marker="^",
        markersize=3.4,
        linewidth=1.7,
        label="Min dist to p107 substrate",
    )
    ax_c.plot(
        xs,
        [r.min_dist_core_ge35 for r in prof],
        color=AMBER,
        marker="d",
        markersize=3.4,
        linewidth=1.9,
        label="Min dist to WD40 core (>=35)",
    )

    ax_c.set_xlim(7, 41)
    ax_c.set_ylim(0, 50)
    ax_c.set_xlabel("Observed B55a (P63151) N-terminal residue number (9C6B)")
    ax_c.set_ylabel("Minimum heavy-atom distance (Å)")
    ax_c.set_title("C. 3D Separation of N-Terminus from PP2A Partners vs. Blade-7 Core")
    ax_c.text(
        28.1, 8.2, "ADIIST\ncore ->", fontsize=7.8, color=VERMILION, fontweight="bold", va="bottom"
    )
    ax_c.legend(
        loc="upper right", frameon=True, facecolor="white", edgecolor=MID_GRAY, fontsize=7.2
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_genetic_constraint_and_clinvar(
    var_res: VariantAuditResult,
    struct_res: StructureAuditResult,
    out_path: Path,
) -> Path:
    """Figure 3: gnomAD constraint, ClinVar audit, and coding variant structural mapping."""
    _apply_pub_style()
    fig = plt.figure(figsize=(13.5, 8.6), constrained_layout=True)
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.05], width_ratios=[1.0, 1.15])

    # --- Panel A: gnomAD o/e with 90% CI for PPP2R2B vs PPP2R2A ---
    ax_a = fig.add_subplot(gs[0, 0])
    gb = var_res.gnomad_ppp2r2b
    ga = var_res.gnomad_ppp2r2a_control

    cats = ["pLoF (LOEUF)", "Missense", "Synonymous\n(neutral control)"]
    x_pos = np.arange(len(cats))
    offset = 0.18

    b_oe = [gb.oe_lof, gb.oe_mis, gb.oe_syn]
    b_err_lo = [gb.oe_lof - gb.oe_lof_lower, gb.oe_mis - gb.oe_mis_lower, 0.0]
    b_err_hi = [gb.oe_lof_upper_loeuf - gb.oe_lof, gb.oe_mis_upper - gb.oe_mis, 0.0]

    a_oe = [ga.oe_lof, ga.oe_mis, ga.oe_syn]
    a_err_lo = [ga.oe_lof - ga.oe_lof_lower, ga.oe_mis - ga.oe_mis_lower, 0.0]
    a_err_hi = [ga.oe_lof_upper_loeuf - ga.oe_lof, ga.oe_mis_upper - ga.oe_mis, 0.0]

    ax_a.axhline(
        1.0,
        color=SLATE,
        linestyle="--",
        linewidth=0.9,
        alpha=0.7,
        label="Neutral expectation (o/e = 1.0)",
    )
    ax_a.axhline(
        0.35,
        color=VERMILION,
        linestyle=":",
        linewidth=0.9,
        alpha=0.8,
        label="Strong LoF constraint (LOEUF < 0.35)",
    )

    ax_a.bar(
        x_pos - offset,
        b_oe,
        width=0.32,
        color=NAVY,
        alpha=0.9,
        label=f"PPP2R2B (pLI={gb.pli:.3f}, LOEUF={gb.oe_lof_upper_loeuf:.3f})",
    )
    ax_a.errorbar(
        x_pos[:2] - offset,
        b_oe[:2],
        yerr=[b_err_lo[:2], b_err_hi[:2]],
        fmt="none",
        ecolor="#1a202c",
        elinewidth=1.2,
        capsize=4,
    )
    ax_a.bar(
        x_pos + offset,
        a_oe,
        width=0.32,
        color=TEAL,
        alpha=0.88,
        label=f"PPP2R2A control (pLI={ga.pli:.3f}, LOEUF={ga.oe_lof_upper_loeuf:.3f})",
    )
    ax_a.errorbar(
        x_pos[:2] + offset,
        a_oe[:2],
        yerr=[a_err_lo[:2], a_err_hi[:2]],
        fmt="none",
        ecolor="#1a202c",
        elinewidth=1.2,
        capsize=4,
    )

    for idx, (vb, va) in enumerate(zip(b_oe, a_oe, strict=True)):
        top_b = gb.oe_lof_upper_loeuf if idx == 0 else (gb.oe_mis_upper if idx == 1 else vb)
        top_a = ga.oe_lof_upper_loeuf if idx == 0 else (ga.oe_mis_upper if idx == 1 else va)
        ax_a.text(
            idx - offset,
            top_b + 0.03,
            f"{vb:.2f}",
            ha="center",
            va="bottom",
            fontsize=7.8,
            color=NAVY,
            fontweight="bold",
        )
        ax_a.text(
            idx + offset,
            top_a + 0.03,
            f"{va:.2f}",
            ha="center",
            va="bottom",
            fontsize=7.8,
            color=TEAL,
            fontweight="bold",
        )

    ax_a.set_xticks(x_pos)
    ax_a.set_xticklabels(cats, fontsize=8.5)
    ax_a.set_ylim(0, 1.32)
    ax_a.set_ylabel("gnomAD Observed / Expected (o/e, 90% CI)")
    ax_a.set_title("A. gnomAD Purifying Selection Constraint (PPP2R2B vs. PPP2R2A)")
    ax_a.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=MID_GRAY, fontsize=7.3)

    # --- Panel B: ClinVar classification breakdown separating multi-gene CNVs ---
    ax_b = fig.add_subplot(gs[0, 1])
    sig_groups = [
        ("Single-gene Pathogenic / LP", var_res.clinvar_single_gene_pathogenic_count, VERMILION),
        ("Multi-gene chr5 CNV (Pathogenic)", var_res.clinvar_multigene_cnv_pathogenic_count, PLUM),
        (
            "Uncertain significance (VUS)",
            var_res.clinvar_by_significance.get("Uncertain significance", 0),
            AMBER,
        ),
        (
            "Conflicting classifications",
            var_res.clinvar_by_significance.get("Conflicting classifications of pathogenicity", 0),
            SKY,
        ),
        ("Likely benign", var_res.clinvar_by_significance.get("Likely benign", 0), TEAL),
        ("Benign", var_res.clinvar_by_significance.get("Benign", 0), NAVY),
        (
            "Other / unprovided / unflagged",
            sum(
                v
                for k, v in var_res.clinvar_by_significance.items()
                if k
                not in {
                    "Pathogenic",
                    "Likely pathogenic",
                    "Uncertain significance",
                    "Conflicting classifications of pathogenicity",
                    "Likely benign",
                    "Benign",
                }
            ),
            MID_GRAY,
        ),
    ]
    y_sig = np.arange(len(sig_groups))[::-1]
    counts_sig = [g[1] for g in sig_groups]
    cols_sig = [g[2] for g in sig_groups]
    bars_sig = ax_b.barh(y_sig, counts_sig, height=0.62, color=cols_sig, alpha=0.90)
    for bar, (_, cnt, _) in zip(bars_sig, sig_groups, strict=True):
        ax_b.text(
            cnt + 1.2,
            bar.get_y() + bar.get_height() / 2.0,
            f"{cnt} ({100.0 * cnt / var_res.clinvar_total_count:.1f}%)",
            va="center",
            ha="left",
            fontsize=8.2,
            fontweight="bold" if cnt == 0 or cnt >= 12 else "normal",
            color="#9b2c2c" if cnt == 0 else "#1a202c",
        )
    ax_b.set_yticks(y_sig)
    ax_b.set_yticklabels([g[0] for g in sig_groups], fontsize=8.3)
    ax_b.set_xlim(0, max(counts_sig) + 18)
    ax_b.set_xlabel(
        f"ClinVar record count (total n = {var_res.clinvar_total_count} under PPP2R2B[gene])"
    )
    ax_b.set_title("B. ClinVar Classification Audit: Zero Single-Gene Coding Pathogenic Variants")

    # --- Panel C: Positional mapping of ClinVar NM_181675 & UniProt variants on Q00005-1 ---
    ax_c = fig.add_subplot(gs[1, :])
    ax_c.axvspan(1, 23.5, color=AMBER, alpha=0.18, label="Alt N-term exon (1-23)")
    ax_c.axvline(23.5, color=VERMILION, linestyle="--", linewidth=1.0)

    # Map B55a contact sets to Q00005-1 coordinates (pos - 4 for core >=28)
    def _to_q5(b55a_positions: tuple[int, ...]) -> list[int]:
        out = []
        for p in b55a_positions:
            pair = struct_res.b55a_to_b55b_alignment.get(p)
            if pair and pair.b55b_pos is not None:
                out.append(pair.b55b_pos)
        return sorted(out)

    q5_a = _to_q5(struct_res.union_contacts_a_b55a)
    q5_c = _to_q5(struct_res.union_contacts_c_cryoem_b55a)
    q5_d = _to_q5(struct_res.union_contacts_d_b55a)

    # Bottom contact strips
    ax_c.vlines(q5_a, -0.42, -0.18, color=NAVY, linewidth=2.1, label="PP2A-A interface")
    ax_c.vlines(q5_c, -0.72, -0.48, color=TEAL, linewidth=2.1, label="PP2A-C interface (Cryo-EM)")
    ax_c.vlines(q5_d, -1.02, -0.78, color=VERMILION, linewidth=2.1, label="p107 / FAM122A groove")
    ax_c.axhline(0, color=SLATE, linewidth=0.8)

    # Count ClinVar coding variants per residue by clinical significance group
    pos_counts_vus: dict[int, int] = {}
    pos_counts_benign: dict[int, int] = {}
    pos_counts_other: dict[int, int] = {}
    for rec in var_res.clinvar_records:
        if rec.protein_pos_q00005 is None:
            continue
        p = rec.protein_pos_q00005
        sl = rec.clinical_significance.lower()
        if "uncertain" in sl or "conflicting" in sl:
            pos_counts_vus[p] = pos_counts_vus.get(p, 0) + 1
        elif "benign" in sl:
            pos_counts_benign[p] = pos_counts_benign.get(p, 0) + 1
        else:
            pos_counts_other[p] = pos_counts_other.get(p, 0) + 1

    all_var_pos = sorted(set(pos_counts_vus) | set(pos_counts_benign) | set(pos_counts_other))
    for p in all_var_pos:
        c_v = pos_counts_vus.get(p, 0)
        c_b = pos_counts_benign.get(p, 0)
        c_o = pos_counts_other.get(p, 0)
        bottom = 0
        if c_v:
            ax_c.bar(p, c_v, bottom=bottom, width=2.2, color=AMBER, edgecolor="none", alpha=0.92)
            bottom += c_v
        if c_b:
            ax_c.bar(p, c_b, bottom=bottom, width=2.2, color=TEAL, edgecolor="none", alpha=0.85)
            bottom += c_b
        if c_o:
            ax_c.bar(p, c_o, bottom=bottom, width=2.2, color=MID_GRAY, edgecolor="none", alpha=0.92)

    # Annotate UniProt curated natural variants (G36V, R138P)
    for uv in var_res.uniprot_natural_variants:
        y_uv = 2.95 if uv.position_q00005 == 138 else 2.25
        ax_c.scatter([uv.position_q00005], [y_uv], color=PLUM, s=55, zorder=6, marker="D")
        lbl_uv = f"UniProt p.{uv.ref_aa}{uv.position_q00005}{uv.alt_aa}"
        if uv.position_q00005 == 138:
            lbl_uv += " (ID/autism case, 9.1 Å to A)"
            text_xy = (uv.position_q00005 + 18, 2.75)
        else:
            lbl_uv += " (rs11547494)"
            text_xy = (uv.position_q00005 + 12, 2.48)
        ax_c.annotate(
            lbl_uv,
            xy=(uv.position_q00005, y_uv),
            xytext=text_xy,
            fontsize=7.8,
            color=PLUM,
            fontweight="bold",
            arrowprops={"arrowstyle": "->", "color": PLUM, "lw": 0.9},
        )

    # Add dummy patches for bar colors in legend
    extra_handles = [
        mpatches.Patch(color=AMBER, label="ClinVar VUS / Conflicting"),
        mpatches.Patch(color=TEAL, label="ClinVar Benign / Likely benign"),
        mpatches.Patch(color=MID_GRAY, label="ClinVar Unclassified"),
    ]
    existing_h, existing_l = ax_c.get_legend_handles_labels()
    ax_c.legend(
        handles=existing_h + extra_handles,
        loc="upper right",
        ncol=4,
        frameon=True,
        facecolor="white",
        edgecolor=MID_GRAY,
        fontsize=7.3,
    )

    ax_c.set_xlim(1, 443)
    ax_c.set_ylim(-1.15, 3.85)
    ax_c.set_yticks([0, 1, 2, 3])
    ax_c.set_xlabel("Canonical PPP2R2B (Q00005-1 / NM_181675.4) residue position")
    ax_c.set_ylabel("ClinVar variants / residue")
    ax_c.set_title(
        "C. Structural Distribution of ClinVar NM_181675 Coding Variants "
        "(n = 85) & UniProt Natural Variants"
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path
