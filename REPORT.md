# Structural and Holoenzyme Interface Audit of Human *PPP2R2B* (PP2A B55β) Alternative Isoforms

**Open Computational Structural Biology Study · Reproducible Offline Analysis**

## Executive Summary

Alternative 5′ splicing at the human *PPP2R2B* (SCA12) locus generates seven UniProtKB-curated protein isoforms (`Q00005-1` through `Q00005-7`) spanning 432 to 549 amino acids. This study provides a fully reproducible, structure-first computational audit of how *PPP2R2B* alternative splicing maps onto the 3D architecture of the protein phosphatase 2A (PP2A) heterotrimeric holoenzyme, AlphaFold DB v6 confidence and domain-pair error profiles, and human population/clinical genetic variation. It serves as the protein-structure and holoenzyme-interface companion to transcript-level RNA-seq splicing analyses of *PPP2R2B* (including the `NM_181674` / `ENST00000394414` variant-2 transcript family).

**Five verified empirical findings:**

1. **All seven curated human *PPP2R2B* protein isoforms share an exact, 100% invariant 420-residue WD40 β-propeller core (`ADIISTVEFNHT…`, canonical `Q00005-1` residues 24–443).** Splicing divergence is strictly restricted to the N-terminal segment preceding `Ala24` and splits into two structural classes: **Class A** alternative exon replacements (`Q00005-1` [Bβ1, 443 aa], mitochondrial-targeting `Q00005-2` [Bβ2, 446 aa], `WCFSQVKG`-bearing `Q00005-3` [449 aa], and `E23→K12` `Q00005-6` [432 aa]) and **Class B** upstream extensions prepended to intact canonical Bβ1 (`Q00005-4` [501 aa], variant-2 family `Q00005-5` [509 aa, `ENST00000394414.6` / `NM_181674.3`], and poly-serine `Q00005-7` [549 aa, no current GRCh38 Ensembl match]).
2. **No experimental 3D structure exists for human *PPP2R2B* (nor *PPP2R2C* or *PPP2R2D*) in RCSB PDB.** Both exact UniProt accession queries (`Q00005`, `Q9Y2T4`, `Q66LE6`) and an RCSB sequence search at `≥90%` identity against `Q00005` return **0** entries. All **10** experimental B55-family holoenzyme structures in RCSB PDB contain human paralog **PPP2R2A** (B55α, `P63151`; 85.33% full-length and 89.29% WD40-core identity to canonical `Q00005-1`).
3. **Zero alternatively spliced N-terminal residues make direct `<4.5 Å` heavy-atom contact with PP2A-A (`PPP2R1A`), PP2A-C (`PPP2CA`), bound substrate (`p107`), or bound inhibitor (`FAM122A`).** Across four high-resolution experimental PP2A-B55α holoenzyme structures (`3DW8` X-ray 2.85 Å; `8SO0` Cryo-EM +FAM122A 2.80 Å; `9C6B` Cryo-EM +p107 2.60 Å; `9MZW` Cryo-EM apo 3.16 Å), observed B55α N-terminal residues (`8–27`) remain physically separated from PP2A-A (`≥24.8 Å`), PP2A-C (`≥21.2 Å`), and `p107` (`≥15.2 Å`). In contrast, the experimentally resolved substrate/inhibitor pockets are **100.0% conserved** between B55α and B55β (`23/23` `p107` contacts in `9C6B`; `17/17` `FAM122A` contacts in `8SO0`; `28/28` union), while PP2A-A (`42/48`, `87.5%`) and Cryo-EM PP2A-C (`28/31`, `90.3%`) interfaces match the non-interface WD40 core (`285/321`, `88.8%`).
4. **AlphaFold DB v6 reveals an intramolecular Blade-7 "Velcro" dichotomy across the seven *PPP2R2B* isoforms.** In experimental B55α structures, residues `12–19` (`WCFSQVKG`) pack at `2.5–3.5 Å` exclusively against Blade 7 (`375–392`, `424–445`) to close the 7-bladed β-propeller while `1–7` are universally disordered. Among all seven *PPP2R2B* isoforms, **only `Q00005-3`** retains `WCFSQVKG` (`14–21`), folding onto experimental `9C6B` `12–19` at **0.69 Å Cα RMSD** with the highest N-terminal confidence (`mean pLDDT 67.95`, `median 72.75`) and lowest inter-region PAE (`13.67 Å`). Conversely, canonical `Q00005-1` (Bβ1) and all three Class B upstream extensions—including variant-2 family `Q00005-5` (`NM_181674.3`, 89-aa N-terminus)—exhibit predicted intrinsically disordered, unanchored N-terminal tails (`mean pLDDT 38.3–41.2`, `median 32.4–33.0`, `inter-region PAE 22.7–25.2 Å`) fused to an ultra-confident invariant WD40 core (`mean pLDDT 92.3–93.6`, `core Cα RMSD 1.00–1.67 Å` vs. `9C6B`).
5. **Strong human purifying selection contrasts with an absence of single-gene coding pathogenic classifications in ClinVar.** gnomAD v4 shows strong loss-of-function intolerance (`pLI = 1.000`, `LOEUF = 0.228`, `5` observed vs. `46.05` expected pLoF) and missense constraint (`mis_z = 3.70`, `o/e = 0.638`; synonymous control `syn_z = -0.34`). Yet across all `138` ClinVar entries indexed under `PPP2R2B[gene]`, **0** single-gene coding SNVs or indels are classified `Pathogenic` or `Likely pathogenic` (all `12` `Pathogenic` entries are multi-megabase chr5 CNVs; `71` are VUS).

**Scope & non-overclaiming note:** These structural results establish that *PPP2R2B* N-terminal splicing modulates extrapropeller targeting/extension geometry and Blade-7 Velcro closure rather than rewriting the core PP2A-A/C/substrate contact footprint. They do **not** establish a disease mechanism for SCA12 or imply any therapeutic strategy; functional consequences of disordered N-terminal extensions on subcellular trafficking, liquid–liquid phase behavior, or non-canonical interactors cannot be excluded from static monomer or B55α-template holoenzyme structures alone.

---

## 1. Isoform Catalog and Exon Divergence Boundary (`Q00005` & `ENSG00000156475`)

Human *PPP2R2B* (`ENSG00000156475`, GRCh38 `chr5:146580742-147084784`, minus strand, 504 kb locus) encodes **37** Ensembl transcripts: **23** `protein_coding`, **9** `nonsense_mediated_decay`, and **5** `protein_coding_CDS_not_defined` ([ensembl_transcripts.tsv](results/ensembl_transcripts.tsv)). UniProtKB Swiss-Prot entry `Q00005` (`2ABB_HUMAN`) curates **7** protein isoforms (`Q00005-1` through `Q00005-7`) ([isoforms_catalog.tsv](results/isoforms_catalog.tsv)).

Exact residue-by-residue suffix comparison across all seven isoforms identifies an **exact 420-residue invariant C-terminal core** beginning at `ADIISTVEFNHT…` (canonical `Q00005-1` `Ala24–Asn443`, spanning 94.8% of canonical Bβ1 and encompassing all seven annotated WD40 repeats except the first two residues `Thr22–Glu23` of `WD 1 [22..61]`). Six of the seven isoforms also share the `TE` dipeptide immediately preceding `ADIIST` (422 invariant C-terminal residues), whereas `Q00005-6` uniquely replaces `1..23` (`…TE`) with a 12-aa exon terminating in `Lys12` (`MNYPDENTYGNK`), creating a charge reversal (`E23 → K12`) at the boundary of `WD 1`.

| UniProt Isoform | Length (aa) | Alt N-Term (aa) | Core Start (`ADIIST`) | Structural Class | `WCFSQVKG` Velcro? | Matched Ensembl GRCh38 Transcripts (`n`) | RefSeq mRNA Xrefs |
|---|---:|---:|---:|---|:---:|---|---|
| `Q00005-1` (`Bβ1`) | 443 | 23 | 24 | Class A (canonical) | No | `ENST00000394411.9` (MANE Select) + 13 alt-5′UTR transcripts (`14` total) | `NM_181675.4`, `NM_181677.2`, `NM_001428277.1`, `NM_001428279.1` |
| `Q00005-2` (`Bβ2`) | 446 | 26 | 27 | Class A (mito exon replacement) | No | `ENST00000336640.11` (`1`) | `NM_181676.3` |
| `Q00005-3` | 449 | 29 | 30 | Class A (Velcro exon replacement) | **Yes (`14–21`)** | `ENST00000504198.6` (`1`) | `NM_001271899.1` |
| `Q00005-4` | 501 | 81 | 82 | Class B (+58 aa upstream of `Bβ1`) | No | `ENST00000394413.8` (`1`) | `NM_001271900.2` |
| `Q00005-5` | 509 | 89 | 90 | Class B (+66 aa upstream of `Bβ1`) | No | `ENST00000394414.6` (`1`, companion variant-2 family) | `NM_181674.3` |
| `Q00005-6` | 432 | 12 | 13 | Class A (replaces `1..23`, `E23→K12`) | No | `ENST00000453001.6`, `ENST00000508545.7` (`2`) | `NM_181678.2`, `NM_001271948.2` |
| `Q00005-7` | 549 | 129 | 130 | Class B (+106 aa, poly-Ser `S10–S19`) | No | None in current GRCh38 Ensembl (`0`) | None in Ensembl xrefs |

Two annotation bridges to RNA-seq splicing studies are notable:
- **`ENST00000394414.6` (`NM_181674.3`) encodes `Q00005-5` (509 aa)**—a Class B isoform that retains the entire canonical `Bβ1` sequence (`E2–N443`) intact behind a 67-aa upstream N-terminal extension (`MLLSLPALHLQTSEHHPFFQLPHRRLGPWCSPTGSPAPLSCETGCGEGSWILVCRLLVPTQVSLLSM`). `Q00005-4` and `Q00005-5` share an identical 44-aa internal linker (`RRLGPWCSPTGSPAPLSCETGCGEGSWILVCRLLVPTQVSLLSM`) immediately upstream of canonical `Glu2`.
- **`Q00005-7` (549 aa)** contains a 10-serine tract (`S10–S19`) upstream of the same 43-aa linker (`RLGPW…`), reflecting an upstream `AGC`/Ser reading frame, but has **no** exact protein match among the 37 current GRCh38 Ensembl transcripts for `ENSG00000156475`.

Across the four human B55 paralogs ([b55_paralog_identity.tsv](results/b55_paralog_identity.tsv)), `PPP2R2B` (`Q00005-1`) shares `85.33%` full-length identity (`89.29%` over the 420-aa core) with `PPP2R2A` (`P63151`), `87.13%` (`87.38%` core) with `PPP2R2C` (`Q9Y2T4`), and `84.42%` (`88.33%` core) with `PPP2R2D` (`Q66LE6`). Notably, canonical `PPP2R2A` and `PPP2R2D` both carry the N-terminal `WCFSQVKG` motif, whereas canonical `PPP2R2B` (`Q00005-1`) and `PPP2R2C` share a distinct acidic/polar N-terminus (`MEEDIDTRKINNSFLRDHSYATE` vs. `MGEDTDTRKINHSFLRDHSYVTE`), and `PPP2R2B` recovers `WCFSQVKG` solely via alternative isoform `Q00005-3`.

---

## 2. Experimental PP2A-B55 Holoenzyme 3D Interface Audit (RCSB PDB + `gemmi`)

### 2.1 Explicit Negative Finding: Zero Experimental Structures of `PPP2R2B`

Exact UniProt accession queries against RCSB PDB return **0** entries for `PPP2R2B` (`Q00005`), **0** for `PPP2R2C` (`Q9Y2T4`), **0** for `PPP2R2D` (`Q66LE6`), and **10** entries for `PPP2R2A` (`P63151`) ([pdb_catalog.tsv](results/pdb_catalog.tsv)). To rule out unmapped human chains or close mammalian orthologs, an RCSB sequence search against `Q00005` at `≥90%` identity also returned **0** polymer entities; relaxing to `≥80%` identity returned strictly the same **10** human `PPP2R2A` holoenzyme entries (`3DW8`, `8SO0`, `8TTB`, `8TWE`, `8UO5`, `9C6B`, `9C7T`, `9MZW`, `9N0Y`, `9N0Z`; resolution `2.55–3.71 Å`). All experimental 3D holoenzyme analyses therefore rely on `PPP2R2A` (`P63151`, 447 aa) as a high-identity structural template (`89.29%` over the 420-aa WD40 core; gapless 1-to-1 offset `B55α_pos − 4 = Q00005-1_pos` across `P63151 27..447 ↔ Q00005-1 23..443`).

### 2.2 Heavy-Atom Contact Footprints (`<4.5 Å`) Across Four Complementary Holoenzyme Structures

Four complementary structures were analyzed using `gemmi.NeighborSearch` (`<4.5 Å`, heavy atoms only, polymer–polymer contacts): X-ray apo/microcystin-LR holoenzyme **`3DW8`** (2.85 Å, both NCS copies `A/B/C` and `D/E/F` as an internal replicate control), Cryo-EM + `FAM122A` inhibitor **`8SO0`** (2.80 Å), Cryo-EM + physiological substrate `p107/RBL1` **`9C6B`** (2.60 Å), and Cryo-EM apo holoenzyme **`9MZW`** (3.16 Å) ([holoenzyme_interfaces.tsv](results/holoenzyme_interfaces.tsv)).

| PDB (Chain B) | Method / State | B55α Obs. (`447`) | Missing / Disordered Ranges | PP2A-C Max Res | PP2A-A `<4.5 Å` (`B55β ID`) | PP2A-C `<4.5 Å` (`B55β ID`) | Chain D `<4.5 Å` (`B55β ID`) | Contacts in Alt N-Term (`1–27`) |
|---|---|---:|---|---:|---:|---:|---:|---:|
| `3DW8` (B) | X-ray 2.85 Å, apo/MCLR (copy 1) | 421 | `1–7; 60–64; 138–145; 273–277; 447` | 293 (no C-tail) | 41 (`87.8%`) | 2 (`100.0%`) | — | **0** |
| `3DW8` (E) | X-ray 2.85 Å, apo/MCLR (copy 2, NCS) | 421 | `1–7; 60–64; 138–145; 273–277; 447` | 293 (no C-tail) | 37 (`91.9%`) | 2 (`100.0%`) | — | **0** |
| `8SO0` (B) | Cryo-EM 2.80 Å, +`FAM122A` | 423 | `1–7; 21–25; 61–65; 273–275; 400–402; 447` | 309 (full C-tail) | 37 (`91.9%`) | 22 (`86.4%`) | 17 (`100.0%`) | **0** |
| `9C6B` (B) | Cryo-EM 2.60 Å, +`p107` substrate | 434 | `1–7; 61–65; 447` | 309 (full C-tail) | 38 (`86.8%`) | 26 (`88.5%`) | 23 (`100.0%`) | **0** |
| `9MZW` (B) | Cryo-EM 3.16 Å, apo holoenzyme | 432 | `1–8; 400–406` | 309 (full C-tail) | 40 (`92.5%`) | 19 (`84.2%`) | — | **0** |

**Important methodological control (X-ray `3DW8` vs. Cryo-EM `8SO0`/`9C6B`/`9MZW`):** In the 2008 X-ray structure `3DW8`, the C-terminal tail of catalytic subunit `PPP2CA` (`294–309`, carrying the regulatory carboxymethylation site `Leu309`) is absent (`max_res = 293`), leaving only **2** direct B55α–C contacts (`87`, `403`). In all three modern Cryo-EM structures where `PPP2CA 294–309` is resolved, the methylated C-terminal tail docks directly against B55α blades 2–4, expanding the direct B55–C contact footprint to **19–26** residues (`31` union residues across `8SO0`/`9C6B`/`9MZW`). Relying solely on `3DW8` would miss >90% of the physical B55–PP2A-C interface.

### 2.3 Paralog Conservation Stratification and N-Terminal Geometry

Stratifying `PPP2R2A` vs. `PPP2R2B` amino acid identity across structural zones reveals an unmistakable functional gradient ([interface_zone_conservation.tsv](results/interface_zone_conservation.tsv), Figure 2):

| Structural Zone | B55α Residues | Aligned Pairs | Identical in `Q00005-1` | Identity (%) | Overlap w/ Alt N-Term |
|---|---:|---:|---:|---:|---:|
| Alternatively spliced N-terminal region (`B55α 1–27` / `B55β 1–23`) | 27 | 4 | 3 | **11.1%** | 27 |
| Non-interface WD40 core (excluding A/C/D contacts) | 321 | 321 | 285 | **88.8%** | 0 |
| PP2A-A (`PPP2R1A`) scaffold interface (4-PDB union) | 48 | 48 | 42 | **87.5%** | 0 |
| PP2A-C (`PPP2CA`) catalytic interface (Cryo-EM union) | 31 | 31 | 28 | **90.3%** | 0 |
| Classical acidic substrate-binding groove (Xu et al. 2008) | 9 | 9 | 9 | **100.0%** | 1 (`E27↔E23`) |
| `FAM122A` inhibitor pocket (`8SO0` chain D) | 17 | 17 | 17 | **100.0%** | 0 |
| `p107` (`RBL1`) substrate pocket (`9C6B` chain D) | 23 | 23 | 23 | **100.0%** | 0 |
| Substrate/inhibitor pocket union (`9C6B D ∪ 8SO0 D`) | 28 | 28 | 28 | **100.0%** | 0 |

Every residue directly contacting the `p107` substrate (`23/23`) or `FAM122A` inhibitor (`17/17`) is **100.0% invariant** between B55α and B55β (and 100% preserved across all seven `PPP2R2B` isoforms). Only **9** total residues across the entire union of PP2A-A and PP2A-C contacts differ between B55α and B55β ([interface_substitutions.tsv](results/interface_substitutions.tsv)): six at the PP2A-A interface (`K105Q`, `Y143L`, `T147A`, `V149I`, `F157L`, `N237H`, in B55α numbering) and three at the Cryo-EM PP2A-C tail interface (`H204N`, `D209N`, `R210Q`).

Meanwhile, the N-terminal segment exhibits a striking **two-part 3D architecture** in `3DW8`/`8SO0`/`9C6B`/`9MZW` ([nterm_distance_profile.tsv](results/nterm_distance_profile.tsv)):
- Residues **`1–7`** (`1–8` in `9MZW`) are **universally disordered/unobserved** in every experimental structure.
- Residues **`8–20`** (`NDIQWCFSQVKGA`) are ordered solely through **intramolecular packing (`2.47–3.53 Å`) against Blade 7** (`375–392`, `424–445`, plus blade-1 contacts `55, 70–72`; `31–32` core contacts in `3DW8`/`8SO0`/`9C6B`), forming the β-propeller "Velcro" closure strand. Even so, every observed N-terminal residue (`8–27`) sits far from every intermolecular partner in `9C6B`: `24.79–38.67 Å` from PP2A-A, `21.19–42.96 Å` from PP2A-C, and `15.17–35.35 Å` from `p107`.
- Residues **`21–25`** (`VDDDV`) form a flexible linker (highest local B-factors in `3DW8` [`111.5–128.6 Å²`] and `9C6B` [`135.1–151.1 Å²`], and completely unobserved in `8SO0`).
- **One subtle isoform-specific caveat:** `B55α Glu27`—one of the nine classical acidic groove residues noted in Xu et al. 2008 (`3DW8`), though `15.17 Å` from the bound `p107` peptide in `9C6B` and `14.84 Å` from `FAM122A` in `8SO0`—maps directly to canonical `Q00005-1 Glu23`, which is preserved in six *PPP2R2B* isoforms but replaced by positively charged `Lys12` in `Q00005-6`.

![Figure 2: Experimental 3D PP2A-B55 holoenzyme contact footprints, paralog conservation, and N-terminal 3D distance profile](results/fig2_holoenzyme_interface_conservation.png)

---

## 3. AlphaFold DB v6 Per-Residue pLDDT, Domain-Pair PAE, and Core Superposition Audit

AlphaFold DB v6 provides full-length predictions (`model_v6.cif`, per-residue `pLDDT`, and full `L×L` PAE matrices) for **all seven** curated `Q00005` isoforms as well as canonical `P63151` (B55α control) ([alphafold_isoform_metrics.tsv](results/alphafold_isoform_metrics.tsv), Figure 1).

| Model (`v6`) | Length (aa) | Alt N-Term (aa) | N-Term pLDDT Mean (Med) | N-Term `<50` Frac | Core pLDDT Mean (`≥90` Frac) | Intra-Core PAE (Å) | Inter N-Term↔Core PAE Mean (Med, Å) | N-Term Core Contacts (`<4.5 Å`) | Core Cα RMSD vs. `9C6B` (`414` Cα) | Velcro `WCFSQVKG` RMSD vs. `9C6B` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Q00005` (`Bβ1`) | 443 | 23 | 40.57 (32.88) | 82.6% | 93.22 (81.9%) | 5.80 | 23.23 (27.0) | 3 / 23 | 1.00 Å | — |
| `Q00005-2` (`Bβ2`) | 446 | 26 | 60.66 (60.56) | 23.1% | 92.27 (76.2%) | 5.99 | 19.20 (19.0) | 15 / 26 | 1.59 Å | — |
| `Q00005-3` (Velcro) | 449 | 29 | **67.95 (72.75)** | 31.0% | 93.59 (81.2%) | 5.77 | **13.67 (11.0)** | **21 / 29** | 1.66 Å | **0.69 Å** |
| `Q00005-4` (Class B) | 501 | 81 | 41.23 (32.41) | 76.5% | 92.78 (80.2%) | 6.18 | 22.73 (26.0) | 22 / 81 | 1.20 Å | — |
| `Q00005-5` (Var-2) | 509 | 89 | 40.67 (32.72) | 78.7% | 92.60 (76.2%) | 6.37 | 23.39 (28.0) | 20 / 89 | 1.67 Å | — |
| `Q00005-6` (`E23→K`) | 432 | 12 | 48.21 (38.52) | 66.7% | 93.19 (81.7%) | 6.10 | 19.63 (21.0) | 3 / 12 | 1.02 Å | — |
| `Q00005-7` (poly-Ser) | 549 | 129 | 38.33 (33.03) | 85.3% | 92.27 (74.8%) | 6.30 | 25.19 (28.0) | 21 / 129 | 1.64 Å | — |
| `P63151` (`B55α` ctrl) | 447 | 27 | **71.30 (82.31)** | 25.9% | 93.63 (81.2%) | 5.96 | **11.84 (8.0)** | 15 / 27 | 1.46 Å | **0.39 Å** |

Three structural conclusions emerge directly from these distributions:

1. **Invariant WD40 fold stability across all seven isoforms:** Regardless of whether the N-terminus is 12 aa (`Q00005-6`) or 129 aa (`Q00005-7`), the 420-aa WD40 propeller core retains virtually identical high confidence (`mean pLDDT 92.27–93.59`, `intra-core PAE 5.77–6.37 Å`) and superposes onto experimental Cryo-EM B55α (`9C6B` chain B, 414 shared Cα atoms) with **1.00–1.67 Å Cα RMSD**.
2. **Sharp structural bifurcation at the `ADIIST` boundary driven by `WCFSQVKG`:** Only `Q00005-3` (`WCFSQVKG` at `14–21`) reproduces the experimental Blade-7 Velcro geometry seen in `P63151` (`0.69 Å` Cα RMSD over the 8-residue motif after core-only superposition, compared to `0.39 Å` for `AF-P63151-F1`), dropping inter-region PAE to `13.67 Å` (`median 11.0 Å`). Mitochondrial `Q00005-2` (`Bβ2`) shows intermediate local confidence (`mean pLDDT 60.66`, `inter-PAE 19.20 Å`), consistent with a conditionally structured/amphipathic targeting motif rather than a rigid canonical Velcro strand.
3. **Intrinsic disorder of canonical `Bβ1` and the Class B upstream extensions (including variant-2 family `Q00005-5`):** Canonical `Q00005-1` (`82.6%` of N-term `<50` pLDDT) and Class B extensions `Q00005-4` (`76.5%`), `Q00005-5` (`78.7%`, `NM_181674.3`), and `Q00005-7` (`85.3%`) exhibit very-low-confidence, positionally unanchored N-terminal tails (`inter-region PAE 22.7–25.2 Å`, `median 26–28 Å`). Any static AlphaFold 3D placement of these disordered N-terminal extensions relative to the WD40 propeller (including occasional heuristic packing contacts in single-model coordinates) must therefore be treated as low-confidence and unsuitable for rigid-body docking.

![Figure 1: PPP2R2B isoform architecture, AlphaFold DB v6 pLDDT cliff, and domain-pair PAE analysis](results/fig1_isoform_architecture_alphafold.png)

---

## 4. Human Genetic Constraint (gnomAD), ClinVar, and UniProt Variant Context

### 4.1 Population Constraint (gnomAD v4)

Human population variation in gnomAD ([gnomad_constraint.tsv](results/gnomad_constraint.tsv), Figure 3A) demonstrates strong purifying selection on *PPP2R2B* (`MANE Select ENST00000394411 / NM_181675`), comparable to paralog *PPP2R2A* (`ENST00000380737 / NM_002717`):

| Gene | pLI | Obs / Exp pLoF | `o/e` pLoF (90% CI) | **LOEUF** | `lof_z` | Obs / Exp Missense | `o/e` Missense (90% CI) | `mis_z` | `o/e` Synonymous (`syn_z`, control) |
|---|---:|---:|---|---:|---:|---:|---|---:|---:|
| **`PPP2R2B`** | 1.000 | 5 / 46.05 | 0.109 (0.057–0.228) | **0.228** | 5.13 | 367 / 575.02 | 0.638 (0.586–0.696) | 3.70 | 1.040 (`-0.34`) |
| `PPP2R2A` (ctrl) | 1.000 | 9 / 53.22 | 0.169 (0.102–0.295) | **0.295** | 5.14 | 235 / 534.64 | 0.440 (0.395–0.490) | 5.53 | 0.970 (`+0.23`) |

Synonymous variation matches neutral expectation in both genes (`o/e ≈ 1.0`), confirming the specificity of strong pLoF (`LOEUF < 0.30`) and missense (`mis_z ≥ 3.7`) depletion.

### 4.2 ClinVar and UniProt Curated Variants (Explicit Negative Finding)

Querying NCBI ClinVar for `PPP2R2B[gene]` returns **138** records ([clinvar_variants.tsv](results/clinvar_variants.tsv), Figure 3B–C):
- **Single-gene `Pathogenic` / `Likely pathogenic` coding variants: `0 / 138` (`0.0%`).**
- **Multi-gene chr5 CNVs classified `Pathogenic`: `12 / 138` (`8.7%`)**—all spanning multi-megabase 5q31–5q32 or whole-chromosome-arm gains/losses encompassing many genes beyond *PPP2R2B*.
- **VUS-dominated single-gene landscape:** `71` `Uncertain significance` (`51.4%`), `24` `Likely benign` (`17.4%`), `10` `Benign` (`7.2%`), `4` `Conflicting classifications` (`2.9%`—three coding missense SNVs `p.Glu122Lys`, `p.Asn236Ser`, `p.Ser405Arg` and one microsatellite `c.27[15]`), and `17` unclassified/not-provided/unflagged records (`12.3%`).
- **Structural-zone distribution of the `85` `NM_181675` (`Q00005-1`) coding variants:** `63` map to non-interface WD40 core (`0.196/aa`), `12` to the PP2A-A scaffold interface (`0.250/aa`), `3` to the PP2A-C interface (`0.097/aa`), `3` to the substrate/inhibitor groove (`0.107/aa`), and `4` to canonical residues `1–23` (two historical `NM_181675.3` microsatellite annotations `5614`/`218860` and two in-frame indels `3780484`/`3780485` classified VUS; **zero** single-nucleotide missense variants in `NM_181675.4` residues `1–23`). One additional benign missense variant (`ClinVar 3059331`, `p.Thr7Ser`) maps exclusively onto the alternative N-terminal exon of `Q00005-3` (`NM_001271899.1`).
- **UniProtKB `Q00005` curated natural variants:** Two entries are annotated: `p.Gly36Val` (`rs11547494`, non-interface WD1, `14.39 Å` to PP2A-A) and `p.Arg138Pro` (reported in a patient with moderate intellectual disability, autism, and intractable epilepsy; classified uncertain significance in UniProt; maps to `B55α Arg142` in blade 2, `9.13 Å` from PP2A-A and adjacent to the PP2A-A binding loop `131–157`).

**Database curation caveat:** Although UniProtKB explicitly links *PPP2R2B* to autosomal dominant **Spinocerebellar ataxia 12 (SCA12, DI-01075)** caused by a 5′-region `CAG/AGC` trinucleotide repeat expansion, ClinVar's `PPP2R2B[gene]` index contains `11` normal/conflicting microsatellite records (e.g., `NM_181674.3:c.75-562AGC[4..19]`, `NM_181675.3:c.27CAG[7_28]`) and **does not** contain a separate `Pathogenic` expanded-repeat allele record under this gene query. Absence from ClinVar `Pathogenic` counts therefore reflects both clinical under-characterization of coding SNVs and incomplete representation of repeat-expansion alleles in gene-indexed SNV/indel tables.

![Figure 3: gnomAD constraint, ClinVar classification audit, and coding variant structural mapping](results/fig3_genetic_constraint_clinvar.png)

---

## 5. Limitations and Methodological Controls

1. **Paralog template approximation:** Because **0** experimental structures of `PPP2R2B` exist in RCSB PDB, all 3D holoenzyme contact distances are measured on human `PPP2R2A` (`P63151`, `89.29%` core identity). While all `28/28` substrate/inhibitor contacts are identical and AlphaFold `Q00005` cores superpose onto `9C6B` at `1.00–1.67 Å` Cα RMSD, subtle side-chain packing shifts at the `9` A/C interface substitutions (`interface_substitutions.tsv`) cannot be directly resolved without an experimental PP2A-B55β structure.
2. **Static monomer AlphaFold predictions:** AlphaFold DB v6 models represent isolated monomers without PP2A-A, PP2A-C, membranes, or post-translational modifications. Conditionally folding short linear motifs (SLiMs) or amphipathic helices within intrinsically disordered N-termini (such as mitochondrial targeting of `Bβ2` or potential non-canonical interactions of Class B extensions like `Q00005-5`) can undergo disorder-to-order transitions upon binding partners that monomer pLDDT/PAE cannot rule out.
3. **Isoform-specific gnomAD constraint granularity:** Gene-level gnomAD v4 constraint (`LOEUF = 0.228`) is evaluated on the MANE Select transcript (`ENST00000394411` / `NM_181675`) and does not independently resolve purifying selection across alternative N-terminal exons (`Q00005-2` through `Q00005-7`).
4. **Controls included:** Dual-NCS replicate verification (`3DW8` chains B vs. E), X-ray vs. Cryo-EM resolution control (`3DW8` missing `PPP2CA 294–309` vs. `8SO0`/`9C6B`/`9MZW`), paralog control (`PPP2R2A` for AlphaFold `WCFSQVKG` Velcro RMSD `0.39 Å` and gnomAD constraint), and synonymous mutation rate control (`syn_z = -0.34`).

---

## 6. Reproducibility and Public Data Provenance

Every table (`results/*.tsv`, `results/audit_summary.json`) and figure (`results/fig1–3_*.png`) in this report is deterministically generated from cached public database responses (`data/cache/`, SHA-256 checksummed in `data/cache/manifest.json`) via:

```bash
uv sync
uv run python scripts/run_analysis.py --offline
```

**Public Database Sources & License / Usage Terms** (please review upstream terms before redistribution):
- **UniProtKB** (`Q00005`, `P63151`, `Q9Y2T4`, `Q66LE6`, `P30153`, `P67775`): CC BY 4.0 — https://www.uniprot.org/help/license · https://www.uniprot.org/help/api_queries
- **Ensembl REST API** (`ENSG00000156475`, GRCh38): https://useast.ensembl.org/index.html · https://github.com/Ensembl/ensembl-rest/wiki
- **RCSB Protein Data Bank** (`3DW8`, `8SO0`, `9C6B`, `9MZW`, Search & GraphQL APIs): CC0 1.0 / RCSB Usage Policy — https://www.rcsb.org/pages/usage-policy
- **AlphaFold Protein Structure Database v6** (`AF-Q00005-F1` through `AF-Q00005-7-F1`, `AF-P63151-F1`): CC BY 4.0 — https://alphafold.ebi.ac.uk/
- **gnomAD v4** (`PPP2R2B`, `PPP2R2A` constraint): ODC Open Database License — https://gnomad.broadinstitute.org/policies · https://gnomad.broadinstitute.org/data#api
- **NCBI ClinVar** (`PPP2R2B[gene]` via E-utilities): Public Domain / NCBI Terms — https://www.ncbi.nlm.nih.gov/clinvar/
