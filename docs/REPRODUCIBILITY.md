# Reproducibility & Computational Provenance

This document details the software environment, input data provenance, analytical pipeline, and exact figure-to-script mappings for the 2026 phylogenetic, ancestral sequence reconstruction (ASR), and structural biology re-evaluation of **Goldstein & Elde (2024)** (*PNAS* 121(5):e2312691121).

---

## 1. Software Environment

All computational analyses were executed inside a dedicated Conda environment (`pnas2024_reanalysis`, Python `3.11.18`). Create a portable replica using the root specification:

```bash
conda env create -f environment.yml
conda activate pnas2024_reanalysis
```

### Core Bioinformatics & Statistical Software

| Component | Version | Role |
| :--- | :--- | :--- |
| **IQ-TREE 3** | `3.1.4` | Maximum-likelihood phylogenetics (`MFP`, `SH-aLRT`, `UFBoot2`), AU topology tests (`-au -zb 10000`), PMSF (`-ft`), marginal AA & codon ASR (`-asr`), and codon `dN/dS` |
| **MAFFT** | `7.526` | *De novo* sequence alignments (`L-INS-i`) and profile-anchored MSA |
| **FAMSA** | `2.4.1` | Independent *de novo* alignment sensitivity controls |
| **trimAl** | `1.5.1` | Gap/column trimming sensitivity (`-automated1`, `-gt`) |
| **HMMER** | `3.4` | Profile-HMM mining for divergent viral 2H-PDEs |
| **US-align** | `20241201` | Pairwise & multi-structure 3D superpositions (`TM-score`, `Cα RMSD`, 3D-anchored core alignment) |
| **Foldseek** | `10.941cd33` | Structural database searches |
| **AlphaFold 3** | Server (2026) | Five-model protein and 5′-AMP-bound conformational ensembles (blind ancestral folds, *Sobecovirus* ORF3a, RVB/RVG active-site mutagenesis series) |
| **Python stack** | `3.11.18` | `biopython 1.88`, `dendropy 5.1.3`, `tmtools 0.3.0`, `biotite 1.6.0`, `treeswift 1.1.51`, `numpy 2.4.6`, `pandas 3.1.1`, `scipy 1.17.1`, `statsmodels 0.15.0`, `matplotlib 3.11.2`, `seaborn 0.13.2` |

---

## 2. Input Data & External Database Provenance

1. **Deposited 2024 PNAS Dataset (`original_data/`):** 83 read-only files mirrored verbatim from FigShare Project 164854 (`phylogenetics/`, `ancestral_reconstructions/`, `structural_models/`). Never modified by any script in this repository.
   - Note on `'X'` padding: Geneious-exported deposited alignments (`ViralPDEs.fasta`, `Embeco_AKAP.fasta`, `Merbeco_AKAP.fasta`) contain terminal `'X'` padding characters; all sequence identity scripts explicitly mask `'X'` positions so `'X' == 'X'` is never scored as a match.
2. **Host AKAP7 Crystal Provenance (`PDB 5JJ2` vs. `PDB 2VFK`):**
   - RCSB entries `2VFK`, `2VFY`, and `2VFL` carry a historical `HOMO SAPIENS` source-organism header annotation while matching **rat** AKAP7 (`UniProt Q6JP77`, 205/205 residues).
   - The sole true **human** AKAP7 central 2H-PDE crystal structure in the PDB is **`5JJ2`** (`1.25 Å`, `UniProt Q9P0M2`, 34 amino acid differences relative to `2VFK`). Structural benchmarks report true human `5JJ2` alongside rat `2VFK` (`results/ws3_structures/pdb_refs/`).
3. **2024–2026 GenBank Nidovirus & Rotavirus Mining:**
   - ***Sobecovirus* (`PX207553.1`):** Shrew *Betacoronavirus* encoding a folded post-Spike ORF3a 2H-PDE, analyzed jointly with partial Russian shrew betacoronavirus RdRps (`OR640966.1`, `OR640967.1`) and strictly separated from the *Alphacoronavirus* *Soracovirus* (`KY370053`, ORF4).
   - **Expanded RVB/RVG VP3 Dataset:** 34 rotavirus B/G VP3 sequences (`19` RVB outgroup + `15` RVG spanning duck, waterbird/avocet, and terrestrial avian lineages) with matched PDE and VP3 capping-enzyme backbone alignments (`results/ws3b_rvbg_deep_dive/evolution/`).

---

## 3. Analytical Pipeline Modules

| Module | Scripts | Saved Outputs | Scientific Scope |
| :--- | :--- | :--- | :--- |
| **WS1 — Phylogenetics & Recombination** | `scripts/ws1_01_*` – `ws1_04b_*`, `scripts/ws1_phase3_*` | `results/ws1_phylogenetics/` | IQ-TREE 3 re-inference of all 9 deposited datasets (`+G4`/`+R`), *de novo* MAFFT/FAMSA sensitivity, 3D-anchored 192-col core tree, PMSF, pan-viral & 70-taxon Embeco/α-CoV AU tests, 89-taxon PDE–RdRp congruence & intra-clade RF/AU decomposition, *Sobecovirus* `PX207553.1` & *Soracovirus* `KY370053` analyses |
| **WS2 — Outgroup-Free ASR** | `scripts/ws2_1_*` – `ws2_p3_04_*` | `results/ws2_asr_divergence/` | Audit of mouse `NM_018747` outgroup artifacts, blind viral-only midpoint-rooted ASR (`IQ-TREE 3`), 1D vs. 3D US-align correspondence benchmarks, pan-vertebrate AKAP7 Track 3 controls, bootstrap CIs |
| **WS3 — `pLDDT`-Gated Structural Biology** | `scripts/ws3_01_*` – `ws3_05_*` | `results/ws3_structures/` | `pLDDT ≥ 70` coordinate-confidence masking of AF2 models, dual-normalized US-align TM-scores (`tm_norm_query`, `tm_norm_target`), human `5JJ2` vs. rat `2VFK` & viral crystal (`4Z5V`, `5AF2`, `4RPT`, `4YE2`) benchmarking, Mantel permutation tests |
| **WS3b / WS3c — Avian RVG Cascade & AF3 Ensembles** | `scripts/ws3b_asr_*`, `scripts/ws3b_struct_*`, `scripts/ws3c_*`, `scripts/peer_review_fixes_01_compute.py` | `results/ws3b_rvbg_deep_dive/`, `results/ws3c_af3_validation/`, `results/peer_review_fixes/` | 34-taxon RVB/RVG phylogeny, rate-heterogeneous codon ASR (`+G4`), `dS` saturation audit & matched PDE vs. VP3 `dN/dS`, AF2/AF3 five-model active-site cleft (`Cβ18–Cβ90`) and Motif-2-flanking trailing loop (`93–98`) remodeling |
| **Publication Figures & Style Audit** | `scripts/pub_00_*` – `pub_04_*`, `scripts/pub_style.py`, `scripts/pub_style_audit.py` | `output/publication_figures/` | Deterministic rendering of all 12 figures directly from saved CSV/JSON/Newick outputs (zero stochastic simulation) and AST typography/style verification |

---

## 4. Figure-to-Script-to-Data Provenance Matrix

Every figure panel reads directly from saved machine-readable outputs under `results/` and `original_data/`.

### Main Figures

| Figure | Output File | Generator Script | Primary Data Inputs |
| :--- | :--- | :--- | :--- |
| **Figure 1** | `output/publication_figures/Fig1_PanViral_Phylogeny.png` | `scripts/pub_01_main_figs_1_3.py` (`make_fig1`) | `results/ws1_phylogenetics/01_reinferred_trees/`, `results/ws1_phylogenetics/05_phase3_followups/ws1_f2_3d_core/`, `results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha/` |
| **Figure 2** | `output/publication_figures/Fig2_Sobecovirus_Discovery.png` | `scripts/pub_01_main_figs_1_3.py` (`make_fig2`) | `results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/`, `output/publication_figures/pymol_panels/panel_fig2c_sobeco_3d.png` |
| **Figure 3** | `output/publication_figures/Fig3_Nidovirus_Recombination.png` | `scripts/pub_01_main_figs_1_3.py` (`make_fig3`) | `results/ws1_phylogenetics/04_pde_rdrp_congruence/` |
| **Figure 4** | `output/publication_figures/Fig4_ASR_WalkBack_Revision.png` | `scripts/pub_02_main_figs_4_6.py` (`make_fig4`) | `results/ws2_asr_divergence/`, `results/ws3c_af3_validation/` |
| **Figure 5** | `output/publication_figures/Fig5_pLDDT_Structural_Refinement.png` | `scripts/pub_02_main_figs_4_6.py` (`make_fig5`) | `results/ws3_structures/`, `original_data/structural_models/`, `output/publication_figures/pymol_panels/panel_fig5b_merbeco_tail_3d.png` |
| **Figure 6** | `output/publication_figures/Fig6_RVG_Cascade_Flagship.png` | `scripts/pub_02_main_figs_4_6.py` (`make_fig6`) | `results/ws3b_rvbg_deep_dive/`, `results/ws3c_af3_validation/`, `results/peer_review_fixes/`, `output/publication_figures/pymol_panels/panel_fig6b_rvg_loop_3d.png` |

### Supplemental Figures

| Figure | Output File | Generator Script | Primary Data Inputs |
| :--- | :--- | :--- | :--- |
| **Figure S1** | `output/publication_figures/FigS1_ModelGains_and_AlignmentSensitivity.png` | `scripts/pub_03_supp_figs_s1_s5.py` (`make_figs1`) | `results/ws1_phylogenetics/01_reinferred_trees/`, `02_denovo_alignments/`, `03_topology_tests/` |
| **Figure S2** | `output/publication_figures/FigS2_Embeco_AlphaCoV_Transfer.png` | `scripts/pub_03_supp_figs_s1_s5.py` (`make_figs2`) | `results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha/` |
| **Figure S3** | `output/publication_figures/FigS3_Sobecovirus_and_Soracovirus_Controls.png` | `scripts/pub_03_supp_figs_s1_s5.py` (`make_figs3`) | `results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/`, `results/ws3c_af3_validation/phase3_controls/` |
| **Figure S4** | `output/publication_figures/FigS4_2VFK_Crystals_Mantel_AncMerbeco.png` | `scripts/pub_03_supp_figs_s1_s5.py` (`make_figs4`) | `results/ws3_structures/`, `results/ws3c_af3_validation/phase3_controls/` |
| **Figure S5** | `output/publication_figures/FigS5_ASR_Confidence_and_RVG_Saturation_Audit.png` | `scripts/pub_03_supp_figs_s1_s5.py` (`make_figs5`) | `results/ws2_asr_divergence/`, `results/ws3b_rvbg_deep_dive/evolution/`, `results/peer_review_fixes/` |
| **Figure S6** | `output/publication_figures/FigS6_FullUncollapsed_ViralPDE_Trees.png` | `scripts/pub_04_supp_fig_s6_full_trees.py` | `results/ws1_phylogenetics/01_reinferred_trees/`, `results/ws1_phylogenetics/05_phase3_followups/ws1_f2_3d_core/` |

---

## 5. Large Raw Data Deposition (Zenodo / FigShare)

Following standard computational biology repository practice, this GitHub repository tracks all analysis code, environment specifications, lightweight curated summary tables (`.csv`, `.json`), maximum-likelihood phylogenies (`.treefile`, `.iqtree`), alignments (`.fasta`, `.fa`, `.phy`, `.nwk`), the read-only 2024 FigShare dataset (`original_data/`), and the 12 publication-ready figures (`output/publication_figures/`).

Large raw intermediate files (~600 MB total) are excluded from Git history via `.gitignore` and earmarked for archival deposition on **Zenodo** (linked to a versioned GitHub Release for a citable DOI) or **FigShare**:
- Raw IQ-TREE 3 1,000-replicate bootstrap tree sets (`*.ufboot`), marginal ancestral posterior probability matrices (`*.state`), binary checkpoints (`*.ckp.gz`), and pairwise distance/log files (`*.mldist`, `*.log`, `*.trees`).
- Raw five-model AlphaFold 3 structural ensembles (`*.cif`, `*full_data*.json`) and derived/masked/superposed PDB directories (`results/**/*.pdb`, except the two lightweight coordinate files required by `scripts/pub_00_pymol_renders.py`).
- Raw GenBank sequence dumps (`deep_2026_wild_cov_corpus.gb`).

All 12 publication figures (`make figures`) regenerate deterministically from the lightweight files tracked directly in this repository without downloading external raw archives.

---

## 6. Verification & Regeneration Commands

```bash
# Validate Python syntax across all analysis & figure scripts
make check-syntax

# Run the AST publication-figure style & empiricism linter (must report 0 violations)
make audit-style

# Confirm all 83 original_data/ files and 12 publication PNGs + 3 PyMOL panels are intact
make verify-data
make verify-figures

# Run the full verification suite (matches GitHub Actions CI)
make verify

# Regenerate all 12 publication PNGs from saved results/
make figures
```
