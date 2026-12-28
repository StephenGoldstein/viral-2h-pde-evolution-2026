# Reproducibility & Computational Provenance

This document details the software environment, external data provenance, analytical pipeline, figure-to-script mappings, and verification commands for the 2026 phylogenetic, ancestral sequence reconstruction (ASR), structural biology, and motif coevolution re-evaluation of **Goldstein & Elde (2024)** (*PNAS* 121(5):e2312691121). See [`output/METHODS.md`](../output/METHODS.md) for the full Methods narrative and [`output/project_telemetry_public.json`](../output/project_telemetry_public.json) for sanitized computational telemetry.

---

## 1. Software Environment

All computational analyses were executed inside a dedicated Conda environment (`pnas2024_reanalysis`, Python `3.11.18`). Create a portable replica using the root specification:

```bash
conda env create -f environment.yml
conda activate pnas2024_reanalysis
```

### Core Bioinformatics, Structural & Statistical Software

| Component | Version | Role |
| :--- | :--- | :--- |
| **IQ-TREE 3** | `3.1.4` | Maximum-likelihood phylogenetics (`MFP`, `SH-aLRT`, `UFBoot2`), AU topology tests (`-au -zb 10000`), PMSF (`-ft`), marginal AA & codon ASR (`-asr`), and codon `dN/dS` |
| **MAFFT** | `7.526` | *De novo* sequence alignments (`L-INS-i`) and profile-anchored MSA |
| **FAMSA** | `2.4.1` | Independent *de novo* alignment sensitivity controls |
| **trimAl** | `1.5.1` | Gap/column trimming sensitivity (`-automated1`, `-gt`) |
| **HMMER** | `3.4` | Profile-HMM mining for divergent viral 2H-PDEs |
| **US-align** | `20241201` | Pairwise & multi-structure 3D superpositions (`TM-score`, `Cα RMSD`, 3D-anchored structural alignment) |
| **Foldseek** | `10.941cd33` | Structural database searches |
| **PyMOL** | `pymol-open-source` | Ray-traced structural panels for Figures 2C, 3C, 4B, 5B, and 5C (`scripts/pub_00_pymol_renders.py`, `scripts/pub_05_pymol_fig5.py`) |
| **AlphaFold 3** | Server (2026) | Five-model protein and 5′-AMP-bound conformational ensembles (blind ancestral folds, *Sobecovirus* ORF3a, RVB/RVG active-site mutagenesis series, and WS4 motif-interface ensembles) |
| **Python stack** | `3.11.18` | `biopython 1.88`, `dendropy 5.1.3`, `tmtools 0.3.0`, `biotite 1.6.0`, `treeswift 1.1.51`, `numpy 2.4.6`, `pandas 3.1.1`, `scipy 1.17.1`, `statsmodels 0.15.0`, `matplotlib 3.11.2`, `seaborn 0.13.2`, `pillow` |

---

## 2. Input Data & External Database Provenance

1. **Deposited 2024 PNAS Dataset (`original_data/`):** 83 read-only files mirrored verbatim from FigShare Project 164854 (`phylogenetics/`, `ancestral_reconstructions/`, `structural_models/`). Never modified by any script in this repository.
   - Note on `'X'` padding: Geneious-exported deposited alignments (`ViralPDEs.fasta`, `Embeco_AKAP.fasta`, `Merbeco_AKAP.fasta`) contain terminal `'X'` padding characters; all sequence identity scripts explicitly mask `'X'` positions so `'X' == 'X'` is never scored as a match.
2. **Host AKAP7 Crystal Provenance (`PDB 5JJ2` vs. `PDB 2VFK`):**
   - RCSB entries `2VFK`, `2VFY`, and `2VFL` carry a historical `HOMO SAPIENS` source-organism header annotation while matching **rat** AKAP7 (`UniProt Q6JP77`, 205/205 residues).
   - The sole true **human** AKAP7 central 2H-PDE crystal structure in the PDB is **`5JJ2`** (`1.25 Å`, `UniProt Q9P0M2`, 34 amino acid differences relative to `2VFK`). Structural benchmarks report true human `5JJ2` alongside rat `2VFK` (`results/ws3_structures/pdb_refs/`).
3. **2024–2026 GenBank Nidovirus & Rotavirus Mining:**
   - ***Sobecovirus* (`PX207553.1`):** Shrew *Betacoronavirus* encoding a folded post-Spike ORF3a 2H-PDE, analyzed jointly with partial Russian shrew betacoronavirus RdRps (`OR640966.1`, `OR640967.1`) and strictly separated from the *Alphacoronavirus* *Soracovirus* (`KY370053`, ORF4).
   - **Expanded RVB/RVG VP3 Dataset:** 34 rotavirus B/G VP3 sequences (`19` RVB outgroup + `15` RVG spanning duck, waterbird/avocet, and poultry/pigeon avian lineages) with matched PDE and VP3 capping-enzyme backbone alignments (`results/ws3b_rvbg_deep_dive/evolution/`).
4. **Public External Structures (`scripts/fetch_external_data.sh`):**
   - To replay Workstream 4 (`scripts/ws4_01_motif_coevolution.py`, `scripts/ws4_02_motif_3d_audit.py --experimental-only`) or re-render the Figure 5 PyMOL panels (`scripts/pub_05_pymol_fig5.py`) from a clean checkout, run:
     ```bash
     make fetch-data   # or: bash scripts/fetch_external_data.sh
     ```
   - This idempotently downloads the 11 pinned RCSB PDB/mmCIF structures (`5JJ2`, `2VFK`, `2VFY`, `4Z5V`, `4RPT`, `5AF2`, `4YE2`, `6O6B`, `4H7W`, `1WOJ`, `7T26`) and 2 pinned AlphaFold DB models (`Q9P0M2`, `P53314`) into the exact local cache paths and prints a SHA-256 verification table. Ensembl exon-boundary JSON caches for vertebrate AKAP7 are tracked directly in `results/ws4_motif_coevolution/seq/cached_refs/`.

---

## 3. Analytical Pipeline Modules

| Module | Scripts | Saved Outputs | Scientific Scope |
| :--- | :--- | :--- | :--- |
| **WS1 — Phylogenetics & Recombination** | `scripts/ws1_00_*` – `ws1_04b_*`, `scripts/ws1_phase3_*`, `scripts/ws1_phylo_utils.py` | `results/ws1_phylogenetics/` | IQ-TREE 3 re-inference of all 9 deposited datasets (`+G4`/`+R`), *de novo* MAFFT/FAMSA sensitivity, 3D-anchored 192-col alignment, PMSF, pan-viral & 70-taxon Embeco/α-CoV AU tests, 89-taxon PDE–RdRp congruence & intra-clade RF/AU decomposition, *Sobecovirus* `PX207553.1` & *Soracovirus* `KY370053` analyses |
| **WS2 — Outgroup-Free ASR** | `scripts/ws2_1_*` – `ws2_p3_04_*` | `results/ws2_asr_divergence/` | Audit of mouse `NM_018747` outgroup artifacts, blind viral-only midpoint-rooted ASR (`IQ-TREE 3`), 1D vs. 3D US-align correspondence benchmarks, pan-vertebrate AKAP7 Track 3 controls, bootstrap CIs |
| **WS3 — `pLDDT`-Gated Structural Biology** | `scripts/ws3_01_*` – `ws3_05_*` | `results/ws3_structures/` | `pLDDT ≥ 70` coordinate-confidence masking of AF2 models, dual-normalized US-align TM-scores (`tm_norm_query`, `tm_norm_target`), human `5JJ2` vs. rat `2VFK` & viral crystal (`4Z5V`, `5AF2`, `4RPT`, `4YE2`) benchmarking, Mantel permutation tests |
| **WS3b / WS3c — Avian RVG Cascade & AF3 Ensembles** | `scripts/ws3b_asr_*`, `scripts/ws3b_struct_*`, `scripts/ws3c_*`, `scripts/peer_review_fixes_01_compute.py` | `results/ws3b_rvbg_deep_dive/`, `results/ws3c_af3_validation/`, `results/peer_review_fixes/` | 34-taxon RVB/RVG phylogeny, rate-heterogeneous codon ASR (`+G4`), `dS` saturation audit & matched PDE vs. VP3 `dN/dS`, AF2/AF3 five-model active-site cleft (`Cβ18–Cβ90`) and Motif-2-flanking trailing loop (`93–98`) remodeling |
| **WS4 — Motif Coevolution & 3D Geometry Audit** | `scripts/ws4_01_motif_coevolution.py`, `scripts/ws4_02_motif_3d_audit.py` | `results/ws4_motif_coevolution/` | Pan-2H-PDE conservation & coevolution audit across 175 viral PDEs, 30 vertebrate AKAP7s, and 4 non-AKAP7 superfamily outgroups; exon-boundary collapse test; crystal/cryo-EM (`5JJ2`, `2VFK`, `2VFY`, `4Z5V`, `4RPT`, `5AF2`, `4YE2`, `6O6B`), AF2, and 23 five-model AF3 Ramachandran & upstream-to-R-loop H-bond geometry audit |
| **Publication Figures, PyMOL & Interactive Supplement** | `scripts/pub_00_*` – `pub_06_*`, `scripts/pub_style.py`, `scripts/pub_style_audit.py`, `scripts/build_interactive_supplement.py` | `output/publication_figures/`, `interactive_supplement.html` | Deterministic rendering of all 14 publication figures (5 Main + 9 Supplemental) and 6 PyMOL panels directly from saved CSV/JSON/Newick outputs (zero stochastic simulation), AST style/empiricism audit, and single-file interactive HTML supplement build |

---

## 4. Figure-to-Script-to-Data Provenance Matrix

Every figure panel reads directly from saved machine-readable outputs tracked under `results/` and `original_data/`.

### Main Figures (5)

| Figure | Output File | Generator Script | Primary Data Inputs |
| :--- | :--- | :--- | :--- |
| **Figure 1** | `output/publication_figures/Fig1_PanViral_Phylogeny.png` | `scripts/pub_01_main_figs_1_2.py` (`make_fig1`) | `results/ws1_phylogenetics/01_reinferred_trees/`, `results/ws1_phylogenetics/05_phase3_followups/ws1_f2_3d_core/`, `results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha/` |
| **Figure 2** | `output/publication_figures/Fig2_Sobecovirus_Discovery.png` | `scripts/pub_01_main_figs_1_2.py` (`make_fig2`) | `results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/`, `output/publication_figures/pymol_panels/panel_fig2c_sobeco_3d.png` |
| **Figure 3** | `output/publication_figures/Fig3_Revising_ASR_and_Merbeco.png` | `scripts/pub_02_main_figs_3_4.py` (`make_fig3`) | `results/ws2_asr_divergence/`, `results/ws3_structures/`, `output/publication_figures/pymol_panels/panel_fig5b_merbeco_tail_3d.png` |
| **Figure 4** | `output/publication_figures/Fig4_RVG_Cascade_Flagship.png` | `scripts/pub_02_main_figs_3_4.py` (`make_fig4`) | `results/ws3b_rvbg_deep_dive/`, `results/ws3c_af3_validation/`, `results/peer_review_fixes/`, `output/publication_figures/pymol_panels/panel_fig6b_rvg_loop_3d.png` |
| **Figure 5** | `output/publication_figures/Fig5_Motif_Coevolution.png` | `scripts/pub_05_main_fig_5_motifs.py` | `results/ws4_motif_coevolution/seq/`, `results/ws4_motif_coevolution/struct/`, `output/publication_figures/pymol_panels/panel_fig5b_motifs_3d.png`, `panel_fig5c_akap7_pocket.png`, `panel_fig5c_rva_pocket.png` |

### Supplemental Figures (9)

| Figure | Output File | Generator Script | Primary Data Inputs |
| :--- | :--- | :--- | :--- |
| **Figure S1** | `output/publication_figures/FigS1_ModelGains_and_AlignmentSensitivity.png` | `scripts/pub_03_supp_figs_s1_s7.py` (`make_fig_s1`) | `results/ws1_phylogenetics/01_reinferred_trees/`, `02_denovo_alignments/`, `03_topology_tests/` |
| **Figure S2** | `output/publication_figures/FigS2_Embeco_AlphaCoV_Transfer.png` | `scripts/pub_03_supp_figs_s1_s7.py` (`make_fig_s2`) | `results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha/` |
| **Figure S3** | `output/publication_figures/FigS3_Sobecovirus_and_Soracovirus_Controls.png` | `scripts/pub_03_supp_figs_s1_s7.py` (`make_fig_s3`) | `results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/`, `results/ws3c_af3_validation/phase3_controls/` |
| **Figure S4** | `output/publication_figures/FigS4_Nidovirus_Recombination.png` | `scripts/pub_03_supp_figs_s1_s7.py` (`make_fig_s4`) | `results/ws1_phylogenetics/04_pde_rdrp_congruence/` |
| **Figure S5** | `output/publication_figures/FigS5_ASR_Controls.png` | `scripts/pub_03_supp_figs_s1_s7.py` (`make_fig_s5`) | `results/ws2_asr_divergence/`, `results/ws3c_af3_validation/phase3_controls/` |
| **Figure S6** | `output/publication_figures/FigS6_pLDDT_and_Structural_Controls.png` | `scripts/pub_03_supp_figs_s1_s7.py` (`make_fig_s6`) | `results/ws3_structures/`, `original_data/structural_models/` |
| **Figure S7** | `output/publication_figures/FigS7_RVG_Controls.png` | `scripts/pub_03_supp_figs_s1_s7.py` (`make_fig_s7`) | `results/ws3c_af3_validation/phase3_controls/`, `results/ws3b_rvbg_deep_dive/evolution/`, `results/peer_review_fixes/` |
| **Figure S8** | `output/publication_figures/FigS8_FullUncollapsed_ViralPDE_Trees.png` | `scripts/pub_04_supp_fig_s8_full_trees.py` | `results/ws1_phylogenetics/01_reinferred_trees/`, `results/ws1_phylogenetics/05_phase3_followups/ws1_f2_3d_core/` |
| **Figure S9** | `output/publication_figures/FigS9_WS4_Motif_Geometry_Audit.png` | `scripts/pub_06_supp_fig_s9_motif_audit.py` | `results/ws4_motif_coevolution/struct/ramachandran_audit.csv`, `upstream_rloop_experimental.csv`, `upstream_rloop_af3_ensembles.csv` |

### PyMOL Structural Panels (6)

- `scripts/pub_00_pymol_renders.py` → `panel_fig2c_sobeco_3d.png`, `panel_fig5b_merbeco_tail_3d.png`, `panel_fig6b_rvg_loop_3d.png` (all input PDBs tracked in Git).
- `scripts/pub_05_pymol_fig5.py` → `panel_fig5b_motifs_3d.png`, `panel_fig5c_akap7_pocket.png`, `panel_fig5c_rva_pocket.png` (requires `make fetch-data` for `2VFK`, `4RPT`, `6O6B`).

---

## 5. Tracked GitHub Scope vs. Zenodo Raw Archive Boundary

This GitHub repository tracks all `67` public analysis and figure scripts (`79` total Python scripts including `12` archived/local helper utilities recorded in telemetry), environment specifications, curated summary tables (`.csv`, `.json`), maximum-likelihood trees (`.treefile`, `.iqtree`), alignments (`.fasta`, `.fa`, `.phy`, `.nwk`), the read-only 2024 FigShare dataset (`original_data/`), the 14 publication figures + 6 PyMOL panels (`output/publication_figures/`), public Methods & sanitized telemetry (`output/METHODS.md`, `output/verified_references.json`, `output/project_telemetry_public.json`), and the interactive web supplement (`interactive_supplement.html`).

Large raw intermediate files (**715.2 MB** uncompressed / **~215 MB** compressed across four modular workstream `.tar.gz` bundles, `2,258` files under `results/`, of which **~654 MB** are raw IQ-TREE 3 + AlphaFold 3 archives) are excluded via `.gitignore` and permanently archived on **Zenodo**:

- **Modular Raw Phylogenetics & AlphaFold 3 Archive (`v1.1.0`, Dataset, CC BY 4.0):** Evergreen Concept DOI [10.5281/zenodo.25621024](https://doi.org/10.5281/zenodo.25621024) (latest `v1.1.0` record [zenodo.org/records/25645000](https://zenodo.org/records/25645000); four modular workstream `.tar.gz` bundles + `FILE_MANIFEST.csv` + `ZENODO_README.md` + per-bundle `SHA256SUMS.txt`).
- **Repository Software Release (`v1.0.2`, Software, MIT):** Evergreen Concept DOI [10.5281/zenodo.25620901](https://doi.org/10.5281/zenodo.25620901) (latest `v1.0.2` record [zenodo.org/records/25701471](https://zenodo.org/records/25701471)).

| Raw Archive Category | Files | Size | Distribution |
| :--- | ---: | ---: | :--- |
| IQ-TREE 3 raw intermediates (`.ufboot`, `.state`, `.ckp.gz`, `.gz`, `.mldist`, `.log`, `.trees`, `.contree`, `.bionj`, `.splits.nex`, `.sitefreq`, `.parstree`) | 1,002 | 488.0 MB | Zenodo archive |
| AlphaFold 3 raw five-model ensembles (`.cif`, `*full_data*.json`, `*summary_confidences*.json`, `*job_request.json`) | 1,057 | 166.1 MB | Zenodo archive |
| Exploratory intermediate plots under `results/` (`.png`, `.svg`) | 44 | 22.0 MB | Zenodo archive |
| Public RCSB PDB/mmCIF & AFDB structures + derived masked/superposed PDBs | 88 | 20.5 MB | `scripts/fetch_external_data.sh` (public structures) + Zenodo |
| Raw GenBank sequence dumps (`*.gb`) | 3 | 15.4 MB | Zenodo archive |
| Miscellaneous raw intermediates (`.nex`, etc.) | 64 | 3.2 MB | Zenodo archive |
| **Total raw `results/` excluded from Git** | **2,258** | **715.2 MB** | **Zenodo + `fetch_external_data.sh`** |

All **14 publication figures (`make figures`)** and **`interactive_supplement.html` (`make supplement`)** regenerate deterministically in a clean Git checkout with zero external downloads.

---

## 6. Verification & Regeneration Commands

```bash
# Validate Python syntax across all tracked scripts
make check-syntax

# Run the AST publication-figure style & empiricism linter (must report 0 violations)
make audit-style

# Confirm all 83 original_data/ files and 14 publication PNGs + 6 PyMOL panels are intact
make verify-data
make verify-figures

# Run the full verification suite (matches GitHub Actions CI)
make verify

# Regenerate all 14 publication PNGs from saved results/ (100% offline)
make figures

# Rebuild the single-file interactive HTML supplement from tracked outputs
make supplement

# Fetch pinned public RCSB PDB/mmCIF + AlphaFold DB structures for WS4 & PyMOL replay
make fetch-data
```
