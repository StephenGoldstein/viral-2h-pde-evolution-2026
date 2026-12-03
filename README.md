# Viral 2H-Phosphodiesterase Evolution (2026 Re-Evaluation)

Reproducible phylogenetic, ancestral sequence reconstruction (ASR), and structural biology pipeline re-evaluating and extending **Goldstein & Elde (2024)**, *PNAS* 121(5):e2312691121 ([10.1073/pnas.2312691121](https://doi.org/10.1073/pnas.2312691121)).

## Summary of Findings

1. **Five Independent Captures Confirmed Under Rate-Heterogeneous & 3D-Anchored Modeling:** Re-inferring all nine 2024 datasets in IQ-TREE 3 with full among-site rate heterogeneity (+47.8 to +1,461.6 lnL) and an independent 100% 3D-structure-anchored 192-column core alignment confirms five independent viral 2H-PDE captures and an early *Embecovirus* → rodent *Alphacoronavirus* NS2 transfer (nesting within the derived MHV + BCoV clade rejected, AU *p* < 10⁻⁴).
2. **A Non-Syntenic Betacoronavirus 2H-PDE (*Sobecovirus* `PX207553.1`):** Mining 2024–2026 nidovirus genomes reveals a folded, catalytically intact post-Spike ORF3a 2H-PDE in a shrew betacoronavirus distinct from the *Alphacoronavirus* *Soracovirus* (`KY370053`), raising *Coronaviridae* 2H-PDE architectures to four non-syntenic loci.
3. **Intra-Clade Recombination Separates From Tip Noise:** Matched 89-taxon nidovirus PDE vs. RdRp bootstrap distributions localize strong modular exchange within *Embecovirus* and *Merbecovirus* while ruling out cross-clade RdRp–PDE discordance.
4. **Outgroup-Free ASR & Coordinate-Confidence Structural Masking:** Removing host mouse AKAP7 outgroup peeking and 1D misalignment revises the apparent ancestral "walk-back" toward cellular AKAP7; masking low-confidence AlphaFold 2 regions (`pLDDT ≥ 70`) separates disordered merbecovirus N-termini from folded-core divergence benchmarked against true human AKAP7 (`PDB 5JJ2`) and rat AKAP7 (`PDB 2VFK`).
5. **Avian Rotavirus G Active-Site Remodeling & Post-Inactivation Purifying Selection:** Expanded 34-taxon RVB/RVG VP3 phylogenetics, rate-heterogeneous codon ASR, and AlphaFold 3 ensembles resolve a two-component intramolecular epistatic shift widening the active-site cleft (`T18–pos90`) in terrestrial avian RVG, followed by continued purifying selection (`dN/dS = 0.165`) on the catalytically inactive fold.

## Repository Layout

```text
.
├── original_data/                 # Read-only 2024 PNAS FigShare dataset (Project 164854, 83 files)
├── scripts/                       # Modular analysis (ws1–ws3c), peer-review, and figure scripts
├── results/                       # Saved alignments, IQ-TREE 3 outputs, AU tests, AF3 & US-align tables
├── output/
│   ├── publication_figures/       # 12 publication-ready 300-DPI PNGs (Fig1–Fig4, FigS1–FigS8)
│   └── paperpile_pmids.txt        # Verified PubMed identifiers for bibliography management
├── docs/
│   └── REPRODUCIBILITY.md         # Full pipeline guide, software versions & figure provenance table
├── environment.yml                # Portable Conda environment specification
├── Makefile                       # Verification, linting, and figure regeneration targets
├── CITATION.cff                   # Machine-readable citation metadata
└── LICENSE                        # MIT License (code); CC-BY-4.0 (figures & derived tables)
```

## Quickstart

```bash
# 1. Create and activate the reproducible Conda environment
conda env create -f environment.yml
conda activate pnas2024_reanalysis

# 2. Run syntax, publication style-lint, data integrity, and figure checks
make verify

# 3. Regenerate all 4 main and 8 supplemental publication figures from saved results/
make figures
```

See [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) for the complete figure-to-script-to-data provenance matrix, CLI tool versions, database provenance (`PDB 5JJ2` vs. `2VFK`), and step-by-step pipeline commands.

## Data Provenance & Citation

- **Original 2024 Dataset:** `original_data/` mirrors FigShare Project 164854 ([Goldstein & Elde 2024, *PNAS*](https://doi.org/10.1073/pnas.2312691121)).
- **Large Raw Archives:** Multi-hundred-MB raw IQ-TREE replicate/state outputs (`*.ufboot`, `*.state`) and AlphaFold 3 coordinate/PAE ensembles (`*.cif`, `*full_data*.json`) are excluded from Git and reserved for Zenodo/FigShare deposition (see [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md)); all 12 figures regenerate directly from tracked summary tables and trees.
- **Citation & License:** See [CITATION.cff](CITATION.cff). Code is under the [MIT License](LICENSE); derived tables and figures are shared under CC-BY-4.0.
