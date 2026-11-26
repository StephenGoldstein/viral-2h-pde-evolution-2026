# Workstream 3 Summary: pLDDT-Gated & Core-Domain Structural Biology, Experimental Crystal Benchmarking, and RVB/RVG Active-Site Forensics

Reanalysis of **Goldstein SA & Elde NC (2024), *PNAS* 121(5):e2312691121** (*"Recurrent viral capture of cellular phosphodiesterases that antagonize OAS-RNase L"*), correcting all structural-biology defects identified in the prior Claude reanalysis (`AM-05`, `AM-07`, `AM-08`, `AM-10`) and extending the 2024 study with experimental viral PDE crystal benchmarks and atomic-resolution active-site forensics.

---

## Executive Verdict: What Holds Up, What Was Artifactual, and What Is New

1. **Resolution of the 2007 RCSB PDB AKAP7 misannotation (`2VFK`/`2VFY` = Rat `Q6JP77`; `5JJ2` = only true Human experimental crystal) — ALL WS3 structural conclusions hold identically against true Human AKAP7:** Exhaustive RCSB PDB sequence search (`≥40%` id to human `NP_057461.2` / `Q9P0M2` res 83–287) recovered 6 structures: **5 of 6** (`2VFK` 1.50 Å + AMP, `2VFY` 1.80 Å apo, `2VFL` 2.25 Å + CMP, `3J4Q`/`3J4R` 35 Å EM) carry `SOURCE: HOMO SAPIENS / TAXID 9606` in their PDB header while mapping to **Rat (*Rattus norvegicus*) `Q6JP77`** (100.0% Rat; only 83.4% / 34 differences vs true Human), whereas **`5JJ2` (1.25 Å, Bjerregaard-Andersen et al. 2016)** is the **sole true Human (`Q9P0M2`, 100.0% identity)** experimental AKAP7 PDE crystal in the PDB. Despite 34 sequence substitutions, Rat `2VFK` overlays true Human `AF-Q9P0M2` (205-aa PDE, mean pLDDT 94.32) at **0.70 Å** (`TM = 0.984`) and true Human `5JJ2` (+malonate) at **1.14 Å** (`TM = 0.956`; active-site malonate `MLI:A301` sits **0.856 Å** from `2VFK`'s AMP phosphorus; catalytic `H1–H2 Nε2` = **7.12 Å** Rat `2VFK` vs **7.01 Å** Human `5JJ2` vs **7.30 Å** Human `AF-Q9P0M2`). Across all 4 regimes, viral RMSDs against true Human `AF-Q9P0M2` (`r = 0.943–0.989`, mean `|ΔRMSD| = 0.038–0.086 Å`) and `5JJ2` (`r = 0.835–0.940`, mean `|ΔRMSD| = 0.145–0.220 Å`) leave **every clade ranking, Merbeco divergence p-value, and active-site conclusion completely unchanged** (and strengthen Core `seq_id ~ TM_norm_viral` to `ρ = 0.963, p = 1.35 × 10⁻⁷` vs `5JJ2` and `ρ = 0.924, p = 6.45 × 10⁻⁶` vs `AF-Q9P0M2`).
2. **Merbecovirus divergence *from host AKAP7* HOLDS UP across all confidence, core-domain, and mammalian ortholog regimes** — even after removing the 50–70 aa disordered N-terminal tails (pLDDT ≥ 70 masking) and on the deposited `*_Core` domains (`AncMERS_Core`, `AncHKU4_Core`), Merbecovirus NS4b retains the highest rigid RMSD among functional viral PDEs vs Rat `2VFK` (Full **3.225** vs **2.445 Å**, Mann-Whitney `p = 0.00174`; pLDDT ≥ 70 **2.935** vs **2.389 Å**, `p = 0.00336`; Core/Compact **3.195** vs **2.485 Å**, `p = 0.0190`; Core pLDDT ≥ 70 **2.980** vs **2.386 Å**, `p = 0.0302`), vs True Human `5JJ2` (`p = 0.00174, 0.00534, 0.0190, 0.0302`), and vs True Human `AF-Q9P0M2` (`p = 0.00173, 0.00173, 0.0188, 0.0300`).
3. **HOWEVER, Merbecovirus *intra-clade* structural volatility in Fig. 6E (`AncMerbeco` vs `AncHKU25`) was largely an AlphaFold2 disordered N-terminal tail artifact!** Once residues with pLDDT < 70 are masked, rigid US-align RMSD between `AncMerbeco` and `AncHKU25` (69.4% sequence identity; cited in Fig. 6E as FATCAT 2.71 Å with 2 twists vs Embecovirus 1.52 Å) **collapses from 2.81 Å to 1.31 Å** (`TM_max = 0.887`, `TM_min = 0.843`) — virtually indistinguishable from `AncEmbeco` vs `AncGrimso` over the 189-aa PDE core (**1.25 Å**, `TM = 0.945` at 69.4% identity). Across all 6 intra-Merbeco pairs, pLDDT ≥ 70 masking cuts mean RMSD in half (**3.053 Å → 1.505 Å**; `TM_max` **0.712 → 0.887**). Genuine core-domain intra-Merbeco structural divergence persists ONLY across the deepest, sequence-divergent split (`AncMERS_Core` vs `AncHKU4_Core`: **2.54 Å** raw / **1.97 Å** pLDDT ≥ 70 at just **30–31%** sequence identity) — proportionate to sequence divergence, not decoupled from it.
4. **Experimental X-ray crystal benchmarking validates AF2 ancestral models to near-experimental precision:** `AncRVA` overlays experimental RVA VP3 crystals `5AF2` (1.39 Å, Brandmann & Jinek 2015) and `4RPT` (1.35 Å, Ogden et al. 2015) at **0.62 Å** (`TM_max = 0.982`) and **0.81 Å** (`TM_max = 0.972`) after pLDDT ≥ 70 masking — tighter than the `4RPT`-vs-`5AF2` crystal-to-crystal difference (**1.18 Å**, `TM_max = 0.943`)! Likewise, `AncMHV` (pLDDT ≥ 70) and `AncEmbeco_Core` match the experimental MHV NS2 crystal `4Z5V` (3.05 Å, Sui et al. 2016; 4 `MSE` residues cleanly converted to `MET`) at **1.30 Å** (`TM_max = 0.859`, 81% id) and **1.55 Å** (`TM_max = 0.907`, 56% id).
5. **Strict taxonomic separation of Rodent α-CoV (`AncAlphaCoV` / `AncAlphaCoV_Core`) vs Shrew α-CoV (`ShrewOrf4`, `KY370053`) cleanly resolves Fig. 5:** Fixing Claude's taxonomic conflation (`AM-05`) shows `AncEmbeco_Core` ↔ `AncAlphaCoV_Core` at **1.57 Å** (`TM_max = 0.917`, `TM_min = 0.913`, 42.5% id) — and pLDDT-masked full-length `AncEmbeco` ↔ `AncAlphaCoV` at **1.18 Å** (`TM_max = 0.875`) — and `AncAlphaCoV` matches the experimental MHV NS2 crystal `4Z5V` at **1.34 Å** (`TM_max = 0.844`), far closer than either is to Rat `2VFK` (**2.25–2.92 Å**), True Human `5JJ2` (**2.39–2.90 Å**), `AncMERS_Core` (**2.71–2.89 Å**), or degraded `ShrewOrf4` (**3.76 Å** full / **2.50 Å** masked; only 50.2% pLDDT ≥ 70, `TM_min = 0.449`).
6. **Sequence–structure decoupling is sharply attenuated after pLDDT masking and core extraction:** Across all viral-vs-viral AF2 pairs, `seq_id_struct` vs `RMSD` linear fit tightens from **R² = 0.534** (`r = −0.731`, Regime A full-length) → **R² = 0.705** (`r = −0.840`, Regime B pLDDT ≥ 70) → **R² = 0.900** (`r = −0.949`, `p = 9.6 × 10⁻⁴⁰`, Regime C Core/Compact; `TM_max` R² jumps **0.392 → 0.729 → 0.854**). Against AKAP7, Claude's `TM_norm_AKAP7`-only metric completely masked the sequence–structure correlation (`ρ = 0.242, p = 0.43` vs Rat `2VFK`), whereas length-appropriate `TM_norm_viral` on Core/Compact models recovers a strong correlation (`Spearman ρ = 0.846, p = 2.66 × 10⁻⁴` vs Rat `2VFK`; **`ρ = 0.963, p = 1.35 × 10⁻⁷`** vs True Human `5JJ2`; **`ρ = 0.924, p = 6.45 × 10⁻⁶`** vs True Human `AF-Q9P0M2`). True decoupling is confined to the inter-clade twilight zone (<25% identity; inter-clade pLDDT ≥ 70 `ρ = −0.122, p = 0.155`).
7. **Atomic-resolution `RVBactive` (`GU_391303`) vs `RVGinactive` (`NC_021589`) active-site forensics (Fig. 8) identifies concrete, testable structural causes for why `N90T` reversion alone failed to rescue activity:** Although global Cα RMSD is **0.72 Å** (**0.609 Å backbone / 0.661 Å Cα** within ≤6 Å of the cleft), superimposing Rat `2VFK`+AMP reveals:
   - **Catastrophic Motif #2 sidechain displacement:** In `RVGinactive`, `N90` flips **5.61 Å** away from the AMP phosphate oxygen (vs **2.05 Å** in `RVBactive`, **2.17 Å** in `AncRVBG`, **2.25 Å** in `4RPT`, and **2.70 Å** in `2VFK`) and forms an aberrant **3.30 Å** contact with `N54.O`.
   - **Two conserved intramolecular salt bridges collapse in `RVGinactive` (plus loss of a chicken-stem Motif-1-to-loop polar contact):** (i) **`D3Y`** breaks the N-to-C terminal bidentate salt bridge **`D3–R115`** (**2.57–2.73 Å** in `AncRVBG`/`AncRVB`/`RVBactive`/`AncRVG`/`AncRVG_chicken` → **7.40 Å** in `RVGinactive`) — exposing the 3D structural role of the viral `AD(D/K/Q)` motif; (ii) **`R105E + D35F`** abolishes the **`R105–N35/D35`** H-bond/salt bridge (**2.66–3.43 Å** across all ancestral/active models → lost); and (iii) **`K14M`** (4.49 Å from `H16`) eliminates the **`K14–D/E93`** salt bridge present in `AncRVBG`/`AncRVB`/`AncRVG_chicken` (**2.62–2.77 Å** → absent in nonpolar `M14`, as well as in nonpolar `RVBactive` `V14` and `AncRVG` `I14`), leaving the chicken-lineage poly-acidic `93-EDGDDKDE-100` Motif-2 trailing loop uncompensated next to `H16`.
   - **Localized 1.8–2.6 Å backbone remodeling behind Motif #2 + RVB-invariant & HMN-derived cleft shifts:** The 6-residue trailing loop **cols 93–98** (`93-DDSDIP-98` in `AncRVBG` → `93-TERNVP-98` in `RVBactive` → `93-EDGDDK-98` within the `93-EDGDDKDE-100` acidic patch of chicken RVGs) shows the largest local backbone shift in the entire domain (**2.57 Å** peak Cα displacement at col 94 `E94D`, **2.29 Å** at `S95G`, **2.09 Å** at `D93E`, **1.79 Å** at `D96`, **1.13 Å** at `I97D`). Among RVB-invariant sites (`20/20` in `RVBG_AKAP.fasta`), chicken/`HMN` RVGs mutate **`G51K`** (`G:20/20` RVB, `ΔV = +108.5 Å³`, 7.21 Å from AMP adenine), **`N15S`** (`N:20/20` RVB, 1.33 Å from `H16`), **`P98K`** (`P:20/20` RVB), and **`T90N`** (`T:20/20` RVB), joined by near-invariant **`P78A`** (`P:19/20` RVB, `A:3/3` HMN) + **`T23E`** (`T:18/20` RVB, `E:3/3` HMN) on directly H-bonded loops (`3.20–3.29 Å`), and lineage-specific shifts **`K54N`** (polymorphic in RVB `K:9/D:7/N:2/P:1/R:1`, but `K` in `AncRVBG`/waterbird/basal chicken → `N:5/5` in `HMN`/`HMR`), **`I53L`** (`L:3/3` in `HMN`, 4.44 Å from AMP ribose), **`H82S`**, and **`R105E`** (`E:5/5` in `HMN`/`HMR`).

---

## 1. Structural Inventory, Experimental Crystal Anchors & pLDDT Profiles

All 23 deposited AlphaFold2 v2.1.2 `ranked_0.pdb` models from `original_data/structural_models/` and 5 initial experimental X-ray crystal structures fetched/verified in `pdb_refs/` were processed by [ws3_01_inventory_and_crystals.py](../../scripts/ws3_01_inventory_and_crystals.py) (full tables in [model_inventory.csv](model_inventory.csv), [per_residue_plddt.csv](per_residue_plddt.csv), and [crystal_refs_metadata.json](crystal_refs_metadata.json)). Following discovery of the 2007 RCSB PDB header error on `2VFK`/`2VFY`, [ws3_05_true_human_akap7_audit.py](../../scripts/ws3_05_true_human_akap7_audit.py) surveyed all AKAP7 structures in RCSB PDB and added **true Human `5JJ2` (1.25 Å X-ray)** and **true Human `AF-Q9P0M2` (205-aa AFDB v6 PDE domain)** ([akap7_pdb_survey.json](akap7_pdb_survey.json)).

### 1A. Experimental X-Ray Crystal & True Human AKAP7 Structural Anchors

| ID | Label in CSVs | True Species / UniProt | Resolution / pLDDT | Chain | Length | Ligands / Notes | Citation |
|---|---|---|---:|---|---:|---|---|
| `2VFK` | `2VFK_HsAKAP7_AMP` *(legacy ID; **Rat**)* | **Rat** (`Q6JP77`; PDB header misannotated `Homo sapiens`) | 1.50 Å | A | 205 aa (88–292) | **AMP:A1293** (23 heavy atoms in cleft); cloned from rat IMAGE `7315112`; matches live RCSB 205/205 | Gold et al. (2008), *J. Mol. Biol.* 375:1329 (PMID `18082768`) |
| `2VFY` | `2VFY_HsAKAP7_apo` *(legacy ID; **Rat**)* | **Rat** (`Q6JP77`; PDB header misannotated `Homo sapiens`) | 1.80 Å | A | 203 aa (88–290) | Apo control (matches `2VFK` at 0.52 Å, `TM = 0.991`) | Gold et al. (2008), *J. Mol. Biol.* 375:1329 (PMID `18082768`) |
| **`5JJ2`** | **`5JJ2_TrueHuman_AKAP7_MLI`** | **True Human** (`Q9P0M2` / `NP_057461.2`, 100.0% id) | **1.25 Å** | A | 211 aa (76–286) | **`MLI:A301`–`A306`** (`MLI:A301` sits **0.856 Å** from `2VFK` AMP P); sole true human AKAP7 crystal in PDB | Bjerregaard-Andersen et al. (2016), *Acta Crystallogr. F* 72:591 (PMID `27487922`) |
| **`AF-Q9P0M2`** | **`AF_Q9P0M2_Human_AKAP7_PDE205`** | **True Human** (`Q9P0M2` / `NP_057461.2`, 100.0% id) | mean pLDDT **94.32** (88.3% ≥90) | A | 205 aa (83–287) | AlphaFoldDB v6 (`AF-Q9P0M2-F1-model_v6.pdb`), exact 205-aa PDE central domain homologous to `2VFK` | Varadi et al. / AlphaFoldDB v6 |
| `4Z5V` | `4Z5V_MHV_NS2` | MHV (Embecovirus) | 3.05 Å | A | 161 aa (7–167) | **4 `MSE` (SeMet) converted to `MET` ATOM**; longest chain (B = 148 aa) | Sui et al. (2016), *J. Gen. Virol.* 97:880 |
| `4RPT` | `4RPT_RVA_VP3` | Rotavirus A (RVA) | 1.35 Å | A | 144 aa (692–835) | `MLI:A1001` (11.28 Å from `2VFK` AMP P), `EDO:A1002` | Ogden et al. (2015), *J. Virol.* 89:6633 |
| `5AF2` | `5AF2_RVA_VP3` | Rotavirus A (RVA) | 1.39 Å | A | 141 aa (695–835) | `15P:A1836`, `K:A1837/A1838` | Brandmann & Jinek (2015), *Proteins* 83:997 |

### 1B. Per-Model pLDDT Quality & Disordered Tail Localization (All 23 AF2 Models)

| Model | Clade (AM-05 Strict) | Type | Full Len | pLDDT ≥ 70 Len | Mean pLDDT | Median | Min | % ≥ 70 | % ≥ 90 | N-term <70 | C-term <70 | Internal <70 |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `AncEmbeco_Core` | Embeco | core | 181 | 181 | **96.47** | 97.59 | 82.87 | 100.0% | 94.5% | 0 | 0 | 0 |
| `AncEmbeco` | Embeco | full-length | 278 | 244 | 89.33 | 95.66 | 35.87 | 87.8% | 69.8% | 1 | 16 | 17 |
| `AncGrimso` | Embeco | full-length | 283 | 251 | 87.56 | 92.41 | 35.36 | 88.7% | 64.3% | 4 | 11 | 17 |
| `AncHKU24` | Embeco | full-length | 276 | 236 | 85.77 | 91.23 | 27.53 | 85.5% | 56.2% | 1 | 17 | 22 |
| `AncMHV` | Embeco | full-length | 262 | 213 | 83.60 | 89.98 | 41.91 | 81.3% | 50.0% | 1 | 6 | 42 |
| `AncAlphaCoV_Core` | **Rodent α-CoV** | core | 182 | 181 | **92.89** | 93.90 | 62.75 | 99.5% | 85.2% | 0 | 0 | 1 |
| `AncAlphaCoV` | **Rodent α-CoV** | full-length | 275 | 191 | 79.78 | 88.82 | 32.98 | 69.5% | 47.3% | 0 | 19 | 65 |
| `ShrewOrf4` | **Shrew α-CoV (degraded)** | full-length | 249 | **125** | **65.38** | 71.48 | 23.29 | **50.2%** | 14.5% | 6 | **88** | 30 |
| `AncMERS_Core` | Merbeco | core | 207 | 182 | 87.03 | 92.40 | 38.55 | 87.9% | 67.6% | 12 | 0 | 13 |
| `AncHKU4_Core` | Merbeco | core | 200 | 180 | 85.55 | 90.14 | 37.64 | 90.0% | 51.0% | 11 | 2 | 7 |
| `AncMERS` | Merbeco | full-length | 258 | 178 | 77.69 | 89.96 | 31.48 | 69.0% | 49.2% | **62** | 2 | 16 |
| `AncHKU25` | Merbeco | full-length | 251 | 176 | 77.38 | 89.54 | 33.05 | 70.1% | 47.4% | **50** | 6 | 19 |
| `AncMerbeco` | Merbeco | full-length | 246 | 167 | 75.72 | 85.60 | 32.53 | 67.9% | 32.9% | **57** | 5 | 17 |
| `AncHKU4` | Merbeco | full-length | 265 | 185 | **73.18** | 88.07 | 22.39 | 69.8% | 40.0% | **70** | 3 | 7 |
| `AncToV` | Torovirus | compact | 141 | 140 | 94.01 | 95.80 | 66.69 | 99.3% | 88.7% | 0 | 0 | 1 |
| `AncRVA` | RVA | compact | 142 | 136 | 93.46 | 95.62 | 55.39 | 95.8% | 89.4% | 2 | 1 | 3 |
| `AncRVB` | RVBG | compact | 115 | 114 | 95.48 | 96.79 | 68.59 | 99.1% | 92.2% | 0 | 1 | 0 |
| `AncRVBG` | RVBG | compact | 115 | 114 | 95.10 | 96.49 | 69.25 | 99.1% | 91.3% | 0 | 1 | 0 |
| `AncRVG` | RVBG | compact | 115 | 114 | 94.48 | 96.34 | 68.96 | 99.1% | 87.8% | 0 | 1 | 0 |
| `AncRVG_chicken` | RVBG | compact | 116 | 115 | 94.89 | 96.78 | 60.34 | 99.1% | 91.4% | 0 | 1 | 0 |
| `AncRVG_waterbird` | RVBG | compact | 114 | 113 | 94.09 | 96.02 | 62.19 | 99.1% | 82.5% | 0 | 1 | 0 |
| `RVBactive_GU_391303` | RVBG | compact | 115 | 114 | 94.33 | 96.43 | 69.67 | 99.1% | 81.7% | 0 | 1 | 0 |
| `RVGinactive_NC_021589` | RVBG | compact | 116 | 115 | 94.99 | 96.95 | 59.25 | 99.1% | 87.9% | 0 | 1 | 0 |

See [fig1_plddt_and_vs2vfk.png](figures/fig1_plddt_and_vs2vfk.png) (Panels A–B). Notably, even the deposited Merbeco `*_Core` models retain 11–12 aa N-terminal residues <70 pLDDT and 7–13 internal <70 residues, motivating our fourth check (`C_core_plddt70`).

---

## 2. Multi-Regime US-align Structural Matrices & Re-Evaluation of Paper/Claude Claims

Computed via [ws3_02_structural_alignments.py](../../scripts/ws3_02_structural_alignments.py) using `USalign -mol prot` across **Regime A** (full-length, 378 pairs: [pairwise_regimeA_full.csv](pairwise_regimeA_full.csv)), **Regime B** (pLDDT ≥ 70 masked, 378 pairs: [pairwise_regimeB_plddt70.csv](pairwise_regimeB_plddt70.csv)), **Regime C** (deposited `*_Core` + compact + crystals, 153 pairs: [pairwise_regimeC_core.csv](pairwise_regimeC_core.csv)), and **Regime C_plddt70** (153 pairs: [pairwise_regimeC_core_plddt70.csv](pairwise_regimeC_core_plddt70.csv)). Independent cross-validation against `tmtools.tm_align` across all 27 queries vs `2VFK` showed **0.00000** maximum `|ΔTM_norm_target|` in both Regimes A and B ([hypothesis_tests_summary.json](hypothesis_tests_summary.json)).

### 2A. Comparison to Rat AKAP7 (`2VFK`, 205 aa; PDB-Misannotated as Human) Across Regimes (Fixing Claude's Normalization & pLDDT Bugs)

> **Provenance note:** `2VFK` was used as "HsAKAP7" in Goldstein & Elde (2024) and Claude's prior reanalysis due to its 2007 RCSB PDB header error (`SOURCE: HOMO SAPIENS`, actual sequence 100.0% Rat `Q6JP77`). We preserve `2VFK` here for exact apples-to-apples auditing against both prior studies and verify complete invariance against **true Human AKAP7 (`5JJ2` 1.25 Å crystal & `AF-Q9P0M2` 205-aa AFDB v6)** in **Section 2E** below.

Full per-model table in [vs_2VFK_all_regimes.csv](vs_2VFK_all_regimes.csv); clade averages below exclude `*_Core` duplicates in Regimes A & B so every model is counted once:

| Clade (AM-05 Strict) | Regime A: Full-length (RMSD / `TM_viral` / `TM_AKAP7`) | Regime B: pLDDT ≥ 70 (RMSD / `TM_viral` / `TM_AKAP7`) | Regime C: Core / Compact (RMSD / `TM_viral` / `TM_AKAP7`) | Regime C_plddt70 (RMSD / `TM_viral` / `TM_AKAP7`) |
|---|---|---|---|---|
| **Torovirus** (`AncToV`, n=1) | **2.14 Å** / 0.802 / 0.580 | **2.14 Å** / 0.802 / 0.576 | **2.14 Å** / 0.802 / 0.580 | **2.14 Å** / 0.802 / 0.576 |
| **Embeco** (n=4 full / n=1 core) | 2.37 Å / 0.580 / 0.753 | 2.46 Å / 0.647 / 0.732 | **2.25 Å** / **0.817** / **0.732** | **2.25 Å** / **0.817** / **0.732** |
| **RVBG** (n=7 compact) | 2.47 Å / 0.759 / 0.460 | 2.32 Å / 0.763 / 0.459 | 2.47 Å / 0.759 / 0.460 | 2.32 Å / 0.763 / 0.459 |
| **Rodent α-CoV** (`AncAlphaCoV`, n=1) | 2.57 Å / 0.577 / 0.747 | 2.53 Å / 0.751 / 0.706 | 2.92 Å / 0.772 / 0.698 | 2.92 Å / 0.771 / 0.694 |
| **RVA** (`AncRVA`, n=1) | 2.73 Å / 0.789 / 0.577 | 2.70 Å / 0.794 / 0.559 | 2.73 Å / 0.789 / 0.577 | 2.70 Å / 0.794 / 0.559 |
| **Merbeco** (n=4 full / n=2 core) | **3.23 Å** / 0.566 / 0.681 | **2.94 Å** / 0.751 / 0.661 | **3.20 Å** / **0.688** / 0.683 | **2.98 Å** / **0.746** / 0.671 |
| **Shrew α-CoV** (`ShrewOrf4`, degraded) | 3.85 Å / 0.487 / 0.572 | 3.05 Å / 0.721 / 0.484 | *(no core model; degraded)* | *(no core model; degraded)* |
| *Crystal ref:* `4Z5V_MHV_NS2` (161 aa) | 2.32 Å / 0.787 / 0.638 | — | 2.32 Å / 0.787 / 0.638 | — |
| *Crystal ref:* `4RPT_RVA_VP3` (144 aa) | 2.92 Å / 0.757 / 0.563 | — | 2.92 Å / 0.757 / 0.563 | — |
| *Crystal ref:* `5AF2_RVA_VP3` (141 aa) | 2.67 Å / 0.788 / 0.573 | — | 2.67 Å / 0.788 / 0.573 | — |

**Key corrections over Claude's reanalysis (`AM-07`):**
- Reporting only `TM_norm_AKAP7` (`L = 205`) artificially penalized compact viral PDEs (`AncToV` 141 aa: 0.580 → **0.802**; `AncRVA` 142 aa: 0.577 → **0.789**; `AncRVBG` 115 aa: 0.461 → **0.762** when normalized by viral domain length; see [fig1_plddt_and_vs2vfk.png](figures/fig1_plddt_and_vs2vfk.png) Panel D). All functional viral PDE cores exhibit high fold conservation to `2VFK` (`TM_norm_viral = 0.67–0.82`).
- Even with pLDDT ≥ 70 masking and deposited `*_Core` domains, Merbecovirus retains significantly higher RMSD to `2VFK` than other functional viral clades (excluding degraded `ShrewOrf4`): `MWU p = 0.00174` (Regime A), `p = 0.00336` (Regime B), `p = 0.0190` (Regime C), and `p = 0.0302` (Regime C_plddt70). Note that `AncMerbeco` masked (167 aa) drops to **2.64 Å** (`TM_norm_viral = 0.800`), while derived `AncMERS` (**3.20 Å** / `AncMERS_Core` **3.16 Å**) and `AncHKU25` (**3.00 Å**) remain the most structurally diverged from `2VFK`.

### 2B. Experimental Crystal Benchmarking (`4Z5V`, `4RPT`, `5AF2`, `2VFK`, `2VFY`)

Full results in [experimental_crystal_benchmark.csv](experimental_crystal_benchmark.csv) and [fig2_heatmap_intraclade_and_crystals.png](figures/fig2_heatmap_intraclade_and_crystals.png) Panel C:

| Query (`model_A`) | Crystal Ref (`model_B`) | Regime | `L_ali` | RMSD (Å) | `TM_norm_A` | `TM_norm_B` | `seq_id_struct` |
|---|---|---|---:|---:|---:|---:|---:|
| `2VFK_HsAKAP7_AMP` | `2VFY_HsAKAP7_apo` | Crystal ctrl | 203 | **0.52** | 0.981 | 0.991 | 100.0% |
| `4RPT_RVA_VP3` | `5AF2_RVA_VP3` | Crystal ctrl | 141 | **1.18** | 0.924 | 0.943 | 83.7% |
| `AncRVA` | `5AF2_RVA_VP3` (1.39 Å) | A_full / **B_plddt70** | 141 / 136 | 1.03 / **0.62** | 0.963 / **0.982** | 0.970 / 0.947 | 89.4% / 89.0% |
| `AncRVA` | `4RPT_RVA_VP3` (1.35 Å) | A_full / **B_plddt70** | 142 / 136 | 1.02 / **0.81** | 0.962 / **0.972** | 0.949 / 0.919 | 78.2% / 77.2% |
| `AncMHV` | `4Z5V_MHV_NS2` (3.05 Å) | A_full / **B_plddt70** | 160 / 147 | 1.61 / **1.30** | 0.576 / 0.658 | **0.914** / 0.859 | 80.0% / 81.0% |
| `AncEmbeco_Core` | `4Z5V_MHV_NS2` (3.05 Å) | Core (100% ≥70) | 156 | **1.55** | 0.811 | **0.907** | 55.8% |
| `AncAlphaCoV` (Rodent) | `4Z5V_MHV_NS2` (3.05 Å) | A_full / **B_plddt70** | 155 / 145 | 1.60 / **1.34** | 0.533 / 0.718 | **0.885** / 0.844 | 38.7% / 40.0% |
| `AncAlphaCoV_Core` | `4Z5V_MHV_NS2` (3.05 Å) | Core / B_plddt70 | 157 / 156 | 1.76 / **1.70** | 0.789 / 0.792 | **0.884** / 0.883 | 38.2% / 38.5% |
| `AncRVBG` | `4RPT_RVA_VP3` (inter-clade) | B_plddt70 | 107 | 2.35 | 0.769 | 0.628 | 19.6% |
| `ShrewOrf4` (degraded) | `4Z5V_MHV_NS2` | A_full / B_plddt70 | 144 / 125 | 3.04 / 2.50 | 0.495 / 0.819 | 0.728 / 0.658 | 15.3% / 16.8% |
| `AncMERS_Core` | `4Z5V_MHV_NS2` | B_plddt70 | 144 | 2.53 | 0.677 | 0.754 | 17.4% |

**Takeaway:** AF2 ancestral models reproduce real X-ray structures of both Embecovirus NS2 (`4Z5V`) and RVA VP3 (`4RPT`/`5AF2`) with **0.62–1.55 Å** backbone accuracy (`TM_max = 0.86–0.98`), strongly validating the structural fold reconstructions in Goldstein & Elde (2024) — and giving an experimental anchor confirming that **Rodent α-CoV (`AncAlphaCoV`)** matches experimental MHV NS2 (`4Z5V`) at **1.34 Å**, whereas **Shrew α-CoV (`ShrewOrf4`)** is as structurally distant (**2.50–3.04 Å**, 15–17% id) as Merbecovirus (`AncMERS_Core`, **2.53 Å**, 17% id)!

### 2C. Re-Testing Fig. 5 (Embeco → Rodent α-CoV HGT) and Fig. 6 (Merbeco Intra-Clade Volatility)

Full pairwise values in [intra_clade_comparison.csv](intra_clade_comparison.csv) and [embeco_core189_control.csv](embeco_core189_control.csv) ([fig2_heatmap_intraclade_and_crystals.png](figures/fig2_heatmap_intraclade_and_crystals.png) Panel B):

| Comparison | Published PNAS FATCAT | Regime A (Full) RMSD / `TM_max` | Regime B (pLDDT ≥ 70) RMSD / `TM_max` | PDE Core Only (1–189 / `*_Core` pLDDT≥70) | `seq_id_struct` |
|---|---|---|---|---|---|
| **Fig. 5B:** `AncEmbeco_Core` vs `AncAlphaCoV_Core` | 1.59 Å (43.5% id) | **1.57 Å** / **0.917** | **1.57 Å** / **0.912** | `1–189` full: **1.29 Å** / **0.928** | 42.5–44.6% |
| **Fig. 5 Full:** `AncEmbeco` vs `AncAlphaCoV` | — | 2.76 Å / 0.705 | **1.18 Å** / **0.875** | **1.29 Å** / **0.928** | 46.0% |
| **Fig. 5F Ctrl:** `AncEmbeco_Core` vs `AncMERS_Core` | 2.95 Å (14.3% id) | 2.89 Å / 0.744 | 2.71 Å / 0.737 | 2.71 Å / 0.737 | 17.0% |
| **Shrew Ctrl:** `AncEmbeco` vs `ShrewOrf4` | *(SI Fig. S1)* | 3.76 Å / 0.524 | 2.50 Å / 0.811 (`TM_min = 0.449`) | — | 19.4% |
| **Fig. 6B:** `AncEmbeco` vs `AncGrimso` | 1.52 Å (69.3% id) | 2.91 Å / 0.718 | 2.42 Å / 0.775 *(C-term hinge)* | **1.25 Å** / **0.945** | 69.4% |
| **Fig. 6C:** `AncGrimso` vs `AncMHV` | 1.83 Å (61.3% id) | 3.29 Å / 0.722 | 2.66 Å / 0.820 *(C-term hinge)* | **1.16 Å** / **0.902** | 63.6% |
| **Fig. 6E:** **`AncMerbeco` vs `AncHKU25`** | **2.71 Å (2 twists, 69.4% id)** | **2.81 Å** / 0.726 | **1.31 Å** / **0.887** | *(core = pLDDT≥70: **1.31 Å**)* | **69.4%** |
| **Fig. 6F:** `AncMERS` vs `AncHKU4` | 3.02 Å (2 twists, 26.6% id) | 3.43 Å / 0.645 | **2.21 Å** / **0.829** | `*_Core`: 2.54 Å → **1.97 Å** (`TM=0.857`) | 29.3–31.4% |
| Intra-Merbeco: `AncHKU25` vs `AncMERS` | — | 3.18 Å / 0.790 | **0.91 Å** / **0.952** | — | 57.6% |
| Intra-Merbeco: `AncMerbeco` vs `AncMERS` | — | 2.58 Å / 0.725 | **1.11 Å** / **0.911** | — | 49.7% |
| **Fig. 7E:** `AncRVA` vs `AncRVBG` | 3.12 Å (20.5% id) | 2.23 Å / 0.799 | 2.13 Å / 0.768 | 2.13 Å / 0.768 | 19.6–22.2% |
| **Fig. 7F:** `AncRVB` vs `AncRVG_waterbird` | 0.81 Å (47% id) | **0.69 Å** / **0.973** | **0.69 Å** / **0.973** | **0.69 Å** / **0.973** | 58.4% |

**Mechanistic diagnosis of Fig. 6:**
1. In **Embecovirus NS2**, full-length rigid RMSD between `AncGrimso` and `AncEmbeco`/`AncMHV` (2.42–2.66 Å even after pLDDT ≥ 70) is caused by a rigid-body hinge angle of the folded ~85-aa **C-terminal accessory domain** (aa ~190–283); isolating the 189-aa PDE core ([embeco_core189_control.csv](embeco_core189_control.csv)) yields nearly identical PDE folds across all 6 Embeco pairs (**mean 1.18 Å, range 1.14–1.25 Å; mean TM = 0.928**).
2. In **Merbecovirus NS4b**, the 50–70 aa **disordered N-terminal tail** (pLDDT 22–65) inflated every full-length intra-clade RMSD (mean **3.053 Å** → **1.505 Å** after pLDDT ≥ 70 masking; `MWU p` for Merbeco > Embeco flips from `0.090` to `0.880`). Crucially, Fig. 6E's headline contrast (`AncMerbeco–AncHKU25` 2.71 Å vs `AncEmbeco–AncGrimso` 1.52 Å at identical ~69% identity) **vanishes completely** once disordered residues are removed (**1.31 Å** vs **1.25 Å**)! Merbecovirus NS4b truly exhibits rapid N-terminal indel volatility (bicistronic ORF4ab) and deep sequence divergence (`AncMERS`–`AncHKU4` at 29–31% id → **1.97–2.21 Å** core RMSD), rather than anomalous core-fold instability at constant sequence identity.

### 2D. Sequence–Structure Decoupling Re-Test Across All Three Regimes

Full correlation matrix in [seq_struct_decoupling_stats.json](seq_struct_decoupling_stats.json) and [fig3_seq_struct_decoupling.png](figures/fig3_seq_struct_decoupling.png):

| Dataset / Subset | Regime A (Full-length) | Regime B (pLDDT ≥ 70) | Regime C (Core / Compact) | Regime C_plddt70 |
|---|---|---|---|---|
| **All viral pairs (`seq_id` vs `RMSD`)** | n=171, `r = −0.731` (**R² = 0.534**), `ρ = −0.515` (`p=5.8e-13`) | n=171, `r = −0.840` (**R² = 0.705**), `ρ = −0.465` (`p=1.5e-10`) | n=78, `r = −0.949` (**R² = 0.900**), `ρ = −0.770` (`p=1.8e-16`) | n=78, `r = −0.948` (**R² = 0.899**), `ρ = −0.712` (`p=2.7e-13`) |
| **All viral pairs (`seq_id` vs `TM_max`)** | `r = 0.626` (**R² = 0.392**), `ρ = 0.519` | `r = 0.854` (**R² = 0.729**), `ρ = 0.562` | `r = 0.924` (**R² = 0.854**), `ρ = 0.647` | `r = 0.926` (**R² = 0.858**), `ρ = 0.596` |
| **Within-clade (`seq_id` vs `RMSD`)** | n=33, `ρ = −0.723` (`p=2.0e-6`), R²=0.297 | n=33, `ρ = −0.528` (`p=0.0016`), R²=0.140 | n=22, `ρ = −0.912` (`p=3.4e-9`), R²=0.531 | n=22, `ρ = −0.919` (`p=1.7e-9`), R²=0.605 |
| **Within-RVBG (`seq_id` vs `RMSD`)** | n=21, `ρ = −0.899` (`p=3.0e-8`), R²=0.773 | n=21, `ρ = −0.906` (`p=1.6e-8`), R²=0.771 | n=21, `ρ = −0.899`, R²=0.773 | n=21, `ρ = −0.906`, R²=0.771 |
| **Inter-clade (`seq_id` vs `RMSD`)** | n=138, `ρ = −0.417` (`p=3.7e-7`), R²=0.150 | n=138, **`ρ = −0.122` (`p=0.155`)**, R²=0.298 | n=56, `ρ = −0.440` (`p=7.0e-4`), R²=0.473 | n=56, **`ρ = −0.228` (`p=0.092`)**, R²=0.357 |
| **Viral vs `2VFK` (`seq_id` vs `TM_norm_viral`)** | n=19, `ρ = 0.451` (`p=0.053`) | n=19, `ρ = 0.179` (`p=0.463`) | n=13, **`ρ = 0.846` (`p=2.66e-4`, R²=0.584)** | n=13, **`ρ = 0.774` (`p=0.0019`, R²=0.516)** |
| **Viral vs `2VFK` (`seq_id` vs `TM_norm_AKAP7`)** | n=19, `ρ = 0.327` (`p=0.173`) | n=19, `ρ = 0.311` (`p=0.195`) | n=13, `ρ = 0.242` (`p=0.426`, R²=0.004) | n=13, `ρ = 0.320` (`p=0.287`) |

**Nuanced verdict:** Much of the apparent global sequence–structure decoupling in full-length AF2 comparisons was driven by low-pLDDT disordered tails and unequal domain lengths (`R²` rises from **0.53 → 0.90** on core domains). Genuine decoupling persists specifically in the **twilight zone (<25% inter-clade identity)**, where independently captured PDE lineages share a conserved 2H-PE fold (`TM_max = 0.72–0.85`) but drift to clade-specific core RMSDs (2.1–3.2 Å) largely independent of residual sequence identity.

### 2E. Exhaustive RCSB PDB AKAP7 Survey & True Human AKAP7 (`5JJ2` 1.25 Å Crystal + `AF-Q9P0M2`) Benchmark

Executed by [ws3_05_true_human_akap7_audit.py](../../scripts/ws3_05_true_human_akap7_audit.py) ([akap7_pdb_survey.json](akap7_pdb_survey.json), [akap7_ortholog_struct_comparison.csv](akap7_ortholog_struct_comparison.csv), [vs_true_HsAKAP7_all_regimes.csv](vs_true_HsAKAP7_all_regimes.csv), [true_human_akap7_hypothesis_tests.json](true_human_akap7_hypothesis_tests.json), and [fig5_rat_vs_true_human_akap7.png](figures/fig5_rat_vs_true_human_akap7.png)).

#### Complete RCSB PDB Survey of Mammalian AKAP7 PDE Structures (`≥40%` seq id to Human `Q9P0M2` res 83–287)

| PDB ID | Method (Res) | Year | PDB `SOURCE` Header | RCSB UniProt | Len | % id Human `Q9P0M2` | % id Rat `Q6JP77` | % id Mouse `NM_018747` | True Identity Verdict |
|---|---|---:|---|---|---:|---:|---:|---:|---|
| **`5JJ2`** | X-ray (**1.25 Å**) | 2016 | `Homo sapiens` (9606) | **`Q9P0M2`** | 211 aa | **100.00%** | 83.41% | 83.41% | **True Human (`Homo sapiens`) — sole true human experimental crystal** |
| `2VFK` | X-ray (1.50 Å) | 2007 | `Homo sapiens` (9606) | `Q6JP77` | 205 aa | 83.41% | **100.00%** | 96.10% | **Rat (*Rattus norvegicus*) — 2007 PDB header misannotated** |
| `2VFL` | X-ray (2.25 Å) | 2007 | `Homo sapiens` (9606) | `Q6JP77` | 205 aa | 83.41% | **100.00%** | 96.10% | **Rat (*Rattus norvegicus*) — 2007 PDB header misannotated** |
| `2VFY` | X-ray (1.80 Å) | 2007 | `Homo sapiens` (9606) | `Q6JP77` | 205 aa | 83.41% | **100.00%** | 96.10% | **Rat (*Rattus norvegicus*) — 2007 PDB header misannotated** |
| `3J4Q` | EM (35.0 Å) | 2013 | `Homo sapiens` (9606) | `Q6JP77` | 353 aa | 68.10% | **100.00%** | 87.26% | **Rat (*Rattus norvegicus*) — PDB header misannotated** |
| `3J4R` | EM (35.0 Å) | 2013 | `Homo sapiens` (9606) | `Q6JP77` | 353 aa | 68.10% | **100.00%** | 87.26% | **Rat (*Rattus norvegicus*) — PDB header misannotated** |

#### Rat vs. True Human AKAP7 Structural & Active-Site Conservation

- **Backbone fold:** Rat `2VFK` (1.50 Å, AMP) vs True Human `AF-Q9P0M2` (205-aa PDE, mean pLDDT 94.32, 98.5% ≥70, 88.3% ≥90): **RMSD = 0.70 Å**, **`TM = 0.984`** (`L_ali = 205/205`, 83.4% id). Rat `2VFK` vs True Human `5JJ2` (1.25 Å, malonate): **RMSD = 1.14 Å**, **`TM_norm_2VFK = 0.956`** (`TM_norm_5JJ2 = 0.930`, `L_ali = 204`; the +0.44 Å difference reflects `5JJ2`'s malonate-trapped loop state — `5JJ2` vs `AF-Q9P0M2` is **0.75 Å**, `TM_norm_AF = 0.979`, 100.0% id).
- **Catalytic geometry:** `H1–H2 Cα` / `Nε2` spacing is virtually conserved across orthologs — Rat `2VFK` (+AMP): **8.665 / 7.119 Å** (`H132–H224`); True Human `5JJ2` (+MLI): **8.354 / 7.010 Å** (`H127–H219`, `ΔNε2 = 0.109 Å`); True Human `AF-Q9P0M2`: **8.455 / 7.303 Å** (`H127–H219`); Rat `2VFY` (apo): **8.722 / 7.939 Å**. Moreover, `5JJ2` active-site malonate `MLI:A301` superimposes within **0.856 Å** of `2VFK`'s AMP phosphorus!

#### Viral-vs-AKAP7 Benchmark Stability Across All 4 Regimes (Rat `2VFK` vs True Human `5JJ2` & `AF-Q9P0M2`)

| Regime | Target Host Anchor | Merbeco Mean RMSD | Other Functional Mean RMSD | Merbeco > Other MWU `p` | `r(RMSD, Rat 2VFK)` | Mean `\|ΔRMSD\|` vs `2VFK` | `seq_id` vs `TM_viral` (`ρ`, `p`) |
|---|---|---:|---:|---:|---:|---:|---|
| **A_full** | Rat `2VFK` (1.50 Å) | 3.225 Å | 2.445 Å | `0.00174` | 1.0000 | 0.000 Å | `0.383` (`0.117`) |
| **A_full** | **True Human `5JJ2` (1.25 Å)** | **3.402 Å** | **2.677 Å** | **`0.00174`** | 0.9401 | 0.220 Å | `0.353` (`0.151`) |
| **A_full** | **True Human `AF-Q9P0M2` (205 aa)** | **3.202 Å** | **2.384 Å** | **`0.00173`** | 0.9765 | 0.086 Å | `0.366` (`0.135`) |
| **B_plddt70** | Rat `2VFK` (1.50 Å) | 2.935 Å | 2.389 Å | `0.00336` | 1.0000 | 0.000 Å | `0.190` (`0.450`) |
| **B_plddt70** | **True Human `5JJ2` (1.25 Å)** | **2.987 Å** | **2.596 Å** | **`0.00534`** | 0.8346 | 0.193 Å | `0.163` (`0.518`) |
| **B_plddt70** | **True Human `AF-Q9P0M2` (205 aa)** | **2.970 Å** | **2.369 Å** | **`0.00173`** | 0.9426 | 0.072 Å | `0.244` (`0.329`) |
| **C_core_compact** | Rat `2VFK` (1.50 Å) | 3.195 Å | 2.485 Å | `0.01898` | 1.0000 | 0.000 Å | `0.846` (`2.66e-4`) |
| **C_core_compact** | **True Human `5JJ2` (1.25 Å)** | **3.105 Å** | **2.637 Å** | **`0.01898`** | 0.9234 | 0.145 Å | **`0.963` (`1.35e-7`)** |
| **C_core_compact** | **True Human `AF-Q9P0M2` (205 aa)** | **3.100 Å** | **2.425 Å** | **`0.01884`** | 0.9818 | 0.072 Å | **`0.924` (`6.45e-6`)** |
| **C_core_plddt70** | Rat `2VFK` (1.50 Å) | 2.980 Å | 2.386 Å | `0.03021` | 1.0000 | 0.000 Å | `0.774` (`0.00190`) |
| **C_core_plddt70** | **True Human `5JJ2` (1.25 Å)** | **2.945 Å** | **2.554 Å** | **`0.03021`** | 0.9172 | 0.159 Å | **`0.823` (`5.56e-4`)** |
| **C_core_plddt70** | **True Human `AF-Q9P0M2` (205 aa)** | **2.910 Å** | **2.358 Å** | **`0.03003`** | 0.9894 | **0.038 Å** | **`0.880` (`7.16e-5`)** |

**Bottom line:** While correcting the 2007 RCSB PDB misannotation is essential for scholarly accuracy and sequence-level provenance (where Rat `2VFK` differs from Human `Q9P0M2` at 34/205 residues), mammalian AKAP7 PDE tertiary structure is conserved to **0.70–1.14 Å**, leaving **every WS3 structural conclusion 100% robust**!

---

## 3. `RVBactive` (`GU_391303`) vs `RVGinactive` (`NC_021589`) Active-Site & Cleft Forensics (Fig. 8)

Generated by [ws3_03_rvbg_active_site_forensics.py](../../scripts/ws3_03_rvbg_active_site_forensics.py) by superimposing all 7 RVB/G AF2 models and 5 crystal references onto `2VFK` (preserving bound `AMP:A1293`) plus direct superposition onto `AncRVBG` (superposed PDBs saved in `superposed_rvbg/`; tables in [rvbg_active_site_geometry.csv](rvbg_active_site_geometry.csv), [rvbg_cleft_rmsd.csv](rvbg_cleft_rmsd.csv), [rvbg_cleft_substitutions.csv](rvbg_cleft_substitutions.csv), [rvbg_polar_contacts.csv](rvbg_polar_contacts.csv), [rvbg_conservation_and_charge.csv](rvbg_conservation_and_charge.csv), and [rvbg_forensics_summary.json](rvbg_forensics_summary.json); [fig4_rvbg_active_site_forensics.png](figures/fig4_rvbg_active_site_forensics.png)).

### 3A. Catalytic Geometry & Substrate-Cleft Electrostatics

| Structure | Motif 1 | Motif 2 | `H1–H2 Cα` | `H1–H2 Nε2` | `H1 Nε2→AMP P` | `H2 Nε2→AMP P` | **`M2 S/T/N → AMP O_P`** | `AMP ≤8Å` Net Q | `His ≤10Å` Net Q |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `2VFK_HsAKAP7_AMP` *(Rat, 1.50 Å)* | `H132-I-T` | `H224-L-T` | 8.665 Å | 7.119 Å | 4.405 Å | 3.620 Å | **2.701 Å** | +2 | +2 |
| `2VFY_HsAKAP7_apo` *(Rat, 1.80 Å)* | `H132-I-T` | `H224-L-T` | 8.722 Å | 7.939 Å | 4.665 Å | 4.026 Å | **2.823 Å** | +2 | +1 |
| `4RPT_RVA_VP3` (1.35 Å) | `H718-L-T` | `H797-I-T` | 8.298 Å | 7.074 Å | 5.735 Å | 1.825 Å | **2.249 Å** | +2 | +6 |
| `5AF2_RVA_VP3` (1.39 Å) | `H718-L-T` | `H797-I-T` | 8.460 Å | 7.552 Å | 4.527 Å | 3.670 Å | 3.401 Å | +1 | +6 |
| `4Z5V_MHV_NS2` (3.05 Å) | `H46-V-S` | `H126-C-T` | 8.564 Å | 7.124 Å | 4.420 Å | 2.901 Å | 3.301 Å | +1 | +1 |
| `AncRVBG` | `H16-I-T` | `H88-M-T` | 8.455 Å | 7.948 Å | 5.172 Å | 3.333 Å | **2.174 Å** | +3 | +7 |
| `AncRVB` | `H16-I-T` | `H88-M-T` | 8.437 Å | 7.711 Å | 4.971 Å | 3.303 Å | **2.215 Å** | +4 | +6 |
| **`RVBactive_GU_391303`** | `H16-I-T` | `H88-M-T` | 8.583 Å | 8.039 Å | 5.360 Å | 3.233 Å | **2.045 Å** | +3 | +4 |
| `AncRVG` | `H16-I-T` | `H88-M-T` | 8.428 Å | 7.838 Å | 5.085 Å | 3.292 Å | **1.862 Å** | +4 | +5 |
| `AncRVG_waterbird` | `H16-I-T` | `H88-M-T` | 8.571 Å | 7.932 Å | 5.210 Å | 3.307 Å | **2.939 Å** | +2 | +4 |
| `AncRVG_chicken` | `H16-I-T` | `H88-M-S` | 8.481 Å | 8.064 Å | 5.235 Å | 3.340 Å | **3.537 Å** | +2 | +7 |
| **`RVGinactive_NC_021589`** | `H16-I-T` | **`H88-M-N`** | 8.439 Å | 7.767 Å | 4.955 Å | 3.298 Å | **5.614 Å** | +3 | +6 |

Cleft backbone RMSD between `RVBactive` and `RVGinactive` is **0.609 Å** (`CA = 0.661 Å`, n=30 residues ≤6 Å), **0.711 Å** (≤8 Å, n=46), and **0.706 Å** (≤10 Å, n=66) — confirming Goldstein & Elde's observation that the *global apo backbone* is conserved, while revealing that **local sidechain orientation (`N90`: 5.61 Å from phosphate), local loop remodeling (cols 93–98: peak 2.57 Å Cα shift at col 94 `E94D`, 2.29 Å at `S95G`, 2.09 Å at `D93E`, 1.79 Å at `D96`), and two conserved polar/salt-bridge locks (`D3–R115`, `R105–N35/D35`) are severely disrupted**.

### 3B. Complete Catalog of Cleft-Lining (`≤ 10 Å`) & Structural-Lock Substitutions in `RVGinactive` (`NC_021589`)

Across the 66 alignment columns within ≤10 Å of the catalytic His pair or superimposed AMP ligand (`rvbg_forensics_summary.json`), **`AncRVBG → RVGinactive` accumulates 21 substitutions** (**6** within ≤6 Å, **5** in 6–8 Å, **10** in 8–10 Å; vs **23** along `AncRVBG → RVBactive`, including 9 within ≤6 Å, 5 in 6–8 Å, 9 in 8–10 Å), with **6 cleft substitutions ≤10 Å occurring specifically along `AncRVG_chicken → RVGinactive`** (`T90N`, `A56V`, `I53L`, `K14M`, `K54N`, `G51K`). Tracing exact clade distributions across all 28 viral sequences in `RVBG_AKAP.fasta` (`RVB` n=20, `Waterbird RVG` n=2, basal chicken `MH453852` n=1, derived sister `HMR` clade n=2, derived inactive `HMN` clade n=3) cleanly separates **truly RVB-invariant sites (`20/20`: cols 15, 51, 90, 98)** and **near-invariant sites (`18–19/20`: cols 23, 78)** from **RVB-polymorphic yet chicken-RVG-lineage shifts** (FastML `AncRVBG` posteriors from `RVBG_outFile_prob_marginal.txt` normalized block 2):

| Col | `2VFK` / `4RPT` | Dist His / AMP (Å) | `AncRVBG` (`PP`) → `RVBact` → `AncRVGchk` → **`RVGinact`** | Exact Clade Distributions (`RVB` n=20 \| `Wbird` n=2 \| `BasalChk` \| `HMR` n=2 \| `HMN` n=3) | `Δq` / `ΔV (Å³)` | `Cα disp` (Å) | Mechanistic Impact |
|---:|---|---:|---|---|---:|---:|---|
| **90** | `T226` / `T799` | 3.83 / **2.05** | `T` (0.882) → `T` → `S` → **`N`** | **`T:20`** \| `T:2` \| `S:1` \| `R:2` \| **`N:3`** | 0 / −2.0 | 0.95 | **RVB-invariant Catalytic Motif #2:** `N90` flips **5.61 Å** from AMP phosphate into an aberrant **3.30 Å** contact with `N54.O`. |
| **51** | `G181` / `D760` | 9.68 / **7.21** | `G` (0.793) → `G` → `N` → **`K`** | **`G:20`** \| `A:2` \| `N:1` \| **`K:2`** \| **`K:2/E:1`** | **+1** / **+108.5** | 0.23 | **RVB-invariant adenine-cleft rim:** Replaces invariant tiny Gly51 with bulky charged Lys51 (+108.5 Å³) facing AMP adenine (7.21 Å). |
| **15** | `F131` / `P717` | **1.33** / 8.13 | `N` (0.916) → `N` → `S` → **`S`** | **`N:20`** \| `N:2` \| `S:1` \| `S:2` \| `S:3` | 0 / −25.1 | 0.65 | **RVB-invariant Motif #1 flank:** Immediately N-terminal to `H16`; rewires H-bond from `D93/D96.O` to `D96.OD2` (2.55 Å) on chicken RVG stem. |
| **98** | `F257` / `S812` | 8.60 / 14.05 | `P` (0.965) → `P` → `K` → **`K`** | **`P:20`** \| `P:2` \| `K:1` \| `K:2` \| `K:3` | +1 / +55.9 | 0.69 | **RVB-invariant turn proline** deleted across all 6 chicken RVGs inside the remodeled Motif #2 trailing loop. |
| **53** | `V183` / `I762` | 6.44 / **4.44** | `I` (0.324) → `I` → `M` → **`L`** | `I:13/M:5/L:2` \| `N:2` \| `R:1` \| `M:2` \| **`L:3`** | 0 / 0.0 | 0.73 | **Direct AMP-ribose pocket** (`2VFK V183` contacts AMP at 3.83 Å); polymorphic in RVB (`L:2`), uniquely fixed `L:3/3` in `HMN`. |
| **54** | `G184` / `Y763` | 6.72 / **7.23** | `K` (0.927) → `K` → `K` → **`N`** | `K:9/D:7/N:2/P:1/R:1` \| `K:2` \| `K:1` \| **`N:2`** \| **`N:3`** | **−1** / −54.5 | 0.84 | **β-strand adjacent to Motif #2:** Polymorphic in RVB (45% K; 7 D, 2 N), yet ancestrally `K` across `AncRVBG`/waterbird/basal chicken → fixed `N:5/5` in `HMN`/`HMR`; `N54.O` traps `N90.OD1` (3.30 Å). |
| **14** | `G129` / `—` | **4.49** / 9.70 | `K` (0.428) → `V` → `K` → **`M`** | `V:7/K:5/N:4/A:2/R:2` \| `I:2` \| `K:1` \| `I:1/T:1` \| `A:1/I:1/M:1` | **−1** / −5.7 | 0.46 | **Chicken-stem polar bridge lost:** `K14–D/E93` polar bridge exists in `AncRVBG`/`AncRVB`/`AncRVG_chicken` (2.62–2.77 Å) but is absent in nonpolar `V14` (`RVBactive`), `I14` (`AncRVG`), and `M14` (`RVGinactive`), leaving chicken `93-EDGDDKDE-100` uncompensated next to `H16`. |
| **56** | `V186` / `A765` | **3.24** / 8.44 | `A` (0.667) → `I` → `T` → **`V`** | `A:11/I:8/V:1` \| `R:2` \| `T:1` \| `V:2` \| `V:2/T:1` | 0 / +51.4 | 0.29 | Directly backbone-H-bonded to `M89` (2.86 Å) inside Motif #2 β-sheet. |
| **109** | `D266` / `Y821` | **3.26** / 8.80 | `K` (0.410) → `I` → `Y` → **`Y`** | `K:11/I:8/T:1` \| `Y:2` \| `Y:1` \| `Y:2` \| `Y:3` | −1 / +25.0 | 0.88 | Second-shell contact behind `H16` (fixed `Y` across all RVGs including waterbird). |
| **82** | `S218` / `S791` | 12.69 / **8.49** | `H` (0.754) → `H` → `S` → **`S`** | `H:13/T:7` \| `H:2` \| `S:1` \| `S:2` \| `S:3` | 0 / −64.2 | 0.07 | Inside `Q81-H/S82-R83` loop adjacent to AMP-ribose-binding `R83` (1.96 Å); H-bonds conserved `D2` (2.72–2.88 Å). |
| **93–98** *(6 aa)* | `—`/`F252`/`R256–F257` | 5.83–10.52 / 11–14 | `DDSDIP` → `TERNVP` → **`EDGDDK`** | Cols 93–98 (`D93E`, `E94D` vs RVBact, `S95G`, `D96`, `I97D`, `P98K`): all 6 chicken RVGs carry `EDGDDK` | −1/+1 | **0.69–2.57** | **Largest backbone shift in the domain (peak `2.57 Å` at col 94 `E94D`, `2.29 Å` at `S95G`, `2.09 Å` at `D93E`, `1.79 Å` at `D96`, `1.13 Å` at `I97D`):** builds 6-acidic-residue `93-EDGDDKDE-100` loop behind Motif #2. |
| **3** *(lock)* | `Q89` / `D696` | 14.89 / 10.76 | `D` (0.666) → `D` → `D` → **`Y`** | `D:10/K:7/E:3` \| `R:2` \| `D:1` \| `D:1/N:1` \| **`H:2/Y:1`** | **+1** / +82.5 | 0.18 | **Breaks `ADDP` N/C-terminal lock:** `D3–R115` bidentate salt bridge (**2.57–2.73 Å** in all ancestors & `RVBactive` → **7.40 Å** in `RVGinactive`). |
| **23** *(lock)* | `Q139` / `F725` | 14.96 / 14.00 | `T` (0.918) → `T` → `T` → **`E`** | `T:18/M:2` \| `T:2` \| `T:1` \| `E:1/G:1` \| **`E:3`** | **−1** / +22.3 | 0.12 | **Near-invariant loop residue:** Backbone H-bonds directly to col 78 (`T23.N–P78.O = 3.20–3.29 Å`); flips to acidic `E:3/3` in `HMN`. |
| **78** *(lock)* | `L214` / `T787` | 16.42 / 15.17 | `P` (0.994) → `P` → `P` → **`A`** | `P:19/A:1` \| `P:2` \| `P:1` \| `P:2` \| **`A:3`** | 0 / −24.1 | 0.45 | **Near-invariant proline** (`P:19/20` RVB, `P:5/5` non-HMN RVG → `A:3/3` in `HMN`) rigidifying the loop directly upstream of AMP-binding `79-CQQSR-83`. |
| **105** *(lock)* | `—` / `—` | 12.21 / 17.51 | `R` (0.916) → `R` → `R` → **`E`** | `R:12/S:7/K:1` \| `R:2` \| `R:1` \| **`E:2`** \| **`E:3`** | **−2** / −35.0 | **1.95** | **Charge reversal abolishing `R105–N35/D35` bridge** (`2.66–3.43 Å` across all ancestors/`RVBactive` → lost via `R105E + D35F`; col 35 = `N:13/K:7` RVB, `E:2` Wbird, `D:1` BasalChk, `S:2` HMR, `S:2/F:1` HMN). |

### 3C. Concrete, Experimentally Testable Hypotheses for Why `N90T` Alone Failed to Rescue `RVGinactive`

1. **Hypothesis 1 — Active-Site Rim & Context-Dependent Second-Shell Epistasis (`N90T + K51G + N54K + L53I`):** Reverting `N90T` alone restores the Motif #2 Thr hydroxyl, yet leaves the AMP-adenine rim occluded by **`G51K`** (`G:20/20` invariant in RVB; `ΔV = +108.5 Å³`, `Δq = +1`, 7.21 Å from AMP adenine) and leaves the adjacent β-strand carrying **`I53L`** (4.44 Å from AMP ribose; `L:3/3` in `HMN`) and **`K54N`** (polymorphic in RVB [`K:9/D:7/N:2/P:1/R:1`], so not universally lethal in an RVB background, yet ancestrally conserved `K` in `AncRVBG`/waterbird/basal chicken and fixed `N:5/5` in `HMN`/`HMR` where `N54.O` forms a 3.30 Å contact trapping `N90.OD1`). *Test:* Assay `RVGinactive` (`NC_021589`) carrying **`N90T + K51G`** and **`N90T + K51G + N54K + L53I`** in the Ogden et al. (2015) 2-5A cleavage / rRNA integrity assay.
2. **Hypothesis 2 — Loss of N/C-Terminal & Loop Folding Locks + Chicken-Stem Remodeling (`Y3D + A78P + E23T + E105R/F35D` vs `AncRVG_chicken`/`MH453852`):** Even if `N90T` restores active-site chemistry in a static apo backbone, `RVGinactive` loses **two conserved intramolecular locks** (`D3–R115` bidentate salt bridge **2.57–2.73 → 7.40 Å** via `D3Y`; `R105–N35/D35` H-bond/salt bridge **2.66–3.43 Å → lost** via `R105E + D35F`) plus the near-invariant coupled loop pair **`P78A + T23E`** (`P:19/20`, `T:18/20` in RVB → `A:3/3`, `E:3/3` in `HMN`) immediately upstream of AMP-binding `R83`, on top of a remodeled 6-acidic-residue `93-EDGDDKDE-100` loop (peak **2.57 Å** Cα shift at col 94, losing the chicken-stem `K14–E93` counter-charge via `K14M`). Static AF2 v2.1.2 (templated on active 2H-PE MSAs) cannot detect thermal destabilization or substrate-binding loop breathing caused by losing these locks. *Test:* (i) Measure thermal stability (`T_m` via DSF) and PDE activity of `RVGinactive` with **`N90T + Y3D + A78P + E23T + E105R/F35D`**; and (ii) directly assay **basal chicken RVG (`MH453852`, retaining intact `D3`, `K14`, `T23`, `K54`, `P78`, `R105`, and `H88-M89-S90`)** alongside **`AncRVG_chicken`**. If `MH453852`/`AncRVG_chicken` is **active**, loss of function occurred specifically on the `AncRVG_chicken → HMN` branch (`T90N`, `G51K`, `K54N`, `I53L`, `D3Y`, `K14M`, `T23E`, `P78A`, `R105E`); if **already inactive**, the chicken-stem remodeling (`N15S` [`N:20/20` RVB] + `P98K` [`P:20/20` RVB] + `93-EDGDDKDE-100` + `H82S` + `T90S`) initiated loss of function *prior* to `T90N`!

---

## 4. Saved Outputs & Reproducible Scripts Index

- **Scripts (`scripts/`):**
  - [ws3_01_inventory_and_crystals.py](../../scripts/ws3_01_inventory_and_crystals.py) — Crystal fetching/cleaning (`MSE`→`MET`), 23-model pLDDT profiling, and pLDDT ≥ 70 PDB masking.
  - [ws3_02_structural_alignments.py](../../scripts/ws3_02_structural_alignments.py) — Multi-regime US-align matrices (`A_full`, `B_plddt70`, `C_core_compact`, `C_core_plddt70`), `tmtools` cross-check, crystal benchmarks, Embeco `1–189` core control, and decoupling/hypothesis statistics.
  - [ws3_03_rvbg_active_site_forensics.py](../../scripts/ws3_03_rvbg_active_site_forensics.py) — Rat `2VFK`+AMP & `AncRVBG` superpositions, catalytic geometry, cleft RMSDs, exhaustive substitution & polar-only salt-bridge forensics, `RVBG_AKAP.fasta` clade conservation, and FastML normalized marginal posteriors.
  - [ws3_04_make_figures.py](../../scripts/ws3_04_make_figures.py) — All 5 publication PNG/SVG figures reading strictly from persisted CSV/JSON files (`AM-08` compliant).
  - [ws3_05_true_human_akap7_audit.py](../../scripts/ws3_05_true_human_akap7_audit.py) — Exhaustive RCSB PDB AKAP7 survey (`≥40%` id), download/preparation of true Human `5JJ2` (1.25 Å) and `AF-Q9P0M2` (205-aa PDE), ortholog active-site & fold comparison, and 4-regime viral-vs-TrueHuman benchmark.
- **Data Tables & JSONs (`results/ws3_structures/`):**
  - [model_inventory.csv](model_inventory.csv), [per_residue_plddt.csv](per_residue_plddt.csv), [crystal_refs_metadata.json](crystal_refs_metadata.json)
  - [vs_2VFK_all_regimes.csv](vs_2VFK_all_regimes.csv), [vs_true_HsAKAP7_all_regimes.csv](vs_true_HsAKAP7_all_regimes.csv), [akap7_pdb_survey.json](akap7_pdb_survey.json), [akap7_ortholog_struct_comparison.csv](akap7_ortholog_struct_comparison.csv), [true_human_akap7_hypothesis_tests.json](true_human_akap7_hypothesis_tests.json)
  - [pairwise_regimeA_full.csv](pairwise_regimeA_full.csv), [pairwise_regimeB_plddt70.csv](pairwise_regimeB_plddt70.csv), [pairwise_regimeC_core.csv](pairwise_regimeC_core.csv), [pairwise_regimeC_core_plddt70.csv](pairwise_regimeC_core_plddt70.csv)
  - [experimental_crystal_benchmark.csv](experimental_crystal_benchmark.csv), [intra_clade_comparison.csv](intra_clade_comparison.csv), [embeco_core189_control.csv](embeco_core189_control.csv), [seq_struct_decoupling_stats.json](seq_struct_decoupling_stats.json), [hypothesis_tests_summary.json](hypothesis_tests_summary.json)
  - [rvbg_active_site_geometry.csv](rvbg_active_site_geometry.csv), [rvbg_cleft_rmsd.csv](rvbg_cleft_rmsd.csv), [rvbg_cleft_substitutions.csv](rvbg_cleft_substitutions.csv), [rvbg_polar_contacts.csv](rvbg_polar_contacts.csv), [rvbg_conservation_and_charge.csv](rvbg_conservation_and_charge.csv), [rvbg_forensics_summary.json](rvbg_forensics_summary.json)
- **Figures (`results/ws3_structures/figures/`):**
  - [fig1_plddt_and_vs2vfk.png](figures/fig1_plddt_and_vs2vfk.png) / [.svg](figures/fig1_plddt_and_vs2vfk.svg)
  - [fig2_heatmap_intraclade_and_crystals.png](figures/fig2_heatmap_intraclade_and_crystals.png) / [.svg](figures/fig2_heatmap_intraclade_and_crystals.svg)
  - [fig3_seq_struct_decoupling.png](figures/fig3_seq_struct_decoupling.png) / [.svg](figures/fig3_seq_struct_decoupling.svg)
  - [fig4_rvbg_active_site_forensics.png](figures/fig4_rvbg_active_site_forensics.png) / [.svg](figures/fig4_rvbg_active_site_forensics.svg)
  - [fig5_rat_vs_true_human_akap7.png](figures/fig5_rat_vs_true_human_akap7.png) / [.svg](figures/fig5_rat_vs_true_human_akap7.svg)

---

## 5. Machine-Verified Methods & Reproducibility

### 5A. Compute Environment & Exact Software Versions
All WS3 analyses were executed inside conda environment `pnas2024_reanalysis` (miniforge3, macOS) via `conda run -n pnas2024_reanalysis python scripts/ws3_*.py`:
- **Python:** `3.11.18`
- **US-align:** `Version 20241108` (`USalign`)
- **tmtools:** `0.3.0` (`tmtools.tm_align`)
- **Biopython:** `1.88` (`Bio.PDB`, `Bio.SeqIO`, `Bio.SeqUtils`)
- **SciPy:** `1.17.1` (`scipy.stats.mannwhitneyu`, `spearmanr`, `pearsonr`, `linregress`)
- **NumPy:** `2.4.6` | **pandas:** `3.1.1` | **Matplotlib:** `3.11.2`

### 5B. Exact Inputs, External Accessions & Download Provenance (`2026-11-21`)
- **Deposited AF2 models (read-only):** All 23 `*_ranked_0.pdb` files in `original_data/structural_models/` (AlphaFold2 v2.1.2 from Goldstein & Elde 2024 FigShare project 164854).
- **Deposited alignment & FastML posteriors (read-only):** `original_data/phylogenetics/RVBG_AKAP.fasta` (28 viral seqs + `NM_018747`, 116 cols) and `original_data/ancestral_reconstructions/RVBG_outFile_prob_marginal.txt` (parsed strictly from block 2 normalized marginal probability CSV where `|sum(PP) - 1| < 0.02`).
- **Local `2VFK.pdb` (read-only source):** Copied from `claude_reanalysis/PNAS_2024_reanalysis/rerun/struct/2VFK.pdb` → `results/ws3_structures/pdb_refs/2VFK_raw.pdb` (verified 205/205 identical to live RCSB `2VFK`).
- **Live external downloads (`2026-11-21`, saved in `results/ws3_structures/pdb_refs/`):**
  - RCSB PDB (`https://files.rcsb.org/download/{ID}.pdb` + REST metadata `https://data.rcsb.org/rest/v1/core/entry/{ID}` & `polymer_entity/{ID}/1`): `2VFY` (1.80 Å), `4Z5V` (3.049 Å; 4 `MSE` residues converted to `MET` `ATOM` records in clean chain A), `4RPT` (1.35 Å), `5AF2` (1.39 Å), and `5JJ2` (1.25 Å; sole true Human `Q9P0M2` AKAP7 crystal).
  - RCSB sequence search (`https://search.rcsb.org/rcsbsearch/v2/query`, `evalue_cutoff=1e-5`, `identity_cutoff=0.40`, `sequence_type="protein"`, query = `Human_NP057461_Q9P0M2_205aa` from `results/ws2_asr_divergence/reference_akap7_sequences.fasta`).
  - AlphaFoldDB v6 (`https://alphafold.ebi.ac.uk/files/AF-Q9P0M2-F1-model_v6.pdb`): full-length 348-aa human AKAP7 (`Q9P0M2`), sliced cleanly to residues `83–287` (`205 aa`, `AF_Q9P0M2_Human_AKAP7_PDE205.pdb`).

### 5C. Exact CLI Flags, Deterministic Pipeline & Randomness Accounting
- **Zero stochastic seeds required:** Every WS3 computation (`USalign`, `tmtools`, Kabsch/matrix application, distance/RMSD calculations, exact Mann-Whitney U / Spearman / Pearson statistics, and Matplotlib plotting) is **100% deterministic** (`grep -rn "np\.random\|random\." scripts/ws3_*.py` confirms zero random calls).
- **pLDDT masking (`ws3_01_inventory_and_crystals.py`):** Retains every standard residue whose `CA` B-factor (`pLDDT`) ≥ `70.0`, preserving original residue numbering (`results/ws3_structures/masked_plddt70/*_plddt70.pdb`).
- **Rigid structural alignments (`ws3_02_structural_alignments.py`, `ws3_05_true_human_akap7_audit.py`):** Exact CLI command:
  ```bash
  USalign -mol prot <structure_1.pdb> <structure_2.pdb>
  ```
  executed with `ThreadPoolExecutor(max_workers=2)` across 4 regimes (`A_full`: 378 pairs; `B_plddt70`: 378 pairs; `C_core_compact`: 153 pairs; `C_core_plddt70`: 153 pairs; `ws3_05` True Human: 184 pairs). Cross-checked against `tmtools.tm_align(q_coords, ref_coords, q_seq, ref_seq)` (`max |ΔTM_norm_target| = 0.00000` in Regimes A & B).
- **Active-site superposition (`ws3_03_rvbg_active_site_forensics.py`, `ws3_05_true_human_akap7_audit.py`):** Exact CLI command:
  ```bash
  USalign -mol prot <mobile.pdb> <reference.pdb> -m <matrix.txt>
  ```
  applying `X_new = t + U @ X` to all atoms (asserted `|calc_CA_RMSD - USalign_RMSD| < 0.05 Å` for every transformed structure). Polar contact measurements restrict strictly to N/O polar donor–acceptor atoms (`OD1/OD2/OH/OE1/OE2/OG/OG1/ND1/ND2/NE/NE2/NH1/NH2/NZ/N/O`), excluding hydrophobic `C`/`S` atoms.

### 5D. Exact Figure-to-Data Lineage (`scripts/ws3_04_make_figures.py`)
Every figure reads strictly from persisted CSV/JSON files (asserting file existence and non-empty rows):
- **`fig1_plddt_and_vs2vfk.{png,svg}`** ← `model_inventory.csv`, `per_residue_plddt.csv`, `vs_2VFK_all_regimes.csv`
- **`fig2_heatmap_intraclade_and_crystals.{png,svg}`** ← `model_inventory.csv`, `pairwise_regimeA_full.csv`, `pairwise_regimeB_plddt70.csv`, `experimental_crystal_benchmark.csv`, `embeco_core189_control.csv`
- **`fig3_seq_struct_decoupling.{png,svg}`** ← `pairwise_regimeA_full.csv`, `pairwise_regimeB_plddt70.csv`, `pairwise_regimeC_core.csv`, `seq_struct_decoupling_stats.json`
- **`fig4_rvbg_active_site_forensics.{png,svg}`** ← `rvbg_active_site_geometry.csv`, `rvbg_cleft_substitutions.csv`, `rvbg_polar_contacts.csv`
- **`fig5_rat_vs_true_human_akap7.{png,svg}`** ← `vs_true_HsAKAP7_all_regimes.csv`, `akap7_ortholog_struct_comparison.csv`, `true_human_akap7_hypothesis_tests.json`
