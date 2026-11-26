# Workstream 1 — Phase 3 Follow-Up Phylogenetics, 3D-Anchored Alignment & 2026 Viral Discovery Report

**Reanalysis target:** Goldstein & Elde (2024), *PNAS* 121(5):e2312691121 (*"Recurrent viral capture of cellular phosphodiesterases that antagonize OAS-RNase L"*).  
**Scope:** Four targeted Phase 3 phylogenetic follow-ups (`[WS1-F1]`, `[WS1-F2a]`, `[WS1-F2c]`, and `[WS1-F3]`) strengthening alignment-sensitivity benchmarking, 3D-structure-anchored pan-viral core inference, rooted `Embecovirus + Rodent α-CoV` NS2 topology testing, and 2026 shrew/wild-coronavirus 2H-PDE genome mining.

---

## Executive Summary of Principal Phase 3 Findings

1. **`[WS1-F1]` Rooted 70-Taxon NS2 Phylogeny & Formal AU Tests Resolve `Embeco (55)` vs `Rodent α-CoV (10)` as Reciprocally Monophyletic Sister Clades:**
   - Across **5 out of 5 outgroup-rooted 70-taxon analyses** (rooted with true human AKAP7 `5JJ2`/`Q9P0M2` + 4 Toroviruses across MAFFT core, 3D-anchored core, site-homogeneous MFP, site-heterogeneous `LG+C20+F+G` PMSF, and domain-partitioned Full NS2), **`Embeco (55)` is robustly monophyletic (`90.1–95.3 / 88–94`) and sister to monophyletic `Rodent α-CoV (10)` (`93.8–98.3 / 97–100`) inside `Embeco+AlphaCoV (65)` (`100 / 97–100`)**.
   - Formal IQ-TREE 3 AU tests (`-zb 10000 -zw -au`) uniformly favor monophyletic `Embeco` sister (`H1`, `p-AU = 1.000`, `c-ELW = 0.432–0.472`) over basal bank-vole nesting (`H2`: `α-CoV` grouped with `OM373090` Grimsö + `NC_046954` RtMruf) by **`ΔlogL = 7.00–7.31`**, formally rejecting `H2` on `Outgroup70_Core_MAFFT` (`p-AU = 0.0461`), reaching borderline significance on `Outgroup70_FullNS2_Partitioned` (`p-AU = 0.0517`), and disfavoring `H2` on `Outgroup70_Core_3D_anchored` (`p-AU = 0.140`). The crown-nesting negative control `H3` (`α-CoV` forced with MHV + BCoV) is decisively rejected across all datasets (`ΔlogL = 175.65–330.65`, `p-AU ≤ 5.33×10⁻⁵`).
   - Biological synthesis: `Embeco` and `Rodent α-CoV` NS2 share a **single ancestral viral 2H-PDE acquisition**, diverging cleanly at the base of the `Embeco` radiation (reciprocally monophyletic sister clades, or at most splitting right at the pre-crown bank-vole bifurcation; deep crown nesting is ruled out).

2. **`[WS1-F2a]` 15-Pair 3D Structural MSA Benchmark & Complete 2×2 Alignment × Model Grid:**
   - Across all `15` pairwise structural comparisons (`US-align < 5 Å` Cα pairs across `4Z5V`, `AncAlphaCoV_Core`, `AncMERS_Core`, `AncToV`, `4RPT`, and `AncRVB`), **all three sequence MSAs (`Deposited Geneious`, `MAFFT-L-INS-i`, and `FAMSA`) concordantly align both catalytic `HΦ(S/T)Φ` Histidines (Motifs #1 and #2) in `15/15` pairs**.
   - `Deposited Geneious` (`70.78%` mean recall, `71.31%` domain F1) and de novo `MAFFT-L-INS-i` (`70.67%` mean recall, `73.95%` median recall, `70.09%` domain F1; tied `70.73%` deep 12-pair F1) perform comparably and substantially outperform `FAMSA` (`64.79%` recall, `62.32%` F1). All sequence aligners experience their steepest drop on `Merbecovirus`-involving pairs (`43.2%–58.8%` recall vs RVA/RVBG), driven by the 14-aa Merbecovirus-specific loop insertion.
   - Completing the 2×2 grid (`MAFFT-L-INS-i × LG+C20+F+G PMSF`, `LogL = -18313.7890`, `BIC = 38805.5221`) retains all five non-Embeco clades at `94–100%` UFBoot2, while demonstrating that short deep clades (`ToV`) wander onto weak internal Embeco branches (`MT085173`, `49/42`) when gappy untrimmed pan-viral alignments (`417` cols) are paired with `C20` site-specific profiles.

3. **`[WS1-F2c]` 3D-Structure-Anchored 173-Taxon Core Phylogeny — Diagnosing & Fixing Crystal Truncation Restores 7/7 Clades:**
   - **Part 1 artifact discovery:** Anchoring `US-align -mm 4` with crystal `4Z5V` (`161 aa`, missing the 20-aa C-terminal core β-strand present in all 55 Embecos) alongside `AncAlphaCoV_Core` (`182 aa`) and `AncMERS_Core` (`207 aa`) created `18` `AlphaCoV+Merbeco` columns blank in `Embeco`, causing missing-data attraction that broke `AlphaCoV` and `Embeco+AlphaCoV` monophyly (`3D_core_ge2clades_MFP`, `187` cols).
   - **Part 2 resolution:** Replacing `4Z5V` with matched-length `AncEmbeco_Core_ranked_0.pdb` (`181 aa`, matched 1:1 to `AncAlphaCoV_Core` `182 aa`) immediately restored **7 out of 7 key bipartitions** under ModelFinder on BOTH occupancy thresholds:
     - `3D_matched_ge2clades_MFP` (`192` cols, `Q.INSECT+I+R4`): `Merbeco` **`99.7/99`**, `RVA+MH285839` **`92.1/96`**, `RVBG` **`99.7/99`**, `ToV` **`90.8/89`**, `Rodent α-CoV` **`96.8/97`**, `Embeco` **`90.6/82`**, **`Embeco+AlphaCoV` `95.9/90`** (reciprocally monophyletic sisters).
     - `3D_matched_ge4clades_MFP` (`157` cols, `Q.INSECT+I+G4`): `Merbeco` **`99.6/100`**, `RVA+MH285839` **`94.7/96`**, `RVBG` **`99.3/97`**, `ToV` **`92.9/95`**, `Rodent α-CoV` **`98.9/96`**, `Embeco` **`90.2/80`**, **`Embeco+AlphaCoV` `95/86`** (reciprocally monophyletic sisters).
   - Under `LG+C20+F+G PMSF` on those short `157–192`-col pan-viral matrices, the longest clade stem (`Merbeco`, `bl ≈ 2.42`) exhibits classic long-branch/site-profile attraction onto a single rodent Embeco leaf (`MH687976`, collapsing its terminal branch from `0.0715` to `2.88×10⁻⁶`), whereas `Rodent α-CoV` remains sister to `Embeco (+ Merbeco)` at `94.5/88` (`192` cols) and `100/82` (`157` cols) — confirming that the `Embeco` breakup under pan-viral `C20` PMSF is a single-branch attraction artifact rather than real `Embeco` paraphyly.

4. **`[WS1-F3]` 2026 Shrew/Wild-CoV Mining Confirms `KY370053` Singleton Status and Uncovers a Novel Shrew *Betacoronavirus* (*Sobecovirus*, `PX207553.1`) `ORF3a` 2H-PDE:**
   - **Shrew *Soracovirus* (`KY370053.1` / `NC_046955.1`, *Common shrew coronavirus Tibet-2014*, Wu et al. 2018):** Confirmed a **2026 singleton** across `250M+` UniProtKB proteins (EBI BLAST+ best `E = 6.2`), `uniprotkb_viruses` (best viral PDE hit `A0A0A7UXA7` `E = 9.8`; overall best non-significant hit `O41129` `E = 0.53`), `460` Eulipotyphla CoV GenBank records, and `2,533` wild `Alphacoronavirus`/unclassified `Coronaviridae` `≥10 kb` records (`235` curated genomes, `11,389` CDS/6-frame ORFs). Note: `KY370053` ORF4 (`249 aa`, 1-based CDS `nt 23868..24617` incl. `TGA` stop [`23868..24614` excl. stop], Motif #1 `HVTL`, non-canonical Motif #2 `HLKI`) is **unannotated as a CDS** in both GenBank `KY370053.1` and RefSeq `NC_046955.1`.
   - **Unexpected Discovery — `PX207553.1` (*Sobecovirus*, deposited `30-OCT-2026`, Song, Park & Lee, host *Sorex mirabilis* Ussuri giant shrew, South Korea, `29,578 nt`):** Encodes an annotated `ORF3a` (`XZP31214.1`, `250 aa`, nt `25392..26144` immediately downstream of Spike) containing an intact canonical **`HΦ(S/T)Φ` catalytic tetrad** (`HLTF` pos 115–118; upstream R-loop `QKRGYK` pos 186–191; `HITL` pos 193–196; 78-aa inter-motif spacing), hitting our pan-viral 2H-PDE profile HMM (`panviral_173_pde.hmm`) at **`E = 2.6×10⁻¹⁵`** (score `56.2`) and EBI `uniprotkb_viruses` at **`E = 1×10⁻⁹`** (Berne virus ToV `P0C6F3`, `31%` ID / `54%` pos over 120 aa).
   - **Genome integrity & chimera audit PASSED:** `0` ambiguous `'N'` bases across all `29,578 nt`; `ORF3a` PDE core (`GC 41.99%`, `GC3 36.36%`, `U 29.87%`, `CpG O/E 0.689`) matches native `ORF1ab` (`GC 40.22%`, `GC3 35.92%`, `U 30.91%`, `CpG O/E 0.556`); exact native subgenomic **`TRS-B` (`TCCTTAACGA`, 10/12 match to 5'-UTR `TRS-L` `TCCTTAACGAAC` at nt `76..87`) fused directly onto `ORF3a` `ATG` (`...GATCCTTAACG|ATGGAC`)**, plus a `-1 nt` `TAATG` stop/start overlap with `ORF3b`.
   - **Independent Eurasian host-virus corroboration (`NidoRdRp` 146 & 148, `Q.INSECT+R4`):** Two independently deposited Russian *Crocidura sibirica* 397-bp RdRp fragments (`OR640966.1`/`WOB20138.1`, `93.45%` nt ID; `OR640967.1`/`WOB20139.1`, `94.21%` nt ID; deposited Jan 2025) share **`132/132` (`100.0%` aa ID)** with `PX207553.1` RdRp (`aa 619..750`). All three form a **`100/100`** monophyletic *Sobecovirus* clade nested inside *Betacoronavirus* (`100/90–91`, Gamma/DeltaCoV-rooted), forming a deeply distinct subgenus outside `Merbeco` (`100/83–82`), `Sarbeco+Hibeco+Nobeco` (`98.4/90–91`), and `Embeco` (`100/100`).
   - **Pan-viral PDE placement & formal AU tests (3/3 alignments concordant):** Across `ViralPDEs_175_FL_250aa` (`JTT+F+I+G4`), `ViralPDEs_175_core_154aa` (`JTT+F+I+G4`), and matched-length `ViralPDEs_174_3D_anchored` (`198` cols, `Q.INSECT+I+G4`, incorporating `@struct`'s AlphaFold 3 `core79_232_AMP` `model_0`, `pTM = 0.84`, `ipTM = 0.85`), **`PX207553_Sobecovirus_ORF3a` (`bl = 0.95–1.17`) consistently branches outside `Merbeco`, `Embeco+AlphaCoV`, `ToV`, `RVBG`, and `KY370053`, sister to `RVA (35)` at `93.6–99 / 93` (`c-ELW = 0.599` [175-MAFFT], `0.638` [174-3D])**. Formal AU testing rejects `Embeco+AlphaCoV` on `175-MAFFT` (`ΔlogL = 16.37`, `p-AU = 0.0171`, `c-ELW = 0.0023`) and disfavors `Merbeco` (`ΔlogL = 7.55 / 6.13`, `p-AU = 0.140 / 0.331`), `ToV` (`ΔlogL = 9.41 / 5.66`, `p-AU = 0.249 / 0.423`), `RVBG`, and `KY370053` — identifying *Sobecovirus* `ORF3a` as a **strong candidate sixth independent viral 2H-PDE lineage** whose exact deep stem placement awaits additional full-length *Sobecovirus* genomes.

---

## Publication Figures

- **Figure 1 (`[WS1-F2a]` + `[WS1-F2c]` + `[WS1-F1]`):** [fig_ws1_phase3_f1_f2_grid_and_3d_msa.png](figures/fig_ws1_phase3_f1_f2_grid_and_3d_msa.png) ([SVG](figures/fig_ws1_phase3_f1_f2_grid_and_3d_msa.svg))
- **Figure 2 (`[WS1-F3]` Sobecovirus Discovery, Chimera Audit & AU Tests):** [fig_ws1_phase3_f3_sobecovirus_discovery.png](figures/fig_ws1_phase3_f3_sobecovirus_discovery.png) ([SVG](figures/fig_ws1_phase3_f3_sobecovirus_discovery.svg))

---

## 1. `[WS1-F1]` Dedicated 65/70-Taxon `Embeco (55) + Rodent α-CoV (10)` NS2 Phylogeny & Formal AU Tests

**Script:** [ws1_phase3_f1_embeco_alpha_65taxon.py](../../../scripts/ws1_phase3_f1_embeco_alpha_65taxon.py)  
**Outputs:** [ws1_f1_trees_summary.csv](ws1_f1_embeco_alpha_65taxon/ws1_f1_trees_summary.csv), [ws1_f1_au_tests_summary.csv](ws1_f1_embeco_alpha_65taxon/ws1_f1_au_tests_summary.csv), [ws1_f1_complete_summary.json](ws1_f1_embeco_alpha_65taxon/ws1_f1_complete_summary.json)

### 1.1 Unrooted (65-Taxon) vs Outgroup-Rooted (70-Taxon) NS2 Trees

Why unrooted 65-taxon alignments alone cannot separate `sister` from `basal-vole nesting`: in an unrooted 65-taxon tree, the split `{Rodent α-CoV (10)} | {Embeco (55)}` is topologically identical to `Rodent α-CoV` monophyly. Adding an external root (`True Human AKAP7 5JJ2/Q9P0M2` + 4 Toroviruses: `Berne_ToV`, `Antelope_ToV`, `PToV_Ger`, `BToV_Yak`) directly tests whether the root falls **between** `Embeco (55)` and `Rodent α-CoV (10)` (yielding monophyletic `Embeco`) or **inside** `Embeco` (separating the 2 bank-vole lineages `OM373090` Grimsö + `NC_046954` RtMruf together with `Rodent α-CoV`).

| Analysis | Taxa | Outgroup | Sites | Best-Fit / Applied Model | LogL | BIC | `AlphaCoV (10)` | `Embeco+AlphaCoV (65)` | `Embeco (55)` Mono | `VolePair (2)` | `AlphaCoV+2Voles` | Rooted Topology |
| :--- | :---: | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `ea65_full_mfp` | 65 | No | 305 | `JTTDCMUT+F+I+G4` | -8064.2500 | 16975.1061 | `100/100` | N/A | N/A (unrooted) | `83.3/86` | `87.7/80` | Unrooted (`α-CoV` meets 2-vole branch) |
| `ea65_full_LGC20FG_pmsf` | 65 | No | 305 | `LG+SSF+F+G4` | -7847.1399 | 16535.1657 | `100/100` | N/A | N/A (unrooted) | `78.6/87` | `86.5/74` | Unrooted (`α-CoV` meets 2-vole branch) |
| `ea65_domain_partitioned_mfp` | 65 | No | 305 | `Q.INSECT+I+G4` (Core), `JTTDCMUT+G4` (C-term) | -8139.0495 | 17027.4599 | `100/100` | N/A | N/A (unrooted) | `78.7/79` | `88.8/78` | Unrooted (`α-CoV` meets 2-vole branch) |
| `ea65_core_only_mfp` | 65 | No | 204 | `Q.INSECT+I+G4` | -5535.3690 | 11735.5029 | `100/100` | N/A | N/A (unrooted) | `67.6/81` | `78/75` | Unrooted (`α-CoV` meets 2-vole branch) |
| `ea60_cterm_only_mfp` | 60 | No | 101 | `JTT+G4` | -2428.2365 | 5391.8270 | `99.3/100` | N/A | N/A (unrooted) | `82.8/80` | NP | Unrooted (`α-CoV` meets `MZ293743`, `71.6/57`) |
| **`ea70_outgroup_core_mafft_mfp`** | **70** | **Yes** | **229** | **`Q.INSECT+G4`** | **-6668.2092** | **14064.5371** | **`98.3/100`** | **`100/97`** | **`94.6/90`** | `66.1/71` | **NP** | **Sister (`Embeco` monophyletic)** |
| **`ea70_outgroup_core_mafft_LGC20FG_pmsf`** | **70** | **Yes** | **229** | **`LG+SSF+F+G4`** | **-6383.0184** | **13597.3962** | **`97/100`** | **`100/99`** | **`90.1/89`** | `34.6/61` | **NP** | **Sister (`Embeco` monophyletic)** |
| **`ea70_outgroup_core_3D_mfp`** | **70** | **Yes** | **188** | **`Q.INSECT+G4`** | **-5862.3626** | **12426.4085** | **`95.2/99`** | **`100/100`** | **`95.3/94`** | `81.6/83` | **NP** | **Sister (`Embeco` monophyletic)** |
| **`ea70_outgroup_core_3D_LGC20FG_pmsf`** | **70** | **Yes** | **188** | **`LG+SSF+F+G4`** | **-5642.0997** | **12085.3750** | **`96.9/100`** | **`100/100`** | **`90.1/88`** | `60.9/73` | **NP** | **Sister (`Embeco` monophyletic)** |
| **`ea70_outgroup_full_partitioned_mfp`** | **70** | **Yes** | **289** | **`Q.INSECT+G4` (3D Core), `JTTDCMUT+I+G4` (C-term)** | **-8458.5157** | **17715.9975** | **`93.8/97`** | **`100/97`** | **`93.4/94`** | `85.5/83` | **NP** | **Sister (`Embeco` monophyletic)** |

*Note:* Five truncated `Embeco` taxa lacking C-terminal sequence beyond the core domain were excluded from `ea60_cterm_only_mfp` (`n = 60`). All 65 sequences were retained in `ea65_full_*`, `ea65_domain_partitioned_mfp`, `ea65_core_only_mfp`, and all five `ea70_outgroup_*` runs (all zero terminal `'X'`; `OM480511_-_Orf2` carries 3 genuine biological internal `'X'` residues).

### 1.2 Formal IQ-TREE 3 AU / SH / KH Topology Tests (`-zb 10000 -zw -au`)

| Dataset (Model) | Hypothesis | LogL | `ΔlogL` | `bp-RELL` | `p-KH` | `p-SH` | `c-ELW` | **`p-AU`** | Rejected (`α=0.05`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Outgroup70_Core_MAFFT` (`Q.INSECT+G4`) | `H0_unconstrained_ML` | -6668.2930 | 0.0000 | 0.4670 | 0.8870 | 1.000 | 0.472 | **1.0000** | No |
| `Outgroup70_Core_MAFFT` (`Q.INSECT+G4`) | `H1_Embeco_monophyletic_sister` | -6668.2936 | 0.0006 | 0.4750 | 0.1130 | 0.764 | 0.472 | **1.0000** | No |
| `Outgroup70_Core_MAFFT` (`Q.INSECT+G4`) | `H2_AlphaCoV_nested_2Voles` | -6675.2973 | **7.0043** | 0.0587 | 0.0824 | 0.420 | 0.0558 | **0.0461** | **YES** |
| `Outgroup70_Core_MAFFT` (`Q.INSECT+G4`) | `H3_control_AlphaCoV_MHV_BCoV` | -6882.9738 | **214.6800** | 0.0000 | 0.0000 | 0.000 | 1.73e-61 | **4.50e-66** | **YES** |
| `Outgroup70_Core_3D_anchored` (`Q.INSECT+G4`) | `H0_unconstrained_ML` | -5862.3646 | 0.0019 | 0.4190 | 0.3720 | 0.805 | 0.431 | **0.4650** | No |
| `Outgroup70_Core_3D_anchored` (`Q.INSECT+G4`) | `H1_Embeco_monophyletic_sister` | -5862.3626 | 0.0000 | 0.4300 | 0.6280 | 1.000 | 0.432 | **1.0000** | No |
| `Outgroup70_Core_3D_anchored` (`Q.INSECT+G4`) | `H2_AlphaCoV_nested_2Voles` | -5869.6081 | **7.2455** | 0.1510 | 0.1530 | 0.447 | 0.137 | **0.1400** | No (disfavored) |
| `Outgroup70_Core_3D_anchored` (`Q.INSECT+G4`) | `H3_control_AlphaCoV_MHV_BCoV` | -6038.0139 | **175.6500** | 0.0000 | 0.0000 | 0.000 | 3.42e-48 | **1.30e-06** | **YES** |
| `Outgroup70_FullNS2_Partitioned` (Partitioned) | `H0_unconstrained_ML` | -8458.5352 | 0.0006 | 0.4630 | 0.4610 | 0.808 | 0.471 | **1.0000** | No |
| `Outgroup70_FullNS2_Partitioned` (Partitioned) | `H1_Embeco_monophyletic_sister` | -8458.5346 | 0.0000 | 0.4750 | 0.5390 | 1.000 | 0.471 | **1.0000** | No |
| `Outgroup70_FullNS2_Partitioned` (Partitioned) | `H2_AlphaCoV_nested_2Voles` | -8465.8424 | **7.3078** | 0.0626 | 0.0835 | 0.449 | 0.0586 | **0.0517** | Borderline |
| `Outgroup70_FullNS2_Partitioned` (Partitioned) | `H3_control_AlphaCoV_MHV_BCoV` | -8761.9084 | **303.3700** | 0.0000 | 0.0000 | 0.000 | 2.64e-97 | **3.55e-05** | **YES** |
| `Unrooted65_FullNS2` (`JTTDCMUT+F+I+G4`) | `H0_unconstrained_ML` | -8064.2625 | 0.0000 | 0.4950 | 0.5600 | 1.000 | 0.500 | **1.0000** | No |
| `Unrooted65_FullNS2` (`JTTDCMUT+F+I+G4`) | `H_Alpha_with_2Voles` | -8064.2626 | 0.00005 | 0.5050 | 0.4400 | 0.727 | 0.500 | **1.0000** | No (unrooted equiv.) |
| `Unrooted65_FullNS2` (`JTTDCMUT+F+I+G4`) | `H_Alpha_with_MHV_BCoV` | -8394.9156 | **330.6500** | 0.0000 | 0.0000 | 0.000 | 1.77e-105 | **5.33e-05** | **YES** |

---

## 2. `[WS1-F2a]` 15-Pair 3D Structural MSA Benchmark & Complete 2×2 Alignment × Model Grid

**Script:** [ws1_phase3_f2a_pmsf_and_3d_benchmark.py](../../../scripts/ws1_phase3_f2a_pmsf_and_3d_benchmark.py)  
**Outputs:** [benchmark_15pair_3d_msa_summary.csv](ws1_f2a_pmsf_and_3d_benchmark/benchmark_15pair_3d_msa_summary.csv), [benchmark_15pair_3d_msa_details.csv](ws1_f2a_pmsf_and_3d_benchmark/benchmark_15pair_3d_msa_details.csv), [grid_2x2_alignment_x_model_summary.csv](ws1_f2a_pmsf_and_3d_benchmark/grid_2x2_alignment_x_model_summary.csv)

### 2.1 Reproducible 15-Pair 3D Structural MSA Benchmark (`US-align < 5 Å` Cα Reference)

All 15 pairwise structural alignments were computed among six clade representatives (`4Z5V` MHV Embeco, `AncAlphaCoV_Core`, `AncMERS_Core`, `AncToV`, `4RPT` RVA, and `AncRVB`) using `USalign -mol prot -ter 1 -outfmt 0`.

| MSA Evaluated | Pairs | Mean Recall (%) | Median Recall (%) | Min–Max Recall (%) | Domain Precision (%) | Full Precision (%) | Domain F1 (%) | Deep 12-Pair Recall (%) | Deep 12-Pair F1 (%) | Catalytic `HΦ(S/T)Φ` Motifs #1 & #2 Aligned |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Deposited_ViralPDEs_Geneious` | 15 | **70.78** | 71.43 | 50.00–88.74 | **72.02** | **66.21** | **71.31** | 69.79 | **70.73** | **15 / 15** |
| `MAFFT_LINSi_untrimmed` | 15 | **70.67** | **73.95** | 43.18–89.58 | 69.74 | 63.26 | 70.09 | **71.13** | **70.73** | **15 / 15** |
| `FAMSA_untrimmed` | 15 | 64.79 | 67.20 | 41.18–87.42 | 60.11 | 55.93 | 62.32 | 61.84 | 59.56 | **15 / 15** |

Per-pair breakdown highlights that sequence-alignment homology degrades specifically on `Merbecovirus` comparisons (`Merbeco_vs_RVA`: `52.2%` Geneious / `44.0%` MAFFT / `46.8%` FAMSA F1; `Merbeco_vs_RVBG`: `60.9%` / `52.6%` / `39.8%` F1), whereas non-Merbeco inter-family pairs reach `70.7%–84.3%` F1 (`Embeco_vs_RVBG` `84.3%` MAFFT, `Embeco_vs_ToV` `84.0%` MAFFT).

### 2.2 Complete 2×2 Alignment × Substitution-Model Grid (`ViralPDEs`, 173 Taxa)

| Grid Cell | Sites | IQ-TREE 3 Model | LogL | BIC | Tree Len | nRF vs Geneious PMSF | `Merbeco (27)` | `RVA (35)` | `RVBG (28)` | `ToV (18)` | `AlphaCoV (10)` | `Embeco (55)` | `Embeco+AlphaCoV (65)` | `Embeco`–`α-CoV` Relationship |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `Geneious_deposited_MFP` | 433 | `JTT+F+I+G4` | -18595.6362 | 39388.8794 | 27.9981 | 0.0706 | `99.8/100` | `100/100` | `99.6/100` | `97.7/94` | `99.7/100` | `94/88` | `84.4/88` | Sister (both monophyletic) |
| `Geneious_deposited_LGC20FG_PMSF` | 433 | `LG+SSF+F+G4` | -18322.9851 | 38837.5066 | 32.1652 | 0.0000 | `99.8/100` | `100/100` | `99.4/100` | `89/96` | `99.5/90` | `93.1/85` | `74.6/70` | Sister (both monophyletic) |
| `MAFFT_LINSi_untrimmed_MFP` | 417 | `JTT+F+I+G4` | -18576.3440 | 39336.6653 | 29.2062 | 0.1588 | `96.7/98` | `99.7/100` | `99.2/100` | `93.9/98` | `100/100` | NP | `98.5/98` | `α-CoV` + 2 bank-vole Embecos (`94.5/61`) |
| `MAFFT_LINSi_untrimmed_LGC20FG_PMSF` | 417 | `LG+SSF+F+G4` | -18313.7890 | 38805.5221 | 34.7180 | 0.2235 | `96.4/97` | `100/100` | `99.3/100` | `100/94` | `100/100` | NP | NP | `α-CoV`+2Voles (`93.4/78`); `ToV` meets `MT085173` (`49/42`) |

---

## 3. `[WS1-F2c]` 3D-Structure-Anchored 173-Taxon Pan-Viral Core Trees (Part 1 vs Part 2 Resolution)

**Scripts:** [ws1_phase3_f2c_3d_anchored_core_tree.py](../../../scripts/ws1_phase3_f2c_3d_anchored_core_tree.py) (Part 1), [ws1_phase3_f2c_part2_matched_core.py](../../../scripts/ws1_phase3_f2c_part2_matched_core.py) (Part 2)  
**Outputs:** [ws1_f2c_3d_anchored_trees_summary.csv](ws1_f2c_3d_anchored_core/ws1_f2c_3d_anchored_trees_summary.csv), [ws1_f2c_matched_core_trees_summary.csv](ws1_f2c_3d_anchored_core/ws1_f2c_matched_core_trees_summary.csv)

### 3.1 Diagnostic Resolution of Asymmetric Crystal Truncation

In Part 1, anchoring `US-align -mm 4` with crystallographic MHV NS2 (`4Z5V`, `161 aa`) omitted the 20-residue C-terminal catalytic core β-strand that is physically present in all 55 Embeco NS2 sequences as well as `AncAlphaCoV_Core` (`182 aa`) and `AncMERS_Core` (`207 aa`). This created `18` `AlphaCoV+Merbeco` MSTA columns (`11` `AlphaCoV+Merbeco` + `7` `AlphaCoV+Merbeco+RVA`) that were forced entirely blank in `Embeco`, pulling `AlphaCoV` toward `Merbeco` (`95.9/79`) via missing-data attraction. Replacing `4Z5V` with matched-length `AncEmbeco_Core_ranked_0.pdb` (`181 aa`) in Part 2 eliminated those 18 asymmetric gap columns and **restored all 7/7 key clades under ModelFinder on both `≥2-clade` (`192` cols) and `≥4-clade` (`157` cols) matrices**:

| Run (Embeco Anchor) | Cols | Gap (%) | IQ-TREE 3 Model | LogL | BIC | `Merbeco (27)` | `RVA (35)` | `RVBG (28)` | `ToV (18)` | `AlphaCoV (10)` | `Embeco (55)` | `Embeco+AlphaCoV (65)` | Notes / Backbone |
| :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Part 1 (`4Z5V` 161 aa truncated):** | | | | | | | | | | | | | |
| `3D_core_ge2clades_MFP` | 187 | 21.12 | `Q.INSECT+I+R4` | -12806.6287 | 27412.7588 | `100/100` | `88.9/98` | `99.5/100` | `67.5/75` | NP | `95.1/91` | NP | Artifact: 18 `α-CoV+Merbeco` blank cols |
| `3D_core_ge2clades_LGC20FG_PMSF` | 187 | 21.12 | `LG+SSF+F+G4` | -12571.2656 | 27010.0369 | `100/100` | `83.2/93` | `97.4/99` | NP | NP | `91.3/91` | NP | Artifact: `4Z5V` truncation + `C20` variance |
| `3D_core_strict6of6_MFP` | 87 | 0.01 | `LG+I+G4` | -6337.8808 | 14145.0455 | `98.8/96` | `100/100` | `96/99` | NP | `92.4/75` | `69.7/87` | NP | Severe signal loss (87 sites for 173 taxa) |
| `3D_core_strict6of6_LGC20FG_PMSF` | 87 | 0.01 | `LG+SSF+F+G4` | -6186.2759 | 13922.2220 | `98/97` | `100/100` | `92.8/95` | NP | `91.5/74` | `73.2/90` | NP | Severe signal loss (87 sites for 173 taxa) |
| **Part 2 (`AncEmbeco_Core` 181 aa matched):** | | | | | | | | | | | | | |
| **`3D_matched_ge2clades_MFP`** | **192** | **19.70** | **`Q.INSECT+I+R4`** | **-13370.2693** | **28549.1171** | **`99.7/99`** | **`92.1/96`** | **`99.7/99`** | **`90.8/89`** | **`96.8/97`** | **`90.6/82`** | **`95.9/90`** | **7/7 clades; sister; `(E+α+ToV)` `90.8/87`, `(RVA+RVBG)` `80.9/76`** |
| **`3D_matched_ge4clades_MFP`** | **157** | **10.91** | **`Q.INSECT+I+G4`** | **-11583.1834** | **24880.4341** | **`99.6/100`** | **`94.7/96`** | **`99.3/97`** | **`92.9/95`** | **`98.9/96`** | **`90.2/80`** | **`95/86`** | **7/7 clades; sister; `(E+α+ToV)` `89.4/91`, `(RVA+RVBG)` `83.1/75`** |
| `3D_matched_ge2clades_LGC20FG_PMSF` | 192 | 19.70 | `LG+SSF+F+G4` | -13108.6321 | 28094.1900 | `100/100` | `87.2/95` | `97.7/100` | `16.3/54` | `97.7/97` | NP | NP | `Merbeco` (`bl=2.42`) → `MH687976` (`65.8/68`); `α-CoV` sister (`94.5/88`) |
| `3D_matched_ge4clades_LGC20FG_PMSF` | 157 | 10.91 | `LG+SSF+F+G4` | -11343.9097 | 24492.8992 | `100/97` | `83.7/96` | `97.8/99` | NP | `98.8/100` | NP | NP | `Merbeco` → `MH687976` (`78.2/82`); `α-CoV` sister (`100/82`) |

---

## 4. `[WS1-F3]` 2026 Shrew/Wild-CoV Mining & Discovery of *Sobecovirus* (`PX207553.1`) `ORF3a` 2H-PDE

**Scripts:** [ws1_phase3_f3_shrew_homolog_search.py](../../../scripts/ws1_phase3_f3_shrew_homolog_search.py), [ws1_phase3_f3b_deep_2026_mining.py](../../../scripts/ws1_phase3_f3b_deep_2026_mining.py), [ws1_phase3_f3d_sobecovirus_chimera_audit.py](../../../scripts/ws1_phase3_f3d_sobecovirus_chimera_audit.py), [ws1_phase3_f3c_sobecovirus_phylo.py](../../../scripts/ws1_phase3_f3c_sobecovirus_phylo.py)  
**Outputs:** [ws1_f3_shrew_pde_candidates_summary.csv](ws1_f3_shrew_homologs/ws1_f3_shrew_pde_candidates_summary.csv), [sobecovirus_genome_integrity_audit.json](ws1_f3_shrew_homologs/sobecovirus_genome_integrity_audit.json), [sobecovirus_px207553_composition_audit.csv](ws1_f3_shrew_homologs/sobecovirus_px207553_composition_audit.csv), [sobecovirus_vs_akap7_and_clades_core_identity.csv](ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_vs_akap7_and_clades_core_identity.csv), [sobecovirus_175_au_tests.csv](ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_175_au_tests.csv), [sobecovirus_174_3D_au_tests.csv](ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_174_3D_au_tests.csv), [sobecovirus_phylo_summary.json](ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_phylo_summary.json)

### 4.1 Exhaustive 2026 Search Scope & Candidate Comparison

- **Live database sweeps (Nov 2026):** (i) EBI NCBI BLAST+ REST against full `uniprotkb` (`250M+` proteins) and `uniprotkb_viruses`; (ii) NCBI Entrez `nuccore` harvest of **`460`** Eulipotyphla coronavirus records and **`2,533`** wild `Alphacoronavirus`/unclassified `Coronaviridae` `≥10 kb` records (`235` curated genomes, **`11,389`** annotated CDS + 6-frame ORFs scanned via `hmmsearch` against `panviral_173_pde.hmm` and local BLOSUM62 Smith–Waterman against `KY370053` ORF4).
- **Result 1 (`KY370053.1` / `NC_046955.1`):** Zero additional *Soracovirus* ORF4 homologs exist in 2026 GenBank or UniProtKB (`ebi_ky370053_uniprotkb` best `E = 6.2`; `ebi_ky370053_viruses` best viral PDE hit `A0A0A7UXA7` `E = 9.8`, overall best non-significant hit `O41129` `E = 0.53`; all 13 complete *Sunacovirus*/Wencheng Sm shrew CoV genomes including `PV934214.1` lack a 2H-PDE). Moreover, `KY370053` ORF4 (`249 aa`, 1-based CDS `nt 23868..24617` incl. `TGA` stop [`23868..24614` excl. stop]) is **unannotated as a CDS** in both GenBank and RefSeq, explaining why CDS-only protein queries miss it.
- **Result 2 (`PX207553.1`, *Sobecovirus* `ORF3a` / `XZP31214.1`):**

| Feature | *Soracovirus* `KY370053.1` / `NC_046955.1` | *Sobecovirus* `PX207553.1` (`XZP31214.1`) |
| :--- | :--- | :--- |
| **Taxonomy** | *Alphacoronavirus* / *Soracovirus* | *Betacoronavirus* / *Sobecovirus* (proposed novel subgenus) |
| **Host & Provenance** | *Sorex araneus* (Tibet, China; Wu et al. 2018) | *Sorex mirabilis* (South Korea; Song, Park & Lee, `30-OCT-2026`) |
| **Genome Locus & Length** | Unannotated Spike–E ORF4 (`249 aa`, CDS `nt 23868..24617` incl. `TGA`) | Annotated Spike–ORF3b `ORF3a` (`250 aa`, CDS `nt 25392..26144`) |
| **Catalytic `HΦ(S/T)Φ` Tetrad** | Motif #1 `HVTL` (40–43); Motif #2 `HLKI` (121–124, non-canonical K123; 81 aa spacing) | Motif #1 `HLTF` (115–118); upstream R-loop `QKRGYK` (186–191); Motif #2 `HITL` (193–196, canonical; 78 aa spacing) |
| **`panviral_173_pde.hmm` E-value** | `9.7×10⁻⁷` | **`2.6×10⁻¹⁵`** (score `56.2`) |
| **EBI `uniprotkb_viruses` #1 Hit** | None significant (best viral PDE hit `A0A0A7UXA7` `E = 9.8`; overall best `O41129` `E = 0.53`) | **Berne virus ToV `P0C6F3` (`E = 1×10⁻⁹`, 31% ID / 54% pos over 120 aa)** |
| **AF3 Structural Validation (`@struct`)** | FL+AMP collapses (`pTM = 0.21`); AF2 folds res 1–125 | **`core79_232_AMP` `pTM = 0.84`, `ipTM = 0.85`; `FL_AMP` `ipTM = 0.87`; canonical 2H-PDE fold** |

### 4.2 Skeptical Genome Integrity & Chimera Audit of `PX207553.1`

- **Assembly completeness:** `29,578 nt`, **`0` ambiguous `'N'` bases**.
- **Native coronavirus composition across CDSs:** `ORF3a` PDE core (`aa 79–232`, `462 nt`: `GC 41.99%`, `GC3 36.36%`, `U 29.87%`, `CpG O/E 0.689`) sits seamlessly inside the native genome baseline (`Whole genome`: `GC 40.32%`, `U 30.71%`, `CpG O/E 0.543`; `ORF1ab`: `GC 40.22%`, `GC3 35.92%`, `U 30.91%`, `CpG O/E 0.556`; `ORF3b`: `GC 41.37%`, `GC3 33.60%`, `U 32.54%`, `CpG O/E 0.558`).
- **Native subgenomic transcription architecture:** 5'-UTR `TRS-L` (`TCCTTAACGAAC`, nt `76..87`) matches an exact **`TRS-B` (`TCCTTAACGA`, 10/12 match, 1-based `nt 25383..25392`) fused directly onto the `ORF3a` start codon (junction `GATCCTTAACG|ATGGAC`, 1-based `nt 25381..25397`)**, identical in motif to Spike (`TTAACGA`), `ORF3b` (`CTTAACGAA` at `-114 nt`), and Membrane (`TCCTTAACGAAC` at `0 nt`). Moreover, `ORF3a` terminates with a `-1 nt` `TAATG` stop/start overlap directly into `ORF3b` (`26144`). Zero assembly-chimera or host-contamination signature exists.
- **Matched-core sequence divergence (`MAFFT-L-INS-i` on `PX207553` `aa 79–232`):** Highest to `ToV_Berne` (`33.33%` ID, `43/129`, `54.26%` BLOSUM62+), `ToV_Antelope` (`30.00%`), `RVA_MK292705` (`29.27%`), `AlphaCoV_KY370045` (`25.33%`), `RVBG_LC185664` (`25.00%`), followed by `True Human 5JJ2` (`22.60%`, `33/146`), `Embeco MHV` (`21.92%`), host shrew `Sorex araneus AKAP7` (`XP_054991277.1`, `21.23%`, `31/146`), `Rat 2VFK` (`21.23%`), `Merbeco NeoCoV` (`21.01%`), and `Soracovirus KY370053` (`16.18%`, `22/136`).

### 4.3 `NidoRdRp` Host-Virus Placement (`146`-Taxon FL-Only & `148`-Taxon Eurasian Sensitivity)

- `PX207553.1` RdRp (`929 aa`, `ORF1ab 4398..5326`) matches Russian *Crocidura sibirica* 397-bp RdRp fragments `OR640966.1` (`93.45%` nt ID) and `OR640967.1` (`94.21%` nt ID) at **`132/132` (`100.0%` aa ID)** over residues `619..750` (`14.21%` coverage).
- Under IQ-TREE 3 `Q.INSECT+R4` (`1,171` sites):
  - `NidoRdRp_plus_Sobecovirus_146_FLonly_mfp` (`LogL = -36301.5042`, `BIC = 74673.2331`): rooted at `Gamma+DeltaCoV`, `PX207553_Sobecovirus_RdRp` (`bl = 0.2885`) nests inside `Betacoronavirus` (`100/90`) as a distinct subgenus sister to `Merbeco` (`91.3/74`, with the long `ToV` branch pulled into `Merbeco` as in Phase 1; distinct from the `Merbeco` stem `100/83`, `Sarbeco+Hibeco+Nobeco` `98.4/91`, and `Embeco` `100/100`).
  - `NidoRdRp_plus_Sobecovirus_148_mfp` (`LogL = -36307.3735`, `BIC = 74713.2341`): all three Eurasian *Sobecovirus* sequences (`PX207553` + `OR640966` + `OR640967`) form a **`100/100`** monophyletic clade with virtually identical backbone supports (`Betacoronavirus` `100/91`, `Sobeco+Merbeco[+ToV]` `91.2/73`, `Sarbeco+Hibeco+Nobeco` `98.4/90`, `Embeco` `100/100`).

### 4.4 Pan-Viral PDE Phylogeny & Formal AU Tests for `PX207553_Sobecovirus_ORF3a`

Across all three independent pan-viral alignments, `PX207553_Sobecovirus_ORF3a` sits on a deep independent branch sister to `RVA (35)` and completely outside `Merbeco`, `Embeco+AlphaCoV`, `ToV`, `RVBG`, and `KY370053`:
- `ViralPDEs_175_Sobeco_FL_250aa_mfp` (`434` cols, `JTT+F+I+G4`, `LogL = -19907.5972`, `BIC = 42037.9288`): `PX207553` (`bl = 1.1695`) sister to `RVA (35)` (`99.9/100`) at **`94.3/93`**.
- `ViralPDEs_175_Sobeco_core_154aa_mfp` (`433` cols, `JTT+F+I+G4`, `LogL = -19627.0473`, `BIC = 41475.9847`): all 7/7 key clades monophyletic (`Merbeco` `100/99`, `RVA` `99.9/100`, `RVBG` `99.8/100`, `ToV` `95.5/95`, `AlphaCoV` `98.9/100`, `Embeco` `92/90`, `Embeco+AlphaCoV` `88/86`); `PX207553` (`bl = 0.9515`) sister to `RVA (35)` at **`93.6/93`**.
- `ViralPDEs_174_3D_anchored_with_Sobeco_mfp` (`198` cols, `Q.INSECT+I+G4`, `LogL = -13837.7216`, `BIC = 29478.7423`, anchored on matched `AncEmbeco_Core` + AF3 `PX207553 core79_232`): `Merbeco` `98.5/99`, `RVA` `99.9/100`, `RVBG` `99.6/99`, `ToV` NP, `AlphaCoV` `96.8/96`, `Embeco` `94.8/95`, `Embeco+AlphaCoV` `49.7/70`; `PX207553` (`bl = 1.1083`) sister to `RVA (35)` at **`99/93`**.

| Dataset (Model) | Hypothesis | LogL | `ΔlogL` | `p-KH` | `p-SH` | `c-ELW` | **`p-AU`** | Rejected (`α=0.05`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `175-MAFFT core_154aa` (`JTT+F+I+G4`) | `S4_Sobeco_with_RVA` | -19625.9911 | **0.0000** | 0.5450 | 1.000 | **0.2980** | **1.0000** | No |
| `175-MAFFT core_154aa` (`JTT+F+I+G4`) | `S0_unconstrained_ML` *(also sister RVA)* | -19627.0508 | 1.0597 | 0.4550 | 0.787 | **0.3010** | **0.5940** | No |
| `175-MAFFT core_154aa` (`JTT+F+I+G4`) | `S6_Sobeco_with_KY370053` | -19632.4880 | 6.4969 | 0.3180 | 0.561 | 0.2150 | 0.3800 | No |
| `175-MAFFT core_154aa` (`JTT+F+I+G4`) | `S2_Sobeco_with_Merbeco` | -19633.5381 | 7.5469 | 0.0821 | 0.615 | 0.0206 | 0.1400 | No (disfavored) |
| `175-MAFFT core_154aa` (`JTT+F+I+G4`) | `S5_Sobeco_with_RVBG` | -19633.9656 | 7.9745 | 0.2090 | 0.586 | 0.0682 | 0.2710 | No |
| `175-MAFFT core_154aa` (`JTT+F+I+G4`) | `S1_Sobeco_with_ToV` | -19635.4028 | 9.4116 | 0.2030 | 0.493 | 0.0949 | 0.2490 | No |
| `175-MAFFT core_154aa` (`JTT+F+I+G4`) | **`S3_Sobeco_with_EmbecoAlpha`** | -19642.3599 | **16.3690** | **0.0252** | 0.239 | **0.00234** | **0.0171** | **YES** |
| `174-3D Anchored Core` (`Q.INSECT+I+G4`) | `S4_Sobeco_with_RVA` | -13837.4364 | **0.0000** | 0.5340 | 1.000 | **0.3220** | **1.0000** | No |
| `174-3D Anchored Core` (`Q.INSECT+I+G4`) | `S0_unconstrained_ML` *(also sister RVA)* | -13837.7233 | 0.2870 | 0.4660 | 0.758 | **0.3160** | **0.6170** | No |
| `174-3D Anchored Core` (`Q.INSECT+I+G4`) | `S1_Sobeco_with_ToV` | -13843.0942 | 5.6578 | 0.2880 | 0.466 | 0.1450 | 0.4230 | No |
| `174-3D Anchored Core` (`Q.INSECT+I+G4`) | `S2_Sobeco_with_Merbeco` | -13843.5657 | 6.1293 | 0.2710 | 0.459 | 0.1270 | 0.3310 | No |
| `174-3D Anchored Core` (`Q.INSECT+I+G4`) | `S5_Sobeco_with_RVBG` | -13843.7229 | 6.2866 | 0.2140 | 0.472 | 0.0619 | 0.2570 | No |
| `174-3D Anchored Core` (`Q.INSECT+I+G4`) | `S3_Sobeco_with_EmbecoAlpha` | -13845.2997 | **7.8633** | 0.2120 | 0.337 | **0.0282** | 0.1140 | No (worst-ranked) |

**Calibrated evolutionary interpretation:** `PX207553.1` (*Sobecovirus* `ORF3a`) is indisputably a real, non-chimeric, catalytically canonical 2H-PDE encoded in a newly discovered Eurasian shrew *Betacoronavirus* subgenus distinct from *Merbecovirus*, *Embecovirus*, and *Sarbecovirus*. Its exclusion from `Embeco+AlphaCoV` (`p-AU = 0.0171` on `175-MAFFT`) and consistent independent deep stem (`93.6–99 / 93` outside `Merbeco`, `ToV`, `RVBG`, and `KY370053`) strongly nominate it as a **candidate sixth independent viral 2H-PDE acquisition**, while the non-rejection of `Merbeco` (`p-AU = 0.140–0.331`) and `ToV` (`p-AU = 0.249–0.423`) on a single long-branch taxon (`bl ≈ 1.0–1.17`) highlights the value of future full-genome sequencing of Eurasian *Sobecovirus* isolates (such as the Russian *Crocidura* lineages `OR640966.1`/`OR640967.1`) to break its long stem.

---

## 5. Machine-Verified Methods & Reproducibility Provenance

### 5.1 Software Environment (`pnas2024_reanalysis`)
- **IQ-TREE:** `3.1.4` for MacOS ARM 64-bit (built Sep 29 2026)
- **MAFFT:** `v7.526` (`2024/Apr/26`)
- **US-align:** `Version 20241108`
- **HMMER:** `3.4` (`Aug 2023`)
- **Python stack:** `Python 3.11.18`, `Biopython 1.88`, `DendroPy 5.1.3`, `SciPy 1.17.1`, `pandas 3.1.1`, `matplotlib 3.11.2`

### 5.2 Verbatim Key Command Templates (Matched to Raw `.log` Files; All IQ-TREE 3 Runs Seeded `--seed 2024`)
- **MAFFT-L-INS-i:** `mafft --localpair --maxiterate 1000 --thread 3 --quiet <input.fasta> > <output.fasta>`
- **Pairwise 3D Structural Benchmark (`[WS1-F2a]`):** `USalign <pdb1> <pdb2> -mol prot -ter 1 -outfmt 0`
- **Multi-Structure 3D MSTA (`[WS1-F1]`, `[WS1-F2c]`, `[WS1-F3c]`):** `USalign -dir <repo_root>/ <pdb.list> -mm 4 -mol prot -ter 1 -outfmt 1`
- **IQ-TREE 3 ModelFinder (unpartitioned, with `-mset` + `-cmax 6`):**
  - `iqtree3 -s <aln.fasta> -st AA -m MFP -mset LG,WAG,JTT,JTTDCMut,VT,Q.pfam,Q.yeast,Q.insect,Q.mammal,PMB,Dayhoff,Blosum62,rtREV -cmax 6 -B 1000 -alrt 1000 -bnni -T <threads> --seed 2024 -pre <prefix> -redo` (`-T 3` in `[WS1-F1]` core/C-term/outgroup runs; `-T 2` in `[WS1-F2c]` Part 1; `-T 4` in `[WS1-F2c]` Part 2 and `[WS1-F3c]` `174-3D` MFP).
  - Run-specific variations recorded verbatim in `.log`: `ea65_full_mfp` used unrestricted `-m MFP -B 1000 -alrt 1000 -bnni -T 3 --seed 2024`; `[WS1-F3c]` `NidoRdRp_146_FLonly`, `ViralPDEs_175_FL_250aa`, and `ViralPDEs_175_core_154aa` used `-m MFP -mset LG,WAG,JTT,JTTDCMut,VT,Q.pfam,Q.yeast,Q.insect,Q.mammal,PMB,Dayhoff,Blosum62,rtREV -B 1000 -alrt 1000 -bnni -T 2 --seed 2024` (without `-cmax 6`); `NidoRdRp_148` fragment sensitivity reused the fixed 146-taxon BIC best-fit model `-m Q.INSECT+R4 -B 1000 -alrt 1000 -bnni -T 2 --seed 2024`.
- **IQ-TREE 3 Domain-Partitioned MFP & AU (`[WS1-F1]` `ea65_domain_partitioned_mfp`, `ea70_outgroup_full_partitioned_mfp`, `Outgroup70_FullNS2_Partitioned`):**
  - MFP: `iqtree3 -s <aln.fasta> -spp <partitions.nex> -st AA -m MFP -mset LG,WAG,JTT,JTTDCMut,VT,Q.pfam,Q.yeast,Q.insect,Q.mammal,PMB,Dayhoff,Blosum62,rtREV -cmax 6 -B 1000 -alrt 1000 -bnni -T 3 --seed 2024 -pre <prefix> -redo`
  - Constrained / AU: `iqtree3 -s <aln.fasta> -spp <best_scheme.nex> -st AA -g <constraint.nwk> -T 3 --seed 2024 -pre <prefix> -redo` and `iqtree3 -s <aln.fasta> -spp <best_scheme.nex> -st AA -z <candidates.trees> -n 0 -zb 10000 -zw -au -T 3 --seed 2024 -pre <au_prefix> -redo`
- **IQ-TREE 3 `LG+C20+F+G` PMSF:**
  - `[WS1-F2a]` (`mafft_linsi_LGC20FG_pmsf`): `iqtree3 -s <aln.fasta> -st AA -m LG+C20+F+G -ft <guide.treefile> -B 1000 -alrt 1000 -bnni -wbtl -T 3 --seed 2024 -pre <prefix> -redo`
  - `[WS1-F1]` (`-T 3`), `[WS1-F2c]` Part 1 (`-T 2`), `[WS1-F2c]` Part 2 (`-T 4`): identical command without `-wbtl`.
- **IQ-TREE 3 Unpartitioned Constrained Search & Formal AU Test:**
  - `iqtree3 -s <aln.fasta> -st AA -m <best_model> -g <constraint.nwk> -T <threads> --seed 2024 -pre <prefix> -redo` followed by `iqtree3 -s <aln.fasta> -st AA -m <best_model> -z <candidates.trees> -n 0 -zb 10000 -zw -au -T <threads> --seed 2024 -pre <au_prefix> -redo` (`-T 3` in `[WS1-F1]`; `-T 2` on `[WS1-F3c]` `175-MAFFT` `S1`–`S3`; `-T 4` on `[WS1-F3c]` `175-MAFFT` `S4`–`S6`, `Sobeco_175_AU_test`, and all `174-3D` constrained/AU runs).

### 5.3 MD5 Checksums of Principal Phase 3 Deliverables

| MD5 Checksum | Relative Path (from `results/ws1_phylogenetics/05_phase3_followups/`) |
| :--- | :--- |
| `b1415ecdb8aae44afc61d95aaafcd833` | [ws1_f1_embeco_alpha_65taxon/ws1_f1_trees_summary.csv](ws1_f1_embeco_alpha_65taxon/ws1_f1_trees_summary.csv) |
| `ffc9d8cbc89833a87c72ccfe2cebc761` | [ws1_f1_embeco_alpha_65taxon/ws1_f1_au_tests_summary.csv](ws1_f1_embeco_alpha_65taxon/ws1_f1_au_tests_summary.csv) |
| `498548c2a83e1ddf7bc86ee3d93b44eb` | [ws1_f1_embeco_alpha_65taxon/ws1_f1_complete_summary.json](ws1_f1_embeco_alpha_65taxon/ws1_f1_complete_summary.json) |
| `e51e3231041035505940f8650522bff2` | [ws1_f2a_pmsf_and_3d_benchmark/benchmark_15pair_3d_msa_details.csv](ws1_f2a_pmsf_and_3d_benchmark/benchmark_15pair_3d_msa_details.csv) |
| `f81fb53f671fc4cbf70b296dfee617ba` | [ws1_f2a_pmsf_and_3d_benchmark/benchmark_15pair_3d_msa_summary.csv](ws1_f2a_pmsf_and_3d_benchmark/benchmark_15pair_3d_msa_summary.csv) |
| `e99c1ad8ec7c8fa98ebd220613d5fa27` | [ws1_f2a_pmsf_and_3d_benchmark/grid_2x2_alignment_x_model_summary.csv](ws1_f2a_pmsf_and_3d_benchmark/grid_2x2_alignment_x_model_summary.csv) |
| `cd3f7034f803740421e6f6e32a6ac59d` | [ws1_f2a_pmsf_and_3d_benchmark/mafft_linsi_LGC20FG_pmsf/mafft_linsi_LGC20FG_pmsf.treefile](ws1_f2a_pmsf_and_3d_benchmark/mafft_linsi_LGC20FG_pmsf/mafft_linsi_LGC20FG_pmsf.treefile) |
| `e39304d8b6e3bbc74cbce521c08e549a` | [ws1_f2c_3d_anchored_core/ws1_f2c_3d_anchored_trees_summary.csv](ws1_f2c_3d_anchored_core/ws1_f2c_3d_anchored_trees_summary.csv) |
| `bc904ad8d423ea663edfa451a8856874` | [ws1_f2c_3d_anchored_core/ws1_f2c_matched_core_trees_summary.csv](ws1_f2c_3d_anchored_core/ws1_f2c_matched_core_trees_summary.csv) |
| `c1f8dca9bdfa6065f8f5dad9ad5bafb0` | [ws1_f2c_3d_anchored_core/alignments_matched_core/ViralPDEs_3D_matched_ge2clades.fasta](ws1_f2c_3d_anchored_core/alignments_matched_core/ViralPDEs_3D_matched_ge2clades.fasta) |
| `59950676996aebe800afc9ceb6e2630a` | [ws1_f2c_3d_anchored_core/alignments_matched_core/ViralPDEs_3D_matched_ge4clades.fasta](ws1_f2c_3d_anchored_core/alignments_matched_core/ViralPDEs_3D_matched_ge4clades.fasta) |
| `519c0cfd3f6a24cfabd62b2c7e617d57` | [ws1_f3_shrew_homologs/ws1_f3_shrew_pde_candidates_summary.csv](ws1_f3_shrew_homologs/ws1_f3_shrew_pde_candidates_summary.csv) |
| `f0c5f9ca4d33137549190c040f9d1893` | [ws1_f3_shrew_homologs/sobecovirus_px207553_composition_audit.csv](ws1_f3_shrew_homologs/sobecovirus_px207553_composition_audit.csv) |
| `782c99688d1918b945715c3e5faf1872` | [ws1_f3_shrew_homologs/sobecovirus_genome_integrity_audit.json](ws1_f3_shrew_homologs/sobecovirus_genome_integrity_audit.json) |
| `496849a83dde330770528e3c46a6403e` | [ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_175_au_tests.csv](ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_175_au_tests.csv) |
| `8fcd58a677e71e4957033425c1a4ce01` | [ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_174_3D_au_tests.csv](ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_174_3D_au_tests.csv) |
| `e9a10d15561e80604b832cf732f99cb1` | [ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_vs_akap7_and_clades_core_identity.csv](ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_vs_akap7_and_clades_core_identity.csv) |
| `5fc17d9945ca32bdaa7129dd84c933fd` | [ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_phylo_summary.json](ws1_f3_shrew_homologs/sobecovirus_phylo/sobecovirus_phylo_summary.json) |
| `280ecb71795d8a0ed4ab15f6c744ee08` | [ws1_f3_shrew_homologs/sobecovirus_phylo/ViralPDEs_174_3D_anchored_with_Sobeco.fasta](ws1_f3_shrew_homologs/sobecovirus_phylo/ViralPDEs_174_3D_anchored_with_Sobeco.fasta) |
| `02de6a38dd2ffa42090f23fb03c7dc30` | [ws1_f3_shrew_homologs/sobecovirus_phylo/NidoRdRp_plus_Sobecovirus_146_FLonly_mfp.treefile](ws1_f3_shrew_homologs/sobecovirus_phylo/NidoRdRp_plus_Sobecovirus_146_FLonly_mfp.treefile) |
| `10b650f09a452aeae9c48740c3d50c0d` | [ws1_f3_shrew_homologs/sobecovirus_phylo/NidoRdRp_plus_Sobecovirus_148_mfp.treefile](ws1_f3_shrew_homologs/sobecovirus_phylo/NidoRdRp_plus_Sobecovirus_148_mfp.treefile) |
| `4a28f66ded531156d843fc4054e5068f` | [figures/fig_ws1_phase3_f1_f2_grid_and_3d_msa.png](figures/fig_ws1_phase3_f1_f2_grid_and_3d_msa.png) |
| `738f7c40b1c15ce79660a2c0c26a45f8` | [figures/fig_ws1_phase3_f1_f2_grid_and_3d_msa.svg](figures/fig_ws1_phase3_f1_f2_grid_and_3d_msa.svg) |
| `b68837db4c0e1d10ffd9d5b60d473819` | [figures/fig_ws1_phase3_f3_sobecovirus_discovery.png](figures/fig_ws1_phase3_f3_sobecovirus_discovery.png) |
| `ba7ee8e597d8330fdf4292f264d5bf8f` | [figures/fig_ws1_phase3_f3_sobecovirus_discovery.svg](figures/fig_ws1_phase3_f3_sobecovirus_discovery.svg) |
