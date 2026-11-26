# Workstream 1 Summary: Phylogenetics, Alignment Sensitivity, Formal AU Topology Tests & PDE–RdRp Congruence Audit

**Target study:** Goldstein SA & Elde NC (2024), *"Recurrent viral capture of cellular phosphodiesterases that antagonize OAS-RNase L"*, *PNAS* **121(5):e2312691121**.  
**Scope:** Independent IQ-TREE 3.1.4 phylogenetic re-inference of all 9 deposited alignments (plus site-heterogeneous `LG+C20+F+G` PMSF), de novo alignment sensitivity across MAFFT-L-INS-i and FAMSA (± trimAl), formal AU/SH/KH/WKH/WSH/ELW topology tests (`-zb 10000 -zw -au`), and collision-free 89-taxon PDE-vs-RdRp congruence & RF decomposition.

---

## Executive Verdicts (6 Core Findings)

1. **Methods–Log Gap Confirmed & Rescued (`+47.8` to `+1,461.6` ΔlnL):** All 9 deposited trees were inferred with IQ-TREE 1.6.11 (`-b 100`), and 5 key datasets (`NidoRdRp`, `ViralPDEs`, `ViralPDEs_Shrew`, `Merbeco_AKAP`, `RVBG_AKAP`) ran fixed `+FO` models **without rate heterogeneity (`+G`/`+R`)**. Re-inferring with IQ-TREE 3.1.4 ModelFinder (`-m MFP -B 1000 -alrt 1000 -bnni`) dramatically improves model fit on all 5 missing-rate-heterogeneity datasets (`NidoRdRp`: `+1,461.6` lnL, normalized RF `0.2113`; `ViralPDEs`: `+373.6` lnL; `ViralPDEs_Shrew`: `+367.8` lnL; `Merbeco_AKAP`: `+66.8` lnL; `RVBG_AKAP`: `+47.8` lnL) and lifts previously weak clade supports on `ViralPDEs.fasta`: **`ToV` `52 → 97.7/94`**, **`Embeco` `33 → 94.0/88`**, and **`Embeco+AlphaCoV` `50 → 84.4/88`** (SH-aLRT / UFBoot2).
2. **Site-Heterogeneous Profile Mixture (`LG+C20+F+G` PMSF) Outperforms All Single-Matrix Models (`ΔBIC = −551.4`):** On `ViralPDEs.fasta`, `LG+C20+F+G` PMSF (`-ft ViralPDEs_mfp.treefile`) achieves `logL = −18,322.985` (`+646.2` lnL over deposited `JTT+FO`, `+272.7` lnL over `JTT+F+I+G4`; `BIC = 38,837.5` vs `39,388.9`) while independently recovering all 7 key bipartitions (`Merbeco 99.8/100`, `RVA+MH285839 100/100`, `RVBG 99.4/100`, `ToV 89.0/96`, `AlphaCoV 99.5/90`, `Embeco 93.1/85`, `Embeco+AlphaCoV 74.6/70`).
3. **De Novo Alignment Sensitivity Confirms 5 Host Captures & Reveals Genuine `Embeco` Paraphyly Sensitivity:** Stripping all gaps and `25,474` terminal `'X'` Geneious padding characters (explicitly preserving the `3` genuine internal ambiguous codons in `OM480511_-_Orf2`) and realigning de novo with MAFFT-L-INS-i and FAMSA (untrimmed, `trimAl -automated1`, `trimAl -gt 0.5`) recovers all 5 independent host-capture clades (`Merbeco` `98–100%`, `RVA+MH285839` `98–100%`, `RVBG` `99–100%`, `ToV` `84–98%`, `AlphaCoV` `97–100%` UFBoot2) across all 6 MSAs. Crucially, `Embeco+AlphaCoV` (`n=65`) reaches **`98.5/98`** (MAFFT-L-INS-i untrimmed) and **`98.1/95`** (`-automated1`), with **rodent `AlphaCoV` nesting inside `Embeco` sister to vole embecoviruses `OM373090` (Grimsö) and `NC_046954` (RtMruf)** (`94.5/61` and `95.8/65`, making `Embeco` paraphyletic) — whereas trimming to conserved core columns (`MAFFT -gt 0.5`, `FAMSA -automated1`, `FAMSA -gt 0.5`) restores monophyletic `Embeco` (`90–92%` UFBoot2) sister to `AlphaCoV`. Untrimmed `FAMSA` (`414` cols) is the sole MSA that breaks `Embeco+AlphaCoV`, immediately rescued (`93.3/92` and `91.0/71`) upon trimAl removal of gappy flanks.
4. **Formal AU Tests Define Exactly What Viral vs. Host Trees Can Prove:** On the unrooted 173-taxon `ViralPDEs.fasta` alignment alone (`JTT+F+I+G4`), the 5 deeply diverged viral PDE stems form a near-star inter-clade likelihood surface: **no deep inter-clade backbone hypothesis is rejected** (`ΔlnL = 0.00–4.86`, `p_AU = 0.292–1.000`, noting that `(a)` Single Nidovirus `n=110` and `(c)` Single Rotavirus `n=63` define the **exact same unrooted bipartition**!), nor is `Embeco` sister (`p_AU = 0.521`) distinguishable from deep `Embeco` paraphyly (`p_AU = 0.138–0.189`). Conversely, on the **host rotavirus VP3 gene (`AllVP3_2.fasta`, 137 taxa, `Q.YEAST+F+I+R5`)**, enforcing a single Rotavirus PDE origin (`RVA` 39 + `RVBG` 27 monophyletic, excluding 71 PDE-negative RVC/RVD/RVF/RVH/RVI) is **decisively rejected** (**`ΔlnL = 331.02`, `p_AU = 3.2×10⁻⁶`, `p_SH = 0.000`, `c-ELW = 7.09×10⁻⁹³`**). Thus, the ≥5 independent-capture thesis relies rigorously on combining the viral PDE clade phylogeny with host-gene phylogenies (`AllVP3_2`, `NidoRdRp`) and distinct genomic synteny.
5. **Degraded Shrew α-CoV ORF4 (`KY370053`) Placement Is Statistically Unresolvable (AM-05):** Strictly separated from active rodent α-CoV NS2 (`n=10`), `KY370053_-_Orf4_translation` sits on a `2.060`-sub/site terminal branch loosely paired with `RVBG` (`65.6/62`), and **none of the 6 clade attachments are rejected by the AU test** (`ΔlnL = 0.15–6.92`, `p_AU = 0.146–0.641`, with rodent `AlphaCoV` attachment having the worst penalty `ΔlnL = 6.92, p_AU = 0.174`).
6. **Major Audit Discovery — Prior Claude 80-Taxon Congruence Test Suffered Prefix Collisions, Fabricated Plot Data, LBA Artifacts & Unresolved Intra-Clade Confounding:**
   - **Silent Torovirus collision bug:** Claude's `lbl.split('_')[0]` key collapsed `2 BToV_*` into `'BToV'` and `9 PToV_*` into `'PToV'`, silently dropping **9 Torovirus taxa** (`89 → 80`) and creating a **chimeric mismatch pairing `PToV_HB1` PDE with `PToV_Ger` RdRp**. True collision-free overlap is **89 nidoviruses** (`52 Embeco`, `18 ToV`, `11 Merbeco`, `8 AlphaCoV`).
   - **Intra-clade recombination drives 83.0% of raw RF and >99.7% of ΔlnL:** Using 1,000 real persisted IQ-TREE 3 UFBoot2 trees (zero synthetic draws), full-context `ViralPDEs` (`173 → 89`) separates cleanly from `NidoRdRp` (`PDE_boot` vs `RdRp_ICTV_ML`: `0.652 ± 0.030`; `PDE_boot` vs `RdRp_boot`: `0.640 ± 0.034`; vs internal noise `0.278 ± 0.058` [PDE] and `0.291 ± 0.055` [RdRp]). However, **83.02% (`88 / 106` raw ML RF splits)** arises strictly *within* clades (`AlphaCoV`: `1.000`, `Embeco`: `0.653`, `ToV`: `0.400`, whereas `Merbeco` is congruent at `0.125`!), and in formal 89-taxon AU tests, **full RdRp topologies incur `ΔlnL = 1,045.9–1,073.5` (`p_AU ≤ 1.6×10⁻³⁶`)** whereas **inter-clade-only host vs HGT backbones (intra-clade free) differ by only `0.04` lnL (`ΔlnL = 2.50` vs `2.55`, `p_AU = 0.568` vs `0.466`)**!
   - **Dual taxon-sampling LBA artifacts uncovered:** Dropping all 63 Rotaviruses + 16 Merbecoviruses before inferring an 89-taxon PDE tree causes the remaining 11 Merbecoviruses (`bl = 3.034`) to LBA-invade `Embeco` (collapsing HGT quartet `Q1` from `89.1%` in full-173 UFBoot2 to `17.5%`). Independently, in 145-taxon `NidoRdRp` under `Q.INSECT+R4`, undisputed ICTV `Betacoronavirus` (`n=88`) achieves **`100.0%` (`1,000/1,000`) UFBoot2 (`99.9/87`)** among the 127 Coronaviridae, yet the hyper-divergent `ToV` outgroup (`bl = 8.632`) LBA-attaches inside `Betacoronavirus` (`75.7%` UFBoot2), with the ICTV root statistically indistinguishable (`ΔlnL = 4.07`, `p_AU = 0.110`, `p_SH = 0.434`).

---

## 1. IQ-TREE 3.1.4 Re-inference of All 9 Deposited Trees + Site-Heterogeneous `LG+C20+F+G` PMSF

Source CSVs: [deposited_iqtree_logs_summary.csv](metadata/deposited_iqtree_logs_summary.csv), [iqtree3_vs_deposited_summary.csv](01_reinferred_trees/iqtree3_vs_deposited_summary.csv), [viralpdes_7bipartitions_summary.csv](01_reinferred_trees/viralpdes_7bipartitions_summary.csv).

### Table 1.1 — Model Fit & Topological Change Across All 9 Deposited Alignments + Profile Mixture

| Dataset | Taxa | Sites (PI) | Deposited Model (IQT 1.6.11) | Rate Het? | Deposited lnL | IQ-TREE 3.1.4 Model | IQ-TREE 3 lnL | ΔlnL | IQ-TREE 3 BIC | Tree Len (Dep → New) | RF vs Dep (Norm) |
|---|---:|---:|---|:---:|---:|---|---:|---:|---:|---:|---:|
| `NidoRdRp` | 145 | 1176 (871) | `GTR20+FO` | No | −37,079.779 | `Q.INSECT+R4` | −35,618.135 | **+1,461.644** | 73,293.6 | 8.66 → 16.90 | 60/284 (0.2113) |
| `ViralPDEs` | 173 | 433 (346) | `JTT+FO` | No | −18,969.207 | `JTT+F+I+G4` | −18,595.636 | **+373.571** | 39,388.9 | 22.41 → 28.00 | 32/340 (0.0941) |
| `ViralPDEs` (`C20 PMSF`) | 173 | 433 (346) | `JTT+FO` | No | −18,969.207 | `LG+C20+F+G` (PMSF) | −18,322.985 | **+646.222** | **38,837.5** | 22.41 → 32.17 | 38/340 (0.1118) |
| `ViralPDEs_Shrew` | 174 | 440 (346) | `JTT+FO` | No | −19,620.964 | `JTT+F+I+G4` | −19,253.162 | **+367.802** | 40,721.9 | 23.68 → 30.24 | 32/342 (0.0936) |
| `AllVP3_2` | 137 | 824 (748) | `LG+F+I+G4` | Yes | −37,102.379 | `Q.YEAST+F+I+R5` | −37,016.814 | +85.565 | 76,041.2 | 20.85 → 21.30 | 10/268 (0.0373) |
| `Merbeco_AKAP` | 28 | 314 (238) | `JTT+FO` | No | −6,586.925 | `JTT+I+G4` | −6,520.162 | **+66.763** | 13,356.5 | 7.43 → 10.51 | 0/50 (0.0000) |
| `RVBG_AKAP` | 29 | 116 (83) | `JTT+FO` | No | −2,171.069 | `LG+G4` | −2,123.251 | **+47.818** | 4,503.2 | 4.96 → 8.57 | 8/52 (0.1538) |
| `Embeco_AKAP` | 56 | 306 (195) | `JTT+G4` | Yes | −6,652.586 | `Q.INSECT+G4` | −6,649.500 | +3.086 | 13,928.6 | 9.57 → 10.84 | 10/106 (0.0943) |
| `RVA_AKAP` | 35 | 142 (56) | `FLU+G4` | Yes | −1,934.700 | `FLU+G4` | −1,934.697 | +0.003 | 4,206.4 | 4.19 → 4.19 | 4/64 (0.0625) |
| `ToV_AKAP` | 19 | 141 (44) | `LG+G4` | Yes | −1,289.551 | `LG+G4` | −1,289.550 | +0.001 | 2,757.3 | 2.36 → 2.36 | 0/32 (0.0000) |

*Note on standard nonparametric bootstrap (`-b 100`):* Benchmarking `ViralPDEs_mfp` under `JTT+F+I+G4` gave a single tree-search runtime of `~15–20 min` active CPU (`3,065.6 s` elapsed including host sleep), projecting `>25 hours` for `-b 100`; accordingly, `-b 100` was programmatically bypassed per the feasibility budget in favor of dual **SH-aLRT (`-alrt 1000`) + UFBoot2 (`-B 1000 -bnni`)** under both BIC best-fit `JTT+F+I+G4` and site-heterogeneous `LG+C20+F+G` PMSF (which adds `-bnni` specifically to guard UFBoot2 against severe model-violation overconfidence).

### Table 1.2 — Complete 7-Bipartition Support Matrix on Deposited Geneious Alignments (AM-06)

| Reconstruction | Model | `Merbeco` (27) | `RVA+MH285839` (35) | `RVBG` (28) | `ToV` (18) | `AlphaCoV` (10) | `Embeco` (55) | `Embeco+AlphaCoV` (65) | α-CoV vs Embeco | 5-Clade Unrooted Backbone |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| `ViralPDEs` deposited (`b=100`) | `JTT+FO` | 100 | 100 | 98 | **52** | 99 | **33** | **50** | Sister | `(E+A+ToV)[23]`; `(RVA+RVBG)[40]` |
| `ViralPDEs` IQ-TREE 3 MFP | `JTT+F+I+G4` | 99.8/100 | 100/100 | 99.6/100 | **97.7/94** | 99.7/100 | **94.0/88** | **84.4/88** | Sister | `(E+A+ToV)[77.5/77]`; `(Mer+RVBG)[71.9/72]` |
| `ViralPDEs` IQ-TREE 3 PMSF | `LG+C20+F+G` | 99.8/100 | 100/100 | 99.4/100 | **89.0/96** | 99.5/90 | **93.1/85** | **74.6/70** | Sister | `(Mer+RVBG)[76/67]`; `(RVA+ToV)[0/35]` |
| `ViralPDEs_Shrew` dep. (`b=100`) | `JTT+FO` | 100 | 100 | 98 | 66 | 96 | 41 | 54 | Sister | `(E+A+ToV)[32]`; `Shrew+RVBG[48]` (`bl=1.213`) |
| `ViralPDEs_Shrew` IQ-TREE 3 | `JTT+F+I+G4` | 100/100 | 100/100 | 99.1/100 | **99.1/100** | 99.8/100 | **92.7/93** | **82.7/85** | Sister | `(E+A+ToV)[82.9/85]`; `Shrew+RVBG[65.6/62]` (`bl=2.060`) |

---

## 2. De Novo Alignment Sensitivity Analysis (Removing `'X'` Padding & Manual Geneious Edits)

Source CSVs: [alignment_char_audit.csv](metadata/alignment_char_audit.csv), [internal_x_audit.json](metadata/internal_x_audit.json), [unaligned_sequence_lengths.csv](02_denovo_alignments/unaligned_sequence_lengths.csv), [denovo_alignment_sensitivity_summary.csv](02_denovo_alignments/denovo_alignment_sensitivity_summary.csv).

- **Raw sequence recovery & `'X'` audit:** `ViralPDEs.fasta` contains `25,477` `'X'` characters (`34.01%` of matrix). Inspection confirmed `25,474` (`99.988%`) are leading/trailing Geneious alignment padding, whereas exactly **`3`** are genuine internal ambiguous amino acids in a single embecovirus sequence (`OM480511_-_Orf2`, positions `34`, `52`, `63` of the ungapped sequence). We stripped all `'-'` and all `25,474` terminal `'X'` padding while preserving those `3` genuine internal ambiguous sites to avoid introducing artificial 3-residue frameshift deletions. Recovered sequence lengths span `AlphaCoV`: `274–277 aa` (median `274`), `Embeco`: `193–287 aa` (median `262`), `Merbeco`: `242–285 aa` (median `252`), `RVA`: `134–142 aa` (median `142`), `ToV`: `140–141 aa` (median `141`), and `RVBG`: `114–116 aa` (median `115`).

### Table 2.1 — All 7 Key Bipartitions Across 6 De Novo Alignments (IQ-TREE 3 `-m MFP -B 1000 -alrt 1000 -bnni`)

| De Novo Alignment | Cols (PI) | Gap % | Best BIC Model | `Merbeco` (27) | `RVA+MH285839` (35) | `RVBG` (28) | `ToV` (18) | `AlphaCoV` (10) | `Embeco` (55) | `Embeco+AlphaCoV` (65) | RF vs Geneious MFP | α-CoV vs Embeco |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `MAFFT-L-INS-i` untrimmed | 417 (338) | 51.8% | `JTT+F+I+G4` | 96.7/98 | 99.7/100 | 99.2/100 | 93.9/98 | 100/100 | **NM** | **98.5/98** | 0.1294 | Nested w/ `OM373090`+`NC_046954` (`94.5/61`) |
| `MAFFT-L-INS-i` + `trimAl -auto1` | 266 (248) | 32.7% | `JTT+F+I+G4` | 95.8/98 | 100/100 | 99.5/100 | 91.7/88 | 100/100 | **NM** | **98.1/95** | 0.1412 | Nested w/ `OM373090`+`NC_046954` (`95.8/65`) |
| `MAFFT-L-INS-i` + `trimAl -gt 0.5` | 169 (166) | 13.3% | `Q.INSECT+I+G4` | 97.7/98 | 99.9/99 | 99.2/100 | 98.4/93 | 98.5/99 | **94.3/90** | **76.1/70** | 0.2353 | Sister |
| `FAMSA` untrimmed | 414 (337) | 51.5% | `JTT+F+I+G4` | 100/100 | 94.1/98 | 98.8/99 | 86.0/84 | 98.8/97 | 80.0/78 | **NM** | 0.1588 | Split (`AlphaCoV` + `ToV/RVA/RVBG`) |
| `FAMSA` + `trimAl -auto1` | 194 (177) | 31.9% | `Q.INSECT+I+G4` | 99.9/100 | 97.0/100 | 99.4/100 | 86.3/91 | 97.9/98 | **91.9/92** | **93.3/92** | 0.3529 | Sister |
| `FAMSA` + `trimAl -gt 0.5` | 185 (182) | 14.2% | `JTT+F+I+G4` | 100/100 | 95.6/99 | 99.7/100 | 87.5/95 | 99.2/98 | **90.1/90** | **91.0/71** | 0.2412 | Sister |

**Biological takeaway:** Removing manual Geneious edits **never undermines the 5 independent host-capture lineages** (`Merbeco`, `RVA`, `RVB/G`, `ToV`, and `Embeco+AlphaCoV` remain robustly monophyletic across all MAFFT-L-INS-i and trimmed FAMSA regimes). Notably, in full-length and `-automated1` MAFFT-L-INS-i alignments (retaining coronavirus-specific N/C-terminal flanks), rodent `AlphaCoV` nests directly inside `Embeco` as sister to two vole embecoviruses — **Grimsö virus (`OM373090_-_Orf2`)** and **RtMruf-CoV-2 (`NC_046954_-_Orf2`)** (`94.5/61` and `95.8/65`), consistent with horizontal acquisition of ORF2/NS2 from a rodent embecovirus lineage, while underscoring why **scoring `Embeco+AlphaCoV` (`n=65`) alongside `Embeco` (`n=55`)** is mandatory (AM-06).

---

## 3. Formal IQ-TREE 3 AU / SH / KH Topology Tests (`-z ... -n 0 -zb 10000 -zw -au`)

Source CSVs: [viralpdes_173_au_tests.csv](03_topology_tests/viralpdes_173_au_tests.csv), [viralpdes_shrew_174_au_tests.csv](03_topology_tests/viralpdes_shrew_174_au_tests.csv), [allvp3_137_au_tests.csv](03_topology_tests/allvp3_137_au_tests.csv), [embeco_subclades_for_paraphyly_test.json](03_topology_tests/viralpdes_173/embeco_subclades_for_paraphyly_test.json).

*Mathematical note on unrooted 2-realm trees:* Because `ViralPDEs.fasta` (`n=173`) consists exhaustively of `110` Nidoviruses (`Embeco` 55 + `AlphaCoV` 10 + `Merbeco` 27 + `ToV` 18) and `63` Rotaviruses (`RVA` 35 + `RVBG` 28), constraining `(a)` Single Nidovirus PDE monophyly (`Nido_110`) and `(c)` Single Rotavirus PDE monophyly (`Rota_63`) enforce the **exact same unrooted bipartition** (`Nido_110 | Rota_63`). We therefore tested both this minimal split (`H1a`), the stronger Nidovirus vertical-descent RdRp backbone (`H1b`), Betacoronavirus monophyly with/without `AlphaCoV` (`H2a`/`H2b`), Rotavirus non-monophyly (`H3a`/`H3b`), `Embeco` monophyletic vs paraphyletic across its basal subclade split `E1 (n=32)` vs `E2 (n=23)` (`H4a`/`H4b`/`H4c`), AND explicitly tested Single Rotavirus origin directly on the **host rotavirus VP3 alignment (`AllVP3_2.fasta`)**.

### Table 3.1 — Part A: `ViralPDEs.fasta` (173 Taxa, `JTT+F+I+G4`) & Part C: `AllVP3_2.fasta` (137 Taxa, `Q.YEAST+F+I+R5`)

| Dataset | Hypothesis | logL | ΔlnL | bp-RELL | p-KH | p-SH | p-WKH | p-WSH | c-ELW | **p-AU** | Rejected (`α=0.05`)? |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `ViralPDEs` | `H0_Unconstrained_ML` | −18,595.638 | 0.255 | 0.120 | 0.494 | 0.944 | 0.494 | 0.947 | 0.119 | 0.605 | No |
| `ViralPDEs` | `H2b_Strict_BetaCoV_Embeco_Merbeco` (`E+M` excl. `A`) | −18,595.383 | **0.000** | 0.238 | 0.506 | 1.000 | 0.506 | 0.822 | 0.235 | 1.000 | No |
| `ViralPDEs` | `H1a_Single_Nido_or_Single_Rota` (`Nido_110 \| Rota_63`) | −18,596.301 | 0.918 | 0.041 | 0.477 | 0.967 | 0.427 | 0.964 | 0.047 | 0.512 | No |
| `ViralPDEs` | `H4a_Embeco_Monophyletic_Sister_AlphaCoV` | −18,596.332 | 0.948 | 0.167 | 0.477 | 0.864 | 0.464 | 0.863 | 0.164 | 0.521 | No |
| `ViralPDEs` | `H3a_Rota_NonMono_RVA_Merbeco` | −18,596.495 | 1.112 | 0.108 | 0.461 | 0.895 | 0.461 | 0.894 | 0.106 | 0.460 | No |
| `ViralPDEs` | `H2a_Single_BetaCoV_with_AlphaCoV` (`E+A+M`) | −18,596.814 | 1.431 | 0.141 | 0.430 | 0.820 | 0.430 | 0.803 | 0.143 | 0.435 | No |
| `ViralPDEs` | `H1b_Single_Nido_Vertical_RdRp_Backbone` | −18,599.217 | 3.834 | 0.030 | 0.409 | 0.851 | 0.266 | 0.759 | 0.032 | 0.292 | No |
| `ViralPDEs` | `H3b_Rota_NonMono_RVBG_ToV` | −18,600.243 | 4.860 | 0.110 | 0.401 | 0.718 | 0.329 | 0.690 | 0.110 | 0.369 | No |
| `ViralPDEs` | `H4b_Embeco_Paraphyletic_Alpha_with_E1` (`n=32`) | −18,604.959 | 9.576 | 0.026 | 0.303 | 0.567 | 0.165 | 0.519 | 0.026 | 0.189 | No |
| `ViralPDEs` | `H4c_Embeco_Paraphyletic_Alpha_with_E2` (`n=23`) | −18,606.200 | 10.816 | 0.018 | 0.285 | 0.519 | 0.139 | 0.441 | 0.018 | 0.138 | No |
| **`AllVP3_2`** | `VP3_H0_Unconstrained` (`RVA` 39 & `RVBG` 27 separated) | −37,017.142 | 0.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | No |
| **`AllVP3_2`** | **`VP3_H1_RVA_RVBG_Monophyletic` (Single Rota PDE)** | **−37,348.163** | **331.020** | **0.000** | **0.000** | **0.000** | **0.000** | **0.000** | **7.09e−93** | **3.2×10⁻⁶** | **YES** |

*Note:* On the flat deep-stem likelihood surface of `ViralPDEs`, constrained run `H2b` reached a local optimum `0.255` lnL higher than the stochastic unconstrained search `H0` (`−18,595.383` vs `−18,595.638`, `p_AU = 0.605`), underscoring the extreme flatness of inter-clade likelihood among the 5 deeply diverged viral PDE stems.

### Table 3.2 — Part B: `ViralPDEs_Shrew.fasta` (174 Taxa, `JTT+F+I+G4`) — `ShrewOrf4` (`KY370053`) Placement

| Hypothesis | logL | ΔlnL | bp-RELL | p-KH | p-SH | p-WKH | p-WSH | c-ELW | **p-AU** | Rejected (`α=0.05`)? |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `S0_Unconstrained_ML` (`Shrew+RVBG`, `65.6/62`, `bl=2.060`) | −19,253.165 | 0.000 | 0.292 | 0.502 | 1.000 | 0.502 | 0.898 | 0.275 | 1.000 | No |
| `S5_Shrew_with_RVBG` (`n=28+1`) | −19,253.312 | 0.147 | 0.263 | 0.498 | 0.862 | 0.498 | 0.868 | 0.251 | 0.641 | No |
| `S3_Shrew_with_Merbeco` (`n=27+1`) | −19,253.941 | 0.775 | 0.166 | 0.467 | 0.795 | 0.342 | 0.716 | 0.179 | 0.469 | No |
| `S6_Shrew_with_RVA` (`n=35+1`) | −19,254.428 | 1.263 | 0.109 | 0.277 | 0.837 | 0.277 | 0.708 | 0.125 | 0.396 | No |
| `S2_Shrew_with_EmbecoAlphaCoV` (`n=65+1`) | −19,259.368 | 6.203 | 0.077 | 0.155 | 0.447 | 0.155 | 0.380 | 0.075 | 0.227 | No |
| `S4_Shrew_with_ToV` (`n=18+1`) | −19,259.487 | 6.322 | 0.037 | 0.118 | 0.449 | 0.118 | 0.332 | 0.038 | 0.146 | No |
| `S1_Shrew_with_AlphaCoV` (`n=10+1`, rodent α-CoV) | −19,260.086 | 6.921 | 0.057 | 0.246 | 0.421 | 0.152 | 0.343 | 0.058 | 0.174 | No |

---

## 4. Rigorous 89-Taxon PDE-vs-RdRp Congruence Audit & Empirical RF Decomposition

Source CSVs/JSONs: [matched_89_nido_taxa.csv](metadata/matched_89_nido_taxa.csv), [claude_prefix_collision_audit.json](metadata/claude_prefix_collision_audit.json), [nidordrp_145_ictv_rooting_au_test.csv](04_pde_rdrp_congruence/nidordrp_145_ictv_rooting_au_test.csv), [pde_89_vs_rdrp_au_test.csv](04_pde_rdrp_congruence/pde_89_vs_rdrp_au_test.csv), [empirical_89taxon_rf_summary.csv](04_pde_rdrp_congruence/empirical_89taxon_rf_summary.csv), [empirical_89taxon_rf_distributions.csv](04_pde_rdrp_congruence/empirical_89taxon_rf_distributions.csv), [interclade_quartet_decomposition.csv](04_pde_rdrp_congruence/interclade_quartet_decomposition.csv), [intraclade_rf_decomposition.csv](04_pde_rdrp_congruence/intraclade_rf_decomposition.csv), [rf_decomposition_summary.json](04_pde_rdrp_congruence/rf_decomposition_summary.json).

### 4.1 Discovery of Claude's Silent Torovirus Prefix-Collision Bug (`89` True Matches vs `80`)
Programmatic matching by exact RefSeq/GenBank accession prefix (for accession-prefixed labels) and exact full taxon name (for named strains) recovers **89 unique, zero-collision shared nidovirus taxa** (`52 Embeco`, `18 ToV`, `11 Merbeco`, `8 AlphaCoV`). Auditing `claude_reanalysis/.../cophylo_congruence.py` (L15–22) revealed that `lbl.split('_')[0]` collapsed `BToV_Kagoshima` + `BToV_Yak` → `'BToV'` and all 9 porcine toroviruses (`PToV_Tasmania`, `PToV_Ger`, `PToV_15211`, `PToV_15215`, `PToV_Ibaraki`, `PToV_NPL2014`, `PToV_SH1`, `PToV_ZJU39`, `PToV_HB1`) → `'PToV'`, silently dropping **9 Torovirus taxa** AND creating a **chimeric mismatch** (`PToV_HB1` PDE paired with `PToV_Ger` RdRp).

### 4.2 `NidoRdRp` (145 Taxa) Outgroup-LBA Diagnostic & ICTV Rooting AU Test
Re-inferring `NidoRdRp.fasta` under BIC best-fit `Q.INSECT+R4` (`+1,461.6` lnL over `GTR20+FO`) strengthens undisputed **ICTV `Betacoronavirus` (`n=88`) monophyly** among the `127` Coronaviridae from deposited BS `72` to **`99.9/87` (`100.0%` [1,000/1,000] UFBoot2 trees)** and `Alphacoronavirus` (`n=30`) to **`100/99`**. However, under `+R4`, the hyper-divergent `Tobaniviridae` (`ToV`, `n=18`) outgroup branch elongates nearly 4× (`2.28 → 8.63` subs/site) and LBA-attaches inside `Betacoronavirus` onto the Nobeco/Hibeco stem (`75.7%` UFBoot2). A formal 145-taxon AU test confirms the ICTV `Betacoronavirus`-monophyletic root is statistically indistinguishable (`ΔlnL = 4.074`, `p_AU = 0.110`, `p_SH = 0.434`; deposited `GTR20+FO` topology `ΔlnL = 12.145`, `p_AU = 0.189`).

### 4.3 Formal 89-Taxon PDE vs. RdRp AU Test (`pde_89_shared.fasta`, 414 cols, `JTT+F+G4`)

| Topology | Description | logL | ΔlnL | p-KH | p-SH | c-ELW | **p-AU** | Rejected? |
|---|---|---:|---:|---:|---:|---:|---:|:---:|
| `T4_InterClade_BetaCoV_Split_Only` | Inter-clade host BetaCoV split `(E+M)\|(A+T)`, intra-clade FREE | −12,476.732 | 0.000 | 0.560 | 1.000 | 0.270 | 1.000 | No |
| `T1_PDE_89_Unconstrained_ML` | 89-taxon PDE subset ML (Merbeco `bl=3.03` LBA-invades Embeco) | −12,478.643 | 1.911 | 0.440 | 0.838 | 0.288 | 0.474 | No |
| `T5_InterClade_4Clade_RdRp_Backbone` | 4-clade RdRp backbone `((E,M),A,T)`, intra-clade FREE | −12,479.234 | 2.502 | 0.431 | 0.875 | 0.105 | 0.568 | No |
| `T3_InterClade_4Clade_HGT_Backbone` | 4-clade HGT backbone `((E,A),M,T)`, intra-clade FREE | −12,479.278 | 2.546 | 0.429 | 0.875 | 0.113 | 0.466 | No |
| `T2_PDE_Full173_Pruned89` | Full 173-taxon `ViralPDEs_mfp` pruned to 89 (HGT intact) | −12,485.837 | 9.105 | 0.348 | 0.727 | 0.225 | 0.370 | No |
| **`T7_Full_RdRp_New_IQT3_ICTV_Rooted`** | Full 89-taxon NEW `Q.INSECT+R4` RdRp (ICTV-rooted) | **−13,522.613** | **1,045.9** | **0.000** | **0.000** | **0.000** | **1.56×10⁻³⁶** | **YES** |
| **`T6_Full_RdRp_New_IQT3_MFP`** | Full 89-taxon NEW `Q.INSECT+R4` RdRp (unconstrained) | **−13,524.962** | **1,048.2** | **0.000** | **0.000** | **0.000** | **2.79×10⁻⁷²** | **YES** |
| **`T8_Full_RdRp_Deposited_GTR20FO`** | Full 89-taxon DEPOSITED `GTR20+FO` RdRp | **−13,550.267** | **1,073.5** | **0.000** | **0.000** | **0.000** | **7.48×10⁻⁵⁸** | **YES** |

### 4.4 Empirical UFBoot2 RF Distributions & Inter- vs. Intra-Clade Decomposition (Zero Synthetic Data)

- **89-taxon empirical normalized RF (`max_RF = 172`):**
  - `PDE173_internal_boot_noise` (`n=500` disjoint UFBoot2 pairs): **`0.2783 ± 0.0578`** (range `0.1279–0.4767`)
  - `RdRp_internal_boot_noise` (`n=500` disjoint UFBoot2 pairs): **`0.2906 ± 0.0555`** (range `0.1395–0.4535`)
  - `PDE173_boot_vs_RdRp_ICTV_ML` (`n=1,000`): **`0.6518 ± 0.0299`** (range `0.5349–0.7442`; ML-vs-ML = **`0.6163` [`106/172`]**)
  - `PDE173_boot_vs_RdRp_new_ML` (`n=1,000`): **`0.6480 ± 0.0291`** (ML-vs-ML = `0.6163` [`106/172`])
  - `PDE173_boot_vs_RdRp_orig_ML` (`n=1,000`): **`0.6177 ± 0.0281`** (ML-vs-ML = `0.5814` [`100/172`])
  - `PDE173_boot_vs_RdRp_boot` (`n=1,000` paired empirical trees incorporating uncertainty in **both** genes): **`0.6399 ± 0.0343`** (range `0.5116–0.7326`)
- **Inter-clade vs. Intra-clade RF decomposition:** Of the `106` raw ML RF splits separating full-173 PDE (`pruned to 89`) from `NidoRdRp` ICTV-rooted (`106/172 = 0.6163`), **`88` splits (`83.02%`)** occur strictly **within** the 4 clades and only `18` (`16.98%`) reflect the inter-clade backbone & clade-stem rooting:

| Clade | Taxa | Max RF | ML RF (`PDE173` vs `RdRp_ICTV`) | PDE Internal Noise (Mean ± SD) | RdRp Internal Noise (Mean ± SD) | Within-Clade `PDE_boot` vs `RdRp_boot` (Mean ± SD) | Biological Interpretation |
|---|---:|---:|---:|---:|---:|---:|---|
| `Embeco` | 52 | 98 | 64 (`0.6531`) | `0.2629 ± 0.0619` | `0.3263 ± 0.0711` | **`0.7188 ± 0.0376`** | Strong intra-subgenus ORF1ab–NS2 recombination |
| `ToV` | 18 | 30 | 12 (`0.4000`) | `0.3207 ± 0.1282` | `0.2391 ± 0.1292` | **`0.5021 ± 0.1355`** | Moderate intra-genus recombination / resolution noise |
| `Merbeco` | 11 | 16 | 2 (`0.1250`) | `0.1293 ± 0.0983` | `0.1155 ± 0.0974` | **`0.1620 ± 0.0906`** | **Congruent** — vertical ORF4b–ORF1ab co-inheritance |
| `AlphaCoV` | 8 | 10 | 10 (`1.0000`) | `0.3216 ± 0.2125` | `0.3412 ± 0.2275` | **`0.8974 ± 0.1342`** | Complete intra-clade ORF1ab–ORF2 incongruence |

- **Inter-clade 4-clade quartet support (`1,000` real UFBoot2 trees):** Full-context `ViralPDEs_173` (`pruned to 89`) strongly supports the HGT quartet `Q1: (Embeco+AlphaCoV) | (Merbeco+ToV)` (**`89.1%`** vs `6.9%` `Q2` and `0.4%` `Q3`), whereas dropping Rotaviruses (`PDE_89_subset`) triggers Merbeco LBA into Embeco (`Q1 = 17.5%`, `Q2 = 63.1%`, `Q3 = 13.8%`). Together with Section 4.3 (`ΔlnL = 1,045.9` full RdRp vs `2.50–2.55` inter-clade backbones), this demonstrates that Claude's raw 80-taxon ΔlnL (~1,050) and RF gap primarily measured **intra-subgenus coronavirus recombination** (`Embeco`, `AlphaCoV`, `ToV`) rather than isolating deep inter-clade HGT!

---

## 5. Publication-Grade Empirical Figures (300 DPI PNG + Vector SVG)

Every figure reads strictly from persisted CSV/JSON outputs in `results/ws1_phylogenetics/` (zero `random` / `np.random` imports anywhere in `scripts/ws1_05_make_figures.py`):

1. **[ws1_fig1_bipartition_support_heatmap.png](figures/ws1_fig1_bipartition_support_heatmap.png)** ([SVG](figures/ws1_fig1_bipartition_support_heatmap.svg)) — Complete 7-bipartition support matrix across all 11 reconstructions (5 Geneious + 6 de novo MAFFT-L-INS-i/FAMSA ± trimAl; cells display nearest-integer rounded `SH-aLRT/UFBoot2` or `b=100` supports matching exact 1-decimal values in Tables 1.2 & 2.1, alongside best-fit model and α-CoV vs Embeco sister/nested/split status).  
   - *Data lineage:* `01_reinferred_trees/viralpdes_7bipartitions_summary.csv`, `02_denovo_alignments/denovo_alignment_sensitivity_summary.csv`.
2. **[ws1_fig2_model_fit_and_au_tests.png](figures/ws1_fig2_model_fit_and_au_tests.png)** ([SVG](figures/ws1_fig2_model_fit_and_au_tests.svg)) — (A) ΔlnL model-fit gains across all 9 deposited alignments moving from IQ-TREE 1.6.11 to IQ-TREE 3.1.4 MFP; (B) Formal AU test penalties (`ΔlnL`, `p-AU`) across `ViralPDEs` (173 taxa) and host `AllVP3_2` (137 taxa, `ΔlnL = 331.0`, `p_AU < 0.0001`); (C) Formal AU tests of `ShrewOrf4` (`KY370053`) attachment to all 6 clades (`p_AU = 0.146–0.641`, none rejected).  
   - *Data lineage:* `01_reinferred_trees/iqtree3_vs_deposited_summary.csv`, `03_topology_tests/{viralpdes_173,viralpdes_shrew_174,allvp3_137}_au_tests.csv`.
3. **[ws1_fig3_pde_rdrp_congruence_empirical.png](figures/ws1_fig3_pde_rdrp_congruence_empirical.png)** ([SVG](figures/ws1_fig3_pde_rdrp_congruence_empirical.svg)) — 100% empirical replacement of Claude's fabricated Panel B: (A) Real UFBoot2 normalized RF distributions on 89 collision-free nidoviruses; (B) Inter-clade 4-clade quartet & LBA audit (`127-CoV RdRp BetaCoV = 100.0%`); (C) Within-clade RF decomposition (`83.0%` of raw ML RF is intra-clade); (D) Formal 89-taxon AU test separating pure inter-clade backbones (`ΔlnL = 1.9–9.1, NS`) from full RdRp topologies (`ΔlnL = 1,045.9–1,073.5, p_AU < 0.0001`).  
   - *Data lineage:* `04_pde_rdrp_congruence/{empirical_89taxon_rf_distributions,interclade_quartet_decomposition,intraclade_rf_decomposition,pde_89_vs_rdrp_au_test}.csv`, `04_pde_rdrp_congruence/rf_decomposition_summary.json`.

---

## 6. Machine-Verified Methods & Reproducibility

### 6.1 Compute Environment & Exact Tool Versions (`pnas2024_reanalysis`)
- **Phylogenetics & Alignment CLIs:** `IQ-TREE 3.1.4` (MacOS ARM 64-bit, built Sep 29 2026), `MAFFT v7.526` (2024/Apr/26), `FAMSA 2.4.1-45c9b2b` (2025-05-09), `trimAl v1.5.rev1` (build 2025-11-25).
- **Python Environment:** `Python 3.11.18`, `NumPy 2.4.6`, `Pandas 3.1.1`, `SciPy 1.17.1`, `Matplotlib 3.11.2`, `Biopython 1.88`, `DendroPy 5.1.3`.
- **Input Provenance (read-only):** All 10 alignments, 9 `.treefile` trees, and 9 IQ-TREE 1.6.11 `.log` files from `original_data/phylogenetics/` (FigShare project 164854); prior audit comparison read-only from `claude_reanalysis/PNAS_2024_reanalysis/rerun/scripts/cophylo_congruence.py`.

### 6.2 Verbatim Command Templates, Seeds & Verification Safeguards
All stochastic IQ-TREE 3 runs used fixed random seed `--seed 2024` and `-redo`:
1. **Step 1 — All 9 deposited alignments (`scripts/ws1_01_reinfer_deposited_trees.py`):**
   - `iqtree3 -s original_data/phylogenetics/<dataset>.fasta -st AA -m MFP -B 1000 -alrt 1000 -bnni -wbtl -T 4 --seed 2024 -pre <out_prefix> -redo`
   - Profile mixture PMSF (`ViralPDEs.fasta`): `iqtree3 -s original_data/phylogenetics/ViralPDEs.fasta -st AA -m LG+C20+F+G -ft results/ws1_phylogenetics/01_reinferred_trees/ViralPDEs/ViralPDEs_mfp.treefile -B 1000 -alrt 1000 -bnni -wbtl -T 4 --seed 2024 -pre results/ws1_phylogenetics/01_reinferred_trees/ViralPDEs_LGC20FG/ViralPDEs_LGC20FG_pmsf -redo`
2. **Step 2 — De novo alignment sensitivity (`scripts/ws1_02_denovo_alignment_sensitivity.py`):**
   - `mafft --localpair --maxiterate 1000 --thread 4 ViralPDEs_unaligned_raw.fasta > ViralPDEs_mafft_linsi.fasta`
   - `famsa -t 4 ViralPDEs_unaligned_raw.fasta ViralPDEs_famsa.fasta`
   - `trimal -in <msa> -out <out> -automated1` and `trimal -in <msa> -out <out> -gt 0.5`
   - `iqtree3 -s <msa> -st AA -m MFP -B 1000 -alrt 1000 -bnni -T 4 --seed 2024 -pre <out_prefix> -redo`
3. **Step 3 — Constrained ML & AU/SH/KH tests (`scripts/ws1_03_topology_tests.py`, parallel helper `scripts/ws1_03b_parallel_bc.py`):**
   - Constrained ML: `iqtree3 -s <fasta> -st AA -m <best_model> -g <constraint.nwk> -T <4|2> --seed 2024 -pre <prefix> -redo` (every output `.treefile` programmatically verified via exact split matching in `ws1_phylo_utils.py` before entering `-z`).
   - AU test: `iqtree3 -s <fasta> -st AA -m <best_model> -z <all_candidate_trees.nwk> -n 0 -zb 10000 -zw -au -T 4 --seed 2024 -pre <au_prefix> -redo`
4. **Step 4 — 89-taxon congruence & 145-taxon `NidoRdRp` ICTV-rooting (`scripts/ws1_04_pde_rdrp_congruence.py`):**
   - `NidoRdRp` ICTV constrained ML & AU test under `Q.INSECT+R4` (`-g`, `-z ... -n 0 -zb 10000 -zw -au -T 4 --seed 2024`).
   - 89-taxon PDE ML (`-m MFP -B 1000 -alrt 1000 -bnni -wbtl -T 4 --seed 2024`), 3 inter-clade constrained searches under `JTT+F+G4`, and 8-tree AU test (`-z ... -n 0 -zb 10000 -zw -au`).
   - Empirical RF distributions computed via canonical split-bitmask symmetric difference (`assert` cross-checked against `dendropy.calculate.treecompare.symmetric_difference`, with leaf-count assertions on every tree across all 1,000 UFBoot2 replicates; `unquoted_underscores=True` on all pruned Newicks).
5. **Step 5 — Empirical figures & orchestrator (`scripts/ws1_05_make_figures.py`, `scripts/ws1_00_inspect_and_verify.py`, `scripts/ws1_phylo_utils.py`, `scripts/ws1_run_all.py`):**
   - Zero `random` / `np.random` usage anywhere in plotting or RF calculation (all internal UFBoot2 pairs deterministically indexed as `i` vs `i+500` for `i = 0..499` across the 1,000 persisted IQ-TREE 3 UFBoot2 trees).
   - Unmodified split support lookup in `ws1_phylo_utils.py` guarantees zero DendroPy `reroot_at_edge` node-label shifts.
