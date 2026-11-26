# Rotavirus B/G PDE Loss-of-Function: Evolutionary, Phylogenetic, Codon-Selection & 2026 GenBank Deep Dive (Workstream 3B — Evolution Half)

**Companion to:** [Workstream 3B Structural Deep Dive](../structure/RVBG_STRUCTURE_DEEP_DIVE.md) (`@struct`)  
**Target study:** Goldstein SA & Elde NC (2024), *"Recurrent viral capture of cellular phosphodiesterases that antagonize OAS-RNase L"*, *PNAS* **121(5):e2312691121**  
**Primary scripts:** [`ws3b_asr_01_deposited_branch_walk.py`](../../../scripts/ws3b_asr_01_deposited_branch_walk.py), [`ws3b_asr_02_ncbi_rvg_expansion.py`](../../../scripts/ws3b_asr_02_ncbi_rvg_expansion.py), [`ws3b_asr_03_codon_selection.py`](../../../scripts/ws3b_asr_03_codon_selection.py), [`ws3b_asr_03b_saturation_and_aa_rate_audit.py`](../../../scripts/ws3b_asr_03b_saturation_and_aa_rate_audit.py), [`ws3b_asr_04_make_figures.py`](../../../scripts/ws3b_asr_04_make_figures.py)

---

## Executive Summary

Revisiting the functional divergence between active mammalian Rotavirus B (`RVBactive`, `GU391303`) and catalytically inactive avian Rotavirus G (`RVGinactive`, `NC_021589`; Ogden et al., 2015, *J Virol*, PMID `25878106`) through branch-by-branch ancestral reconstruction, a live 2026 NCBI GenBank expansion of all Rotavirus G VP3 sequences, codon-level ancestral reconstruction, a formal `dN/dS` validity and synonymous-saturation audit, saturation-resistant intra-segment amino-acid rate ratios, and a live avian `RNASEL`/`OASL`/`RIG-I` RefSeq audit yields **five major findings**:

1. **Major Host-Provenance & Ancestral-Sequence Corrections to PNAS 2024:**
   - The basal intact `HMS` RVG isolate (`MH453852`) is **not** a chicken virus — live GenBank records confirm it is a **Red-necked Avocet** (*Recurvirostra novaehollandiae*, order **Charadriiformes**, shorebird, Australia 2013).
   - The `HMR` sister clade (`KC876012`, `MF768266`, plus new 2023 isolates `OR800298`, `PP849433`) is a **Pigeon** (*Columba livia*, order **Columbiformes**) lineage, **not** chicken — with one newly discovered 2023 domestic **Goose** spillover (`PQ465875`, Sichuan, China) nested inside the pigeon clade (SH-aLRT/UFBoot = `86.8/82`).
   - Although PNAS 2024 prose (p. 9) states that `AncChicken RVG` encodes `T90`, the deposited FastML node `N4` ([`AncRVG_chicken.fasta`](../../../original_data/structural_models/AncRVG_chicken.fasta)) actually encodes **`S90` (`HMS`)** together with the derived **`93-EDGDDK-98`** loop, **`S15`**, and **`S82`** (independently confirmed in [Workstream 3B Structural Deep Dive](../structure/RVBG_STRUCTURE_DEEP_DIVE.md)).
   - The 1-aa length difference at alignment column 95 is a **deletion in the Anseriform Duck clade** (`MT894415`, `MW388695`, `PP558644`: `DD-DIP/DMP/DVP`), **not** an insertion in terrestrial RVGs; all 19 RVB, Black-headed Gull (`PP239051`), Red-necked Avocet (`MH453852`), and all 10 terrestrial `HMR`/`HMN` RVGs retain 6 residues across columns `93–98`.

2. **Live 2026 GenBank Expansion More Than Doubles RVG VP3 Sampling (`n = 8 → 18` records; `17` unique VP3 proteins) and Reveals a Charadriiform Stepping-Stone Ladder:**
   - Ten newly harvested GenBank RVG VP3 records (`7` complete unique isolates, `1` RefSeq parent `JQ920005` of `NC_021589`, plus `2` partial/unverified sequences) root cleanly on the **660-aa VP3 capping-enzyme backbone** (`Q.YEAST+I+G4`, RVG monophyletic `100/100`).
   - A newly published 2025 *PLoS One* **Black-headed Gull** isolate (`PP239051`, Hungary, Charadriiformes, PMID `40127066`) bridges Anseriform wild ducks (`HMTI`, 5-aa loop) and `Avocet (MH453852) + Terrestrial RVG` (`100/100`), retaining **intact `HMTI` (`ACT`)** and an ancestral **6-aa loop (`EGVKPI`)**.
   - Across the rooted VP3-backbone phylogeny, position 90 follows an exact single-nucleotide codon ladder: **Duck/Gull `ACN` (`ACG`/`ACA`/`ACT`, Thr) → Avocet `AGT` (Ser, still canonical `HxS/T`) → Pigeon/Goose `AGA` (Arg, 1 nt `T→A`) and Galliform `AAT`/`AAC` (Asn, 1 nt `G→A`)**.
   - Two partial/unverified records require explicit curation: `MK204403` (2017 Grey Teal duck, Australia) has a **46-nt out-of-frame `N` scaffold gap** inside PDE (assembly artifact, not biological truncation), and `PQ572708` (2023 Antarctic Kelp gull, `UNVERIFIED`, 397-aa partial ORF) is a deeply divergent RVG-like sequence (`40.4%` PDE identity to Pigeon RVG) with a distinct second-motif change (`HMKT`, `AAA`).

3. **Codon-Level ASR Solves the Ogden et al. (2015) `N90T` Paradox — Six Cleft/Clamp Mutations Fixed *Before* Parallel `S90` Loss:**
   - Under protein-only models (`LG+G4`, `JTT+G4`), `N ↔ R` appears as a 1-step jump, placing `S90N` (`PP = 0.63`) on the `Anc(Avocet+Terr) [N4] → Anc(HMR+HMN) [N5]` stem. Under the true genetic code (`MGK+F3X4`), however, `AAT (N) ↔ AGA (R)` requires two nucleotide substitutions, whereas **`AGT (S)` is 1 nt from both**.
   - Codon-level ML ASR (`MGK+F3X4`, summed across all 61 sense codons in `iqtree3_codon/full34_pde_codon_asr.state` site `103`) reconstructs **intact Serine (`AGT 0.750 + AGC 0.117`, total `PP_Ser = 0.867`)** at `Anc(HMR+HMN)` (`Node13` = deposited `N5`), vs **`PP_Asn = 0.103`** (`AAT 0.089 + AAC 0.014`) and **`PP_Arg = 0.020`** (`AGA 0.016 + AGG 0.005`).
   - Thus, **Stepwise Four-Phase Remodeling** proceeded as:
     - **Phase 1 (Shorebird stem `Anc(Gull+Avoc+Ter) → N4`, while `HMS` was still intact):** Fixed `N15S` (`PP=1.00`), `H82S` (`1.00`), `D93E` (`0.99`), `M97D` (`0.96`), `P98K` (`1.00`, creating `93-EDGDDK-98`), and `T90S` (`ACT → AGT`, `PP_S = 0.903`) — producing **95% of the 3D loop displacement and catalytic pincer widening (`6.2 → 8.10 Å`)** quantified by `@struct`.
     - **Phase 2 (Terrestrial host-jump stem `N4 → N5`, *still* `AGT` Ser, `PP_S = 0.867`):** Fixed **six** active-site/cleft/clamp mutations (`T23E`, `D35S`, `N51K`, `K54N`, `T56V`, `R105E`, all `PP = 0.98–1.00`) during a **`3.55×` saturation-free ML AA acceleration burst (`bl_PDE / bl_VP3`)** — collapsing the `R105–D35` clamp and installing `N54` before `S90` mutated.
     - **Phase 3 (Parallel 1-nt escapes from `AGT` on the two daughter terrestrial stems):** Pigeon/Goose stem (`N5 → Node14`) fixed **`S90R` (`AGT → AGA`, `PP_R = 0.999`, `3.49×` AA burst)** while keeping `P78`/`M53`; Galliform stem (`N5 → Node18`) fixed **`S90N` (`AGT → AAT`, `PP_N = 0.995`)**, `P78A` (`1.00`), `M53L` (`1.00`), and `N3H` (`0.99`).
     - **Phase 4 (`NC_021589` terminal tip only):** `H3Y` (`D3Y`, breaking `D3–R115`) and `S35F` (`D35F`) are private to `NC_021589` and absent from all other Chicken, Turkey, and Pigeon isolates.
   - This directly explains why reverting `N90T` alone in `NC_021589` failed to rescue activity in Ogden et al. (2015): **catalytic `S90` loss occurred *last***, after Phase 1 loop/pincer widening and Phase 2 cleft/clamp disruption had already occurred.

4. **`dN/dS` Validity & Saturation Audit + Saturation-Resistant AA Rates Reject Neutral Pseudogene Drift:**
   - **Critical methodological diagnostic:** Deep/between-clade comparisons (`Waterbird/Duck/Avocet RVG`, `RVB_all`, `RVB_Porcine`, and all inter-clade pairs) are **heavily synonymously saturated** (`67–100%` of pairs have `dS > 1.5` or JC-undefined `pS ≥ 0.75`, with 3rd-position `Ts/Tv` collapsing from `7.6–20.0` down to `0.68–1.63`). Raw ML `ω` on saturated deep wild-bird clades (`ω_VP3 = 0.031`, `ω_PDE = 0.049`) is artificially depressed and **must not** be compared directly to shallow unsaturated clades.
   - **Within strictly valid unsaturated clades (`0.05 < dS < 1.0`, `Ts/Tv_3rd = 7.6–20.0`):** Galliform `HMN` (`PDE dS_med = 0.692`, `0% > 1.0`, `ω_PDE = 0.0968 [0.0592, 0.1535]`, `p_neut = 1.52 × 10⁻²⁵`) and borderline Pigeon/Goose `HMR` (`PDE dS_med = 0.866`, `0% > 1.5`, `Ts/Tv_3rd = 10.0`, `ω_PDE = 0.1035 [0.0660, 0.1585]`, `p_neut = 1.82 × 10⁻²⁷`) show **strong purifying selection (`>90%` of nonsynonymous changes purged)** — statistically indistinguishable from or tighter than unsaturated intact mammalian RVB controls (`RVB_Human ω_PDE = 0.1630`, `RVB_BovCapEq ω_PDE = 0.1078`; joint LRT `p = 0.19–0.61`).
   - **Saturation-resistant primary metric (`d_AA_ML(PDE) / d_AA_ML(VP3_backbone)`):** Confirms an **episodic `3.55×` (Phase 2) and `3.49×` (Phase 3a) AA burst** (`Avocet ↔ HMR+HMN = 2.01× [1.80, 2.22]`), followed by **tight post-inactivation stasis** within `HMR` (`1.30×`) and `HMN` (`1.45×`) — lower than intact `RVB_all` (`1.57×`), `RVB_Human` (`1.98×`), and intact `Duck HMT` (`3.27×`).
   - Across 20 years (2003–2023) and 4 continents, **0/10** terrestrial `HMR`/`HMN` isolates contain truncations, frameshifts, or premature stops, and conserved-RVB-site erosion (**`10–12/46 (21.7–26.1%)`**, incl. Goose `PQ465875` `10/46`) matches intact Duck (`10–11/46`) and Avocet (`12/46`) RVGs — strongly favoring **structural VP3-folding/packaging constraint and/or non-catalytic neofunctionalization (e.g., 2-5A binding or partner interaction)** over neutral pseudogene decay.

5. **Avian Innate Immunity Audit Falsifies Simple Galliform `RIG-I` or `RNASEL` Loss:**
   - Live NCBI RefSeq verification confirms that **Chicken, Turkey, Mallard Duck, and Rock Pigeon** all encode full-length **`RNASEL`** (`686–718 aa`) with 100% conserved KEN/HEPN catalytic residues (`R667`/`N668`/`H672`) AND a single Carinatae **`OASL`** gene (`484–518 aa`) retaining the active Mg²⁺-binding catalytic triad (`D75–D77–D148` + `K213`, verified enzymatically active 2-5A synthetase in chicken and duck; PMIDs `27849431`, `29715528`, `29973937`).
   - **Pigeon retains intact `RIG-I` (`DDX58`, GeneID `102098789`)**, directly falsifying galliform-specific `RIG-I` loss as the driver of ancestral `HMR+HMN` PDE remodeling. Intriguingly, in the RNase L ankyrin 2-5A-binding pocket (`Y312` in human PDB `4O1O`), **Mallard Duck preserves `Y312` whereas Chicken, Turkey, and Pigeon all encode `R312`** — a testable host-interface hypothesis warranting future functional study.

---

## 1. Branch-by-Branch Mutational Walk Across Deposited RVB & RVG Lineages

Comparing our viral-only midpoint-rooted **IQ-TREE 3.1.4 (`LG+G4`)** tree and ASR (from [Workstream 2](../../ws2_asr_divergence/WS2_SUMMARY.md)) against the deposited **FastML (`JTT+G`)** tree and marginal posterior tables ([`RVBG_outFile_prob_marginal.txt`](../../../original_data/ancestral_reconstructions/RVBG_outFile_prob_marginal.txt)) reveals **100% node-for-node topological correspondence** across all 14 key clades of the 28-taxon dataset (`20 RVB | 8 RVG`; complete edge log in [`deposited_branch_walk_all_subs.csv`](deposited_branch_walk_all_subs.csv), 19-site timeline in [`deposited_key_sites_timeline.csv`](deposited_key_sites_timeline.csv), summary in [`deposited_branch_walk_summary.json`](deposited_branch_walk_summary.json)).

### Table 1. Four-Phase Mutational Cascade Along the Deposited RVG Phylogeny (IQ-TREE 3 `LG+G4` & FastML `JTT+G`)

| Phase / Directed Branch | FastML Node | IQ-TREE Node | Total Subs (IQ3 / FML) | Strict IQ3 Cleft Subs (≤10 Å) | Key Active-Site, Loop & Clamp Substitutions (`IQ3 PP` / `FML PP`) | Structural & Functional Consequence (Integrated w/ `@struct`) |
|---|---|---|---:|---:|---|---|
| **Phase 0:** `AncRVBG → AncRVG` | `N1 → N2` | `Node20 → Node21` | `8 / 12` | `4` | `K14I` (`0.17/0.39`), `I97M` (`0.18`), `K109Y` (`0.89/0.94`) | Catalytic `HITL`/`HMTI`, `N15`, `H82`, `P78`, `P98`, `R105`, `6-aa` loop all remain intact |
| **Waterbird arm:** `AncRVG → Anc(Duck)` | `N2 → N3` | `Node21 → Node27` | `28 / 34` | `15` | **`G95-` (1-aa duck loop deletion!)**, `G51A`, `A56R`, `R115A` | Retains intact `HMTI`, `N15`, `T23`, `K54`, `P78`, `H82`, `P98`, `R105`; moderate loop shift (`2.05 Å`) |
| **Phase 1:** `AncRVG → Anc(Avocet+Terr)` | `N2 → N4` | `Node21 → Node22` | **`36 / 28`** | **`21`** | **`N15S` (`1.00/0.98`), `H82S` (`1.00/0.98`), `D93E` (`0.99/0.98`), `M97D` (`0.96/0.99`), `P98K` (`1.00/0.99`), `G51N` (`0.60/0.62`), `T90S` (`0.75/0.69`)** | **Shorebird ancestor (`HMS` STILL INTACT!)**: drives **95% of `93–98` loop shift (`3.23 Å` at col 94)** and pincer widening (`6.2 → 8.10 Å`); all clamps (`D3–R115`, `R105–D35`, `K14–E93`) still intact |
| **Shorebird tip:** `Anc(Avocet+Terr) → MH453852` | `N4 → tip` | `Node22 → tip` | `8 / 12` | `5` | `E47P`, `K49F`, `M53R`, `I86V` | Red-necked Avocet (*Recurvirostra novaehollandiae*); retains `HMSV` (`AGT`), `T23`, `D35`, `K54`, `P78`, `R105` |
| **Phase 2:** `Anc(Avocet+Terr) → Anc(HMR+HMN)` | `N4 → N5` | `Node22 → Node23` | **`17 / 12`** | **`7`** | **`T23E` (`0.99/0.98`), `D35S` (`0.99/0.99`), `N51K` (`0.99/1.00`), `K54N` (`0.99/1.00`), `T56V` (`0.98/0.93`), `R105E` (`0.99/1.00`)**; *(AA ASR `S90N` `0.63/0.56`; **Codon ASR retains `S90` `AGT` `0.867`!**)* | **Terrestrial host jump**: collapses `R105–D35` salt bridge, installs `N54` (backbone O traps `N90.OD1` at `3.30 Å`), remodels cleft rim/floor **before parallel `S90` escape** |
| **Phase 3a:** `Anc(HMR+HMN) → Anc(Pigeon HMR)` | `N5 → N8` | `Node23 → Node26` | `9 / 8` | `3` | **`S90R` (`AGA`, `PP_R = 0.999`)**, `K112R` | Pigeon (`Columbiformes`) + 2023 Goose spillover; retains `P78` (`1.00`) and `M53` (`0.97`) |
| **Phase 3b:** `Anc(HMR+HMN) → Anc(Galliform HMN)` | `N5 → N6` | `Node23 → Node24` | `7 / 6` | `1` | **`S90N` (`AAT`, `PP_N = 0.995`)**, **`P78A` (`1.00/1.00`)**, **`M53L` (`1.00/1.00`)**, `N3H` (`0.99/1.00`) | Galliform (`Chicken + Turkey`) stem; `M53L` relieves steric clash behind col 90 (`@struct`) |
| **Phase 4:** `Anc(HMN_core) → NC_021589` | `N7 → tip` | `Node25 → tip` | `3 / 4` | `0` | **`H3Y` (`D3Y`)**, **`S35F` (`D35F`)** | **Private to `RVGinactive` (`NC_021589`)**: breaks `D3–R115` clamp (`2.64 → 7.40 Å`) & exposes `F35` SASA (`59.8 → 154.4 Å²`); absent from `KJ752086`, `PP228908`, `KY689678`, `MF120216` |

![Four-phase RVG mutational cascade and 19-site structural-role trajectory](figures/fig_ws3b_1_rvbg_mutational_walk.png)
*Figure 1 (`figures/fig_ws3b_1_rvbg_mutational_walk.{png,svg}`): (A) Branch-by-branch total vs strict IQ-TREE 3 active-site cleft (`≤10 Å`) amino-acid substitutions across the deposited RVG tree. (B) 19-site structural-role matrix across 11 ancestral and extant states, showing Phase 1 pre-inactivation loop/cleft remodeling at shorebird node `N4` (`HMS`), Phase 2 six-hit cleft/clamp collapse at `N5` (while codon ASR still supports `S90`, `PP = 0.87`), Phase 3 parallel `S90R`/`S90N` escapes, and Phase 4 private `NC_021589` clamp decay. Note: `Duck HMT (N3)` col 95 shows `-(0.23)` because IQ-TREE 3 treats gaps as missing data (`0.23` = top amino-acid posterior probability), whereas FastML indel reconstruction assigns `PP_gap = 1.00`.*

---

## 2. Live 2026 NCBI GenBank Expansion of All Rotavirus G VP3 Sequences

Comprehensive querying of NCBI `nuccore` on **2026-11-21** (explicitly capturing both `segment 3` and `segment 4` annotations — since `NC_021589`/`JQ920005`/`PP228908` annotate VP3 as segment 4 — plus unclassified avian `Rotavirus sp.`, screened via 4-mer VP3 homology against deposited RVG/RVB with zero missed hits: max rejected `rvg_4mer = 0.056` [RVA `AB009631`] vs inclusion cutoff `0.12`) yielded **18 verified Rotavirus G VP3 records** (8 deposited in PNAS 2024 + **10 newly harvested**; **17 unique VP3 protein representatives** after deduplicating RefSeq `NC_021589` = `JQ920005`) alongside 20 deposited RVB records (19 unique after deduplicating `NC_021551` = `GU391303`). Full metadata, exact `/codon_start`-verified CDS translations (`38/38` records `cds_matches_translation = True`, `0` internal stops), and motifs are tabulated in [`ncbi_rvg_vp3_master_catalog.csv`](ncbi_rvg_vp3_master_catalog.csv) and [`expanded_phylogeny_summary.json`](expanded_phylogeny_summary.json).

### Table 2. Complete 2026 NCBI GenBank Catalog of Rotavirus G VP3 Sequences (`n = 18` Records; `17` Unique Proteins)

| Accession | Status | Host (Avian Order) | Country (Year) | VP3 / PDE (aa) | Motif 1 | Motif 2 | Col 90 Codon | Loop `93–98` | Key Sites (`15/23/51/54/78/82/105`) | Notes |
|---|---|---|---|---:|---|---|---|---|---|---|
| `MT894415` | Deposited | Pacific Black Duck (*Anas superciliosa*, Anserif.) | Australia (2018) | 747 / 114 | `HITI` | **`HMTI`** | `ACG` | `DD-DIP` | `N/T/A/K/P/H/R` | Intact; 1-aa duck col 95 deletion |
| `MW388695` | Deposited | Mallard Duck (*Anas platyrhynchos*, Anserif.) | Australia (2019) | 748 / 114 | `HITI` | **`HMTI`** | `ACG` | `DD-DMP` | `N/T/A/K/P/H/R` | Intact; 1-aa duck col 95 deletion |
| **`PP558644`** | **New (2024)** | Mallard Duck (*Anas platyrhynchos*, Anserif.) | USA (2021) | 751 / 114 | `HITI` | **`HMTI`** | `ACA` | `DD-DVP` | `N/T/A/R/P/H/K` | Confirms 3/3 wild ducks share `HMTI` + col 95 deletion |
| **`MK204403`** | **New (2019)** | Grey Teal Duck (*Anas gracilis*, Anserif.) | Australia (2017) | 733 / 85* | `HITI` | `----`* | — | `------` | `N/T/X/X/-/-/E` | **46-nt out-of-frame `N` scaffold gap** inside PDE (assembly artifact, excluded from trees) |
| **`PP239051`** | **New (2025)** | Black-headed Gull (*Chroicocephalus ridibundus*, Charadriif.) | Hungary (2014) | 763 / 115 | `HITL` | **`HMTI`** | **`ACT`** | **`EGVKPI`** | `G/N/G/P/G/S/K` | **Key stepping stone (PMID `40127066`)**: intact `HMTI`, 6-aa loop, bridges Ducks → Avocet+Terr |
| `MH453852` | Deposited | Red-necked Avocet (*Recurvirostra novaehollandiae*, Charadriif.) | Australia (2013) | 768 / 116 | `HITL` | **`HMSV`** | **`AGT`** | **`EDGDDK`** | `S/T/N/K/P/S/R` | **Host corrected (not chicken!)**: Phase 1 remodeled loop + intact `HMS`; 25-aa in-frame N-gap in VP3 backbone (`0` X in PDE) |
| **`PQ572708`** | **New (2024)** | Kelp Gull (*Larus dominicanus*, Charadriif.) | Antarctica (2023) | 397* / 116 | `HITI` | **`HMKT`** | **`AAA`** | `GKPLIK` | `R/T/G/E/G/S/C` | **`UNVERIFIED`** contig (partial 397-aa ORF); deeply divergent RVG-like (`40.4%` PDE id), independent motif #2 disruption |
| `KC876012` | Deposited | Pigeon (*Columba livia*, Columbif.) | Hong Kong (2011) | 768 / 116 | `HITL` | **`HMRV`** | `AGA` | `EDGDDK` | `S/G/K/N/P/S/E` | Host corrected (not chicken!) |
| `MF768266` | Deposited | Pigeon (*Columba livia*, Columbif.) | China (2014) | 768 / 116 | `HITL` | **`HMRV`** | `AGA` | `EDGDDK` | `S/E/K/N/P/S/E` | Host corrected (not chicken!) |
| **`OR800298`** | **New (2023)** | Pigeon (*Columba livia*, Columbif.) | Thailand (2023) | 767 / 116 | `HITL` | **`HMRV`** | `AGA` | `EDGDDK` | `S/G/K/N/P/S/E` | Extends Pigeon `HMR` clade to 2023 SE Asia |
| **`PP849433`** | **New (2024)** | Pigeon (*Columba livia*, Columbif.) | Poland (2023) | 768 / 116 | `HITL` | **`HMRV`** | `AGA` | `DDGDDK` | `S/E/K/N/P/S/E` | Extends Pigeon `HMR` clade to 2023 Europe |
| **`PQ465875`** | **New (2024)** | Domestic Goose (Anseriformes — **spillover!**) | China (2023) | 764 / 116 | `HITL` | **`HMRV`** | `AGA` | `EDGDDK` | `S/E/G/N/P/S/E` | Nests inside Pigeon `HMR` (`86.8/82` w/ `MF768266`): **pigeon→domestic goose spillover** |
| `NC_021589` | Deposited | Chicken (*Gallus gallus*, Gallif.) | Germany (2003) | 768 / 116 | `HITL` | **`HMNV`** | `AAT` | `EDGDDK` | `S/E/K/N/A/S/E` | **`RVGinactive`** (Ogden et al. 2015); identical to GenBank parent `JQ920005`; private `D3Y`, `D35F` |
| `JQ920005` | New (parent) | Chicken (*Gallus gallus*, Gallif.) | Germany (2003) | 768 / 116 | `HITL` | **`HMNV`** | `AAT` | `EDGDDK` | `S/E/K/N/A/S/E` | GenBank parent of RefSeq `NC_021589` (deduplicated) |
| `KJ752086` | Deposited | Chicken (*Gallus gallus*, Gallif.) | South Africa (2011) | 768 / 116 | `HITL` | **`HMNV`** | `AAT` | `EDGDDK` | `S/E/E/N/A/S/E` | Retains `H3`, `S35` |
| **`PP228908`** | **New (2024)** | Chicken (*Gallus gallus*, Gallif.) | South Africa (2022) | 768 / 116 | `HITL` | **`HMNV`** | **`AAC`** | `EDGDDK` | `S/E/R/S/A/S/E` | **Synonymous `AAT→AAC` at col 90** (`N90` maintained under purifying selection!) |
| `KY689678` | Deposited | Turkey (*Meleagris gallopavo*, Gallif.) | USA (2016) | 768 / 116 | `HITL` | **`HMNV`** | `AAT` | `EDGDDK` | `S/E/K/N/A/S/E` | Retains `H3`, `S35` |
| **`MF120216`** | **New (2018)** | Turkey (*Meleagris gallopavo*, Gallif.) | USA (2016) | 768 / 116 | `HITL` | **`HMNV`** | `AAT` | `EDGDDK` | `S/E/K/N/A/S/E` | Second USA turkey isolate (differs in VP3 backbone) |

![Expanded 2026 GenBank RVG VP3-backbone phylogeny and row-aligned trait/codon strip](figures/fig_ws3b_2_expanded_rvg_phylogeny.png)
*Figure 2 (`figures/fig_ws3b_2_expanded_rvg_phylogeny.{png,svg}`): (A) RVB-rooted IQ-TREE 3.1.4 (`Q.YEAST+I+G4`) VP3 capping-enzyme backbone phylogeny of all 15 unique complete Rotavirus G isolates (`SH-aLRT/UFBoot` support values shown). (B) Row-aligned host order, motifs, exact position-90 codon ladder (`ACG/ACA/ACT → AGT → AGA / AAT / AAC`), `93–98` loop, and active-site/clamp traits.*

---

## 3. Codon-Level ASR Solves the `T90N` Mechanism — Parallel 1-nt Escapes From `AGT` (`S90`)

Fitting **IQ-TREE 3.1.4 `-st CODON -m MGK+F3X4 -asr`** across the 34-taxon matched VP3-backbone topology (660 VP3 codons + 129 PDE codons, 100% verified translation match; [`codon_pos90_and_motif_codons.csv`](codon_pos90_and_motif_codons.csv), [`codon_asr_pos90_and_branch_dnds.csv`](codon_asr_pos90_and_branch_dnds.csv), [`codon_selection_summary.json`](codon_selection_summary.json)) resolves the exact mutational pathway at catalytic residue 90:

| Ancestral Node (34-Taxon Tree) | IQ-TREE Node | Deposited FastML Equiv. | Top Codon (AA) | Codon PP | Summed AA Posterior Probability at Col 90 | Interpretation |
|---|---|---|---|---:|---|---|
| `AncRVB` (19 mammalian) | `Node9` | `N9` | `ACA` (`T`) | `0.407` | **`T = 0.993`** (`ACA/ACT/ACG/ACC`) | Ancestral mammalian intact `HMT` |
| `AncRVG` (15 avian) | `Node10` | `N2` | `ACT` (`T`) | `0.342` | **`T = 0.988`** (`ACT/ACA/ACC/ACG`) | Ancestral avian intact `HMT` |
| `Anc(Duck HMT)` | `Node22` | `N3` | `ACA` (`T`) | `0.482` | **`T = 0.999`** (`ACA 0.48 + ACG 0.45`) | Wild Anseriform `HMT` + col 95 deletion |
| `Anc(Gull+Avocet+Terr)` | `Node11` | — | `ACT` (`T`) | `0.499` | **`T = 0.924`** (`ACT 0.50 + ACC 0.23`) | Black-headed gull (`PP239051`) retains `ACT` (`HMT`) |
| **`Anc(Avocet+Terr)`** | `Node12` | **`N4`** | **`AGT` (`S`)** | `0.725` | **`S = 0.903`** (`AGT 0.725 + AGC 0.178`) | **Phase 1**: `ACT → AGT` (`T90S`) + `EDGDDK` loop in shorebird ancestor |
| **`Anc(HMR+HMN)`** | `Node13` | **`N5`** | **`AGT` (`S`)** | **`0.750`** | **`S = 0.867`** (`AGT 0.750 + AGC 0.117`) vs **`N = 0.103`** (`AAT 0.089 + AAC 0.014`), **`R = 0.020`** (`AGA 0.016 + AGG 0.005`) | **Phase 2**: **All 6 shared cleft/clamp hits (`T23E..R105E`) fixed *WHILE `S90` (`AGT`) WAS STILL INTACT*!** |
| `Anc(Pigeon+Goose HMR)` | `Node14` | `N8` | **`AGA` (`R`)** | `0.978` | **`R = 0.999`** (`AGA 0.978 + AGG 0.021`) | **Phase 3a**: 1-nt `T→A` escape `AGT → AGA` (`S90R`) |
| `Anc(Galliform HMN)` | `Node18` | `N6` | **`AAT` (`N`)** | `0.955` | **`N = 0.995`** (`AAT 0.955 + AAC 0.041`) | **Phase 3b**: 1-nt `G→A` escape `AGT → AAT` (`S90N`) + `P78A`, `M53L` |

**Why this resolves Ogden et al. (2015):** Because `AGT (Ser)` sits **1 nucleotide away** from both Pigeon `AGA (Arg)` and Galliform `AAT (Asn)`, whereas `AAT ↔ AGA` requires **2 simultaneous nucleotide substitutions**, codon-level ML reconstruction overwhelmingly favors retention of `AGT (Ser)` (`PP = 0.867`) across the Phase 2 stem (`Node12 → Node13`) where `T23E`, `D35S`, `N51K`, `K54N`, `T56V`, and `R105E` fixed simultaneously. Thus, catalytic `S90` disruption occurred **in parallel on the two daughter lineages *after*** Phase 1 loop/pincer remodeling and Phase 2 cleft/clamp breakdown had already compromised 2-5A catalysis.

---

## 4. `dN/dS` Validity & Saturation Audit and Saturation-Resistant Rate Analysis

Because viral RNA segments accumulate rapid synonymous substitutions over deep evolutionary timescales, **interpreting raw `dN/dS` (`ω`) without first auditing synonymous saturation (`dS`), 3rd-codon-position saturation, nucleotide-composition shifts, short-domain power, and intrasegment recombination is statistically invalid**. Full audit tables are saved in [`saturation_audit_by_comparison.csv`](saturation_audit_by_comparison.csv), [`saturation_audit_3rd_pos_pairs.csv`](saturation_audit_3rd_pos_pairs.csv), [`codon_selection_clade_ml_omega.csv`](codon_selection_clade_ml_omega.csv), [`codon_selection_between_clade_lrts.csv`](codon_selection_between_clade_lrts.csv), [`aa_relative_rate_by_clade.csv`](aa_relative_rate_by_clade.csv), [`aa_relative_rate_by_branch.csv`](aa_relative_rate_by_branch.csv), [`gc3_enc_composition_by_taxon.csv`](gc3_enc_composition_by_taxon.csv), and [`saturation_and_aa_rate_summary.json`](saturation_and_aa_rate_summary.json).

### 4.1 Synonymous (`dS`) & 3rd-Codon-Position Saturation Audit

| Comparison Group (Scope) | Domain | Pairs (`N`) | `dS` Median [IQR] | `dS` Max (Finite) | `% dS > 1.0` (incl. JC NA) | `% dS > 1.5` (incl. JC NA) | `% JC NA` (`pS ≥ 0.75`) | `% Valid` (`0.05 < dS < 1.0`) | `p_3rd` Med | `Ts/Tv_3rd` Med | `dN/dS` Validity Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`RVG_Galliform_HMN`** (within) | **PDE** | 10 | **`0.692` [`0.58–0.85`]** | `0.92` | **`0%`** | **`0%`** | **`0%`** | **`90%`** | `0.254` | **`7.75`** | **UNSATURATED (`dN/dS` valid)** |
| `RVG_Galliform_HMN` (within) | VP3 | 10 | `0.860` [`0.83–0.90`] | `1.12` | `20%` | `0%` | `0%` | `80%` | `0.288` | `7.58` | Borderline/Valid (`0% > 1.5`) |
| **`RVG_Pigeon_Goose_HMR`** (within) | **PDE** | 10 | **`0.866` [`0.64–1.00`]** | `1.29` | `30%` | **`0%`** | **`0%`** | `60%` | `0.319` | **`10.00`** | **MIXED/BORDERLINE (`Ts/Tv` high, `0% > 1.5`)** |
| `RVG_Pigeon_Goose_HMR` (within) | VP3 | 10 | `1.060` [`0.93–1.26`] | `1.39` | `60%` | `0%` | `0%` | `30%` | `0.322` | `7.95` | Mildly saturated (`0% > 1.5`) |
| **`RVB_Human`** (within, intact ctrl) | **PDE** | 28 | **`0.108` [`0.04–0.25`]** | `0.78` | **`0%`** | **`0%`** | **`0%`** | `64%` | `0.061` | `3.00` | **UNSATURATED (`dN/dS` valid)** |
| `RVB_Human` (within, intact ctrl) | VP3 | 28 | `0.095` [`0.02–0.18`] | `0.48` | `0%` | `0%` | `0%` | `64%` | `0.056` | `12.90` | **UNSATURATED (`dN/dS` valid)** |
| **`RVB_BovCapEq`** (within, intact ctrl) | **PDE** | 21 | **`0.220` [`0.01–0.44`]** | `0.55` | **`0%`** | **`0%`** | **`0%`** | `71%` | `0.104` | **`20.00`** | **UNSATURATED (`dN/dS` valid)** |
| `RVB_BovCapEq` (within, intact ctrl) | VP3 | 21 | `0.261` [`0.04–0.35`] | `0.51` | `0%` | `0%` | `0%` | `71%` | `0.131` | `9.52` | **UNSATURATED (`dN/dS` valid)** |
| `RVG_Inactivated_HMR_HMN` (within) | PDE | 45 | `1.318` [`0.78–1.68`] | `3.37` | `62%` | `49%` | `11%` | `33%` | `0.405` | `1.43` | **SATURATED (between `HMR↔HMN`)** |
| `RVG_Duck_HMT` (within) | PDE | 3 | `0.148` (1 finite) | `0.15` | **`67%`** | **`67%`** | **`67%`** | `33%` | `0.518` | **`1.44`** | **SATURATED (`dN/dS` unreliable!)** |
| `RVG_Intact_Waterbird_HMT` (within) | PDE | 6 | `0.148` (1 finite) | `0.15` | **`83%`** | **`83%`** | **`83%`** | `17%` | `0.596` | **`1.12`** | **SATURATED (`dN/dS` unreliable!)** |
| `RVG_Intact_All_incl_Avocet` (within) | PDE | 10 | `2.167` (2 finite) | `4.19` | **`90%`** | **`90%`** | **`80%`** | `10%` | `0.632` | **`0.88`** | **SATURATED (`dN/dS` unreliable!)** |
| `RVB_all` (within, all 19) | PDE | 171 | `0.374` (70 finite) | `3.81` | **`71%`** | **`71%`** | **`59%`** | `19%` | `0.583` | **`0.94`** | **SATURATED (`dN/dS` unreliable!)** |
| `HMR_vs_HMN` (between) | PDE | 25 | `1.683` [`1.60–2.13`] | `3.37` | **`100%`** | **`88%`** | `20%` | `0%` | `0.440` | `1.28` | **SATURATED** |
| `Avocet_HMS_vs_HMR_HMN` (between) | PDE | 10 | `1.621` [`1.60–2.03`] | `2.45` | **`100%`** | **`100%`** | `70%` | `0%` | `0.526` | `1.14` | **SATURATED** |
| `Duck_HMT_vs_HMR_HMN` (between) | PDE | 30 | `2.507` [`2.02–3.00`] | `4.86` | **`100%`** | **`100%`** | `50%` | `0%` | `0.627` | `0.72` | **SATURATED** |
| `RVB_vs_RVG_deep` (between) | PDE | 285 | `2.473` (72 finite) | `5.26` | **`100%`** | **`100%`** | **`75%`** | `0%` | `0.633` | `0.78` | **SATURATED** |

**Key Methodological Diagnostic:** Across all 561 taxon pairs, 3rd-codon-position transitions saturate sharply above `p_3rd ≈ 0.42`, driving `Ts/Tv_3rd` from `7.6–20.0` (unsaturated shallow clades) down to `0.68–1.63` (near random equilibrium `~0.5–1.0`). Consequently, ML codon estimates on deep wild-bird clades (`RVG_Duck_HMT`, `RVG_Intact_Waterbird_HMT`, `RVG_Intact_All_incl_Avocet`: total tree lengths `10.9–16.8` subs/codon, `κ` collapsed to `2.1–3.4`) suffer severe synonymous-branch inflation that depresses *both* `ω_VP3` (`0.031`) and `ω_PDE` (`0.042–0.052`). **Comparing raw `ω_PDE` of shallow Galliform/Pigeon clades (`0.097–0.104`) against saturated wild-bird clades (`0.042–0.052`) would be a classic saturation artifact.**

### 4.2 Clade ML `ω` (`MGK+F3X4` & `GY+F3X4`) — Strictly Anchored on Unsaturated Clades

| Clade (`n` taxa) | Saturation Status | `ω_VP3` (`MGK+F3X4`, 95% CI) | `ω_PDE` (`MGK+F3X4`, 95% CI) | `ω_PDE / ω_VP3` | `LRT p` (`ω_PDE = ω_VP3`) | `LRT p` (`ω_PDE = 1.0` Neutral) | `GY+F3X4` (`PDE / VP3`) |
|---|---|---:|---:|---:|---:|---:|---:|
| **`RVB_Human` (`n=8`, intact ctrl)** | **VALID (unsaturated)** | `0.0932` [`0.0666, 0.1281`] | **`0.1630` [`0.0872, 0.2924`]** | `1.75×` | `7.88 × 10⁻²` | `3.31 × 10⁻¹⁰` | `0.1480 / 0.0820` |
| **`RVB_BovCapEq` (`n=7`, intact ctrl)** | **VALID (unsaturated)** | `0.0985` [`0.0729, 0.1313`] | **`0.1078` [`0.0547, 0.1993`]** | `1.09×` | `7.83 × 10⁻¹` | `3.43 × 10⁻¹⁴` | `0.1039 / 0.0920` |
| **`RVG_Galliform_HMN` (`n=5`, inact)** | **VALID (unsaturated)** | `0.0550` [`0.0432, 0.0693`] | **`0.0968` [`0.0592, 0.1535`]** | `1.76×` | `2.50 × 10⁻²` | **`1.52 × 10⁻²⁵`** | `0.0712 / 0.0413` |
| **`RVG_Pigeon_Goose_HMR` (`n=5`, inact)** | **Borderline (`0% > 1.5`, `Ts/Tv=10`)** | `0.0811` [`0.0663, 0.0985`] | **`0.1035` [`0.0660, 0.1585`]** | `1.28×` | `2.82 × 10⁻¹` | **`1.82 × 10⁻²⁷`** | `0.0811 / 0.0636` |
| *`RVB_all` (`n=19`)* | *SATURATED (caution)* | *`0.0675` [`0.0584, 0.0769`]* | *`0.0860` [`0.0637, 0.1129`]* | *`1.27×`* | *`1.13 × 10⁻¹`* | *`7.07 × 10⁻⁸⁵`* | *`0.0585 / 0.0510`* |
| *`RVG_Intact_Waterbird_HMT` (`n=4`)* | *SATURATED (do not over-interpret)* | *`0.0313` [`0.0272, 0.0413`]* | *`0.0523` [`0.0391, 0.0892`]* | *`1.67×`* | *`5.39 × 10⁻⁴`* | *`5.28 × 10⁻³⁵`* | *`0.0530 / 0.0286`* |
| *`RVG_Inactivated_HMR_HMN` (`n=10`)* | *SATURATED between clades* | *`0.0648` [`0.0560, 0.0745`]* | *`0.0896` [`0.0655, 0.1204`]* | *`1.38×`* | *`4.25 × 10⁻²`* | *`1.27 × 10⁻⁶⁵`* | *`0.0685 / 0.0494`* |

**Formal Joint 1-df Between-Clade LRTs (Strictly Unsaturated Clades Only):**
- `RVG_Galliform_HMN` (`ω_PDE = 0.0968`) vs `RVB_Human` (`0.1630`): `0.59×`, `LRT = 1.75`, `p = 0.186` (indistinguishable; `HMN` point estimate is lower!).
- `RVG_Pigeon_Goose_HMR` (`0.1035`) vs `RVB_Human` (`0.1630`): `0.64×`, `LRT = 1.41`, `p = 0.235`.
- `RVG_Galliform_HMN` (`0.0968`) vs `RVG_Pigeon_Goose_HMR` (`0.1035`): `0.94×`, `LRT = 0.041`, `p = 0.840` (literally identical PDE purifying constraint in both inactivated terrestrial clades!).
- **Both `HMN` and `HMR` decisively reject neutral pseudogene drift (`H₀: ω_PDE = 1.0`, `LRT = 109.1` and `117.9`, `p < 10⁻²⁵`)** under both `MGK+F3X4` and `GY+F3X4`, and also under pairwise NG86/JC (`HMN` median `PDE dN/dS = 0.0771`, `HMR` `0.0703`, vs `RVB_Human` `0.1014`).

### 4.3 Saturation-Resistant Primary Metric: Paired Intra-Segment `d_AA(PDE) / d_AA(VP3_backbone)`

Because `d_AA(PDE) / d_AA(VP3_backbone)` compares two domains on the **exact same viral RNA segment** without invoking synonymous-site assumptions, it remains valid across both shallow and deep evolutionary scales:

- **Within-clade paired `d_AA_ML(PDE) / d_AA_ML(VP3_backbone)` (95% bootstrap CI, `seed = 20240126`):**
  - **Inactivated `RVG_Galliform_HMN` (`n=10` pairs):** **`1.45×` [`1.24, 1.79`]** (`Poisson = 1.44×`)
  - **Inactivated `RVG_Pigeon_Goose_HMR` (`n=10` pairs):** **`1.30×` [`0.62, 1.38`]** (`Poisson = 1.25×`)
  - **Combined inactivated `HMR+HMN` (`n=45` pairs):** **`1.43×` [`1.37, 1.53`]** (`Poisson = 1.39×`)
  - **Intact mammalian `RVB_all` (`n=171` pairs):** **`1.57×` [`1.52, 1.72`]** (`MWU vs HMR+HMN p = 3.67 × 10⁻³` — inactivated RVG is slightly *more* constrained relative to VP3 than intact RVB!)
  - **Intact mammalian `RVB_Human` (`n=28` pairs):** **`1.98×` [`1.76, 2.66`]** (`MWU p = 8.37 × 10⁻⁷`); **`RVB_BovCapEq` (`n=21` pairs):** **`0.91×` [`0.69, 1.21`]** (`MWU p = 6.00 × 10⁻⁶`)
  - **Intact wild-bird `RVG_Duck_HMT` (`n=3` pairs):** **`3.27×` [`3.02, 3.84`]**; **`RVG_Intact_Waterbird_HMT` (`n=6` pairs):** **`2.35×` [`1.66, 3.55`]** (`MWU p = 1.48 × 10⁻³`).
- **Episodic Acceleration Burst Pinpointed Directly on the Inactivation Transition (Saturation-Free Branch ML AA Ratios `bl_AA(PDE) / bl_AA(VP3)`):**
  - Between-clade jump **`Avocet (HMS) ↔ HMR+HMN`**: **`2.01×` [`1.80, 2.22`]** (vs `Duck ↔ Avocet = 1.11×`, `MWU p = 0.0070`).
  - **Phase 2 stem (`N4 → Anc(HMR+HMN) [N5]`, 6 cleft/clamp hits):** `bl_VP3 = 0.0472`, `bl_PDE = 0.1675` → **`3.55×` burst** (`bl_codon = 0.34 / 0.65`, moderate/unsaturated).
  - **Phase 3a stem (`N5 → Pigeon+Goose HMR`, `S90R`):** `bl_VP3 = 0.0361`, `bl_PDE = 0.1260` → **`3.49×` burst** (`bl_codon = 0.25 / 0.64`).
  - **Phase 3b stem (`N5 → Galliform HMN`, `S90N`, `P78A`, `M53L`):** `bl_VP3 = 0.0657`, `bl_PDE = 0.0632` → **`0.96×`** (unsaturated, `bl_codon = 0.44 / 0.35`).
  - **Post-inactivation Chicken stem & `NC_021589` tip:** **`0.00×`** (`bl_PDE = 0.000`) and **`1.80×`** (`1.795×`, unsaturated, `bl_codon = 0.08–0.18`).

### 4.4 Short-Domain Power, GC3/ENc Composition Bias, Intrasegment Recombination & Conserved-Site Erosion

1. **Short-Domain Power:** Each complete PDE spans only **`114–116` codons** (`~5.6×` shorter than the `633–652`-codon VP3 backbone), producing wider 95% profile-likelihood CIs on `ω_PDE` (e.g., `HMN` `[0.059, 0.154]` vs `VP3` `[0.043, 0.069]`). Even at the upper 95% CI bound (`0.154–0.159`), neutrality (`ω = 1.0`) is rejected by `>6×`.
2. **Marked Avian GC3 & ENc Shift:** Third-codon-position GC drops by **`15.2` percentage points in PDE** (and `12.9` pp in VP3) from intact waterbirds/shorebirds (**`GC3 = 39.95%` VP3 / `39.12%` PDE**, `ENc = 49.6 / 49.7`) to Pigeon/Goose `HMR` (`31.99% / 29.14%`, `ENc = 44.2 / 42.5`) to Galliform `HMN` (**`27.03% / 23.97%`**, `ENc = 43.0 / 41.5`; vs mammalian RVB `32.84% / 38.44%`, `ENc = 47.5 / 54.8`). This strong composition shift mandates empirical `F3X4` codon frequencies (as used in `MGK+F3X4`/`GY+F3X4`) and reinforces prioritizing `d_AA(PDE)/d_AA(VP3)`.
3. **Intrasegment Recombination Audit:** Pairwise ML AA distances between VP3 backbone and PDE correlate tightly (**All 34 taxa: `r = 0.9249`, `ρ = 0.8675`; RVG `n=15`: `r = 0.9649`, `ρ = 0.8809`; `HMR+HMN`: `r = 0.9120`, `ρ = 0.7285`**). While IQ-TREE 3 AU tests reject exact leaf-level topological identity (`RF = 20/62 [0.323]`; `p_AU = 0.0063` on PDE, `1.41 × 10⁻⁵` on VP3), split-by-split inspection confirms **100% of the 10 discordant bipartitions are shallow intra-clade swaps** (mostly weakly supported `0/3–20/38` nodes within `RVB_BovCapEq`, `RVB_Human`, `Duck`, and `HMN`), with **zero inter-clade recombination** across `RVB`, `Duck`, `Gull`, `Avocet`, `HMR`, or `HMN`.
4. **Conserved-RVB-Site Erosion & Structural Integrity:** Across the **46/116 PDE sites that are 100% invariant in all 19 mammalian RVBs** ([`conserved_rvb_site_erosion.csv`](conserved_rvb_site_erosion.csv)), inactivated terrestrial RVGs erode **`10–12 / 46` (`21.7–26.1%`)** — virtually identical to intact wild Ducks (`10–11/46`, `21.7–23.9%`), Black-headed Gull (`9/46`, `19.6%`), and Red-necked Avocet (`12/46`, `26.1%`), while maintaining `0/10` truncations, `0/10` frameshifts, `100%` conserved Motif #1 (`HITL`), `H88`, `93-EDGDDK-98`, and `10/12` substrate-pocket contacts (`@struct`).

![Codon selection clade ML omega with saturation flags, pairwise ratios, and codon-90 ASR](figures/fig_ws3b_3_codon_selection_relaxation.png)
*Figure 3 (`figures/fig_ws3b_3_codon_selection_relaxation.{png,svg}`): (A) Clade ML `ω` (`MGK+F3X4`, 95% profile CIs) with solid bars for valid unsaturated/borderline clades and hatched translucent bars for `dS`-saturated clades. (B) Pairwise NG86 `PDE pN / VP3 pN` distributions across all valid pairs. (C) Codon-level ASR (`MGK+F3X4`) at position 90 demonstrating persistence of `AGT`/`AGC` Serine (`PP = 0.87`) at `Anc(HMR+HMN)` (`Node13`/`N5`) prior to parallel 1-nt escapes to `AGA` (Pigeon) and `AAT` (Galliform). (D) Branch-by-branch codon-ASR `PDE pN / VP3 pN` and `pN/pS` showing a transient Phase 2–3a burst followed by post-inactivation stasis.*

![dN/dS validity and saturation audit plus saturation-resistant paired AA relative rates](figures/fig_ws3b_4_saturation_and_aa_rate_audit.png)
*Figure 4 (`figures/fig_ws3b_4_saturation_and_aa_rate_audit.{png,svg}`): (A) 3rd-codon-position saturation curve (`p_3rd` vs `Ts/Tv_3rd` across all 561 pairs) demarcating the saturation cliff (`p_3rd > 0.42`, `Ts/Tv → 0.7–1.6`). (B) Saturation-resistant primary metric `d_AA_ML(PDE) / d_AA_ML(VP3_backbone)` with 95% bootstrap CIs across within-clade and between-clade comparisons. (C) Saturation-free ML AA branch-length ratios highlighting the episodic `3.55×` Phase 2 and `3.49×` Phase 3a bursts. (D) Strong GC3% vs Wright's ENc shift across mammalian RVB and avian RVG orders.*

---

## 5. Avian Innate Immunity Audit: `RNASEL`, `OASL` & `RIG-I` Across Host Orders

To test whether host-pathway loss explains why terrestrial RVGs lost canonical 2-5A PDE catalysis, we verified live NCBI Gene/RefSeq orthologs and MAFFT-L-INS-i active-site alignments across all four relevant avian host orders alongside human canonical references ([`avian_oas_rnasel_repertoire.json`](avian_oas_rnasel_repertoire.json)):

| Host Species (Order) | RVG PDE State | `RNASEL` Ortholog (Len, %ID vs Hs) | `RNASEL` KEN Catalytic (`R667/N668/H672`) | `RNASEL` 2-5A Pocket (`Y312`, PDB `4O1O`) | `OASL` Ortholog (Len, Triad `D75/D77/D148`, `K213`) | `RIG-I` (`DDX58`) |
|---|---|---|---|---|---|---|
| **Human** (*Homo sapiens*, Mammalia) | RVB `HMT` (active) | `NP_066956.1` (741 aa, 100%) | **`R / N / H`** | **`Y`** | `OAS1` `DDD+K` (active); `OASL` `EET+K` (inactive) | Present |
| **Mallard Duck** (*Anas platyrhynchos*, Anserif.) | RVG **`HMTI`** (intact) | `XP_027318183.3` (718 aa, 44.2%) | **`R / N / H`** (100% intact) | **`Y`** (conserved!) | `XP_038041887.2` (503 aa, **`DDD+K` active**, 2×UbL) | **Present** (`101789567`) |
| **Rock Pigeon** (*Columba livia*, Columbif.) | RVG **`HMRV`** (inact.) | `XP_064927902.1` (701 aa, 45.4%) | **`R / N / H`** (100% intact) | **`R`** (`Y312R`) | `XP_005508920.1` (518 aa, **`DDD+K` active**, 2×UbL) | **Present** (`102098789`) |
| **Chicken** (*Gallus gallus*, Gallif.) | RVG **`HMNV`** (inact.) | `XP_046778470.1` (703 aa, 43.6%) | **`R / N / H`** (100% intact) | **`R`** (`Y312R`) | `XP_046782048.1` (484 aa, **`DDD+K` active**, 2×UbL) | **Absent** (lost in Gallif.) |
| **Turkey** (*Meleagris gallopavo*, Gallif.) | RVG **`HMNV`** (inact.) | `XP_010714059.2` (686 aa, 43.1%) | **`R / N / H`** (100% intact) | **`R`** (`Y312R`) | `XP_085091684.1` (513 aa, **`DDD+K` active**, 2×UbL) | **Absent** (lost in Gallif.) |

### Evolutionary Synthesis: Why Did Terrestrial RVG PDE Remodel Yet Stay Under Strong Purifying Selection?
1. **Simple host gene deletion is falsified:** Unlike mammalian multigene `OAS1–3` families, Carinatae birds encode a single enzymatically active **`OASL`** gene (verified `D75/D77/D148` triad + experimental 2-5A synthesis in chicken, duck, and goose; Tag-El-Din-Hassan et al., 2017/2018, PMIDs `27849431`, `29715528`; Rong et al., 2018, PMID `29973937`), alongside full-length **`RNASEL`** with 100% conserved catalytic `R667/N668/H672`. Moreover, **Pigeon retains intact `RIG-I` (`DDX58`)**, falsifying galliform-specific `RIG-I` loss as the trigger of ancestral `HMR+HMN` PDE remodeling.
2. **Two testable hypotheses consistent with ALL genomic and structural data:**
   - **Non-catalytic retention / neofunctionalization + structural VP3 constraint:** Strong purifying selection (`ω ≈ 0.10`, `p < 10⁻²⁵` vs neutrality), zero truncations over 20 years, `100%` retention of Motif #1 `HITL` + `H88` + `10/12` pocket contacts (`@struct`), and an episodic `3.5×` burst restricted strictly to the terrestrial host-jump transition (`Phase 2–3a`) argue that the terrestrial RVG C-terminal domain is **not** a decaying pseudogene — it is actively maintained either for VP3 folding/capsid-packaging integrity, non-catalytic 2-5A sequestration, or an altered avian-specific host/viral interaction (note avian OASL also restricts dsRNA viruses such as IBDV via 2-5A-independent autophagy degradation of VP2; PMID `38639485`).
   - **Host-interface divergence (`RNASEL Y312R`):** Intriguingly, within the RNase L ankyrin 2-5A-binding pocket (`Y312` stacks against 2-5A adenine in human `4O1O`), Mallard Duck retains canonical `Y312` whereas Chicken, Turkey, and Pigeon all encode `R312`. Whether `Y312R` alters endogenous 2-5A activation thresholds in terrestrial birds — reducing selective pressure for viral 2-5A hydrolysis — is an immediately falsifiable wet-lab hypothesis.

---

## 6. Methods & Reproducibility

### Software Environment & Exact Versions
All analyses ran inside conda environment `pnas2024_reanalysis` (macOS ARM64):
- **Python:** `3.11.18` (`Biopython 1.88`, `DendroPy 5.1.3`, `NumPy 2.4.6`, `SciPy 1.17.1`, `Matplotlib 3.11.2`)
- **IQ-TREE:** `IQ-TREE version 3.1.4 for MacOS ARM 64-bit built Sep 29 2026` (`-T 2`, `--seed 2024`)
- **MAFFT:** `v7.526 (2024/Apr/26)` (`mafft --localpair --maxiterate 1000 --quiet`)

### Exact Reproducible CLI Commands & Parameters
1. **Deposited branch walk (`ws3b_asr_01_deposited_branch_walk.py`):** Parsed viral-only midpoint-rooted `B1_free_probed.{treefile,state}` (`LG+G4`) from WS2 against deposited FastML `RVBG_outTreeFileAncestor.txt` & `RVBG_outFile_prob_marginal.txt` (`JTT+G`), joined to WS3 cleft distances (`results/ws3_structures/rvbg_cleft_substitutions.csv`).
2. **Live 2026 NCBI GenBank expansion (`ws3b_asr_02_ncbi_rvg_expansion.py`, queried `2026-11-21`):** Queried NCBI E-utilities `nuccore` across 5 complementary RVG/VP3/segment 3/segment 4/avian-rotavirus search strings (`107` unique UIDs), verified CDS translation using GenBank `/codon_start` frame trimming, anchored PDE start via `NC_021589` (`res 653–768`), aligned with `MAFFT-L-INS-i`, and ran:
   - `iqtree3 -s expanded_vp3_backbone_aligned.fa -st AA -m MFP -B 1000 -alrt 1000 -bnni -asr --seed 2024 -T 2 -pre iqtree3_expanded/expanded_vp3_backbone -redo -quiet` (BIC: `Q.YEAST+I+G4`)
   - `iqtree3 -s expanded_pde_aligned.fa -st AA -m MFP -B 1000 -alrt 1000 -bnni -asr --seed 2024 -T 2 -pre iqtree3_expanded/expanded_pde_domain -redo -quiet` (BIC: `LG+G4`)
   - `iqtree3 -s expanded_pde_matched_taxa_aligned.fa -st AA -te vp3_backbone_clean_topo.nwk -m LG+G4 -asr --seed 2024 -T 2 -pre iqtree3_expanded/expanded_pde_on_vp3_topo -redo -quiet`
3. **Codon selection, ASR & avian genomics (`ws3b_asr_03_codon_selection.py`):** Threaded verified CDS onto MAFFT protein MSAs (`100%` exact translation match; `660` VP3 codons, `129` PDE codons), ran per-clade IQ-TREE 3 `-st CODON -te <clade_topo.nwk> -m MGK+F3X4 --seed 2024 -T 2 -pre <prefix> -redo -quiet` (plus `GY+F3X4`, `MGK{1.0}+F3X4`, `MGK{w_VP3}+F3X4`, exact `ΔlnL = 1.9207` 95% profile-likelihood CIs, and 1-df joint two-clade LRTs), full 34-taxon codon ASR:
   - `iqtree3 -s <expanded_vp3_backbone_codon.fa | expanded_pde_codon.fa> -st CODON -te vp3_backbone_clean_topo.nwk -m MGK+F3X4 --seed 2024 -T 2 -pre iqtree3_codon/<prefix> -redo -quiet -asr`
   plus exact Nei-Gojobori (1986) + JC pairwise `dN`/`dS` (`2,000` bootstrap replicates, `np.random.default_rng(20240126)`), and live NCBI RefSeq `RNASEL`/`OASL` alignment.
4. **Saturation audit & saturation-resistant AA rates (`ws3b_asr_03b_saturation_and_aa_rate_audit.py`):** Computed exact pairwise `dS`, `p_3rd`, `d_3rd_JC`, `d_3rd_K2P`, `Ts/Tv_3rd`, Wright's (1990) `ENc`, `GC1/2/3`, paired ML AA distances (`.mldist` under `Q.YEAST+I+G4` vs `LG+G4`), branch ML AA length ratios, conserved-RVB-site erosion, and IQ-TREE 3 AU tests:
   - `iqtree3 -s <aln.fa> -st AA -m <model> -z two_trees_vp3_vs_pde.nwk -n 0 -zb 10000 -zw -au --seed 2024 -T 2 -pre iqtree3_sat_recomb/<prefix> -redo -quiet`
5. **Empirical Figures (`ws3b_asr_04_make_figures.py`):** AST-verified **zero** `np.random` / `random` usage (`0` hits); all 4 figures (300 DPI PNG + vector SVG) read strictly from saved CSV/JSON/treefile/`.state` outputs:

| Figure | Empirical Input Files Read |
|---|---|
| [`figures/fig_ws3b_1_rvbg_mutational_walk.png`](figures/fig_ws3b_1_rvbg_mutational_walk.png) (`.svg`) | `deposited_key_sites_timeline.csv`, `deposited_branch_walk_all_subs.csv`, `deposited_branch_walk_summary.json`, `ncbi_rvg_vp3_master_catalog.csv`, `expanded_pde_matched_taxa_aligned.fa` |
| [`figures/fig_ws3b_2_expanded_rvg_phylogeny.png`](figures/fig_ws3b_2_expanded_rvg_phylogeny.png) (`.svg`) | `iqtree3_expanded/expanded_vp3_backbone.treefile`, `ncbi_rvg_vp3_master_catalog.csv` |
| [`figures/fig_ws3b_3_codon_selection_relaxation.png`](figures/fig_ws3b_3_codon_selection_relaxation.png) (`.svg`) | `codon_selection_clade_ml_omega.csv`, `saturation_audit_by_comparison.csv`, `codon_selection_pairwise_dnds.csv`, `codon_asr_pos90_and_branch_dnds.csv`, `codon_selection_summary.json`, `iqtree3_codon/full34_pde_codon_asr.state` |
| [`figures/fig_ws3b_4_saturation_and_aa_rate_audit.png`](figures/fig_ws3b_4_saturation_and_aa_rate_audit.png) (`.svg`) | `saturation_audit_3rd_pos_pairs.csv`, `aa_relative_rate_by_clade.csv`, `aa_relative_rate_by_branch.csv`, `gc3_enc_composition_by_taxon.csv`, `saturation_and_aa_rate_summary.json` |
