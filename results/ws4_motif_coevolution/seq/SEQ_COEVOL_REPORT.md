# Workstream 4 — Sequence Conservation, Co-evolution, and N-Terminal Collapse Audit

**Script:** `scripts/ws4_01_motif_coevolution.py`  
**Outputs:** `results/ws4_motif_coevolution/seq/` (`motif_per_sequence_master.csv`, `motif_frequency_tables.csv`, `coevolution_lineage_and_exception_audit.csv`, `akap7_nterm_collapse_test.csv`, `akap7_exon_boundaries.json`, `viral_genomic_context_table.csv`, `outgroup_3d_alignment_summary.csv`, `motif_coevolution_summary.json`)

---

## Executive Summary

Across **209 2H-phosphodiesterase (2H-PDE) sequences** — all **173 viral PDEs** from `original_data/phylogenetics/ViralPDEs.fasta` (7 clades: Embecovirus $n=55$, Rodent $\alpha$-CoV $n=10$, Torovirus $n=18$, RVA $n=35$, RVB $n=20$, RVG $n=8$, Merbecovirus $n=27$), **2 shrew coronavirus homologs** (*Sobecovirus* `PX207553.1`/`XZP31214.1` ORF3a and *Soracovirus* `KY370053` ORF4), **30 pan-vertebrate AKAP7s** (17 mammals, 10 birds, 1 crocodilian, 1 amphibian, 1 teleost), and **4 non-AKAP7 2H-PDE superfamily outgroups** (yeast `CPD1`, human `USB1`, human `CNPase`, phage `Acb1`, 3D-anchored via `USalign` onto human AKAP7 PDB `5JJ2`):

1. **Superfamily vs. AKAP7-family motif specificity:** Only **Catalytic Motifs 1 & 2 (`H-x-[S/T]-x`)** are pan-2H-PDE superfamily motifs (4/4 outgroups). By contrast, **`PxxF`**, the **mid $\beta$-hairpin (`[L/M/F]-[G/S]..V..[V/I/A/Y/L]`)**, the **`(R/Q)xxG` helix C-cap**, and the **5-residue `x-[G/D/Q]-[E/Q]-[S/T/H/K]-R` R-loop** are strictly restricted to the **AKAP7 + viral PDE clade** (with only partial structural edge overlap in human `CNPase` `1WOJ`, which has a 1-aa shifted `P209-L-Y-F` on $\beta 1$ and a 3-aa shorter `R-G-S-R-A-H` loop lacking both `E/Q` and the 4-aa spacer).
2. **Lineage-level co-evolution of upstream `A-(D/E)-x` $\times$ R-loop `Q` (zero pseudoreplication):** Controlling strictly for phylogenetic non-independence at the level of **independent evolutionary acquisitions**, `A-(D/E)-x` at `[−3, −2, −1]` before `PxxF` and `E→Q` at R-loop position 3 (`x-[G/D/Q]-Q-x-R`, ~128 residues downstream) co-occur with **100% concordance ($\Phi = 1.0$, zero discordant lineages)**:
   - **Primary test — 6 established independent lineages** (5 established viral captures: Embeco+$\alpha$-CoV, ToV, RVA, RVB/G, Merbeco + 1 cellular AKAP7): **4/4 vs. 0/2** (`[[4, 0], [0, 2]]`, exact two-sided Fisher **$p = 1/15 = 0.0667$**; established viral captures alone without AKAP7: `[[4, 0], [0, 1]]`, $p = 0.20$). Statistical power is inherently bounded by the small number of established captures ($N=6$).
   - **Conditional sensitivity — 7 lineages (ONLY if *Sobecovirus* `PX207553.1` is an independent 6th host capture):** Because *Sobecovirus* origin remains unresolved (0/6 3D-anchored AU topology hypotheses rejected in Finding 2; mosaic RVA-like `PHLTFGV`/`FGQKR`/`HITL` motifs), treating *Sobecovirus* (`A79-E80-V81` + `F184-G185-Q186-K187-R188`) as an independent 6th viral capture is reported strictly as a **conditional sensitivity**: **5/5 vs. 0/2** (`[[5, 0], [0, 2]]`, exact two-sided Fisher **$p = 1/21 = 0.0476$**).
   - ***Soracovirus* `KY370053` ORF4 excluded from Fisher tests:** *Soracovirus* is an unplaced, catalytically inactivated (`HLKI`) singleton whose `USalign` 3D register places `V6-T7-H8-Y9` on `PNYF` and `C112-E113-S114-R115-D116` on `VGESR` (placing `E113` on pos 2, not pos 3) and whose AF3 ensemble collapses into disorder across the R-loop (`pLDDT 23.5–44.0`). It is cataloged qualitatively and excluded from statistical tests.
   - *(By contrast, a naive tip-level test across 204 sequences yields `[[146, 0], [1, 57]]`, $p = 3.1 \times 10^{-50}$ — invalid due to within-clade pseudoreplication and shown solely to illustrate why lineage-level collapsing is essential.)*
3. **Complete within-clade exception scan (175 viral sequences):** Across all **147 non-Merbeco viral tips** (146 in `ViralPDEs.fasta` + *Sobecovirus*), **`A` at `−3` is 147/147 (100.0%, $H=0.00$ bits)**, **`Q` at R-loop pos 3 is 147/147 (100.0%, $H=0.00$ bits)**, and **`D/E` at `−2` is 146/147 (99.3%)** — with **exactly ONE exception**: Ugandan porcine RVA **`KY055418`** (`A-G-D` + `P-G-N-F`, which still retains `F-G-Q-S-R`). However, comparing `KY055418` against near-identical sister `HM534674` shows **`11/13` mismatches cluster within N-terminal residues 2–21**, raising the possibility of a single-isolate sequencing or assembly artifact rather than a confirmed natural `D→G` escape variant. Across all **27 Merbecoviruses**, **0/27** have `A` at `−3` and **0/27** have `Q` (or `E`) at R-loop pos 3 (`N`=19, `H`=7, `S`=1); even 3 HKU5-clade tips with `E` at `−2` (`C-E-K`) have `V/L-Y-H-T-G`.
4. **Formal refutation of the 2024 "AKAP7 N-terminal collapse (AA 1–48)" hypothesis:** Four independent tests **refute N-terminal collapse** and favor **convergent structural selection**:
   - **Compositional decomposition (pooling artifact):** Across mammalian AKAP7s ($n=17$), apparent enrichment of pooled `A+D+K+Q` in the conserved proximal N-terminus homologous to mouse AA 1–48 (`39.87%` vs. `23.44%` Swiss-Prot background, $p=1.7\times 10^{-24}$) is driven exclusively by **NLS lysines `K` (`19.49%`, $3.36\times$, $p=1.8\times 10^{-39}$)** and **acidic-patch aspartates `D` (`12.99%`, $2.38\times$, $p=1.2\times 10^{-15}$)**. **`Q` is unenriched** (`4.20%` vs. `3.93%`, $p=0.65$), and **`A` — the only 100% invariant viral residue at `−3` — is unenriched in mouse AA 1–48 (`8.33%`, $1.01\times$ bg) and full pre-`PNYF` mammalian N-termini (`8.23%`, $1.00\times$ bg, $p=1.00$), and 2.6-fold DEPLETED across the conserved mammalian proximal cassette** (`3.18%`, median `2.22%`, vs. `8.25%` background, $0.39\times$, binomial **$p = 8.64 \times 10^{-9}$**; paired Wilcoxon vs. PDE core `4.16%` is $p=0.0669$ in mammals and $p=0.0092$ across all 30 vertebrates [`3.69%` vs. `4.80%`]). Moreover, contiguous **`AD` (and `AE`) dipeptides occur 0 times in 17/17 mammals** (`0/785` aa in the proximal cassette, including `0` in mouse AA 1–48 and `0` in human AA 1–84).
   - **Exon–intron architecture:** In both human `AKAP7` (`ENST00000431975`, Exon 3 `ENSE00003694064`, AA 51–97) and mouse `Akap7` (`ENSMUST00000041984`, Exon 3 `ENSMUSE00000437480`, AA 14–63), a **single contiguous exon** encodes the acidic linker, the entire NLS, `DYQ`, `PNYF`, and the first 9 residues of the PDE core, ruling out host exon-skipping or canonical splice-boundary clipping at `[−3, −2, −1]`.
   - **Full-length viral genomic architecture:** **3 of 4 established independent `A-(D/E)-x` captures** (plus *Sobecovirus* ORF3a with its 78-aa N-terminal extension, making **4 of 5** if *Sobecovirus* is independent) are **not** autonomous N-terminally truncated ORFs: RVA (**AA 694**/835), RVB (**AA 649**/763), and RVG (**AA 653**/768) PDEs are uncut C-terminal domains continuously fused to ~650–693 aa of VP3, and Torovirus PDE is encoded internally at **AA 4,279** of the 4,445-aa ORF1a replicase polyprotein (with Mpro cleavage `Q4272|S4273` leaving a 6-aa mature upstream linker).
   - **Long-range co-evolution:** Random N-terminal deletion cannot explain why the exact same lineages — and zero others — switched R-loop position 3 (~128 aa downstream) strictly from `E` to `Q`.

---

## 1. Per-Clade Motif Conservation & Sequence Logo Summary

Exact residue coordinates are structurally anchored to **Human AKAP7$\delta$ (`Q9P0M2`, PDB `5JJ2`)** and mapped onto `ViralPDEs.fasta` (433 alignment columns; 1-based column indices shown below):

| Motif | `5JJ2` (Human AKAP7$\delta$) | `ViralPDEs.fasta` Cols (1-based) | Biological / Structural Role |
|---|---|---|---|
| **(a) Upstream `[−3, −2, −1]`** | `D82-Y83-Q84` | Ungapped 3 aa before col 101 (aligned 98–100) | Virus-specific `A-(D/E)-x` upstream–R-loop H-bond interface boundary |
| **(b) `PxxF`** | `P85-N86-Y87-F88` | 101–104 | $\beta 1$ anchor packing against Cat-1 & C-terminal strand |
| **(c) Mid $\beta$-hairpin (`LG..V`)** | `F174-G175-[NQVGF]-V181-K182-L183-A184` | 193–194 (`HP1–2`) + turn + 201–204 (`HP3–6`) | Substrate-pocket $\beta$-hairpin framing AMP/2-5A & Cat-2 |
| **(d) `(R/Q)xxG`** | `Q204-E205-K206-G207` | 234–237 | Schellman helix C-cap (`G4` obligate $+\phi$ in AKAP7/nidoviruses) |
| **(e) `x-G-[E/Q]-S-R` R-loop** | `V210-G211-E212-S213-R214` | 240–244 | Adenine recognition loop (`R5` cation–$\pi$, `E/Q3` switch) |
| **(f1) Catalytic Motif 1** | `S125-F126-H127-I128-T129-L130` | 142–147 (`H-x-[S/T]-x` = 144–147) | Pan-2H-PDE catalytic triad 1 (`H-x-[S/T]-x`) |
| **(f2) Catalytic Motif 2** | `P218-H219-L220-T221-F222` | 248–252 (`H-x-[S/T]-x` = 249–252) | Pan-2H-PDE catalytic triad 2 (`H-x-[S/T]-x`) |

### Table 1A — Master Clade Consensus & Conservation Rates (All 209 Sequences)

| Clade | $n$ | Upstream `[−3..−1]` (top; `A−3`, `D/E−2`) | `PxxF` (top; `P1`, `F4`) | Mid Hairpin `HP1–2..HP3–6` (`G2`, `V3`) | `(R/Q)xxG` (top; `G4`) | R-loop `1-2-3-4-5` (top; `pos2`, `pos3`, `R5`) | Cat-1 (`H-x-[S/T]-x`) | Cat-2 (`H-x-[S/T]-x`) |
|---|---:|---|---|---|---|---|---|---|
| **Embeco** | 55 | `ADK` (74.5%); **100% A**, **100% D** | `PNHF` (60%); **100% P**, **100% F** | `LG..VLDV` (**100% G**, **100% V**) | `RRRG`/`RDKG`/`REKG` (**98.2% G**) | `ADQSR` (76.4%); **81.8% D / 18.2% G**, **100% Q**, **100% R** | `HVSI`/`HISL` (**98.2%**) | `HCTI`/`HCTV` (**100%**) |
| **Rodent $\alpha$-CoV** | 10 | `ADK` (70.0%); **100% A**, **100% D** | `PTHF` (90%); **100% P**, **100% F** | `LG..VADV` (**100% G**, 90% V) | `KNAG`/`KDAG` (**90.0% G**) | `CGQSR` (100%); **100% G**, **100% Q**, **100% R** | `HVSL` (**100%**) | `HLTI` (**100%**) |
| **Torovirus** | 18 | `ADQ` (72.2%); **100% A**, **100% D** | `PTHF` (94.4%); **100% P**, **100% F** | `MG..VCEV` (**100% G**, **100% V**) | `RQHG` (94.4%; **100% G**) | `CDQSR` (66.7%); **94.4% D / 5.6% G**, **100% Q**, **100% R** | `HVSL`/`HISL` (**100%**) | `HLTI` (**100%**) |
| **RVA** | 35 | `ADD` (97.1%); **100% A**, **97.1% D** | `PNYF` (97.1%); **100% P**, **100% F** | `LS..VAN[VIA]` (**0% G** [91% S], **100% V**) | `YKEQ`/`YRNH`/`YKSQ` (**0% G**; 57% Q, 40% H) | `FGQSR` (100%); **100% G**, **100% Q**, **100% R** | `HLTF`/`HLTL` (**100%**) | `HITL`/`HVTL` (**100%**) |
| **RVB** | 20 | `ADD` (50.0%); **100% A**, **100% D** | `PKFA` (45%); **100% P**, **0% F** (65% A, 35% C) | `FG..V[AI]LY` (**100% G**, 85% V) | `RSMD`/`RTMD` (**0% G**; 100% D) | `CQQHR` (65%)/`CQQTR` (35%); **100% Q2**, **100% Q3**, **100% R** | `HITL` (**100%**) | `HMTV`/`HMTI` (**100%**) |
| **RVG** | 8 | `AD[DHRNY]`; **100% A**, **100% D** | `PQYY` (50%); **100% P**, **0% F** (100% Y) | `FK..VVLY` (**0% G**, **100% V**) | `RQNK`/`RQNR`/`RRAG` (**25% G**, 2 duck RVGs) | `CQQSR` (75%)/`CQQHR` (25%); **100% Q2**, **100% Q3**, **100% R** | `HITL`/`HITI` (**100%**) | `HMNV`/`HMRV`/`HMTI` (**37.5%** active) |
| **Sobecovirus** | 1 | `AEV`; **A**, **E** | `PTHF`; **P**, **F** | `MG..VLNV` (**G**, **V**) | `RVLG` (**G**) | `FGQKR`; **G**, **Q**, **R** | `HLTF` (canon) | `HITL` (canon) |
| **Merbecovirus** | 27 | `HPG`/`PPQ`/`IVQ`/`CEK` (**0% A**, 11.1% E) | `PTHY` (70%)/`PTHC` (30%); **100% P**, 0% F | `LG..VLNA` (77.8% G, 77.8% V) | `KEHG`/`KVHG`/`RVQG` (**96.3% G**) | `IYNSH`/`IHNSH`/`IYNSQ` (**0% G/D/Q2** [78% Y, 22% H], **0% Q/E3** [70% N, 26% H], **7.4% R5**) | `HITL`/`HVTL` (**100%**) | `HLSV`/`HMSI`/`HMSL` (**100%**) |
| **Soracovirus** *(unplaced, degraded)* | 1 | `IRT` (3D `-RT`); **no A**, **no D/E** | `VTHY` (degraded; **no P/F**) | `FG..LTVG` (**G**, no V) | `CSWG` (**G**) | `CESRD` *(AF3 disordered, pLDDT 23.5–44.0; E2, S3, D5)* | `HVTL` (canon) | `HLKI` (**inactive**) |
| **AKAP7 (All 30)** | 30 | `DYQ` (56.7%)/`QYQ` (26.7%); **0% A**, **0% D/E** | `PNYF` (96.7%; `ANYF` *Xenopus*); **96.7% P**, **100% F** | `F[KGRQE]..VKLA` (**26.7% G**, 96.7% V) | `QEKG` (83.3%; **100% G**) | `AGESR` (40%)/`AGEER` (13%); **93.3% G2**, **93.3% E3 (0% Q)**, **90% R5** | `HITL`/`HVTM` (**100%**) | `HLTF`/`HLTL` (**100%**) |
| — Mammals | 17 | `DYQ` (**100%**, $H=0.00$) | `PNYF` (**100%**) | `F[GRQE]..VKLA` (47.1% G, **100% V**) | `QEKG` (82.4%; **100% G**) | `AGESR` (70.6%); **100% G2**, **100% E3**, **94.1% R5** | `HITL` (**100%**) | `HLTF` (**100%**) |
| — Birds | 10 | `QYQ` (80%)/`QSQ`/`EYQ` (**0% A**, **0% D/E**) | `PNYF` (**100%**) | `FK..VKL[AT]` (**0% G**, **100% V**) | `QEKG` (**100%**) | `AGE[EGD]R`; **100% G2**, **100% E3**, **100% R5** | `HVTM`/`HVTL` (**100%**) | `HLTF` (**100%**) |
| **Outgroups (4)** | 4 | Absent (3D-aligned `---`/`--N`) | Absent in 3/4 (`PLYF` shifted 1 aa in CNPase) | Absent (**0% G**, **0% V**) | Absent (**0% G**) | Absent (**0% G2**, **0% Q/E3**, **0% R5** at pos 5) | **100%** (4/4) | **100%** (4/4) |

### Table 1B — Detailed Per-Position Shannon Entropy ($H$, bits) & Logo Distributions for Key Motifs

Full 429-row per-position tables are stored in `results/ws4_motif_coevolution/seq/motif_frequency_tables.csv`. Key structural highlights:

- **Upstream `[−3, −2, −1]` asymmetry:** Across all 6 non-Merbeco viral clades + *Sobecovirus* ($n=147$), positions `−3` (`A`, $H=0.00$ in all 7 clades) and `−2` (`D/E`, $H=0.00$ in 6/7 clades, $H=0.19$ in RVA due to 1 tip) are under extreme purifying selection, whereas position `−1` is evolutionarily labile (`K/R/N/M/S` in Embeco $H=1.23$ and $\alpha$-CoV $H=1.16$; `Q/E/D` in ToV $H=1.12$; `D` in RVA $H=0.00$; `D/K/E` in RVB $H=1.44$; `D/H/R/Y/N` in RVG $H=2.25$; `V` in *Sobecovirus*). In stark contrast, Merbecovirus shows near-maximal entropy across all three upstream positions ($H = 3.09, 2.67, 2.04$ bits), confirming absence of a conserved `A-(D/E)-x` motif.
- **R-loop hinge (pos 2) vs. distal co-evolutionary switch (pos 3):**
  - **Pos 2 (`G/D/Q`):** Conserved as `G` in 28/28 amniote AKAP7s (`100%`), `AlphaCoV` (`10/10`), `RVA` (`35/35`), and `Sobecovirus` (`1/1`), AND reconstructed as `G` in both `AncEmbeco` (`AGQSR`) and `AncToV` (`CGQSR`). However, derived `Embeco` (`45/55 = 81.8%` `D`, e.g., MHV NS2 `4Z5V` `ADQSR`; only `10/55` retain `G`) and derived `ToV` (`17/18 = 94.4%` `D`; only `Antelope_ToV` retains `CGQSR`) secondarily transitioned `G→D`, while `RVB` (`20/20`) and `RVG` (`8/8`) fixed `Q` (`CQQ[H/T/S]R`).
  - **Pos 3 (`E` vs. `Q`):** **Zero overlap** between cellular AKAP7 (`28/28` amniotes `E`, `0/30` `Q`; *Xenopus* `AFGYK`, *Danio* `SADDT`) and the non-Merbeco viral clades + *Sobecovirus* (`147/147 = 100.0%` `Q`, $H = 0.00$ bits across every single clade).
  - **Pos 4 (`S` vs. clade-specific):** Strictly `S` in Embeco (`55/55`), $\alpha$-CoV (`10/10`), RVA (`35/35`), and 15/17 mammalian AKAP7s (`N` in *Apodemus*, `D` in *Sorex*), but `E/G/D` in 10/10 birds, `H/T` in RVB (`13 H, 7 T`), `S/H` in RVG (`6 S, 2 H`), `S/T/K` in ToV (`14 S, 3 T, 1 K`), and `K` in *Sobecovirus* (`FGQKR`). This side-chain variability agrees with wet-lab mutagenesis showing MHV-A59 `S120A` is dispensable in vivo (`Roth-Cross et al. 2009`).
  - **Pos 5 (adenine cation–$\pi$ `R`):** `147/147` (`100%`) in all non-Merbeco viral PDEs + *Sobecovirus* and `27/30` in vertebrate AKAP7 (`K` in pig *Sus scrofa* and *Xenopus*, `T` in *Danio*), but **lost in 25/27 Merbecoviruses** (`H`=11, `G`=8, `Q`=6; retained only in `MERSr-CoV_Hsavii` and `MERSr-CoV_Pkuhlii` `LYNSR`).
- **`(R/Q)xxG` Schellman helix C-cap (`G4`):** Strictly `G` in AKAP7 (`30/30`), ToV (`18/18`), *Sobecovirus* (`1/1`), *Soracovirus* (`1/1`), and nearly invariant in Embeco (`54/55`, exception `MH687968` `RRRD`), Merbeco (`26/27`, exception `MOW_BatCoV15-22` `RVHA`), and $\alpha$-CoV (`9/10`, exception `MZ577265` `REAF`). Completely replaced in **RVA (`0/35` `G`: `20 Q, 14 H, 1 A`, including `4RPT Q785`)** and **RVB (`0/20` `G`: `20 D`)**, whereas **2/8 RVG** (the two duck RVGs `MT894415` and `MW388695` with active Cat-2 `HMTI`) retain `RRAG`, suggesting the ancestral RVB/G capture may have originally possessed `G4` before loss in RVB and galliform/pigeon RVGs.
- **Mid $\beta$-hairpin (`LG..V`):** Remarkably, the turn-entry `G` (`HP2`, equivalent to `5JJ2 G175`) is **more conserved in nidovirus/RVB PDEs** (Embeco 55/55, $\alpha$-CoV 10/10, ToV 18/18, RVB 20/20, *Sobecovirus* 1/1) **than in vertebrate AKAP7 itself (`8/30 = 26.7%` `G`**, 8/17 mammals, 0/10 birds — mouse/rat have `Q`, birds have `K/R/Q`), whereas the flanking hydrophobic anchors `HP1` (`F` 30/30 AKAP7; `L/M/F` 99.4% viral) and `HP3` (`V` 29/30 AKAP7; 93.7% viral) are the truly universal structural anchors.

---

## 2. Non-AKAP7 2H-PDE Superfamily Outgroups (3D-Anchored via `USalign`)

To separate strictly AKAP7-family motifs from pan-2H-PDE superfamily motifs, all four non-AKAP7 outgroups were structurally aligned onto Human AKAP7 (`5JJ2_raw.pdb`, chain A, AA 76–286) using `USalign` (full table in `outgroup_3d_alignment_summary.csv`):

| Protein (UniProt / Structure) | `USalign` $L_{\text{ali}}$ / RMSD / TM$_{\text{qry}}$ | `[−3..−1]` (`DYQ`) | `PxxF` (`PNYF`) | Cat-1 (`SFHITL`) | Mid HP (`FG..VKLA`) | `(R/Q)xxG` (`QEKG`) | R-loop (`VGESR`) | Cat-2 (`PHLTF`) | Verdict |
|---|---:|---|---|---|---|---|---|---|---|
| **Human AKAP7** (`Q9P0M2` / `5JJ2`) | ref (211 aa) | `DYQ` | `PNYF` | `SFHITL` | `FG..VKLA` | `QEKG` | `VGESR` | `PHLTF` | AKAP7 canonical |
| **MHV NS2** (Embeco / `4Z5V`) | 149 / 2.45 Å / 0.776 | *(disordered)* `ADK` | `PNHF` | `APHVSI` | `LG..LDVR` | `RRRG` | `ADQSR` | `PHCTV` | All 4 AKAP7 motifs + `ADK`/`Q` |
| **RVA VP3** (RVA / `4RPT`) | 143 / 2.74 Å / 0.790 | `ADD` | `PNYF` | `IPHLTF` | `LS..VANV` | `YKSQ` | `FGQSR` | `PHITL` | `PxxF`, HP, R-loop + `ADD`/`Q`; `Q785` replaces `G` |
| **Soracovirus** (`KY370053` / AF2) | 162 / 4.05 Å / 0.492 | `-RT` (`IRT`) | `VTHY` | `NMHVTL` | `FG..LTVG` | `CSWG` | `CESRD` *(AF3 disordered)* | `AHLKI` | Degraded/inactive (`HLKI`, AF3 R-loop pLDDT 23.5–44.0) |
| **Yeast `CPD1`** (`P53314` / AF v6) | 176 / 3.89 Å / 0.569 | `---` | `MAIA` | `EPHVTV` | `GK..LEC-` | `VEID` | `RAW-E` | `PHVSL` | **Pan-2H-PDE Cat-1/2 only** |
| **Human `USB1`** (`Q9BQ65` / `4H7W`) | 171 / 2.82 Å / 0.748 | `--N` | `WATH` | `VFHLSL` | `YT..LEV-` | `EEFN` | `TFY-Q` | `FHLSL` | **Pan-2H-PDE Cat-1/2 only** |
| **Human `CNPase`** (`P09543` / `1WOJ`) | 143 / 4.16 Å / 0.487 | `---` | `-PLY` (`PLYF` +1 shift) | `VLHCTT` | `-T..ARVE` | `----` | `DVDKL` (`RGSR` short) | `AHITL` | **Pan-2H-PDE Cat-1/2** + divergent `PLYF` / short `RGSRAH` |
| **Phage `Acb1`** (`A0A868BQY3` / `7T26`; T4 `P04533`) | 132 / 3.18 Å / 0.723 | `---` | `SGLY` | `KLHTTI` | `VF..LEM-` | `A---` | `SYDYP` | `PHITL` | **Pan-2H-PDE Cat-1/2 only** (5-aa deletion across R-loop) |

**Key takeaway:** Despite high fold similarity (TM-scores 0.57–0.75 for `CPD1`, `USB1`, and `Acb1`), **zero non-AKAP7 2H-PDEs** possess the AKAP7-family quadruple signature (`PxxF` + mid $\beta$-hairpin + `(R/Q)xxG` + 5-aa `x-G-[E/Q]-S-R` R-loop), and **zero** possess `A-(D/E)-x`. *(Note on phage `Acb1`: although T4 `P04533` has `R97-A-L-G100` / FBB1 `K98-A-L-G101` 16 residues before Cat-2 `H113`/`H114`, `USalign` confirms it is shifted 3 residues earlier into the preceding helix and followed by a 5-aa deletion replacing `K-G-I-L-V`, recognizing adenosine via C-terminal `Y141` rather than an AKAP7 R-loop.)*

---

## 3. Co-evolution Analysis Avoiding Phylogenetic Pseudoreplication & Complete Exception Scan

### 3.1 Independent Evolutionary Acquisitions Test

Testing `A-(D/E)-x` $\times$ R-loop `Q` across all 204 non-degraded tips without phylogenetic control yields `[[146, 0], [1, 57]]` ($p = 3.06 \times 10^{-50}$), which is **severely pseudoreplicated** because tips within each clade descend from a single host-to-virus capture. Collapsing strictly to **independent evolutionary acquisitions** eliminates pseudoreplication:

| Test Scope | Lineages with `A-(D/E)-x` + R-loop `Q` | Lineages with Neither | Discordant Lineages | 2×2 Table | Exact Two-Sided Fisher $p$ |
|---|---|---|---|---|---|
| **Primary — 6 established independent lineages (5 viral captures + AKAP7)** | Embeco+$\alpha$-CoV, ToV, RVA, RVB/G (**4**) | Vertebrate AKAP7, Merbecovirus (**2**) | **0** | `[[4, 0], [0, 2]]` | **$0.0667$** ($1/15$) |
| **Established viral captures only ($N=5$, excl. AKAP7)** | Embeco+$\alpha$-CoV, ToV, RVA, RVB/G (**4**) | Merbecovirus (**1**) | **0** | `[[4, 0], [0, 1]]` | $0.2000$ ($1/5$) |
| **Conditional sensitivity — 7 lineages (ONLY if *Sobecovirus* is an independent 6th host capture)** | Embeco+$\alpha$-CoV, ToV, RVA, RVB/G, *Sobecovirus* (**5**) | Vertebrate AKAP7, Merbecovirus (**2**) | **0** | `[[5, 0], [0, 2]]` | **$0.0476^*$** ($1/21$) |
| *Naive tip-level (PSEUDOREPLICATED, $N=204$, excl. Soracovirus)* | *146 tips* | *57 tips* | *1 (`KY055418`: `AGD`+`FGQSR`)* | *`[[146, 0], [1, 57]]`* | *$3.06 \times 10^{-50}$ (invalid)* |

**Caveats & interpretation:**
- Across the **6 established independent lineages**, concordance is perfect (`4/4` vs. `0/2`, $\Phi = 1.0$, $\text{OR} = \infty$, zero discordant lineages), but the exact two-sided Fisher test ($p = 0.0667$) is bounded above `0.05` purely by small $N = 6$.
- Reaching $p = 0.0476$ ($N = 7$) is **strictly conditional** on *Sobecovirus* `PX207553.1` (`A79-E80-V81` + `F184-G185-Q186-K187-R188`) representing an independent 6th host capture — an evolutionary placement that remains unresolved in Finding 2 (0/6 3D-anchored AU topology hypotheses rejected; shares mosaic RVA-like motifs).
- *Soracovirus* `KY370053` ORF4 is **strictly excluded** from Fisher tests because it is an unplaced, catalytically dead (`HLKI`) singleton whose AF3 models collapse into disorder across the R-loop (`pLDDT 23.5–44.0`) and whose `USalign` register (`CESRD`) does not place `E` on R-loop pos 3.

### 3.2 Complete Within-Clade Exception Scan (All 173 ViralPDEs + *Sobecovirus* + *Soracovirus*)

Every individual sequence deviating from `A` at `−3`, `D/E` at `−2`, or `Q` at R-loop pos 3 (plus all secondary catalytic/motif exceptions) is cataloged in `coevolution_lineage_and_exception_audit.csv` (and zero motif columns across all 173 `ViralPDEs.fasta` sequences contain internal `X` characters; only Embeco `OM480511_-_Orf2` has 3 non-motif internal `X`s at alignment columns 133, 151, 163):

1. **Non-Merbeco active-architecture viral tips ($n=147$: Embeco 55, $\alpha$-CoV 10, ToV 18, RVA 35, RVB 20, RVG 8, *Sobecovirus* 1):**
   - **Deviations from `A` at `−3`:** **0 / 147 (0.0%)** — completely invariant.
   - **Deviations from `Q` at R-loop pos 3:** **0 / 147 (0.0%)** — completely invariant.
   - **Deviations from `D/E` at `−2`:** **EXACTLY 1 / 147 (0.68%)**:
     - **`KY055418`** (Rotavirus A strain `RVA/Pig-wt/UGA/BUW-14-A008/2014/G12P8`, Ugandan asymptomatic pig): `up3 = AGD`, `PxxF = PGNF`, `RxxG = YRNH`, **`R-loop = FGQSR`** (retains `Q`), `Cat-1 = PHLT`, `Cat-2 = HITL`.
     - **Important artifact caveat:** Direct comparison of `KY055418` against its near-identical sister `HM534674` (`129/142 = 90.8%` identical across the PDE domain) reveals that **11 of 13 total mismatches cluster within N-terminal residues 2–21** (positions `2, 5, 6, 14–21`: `AGD-PGNF...RSEEHTPC` vs. universal RVA `ADD-PNYF...NIPYEYDV`, with only 2 substitutions across the remaining 121 residues at positions `52` and `135`). This localized 20-aa mismatch cluster raises a strong possibility of a **single-isolate sequencing or assembly artifact** rather than a confirmed viable natural `D→G` escape variant.
   - **Within-clade co-variation verdict:** Because R-loop pos 3 has **zero variance (`0/147` exceptions)** and `[−3, −2]` has at most a single potentially artifactual `D→G` singleton (`KY055418`) unaccompanied by any R-loop change, there is **no within-clade toggling**; both poles are fixed under intense purifying selection within every `A-(D/E)-x`+`Q` clade, and all co-variation is **macro-evolutionary between captures**.
2. **Merbecovirus tips ($n=27$):**
   - **27/27** deviate from `A` at `−3` (**0/27 `A`**) and **27/27** deviate from `Q` at R-loop pos 3 (**0/27 `Q`**, **0/27 `E`**; pos 3 is `N` in 19, `H` in 7, `S` in 1).
   - **3/27** monophyletic HKU5-clade tips (`HKU5`, `KJ473820`, `MN611520`) carry `E` at `−2` (`up3 = CEK`) with `R-loop = VYHTG`/`LYHTG` (no `A` at `−3`, no `Q` at pos 3, no `R` at pos 5); `ON378807` has `DLQ` (`D` at `−3`, not `−2`) with `QHHTQ`.
   - Only **2/27** (`MERSr-CoV_Hsavii` `ISQ` and `MERSr-CoV_Pkuhlii` `TSQ`) retain `R` at R-loop pos 5 (`LYNSR`).
3. ***Soracovirus* (`KY370053` ORF4, $n=1$, excluded from Fisher tests):**
   - `USalign` 3D register: `up3 = IRT` (`-RT`), `PxxF = VTHY`, `RxxG = CSWG`, `R-loop = CESRD` (disordered in AF3, `pLDDT 23.5–44.0`), `Cat-1 = HVTL`, `Cat-2 = HLKI` (catalytically inactivated).
4. **Notable Secondary Motif Exceptions across ViralPDEs (173):**
   - **Cat-1 inactivation (1/173):** Embecovirus `MZ328295_-_NS2a_CDS` (`Cat-1 = HVII`, `S→I`; retains canonical `Cat-2 = HCTV`, `ADK`, `VDQSR`).
   - **Cat-2 inactivation (5/173, all in RVG):** `NC_021589`, `KJ752086`, `KY689678` (`HMNV`) and `KC876012`, `MF768266` (`HMRV`), all retaining `ADx` and `CQQSR` (whereas duck RVGs `MT894415`/`MW388695` have active `HMTI` + `RRAG` + `CQQHR` and avocet `MH453852` has `HMSV` + `CQQSR`).
   - **`(R/Q)xxG` `G4` singletons in nidoviruses:** Embeco `MH687968` (`RRRD`), $\alpha$-CoV `MZ577265` (`REAF`), Merbeco `MOW_BatCoV15-22` (`RVHA`).

---

## 4. Formal Test of the 2024 "AKAP7 N-Terminal Collapse (AA 1–48)" Hypothesis

Goldstein & Elde (2024, *PNAS* 121:e2312691121, p. 3) hypothesized that viral `AD(D/K/Q)` is *"a remnant of N-terminal truncation"* of mammalian AKAP7 AA 1–48 (referencing mouse AKAP7$\gamma$ `NP_061217`, where the NLS `KKRKKAKK` occupies AA 40–47 and `D48-Y49-Q50` precedes `P51-N52-Y53-F54`), on the grounds that `A, D, K, Q` are enriched in AKAP7 AA 1–48. We tested this hypothesis across four orthogonal lines of evidence.

### 4.1 Test 1 — Residue-by-Residue Enrichment Audit across All 30 Vertebrate AKAP7 N-Termini

We quantified `A, D, E, K, Q` individually and pooled (`A+D`, `A+D+K+Q`), plus contiguous `AD`/`AE` dipeptides, in (i) the **conserved proximal N-terminus** homologous to mouse AA 1–48 (`[M/L/I/K/T/E][P/L]F[A/V]..D`, ending 2 aa before `PNYF`, present across all 30 vertebrates; `45 aa` `MPFA..D82` in human `Q9P0M2`, `48 aa` `MPFA..D48` in mouse `NP_061217`) and (ii) the **full pre-`PNYF` N-terminus**, comparing against both the **paired AKAP7 PDE core domain** (205 aa, paired Wilcoxon signed-rank test) and **UniProtKB/Swiss-Prot proteome background** (exact two-sided binomial test; full per-species table in `akap7_nterm_collapse_test.csv`):

| Dataset & Region | Total AA | `A` % (vs 8.25% bg; fold; binom $p$) | `D` % (vs 5.46% bg; fold; binom $p$) | `K` % (vs 5.80% bg; fold; binom $p$) | `Q` % (vs 3.93% bg; fold; binom $p$) | Pooled `ADKQ` % (vs 23.44% bg; $p$) | Contiguous `AD` Dipeptides (0-AD species) |
|---|---:|---|---|---|---|---|---|
| **Mouse `NP_061217` AA 1–48** | 48 | **8.33%** ($1.01\times$, $p=1.00$) | **16.67%** ($3.05\times$, $p=0.0042$) | **18.75%** ($3.23\times$, $p=0.0016$) | **4.17%** ($1.06\times$, $p=0.71$) | 47.92% ($2.04\times$, $p=2.2\times 10^{-4}$) | **0** |
| **Human `Q9P0M2` AA 38–82 (prox)** | 45 | **2.22%** ($0.27\times$, $p=0.18$) | **13.33%** ($2.44\times$, $p=0.035$) | **17.78%** ($3.07\times$, $p=0.0040$) | **8.89%** ($2.26\times$, $p=0.10$) | 42.22% ($1.80\times$, $p=0.0072$) | **0** |
| **Human `Q9P0M2` AA 1–84 (full)** | 84 | **3.57%** ($0.43\times$, $p=0.16$) | **9.52%** ($1.74\times$, $p=0.14$) | **13.10%** ($2.26\times$, $p=0.0092$) | **5.95%** ($1.51\times$, $p=0.39$) | 32.14% ($1.37\times$, $p=0.070$) | **0** |
| **Mammals ($n=17$) proximal N-term** | 785 | **3.18%** (med 2.22%; **$0.39\times$ DEPLETED**, $p=8.6\times 10^{-9}$; vs core 4.16% Wilcoxon $p=0.0669$) | **12.99%** ($2.38\times$, $p=1.2\times 10^{-15}$) | **19.49%** ($3.36\times$, $p=1.8\times 10^{-39}$) | **4.20%** ($1.07\times$, $p=0.65$) | 39.87% ($1.70\times$, $p=1.7\times 10^{-24}$) | **0** (**17/17** have zero `AD`!) |
| **All 30 Vertebrates proximal N-term** | 1,382 | **3.69%** (med 2.22%; **$0.45\times$ DEPLETED**, $p=1.1\times 10^{-11}$; vs core 4.80% Wilcoxon $p=0.0092$) | **9.91%** ($1.82\times$, $p=4.6\times 10^{-11}$) | **20.12%** ($3.47\times$, $p=2.7\times 10^{-73}$) | **3.18%** ($0.81\times$, $p=0.17$; vs core 4.18% Wilcoxon $p=9.6\times 10^{-4}$) | 36.90% ($1.57\times$, $p=3.3\times 10^{-29}$) | **4** (**26/30** have zero `AD`!) |
| **Mammals ($n=17$) full pre-`PNYF`** | 1,617 | **8.23%** (med 6.10%; $1.00\times$, $p=1.00$) | **8.23%** ($1.51\times$, $p=5.0\times 10^{-6}$) | **10.88%** ($1.88\times$, $p=3.8\times 10^{-15}$) | **3.77%** ($0.96\times$, $p=0.80$) | 31.11% ($1.33\times$, $p=2.0\times 10^{-12}$) | **5** (14/17 have zero `AD`; rat/horse/pig only) |
| **All 30 Vertebrates full pre-`PNYF`** | 3,377 | **9.03%** (med 6.24%; $1.09\times$, $p=0.104$) | **5.98%** ($1.10\times$, $p=0.185$) | **11.52%** ($1.99\times$, $p=1.5\times 10^{-36}$) | **3.97%** ($1.01\times$, $p=0.89$) | 30.50% ($1.30\times$, $p=6.1\times 10^{-21}$) | **19** (17/30 have zero `AD`) |

**Result (with exact guardrails):** Pooled `ADKQ` enrichment in mammalian AKAP7 AA 1–48 is an **aggregation artifact** driven exclusively by NLS `K` (`19.49%`) and acidic-patch `D` (`12.99%`). **`Q` is never enriched**, while **`A` — the sole 100.0% invariant viral residue at `−3` (147/147) — is unenriched in mouse AA 1–48 (`8.33%`, $1.01\times$ Swiss-Prot background; $1.90\times$ mouse core `4.39%`) and in full pre-`PNYF` mammalian N-termini (`8.23%`, $1.00\times$ bg, $p=1.00$), and is 2.6-fold depleted across the conserved mammalian proximal cassette (`3.18%`, $p = 8.64 \times 10^{-9}$; paired Wilcoxon vs. PDE core $p = 0.0669$ in mammals, $p = 0.0092$ across all 30 vertebrates).** Crucially, contiguous **`AD` (and `AE`) dipeptides occur zero times across all 17 mammals** (`0/785` aa in the conserved proximal cassette, including `0` in mouse AA 1–48 and `0` in human AA 1–84).

### 4.2 Test 2 — Human & Mouse `AKAP7` Exon–Intron Boundary Audit

Exact genomic-to-protein exon mappings fetched from Ensembl (`akap7_exon_boundaries.json`):

| Transcript | Exon 2 (CDS / AA span) | **Exon 3 (CDS / AA span)** | Exon 4 (CDS / AA span) | Position of NLS, `DYQ`, `PNYF` |
|---|---|---|---|---|
| **Human `AKAP7`$\delta$** (`ENST00000431975`, 348 aa, chr6+) | `ENSE00003567883` (nt 20–151, AA 7–51) | **`ENSE00003694064` (140 bp; nt 152–291, AA 51–97, end phase 0)** | `ENSE00003637531` (nt 292–428, AA 98–143) | **ALL on Exon 3:** NLS AA 74–81, `DYQ` AA 82–84, `PNYF` AA 85–88 (34 aa after Exon 2\|3; 9 aa before Exon 3\|4) |
| **Mouse `Akap7`$\gamma$** (`ENSMUST00000041984`, 314 aa, chr10−) | `ENSMUSE00001242476` (nt 1–40, AA 1–14) | **`ENSMUSE00000437480` (149 bp; nt 41–189, AA 14–63, end phase 0)** | `ENSMUSE00000311353` (nt 190–326, AA 64–109) | **ALL on Exon 3:** NLS AA 40–47, `DYQ` AA 48–50, `PNYF` AA 51–54 (37 aa after Exon 2\|3; 9 aa before Exon 3\|4) |

**Result:** **No exon boundary separates the NLS, `DYQ`, and `PNYF`**, ruling out host exon-skipping or canonical splice-boundary clipping at `[−3, −2, −1]` (while intra-exonic non-homologous RNA recombination remains formally possible during capture, it is independently excluded as the source of `A-(D/E)-x` by the absence of `AD` dipeptides and by viral genomic context below).

### 4.3 Test 3 — Full-Length Viral Genomic & Polyprotein Context Across All Clades

Full verified table in `viral_genomic_context_table.csv`:

| Clade | Independent Capture | Full-Length Locus & Architecture | Full Len (aa) | `[−3..−1]` Position (aa) | Upstream AA Before `[−3]` | Context Sequence | `A-(D/E)-x`? | R-loop `Q`? |
|---|---|---|---:|---:|---:|---|:-:|:-:|
| **Embeco** (`NC_001846` MHV) | Capture 1 | Autonomous ORF2a (NS2) | 261 | 4–6 | 3–6 | `MAF \| ADK \| PNHF` | **Yes** | **Yes** |
| **Rodent $\alpha$-CoV** (`MT820626`) | HGT from Cap. 1 | Autonomous ORF2 (NS2) | 274 | 4–6 | 3 | `MAF \| ADK \| PTHF` | **Yes** | **Yes** |
| **Torovirus** (`NC_007447` Breda) | Capture 2 | **Internal C-term of ORF1a (`pp1a`/`pp1ab`)** | **4,445** | **4,279–4,281** | **4,278** *(6 aa post-Mpro `Q4272\|S`)* | `...PIFQ\|SQSVAY \| ADE \| PTHF` | **Yes** | **Yes** |
| **RVA** (`AB792646` / `4RPT` / `6O6B`) | Capture 3 | **Internal C-term of VP3 (uncut fusion)** | **835** | **694–696** | **693** | `...NKVYSITY \| ADD \| PNYF` | **Yes** | **Yes** |
| **RVB** (`GU391303`) | Capture 4 | **Internal C-term of VP3 (uncut fusion)** | **763** | **649–651** | **648** | `...SNLVTNKF \| ADD \| PKFA` | **Yes** | **Yes** |
| **RVG** (`NC_021589`) | Capture 4 | **Internal C-term of VP3 (uncut fusion)** | **768** | **653–655** | **652** | `...DLIECSGI \| ADY \| PQYY` | **Yes** | **Yes** |
| ***Sobecovirus*** (`PX207553.1`) | *Unresolved (putative Cap. 6)* | **Autonomous ORF3a w/ 78-aa N-ext** | **250** | **79–81** | **78** | `...RYDVEALR \| AEV \| PTHF` | **Yes** | **Yes** |
| **Merbeco** (`NC_019843` MERS) | Capture 5 | Autonomous ORF4b w/ 52–91 aa NLS N-term | 246 | 50–52 | 49–88 | `...RHEDLSV \| IVQ \| PTHY` | **No** | **No** |
| ***Soracovirus*** (`KY370053`) | *Unplaced degraded singleton* | Autonomous ORF4 (short N-term; inactive Cat-2) | 249 | 3–5 | 2 | `MK \| IRT \| VTHY` | **No** | **No** |

**Result:** Only **1 of 4** established independent `A-(D/E)-x` captures (Embeco+$\alpha$-CoV NS2) is an autonomous short-N-terminal ORF. **3 of 4** established captures (`RVA` VP3 AA 694; `RVB/G` VP3 AA 649–653 — both uncut continuous VP3 fusions — plus `ToV` encoded internally at ORF1a AA 4,279, cleaved 6 aa upstream by Mpro), together with ***Sobecovirus* ORF3a** (which retains an intact 78-aa N-terminal extension upstream of `A79-E80-V81-P82-T-H-F`, making **4 of 5** if *Sobecovirus* is an independent capture), are **not** N-terminally truncated autonomous ORFs. Conversely, *Soracovirus* `KY370053` has a short N-terminus (`M1-K2-I3-R4-T5`) yet lacks `A-(D/E)-x`.

### 4.4 Honest Verdict: N-Terminal Collapse vs. Convergent Selection

**Verdict: The 2024 "AKAP7 N-terminal collapse (AA 1–48)" hypothesis is quantitatively and mechanistically refuted; the `A-(D/E)-x` + R-loop `E→Q` pair is best explained by convergent structural selection across independent viral PDE captures.**

Five converging lines of evidence rule out an N-terminal collapse origin:
1. **No `A` enrichment and zero `AD` dipeptides:** `A` at `−3` (`147/147 = 100%` in viruses) is unenriched in mouse AA 1–48 (`8.33%`) and full mammalian pre-`PNYF` N-termini (`8.23%`), 2.6-fold depleted across the conserved mammalian proximal cassette (`3.18%`, $p = 8.6 \times 10^{-9}$), and contiguous `AD` dipeptides are absent in **17/17 mammals** (`0/785` aa).
2. **Unbroken Exon 3:** No exon boundary separates the AKAP7 NLS, `DYQ`, and `PNYF` in human or mouse, ruling out splice-boundary truncation.
3. **Non-truncated viral domain contexts:** `3/4` established `A-(D/E)-x` captures (`RVA` and `RVB/G` uncut VP3 fusions; `ToV` internally encoded in ORF1a with a 6-aa post-Mpro linker) — plus *Sobecovirus* ORF3a with its 78-aa N-terminal extension (`4/5` if independent) — are not N-terminally collapsed ORFs.
4. **Positional asymmetry (`−3 = A` 100%, `−2 = D/E` 99.3%, `−1` highly variable):** Reflects position-specific structural constraint rather than stochastic deletion remnants.
5. **100% lineage-level concordance with a distal non-adjacent switch (`E→Q` at R-loop pos 3, ~128 aa downstream; exact Fisher $p = 0.0667$ across 6 established lineages, $p = 0.0476$ conditionally across 7 if *Sobecovirus* is independent):** Directly links `[−3, −2]` to R-loop remodeling (whose state-dependent experimental vs. AF3 contact geometry is audited in `results/ws4_motif_coevolution/struct/STRUCT_3D_REPORT.md`, alongside wet-lab boundaries from `Gusho et al. 2014` and `Roth-Cross et al. 2009` in `results/ws4_motif_coevolution/lit/LIT_MOTIF_AUDIT.md`).
