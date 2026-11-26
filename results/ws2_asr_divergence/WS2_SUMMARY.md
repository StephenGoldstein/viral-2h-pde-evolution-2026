# Workstream 2 Summary — Honest AKAP7 Divergence Audit, FastML Posterior Audit & ASR Rooting-Circularity Experiment

**Reanalysis Target:** Goldstein SA & Elde NC (2024), *"Recurrent viral capture of cellular phosphodiesterases that antagonize OAS-RNase L"*, *PNAS* **121(5):e2312691121** (DOI: [10.1073/pnas.2312691121](https://doi.org/10.1073/pnas.2312691121)).

All analyses executed inside conda environment `pnas2024_reanalysis` (IQ-TREE 3.1.4 `-T 2`, MAFFT 7 L-INS-i, US-align 20241108, Biopython, DendroPy, SciPy). Every table, statistic, and figure panel reads directly from saved empirical CSV/JSON outputs in this directory (zero synthetic or simulated plot data; `{'-', 'X', 'x', '?', '.', '*'}` strictly excluded from all clean sequence metrics).

---

## Executive Headline Findings

1. **Triple AKAP7 Provenance Twist (`2VFK` = Rat, Deposited `*_AKAP.fasta` = Mouse, Paper Text = Human):**
   - All five deposited clade alignments (`*_AKAP.fasta`) use **mouse (*Mus musculus*) Akap7 (`NM_018747.5` / `NP_061217.3`, 314 aa)**, sliced unevenly to **82–177 aa** (with 28–185 internal mouse PDE/C-term residues deleted, or 28–232 raw MAFFT span including N-term res 2–59 mapped before grafted `ADD`/`ADQ`) — NOT full-length human HsAKAP7 (`NP_057461.2` / UniProt `Q9P0M2`, 348 aa; 205-aa central PDE domain res 83–287).
   - **Forensic PDB discovery:** Crystal structure **`2VFK` chain A** (res 88–292, 205 aa; Gold et al. 2008), though annotated `SOURCE: HOMO SAPIENS` in the PDB header and treated as human HsAKAP7 in both the 2024 paper and Claude's prior reanalysis, is **100.0% (205/205 aa) identical to rat (*Rattus norvegicus*) AKAP7/AKAP18δ (`Q6JP77` res 88–292)** — sharing **96.1% (197/205, 8 diffs)** identity with mouse `NP_061217.3` (res 49–253) and only **83.4% (171/205, 34 diffs)** with true human `NP_057461.2` (res 83–287). All cross-clade benchmarks below are therefore reported against **all three** canonical 205-aa orthologs (`2VFK` Rat, Mouse `NP_061217.3`, Human `NP_057461.2`).
   - **Manual `ADD`/`ADQ`/`PKYF` outgroup grafting:** Native mouse, rat, and human AKAP7 have **zero** `ADD`/`ADK`/`ADQ` motifs adjacent to `PNYFL` (the native flanking sequence is `KRKK(A/R)KKDYQ-PNYFL`; only a single `ADQ` occurs in human at extreme C-terminal res 336). Yet the deposited `NM_018747` outgroup had **`ADD` manually prepended in `RVA_AKAP.fasta`**, **`ADDPKYF` (`ADD` + `N→K` mutation) grafted in `RVBG_AKAP.fasta`**, and **`ADQ` manually prepended in `ToV_AKAP.fasta`**, artificially adding 3–4 identical residues to viral comparisons and seeding FastML with synthetic outgroup states.

2. **Exact Forensic Reproduction of Claude's `'X' == 'X'` Bug & Collapse of the RVA/ToV "48–49% Identity" Illusion:**
   - Counting Geneious `'X'` padding as matching residues (`'X' == 'X'`) reproduces **all 10** of Claude's reported clade mean/max numbers to the rounded integer (e.g., Embeco `17.4%/46.7%` vs Claude `17%/47%`, driven by **`OM937885_-_NS2_CDS`** having **96 false `'X' == 'X'` matches** out of 127 total; clean identity of `OM937885` is **`27.68%`**, and clean Embeco mean/max is **`25.13% / 28.57%` (`KY370052`)**).
   - Eliminating unequal column slicing via **US-align structure-anchored projection onto full-length 205-aa AKAP7** collapses the apparent 49.4% deposited identity of RVA and ToV by **−31.3 pp** and **−28.2 pp**, respectively (full structural overlap vs `2VFK`: **ToV `21.2%`**, **RVA `18.1%`**, **Rodent α-CoV `17.4%`**, **Embeco `17.1%`**, **RVB/G `15.2%`**, **Shrew α-CoV ORF4 `14.7%`**, **Merbeco `14.3%`**).
   - On a strictly matched **79-aa Universal Catalytic Core** (`d < 5.0 Å` shared across all 5 capture roots + `2VFK`), extant clades separate cleanly but far more modestly (**ToV `24.7%` > RVA `22.3%` > Embeco `21.3%` ≈ Rodent α-CoV `21.0%` > Shrew ORF4 `20.5%` > RVB/G `17.9%` > Merbeco `15.2%`**; identical ranking against true human `NP_057461.2`). Remarkably, four ancestral clade roots (**`AncToV`, `AncRVA`, `AncEmbeco`, `AncAlphaCoV`**) converge to the **exact same `26.6%` (21/79 aa)** identity on this universal core (with `AncRVBG = 21.5%`, `AncMerbeco = 20.2%`), proving that the paper's published spread (`AncToV 39.4%` / `AncRVA 35.9%` / `AncRVBG 34.8%` vs `AncEmbeco 27.3%`) was substantially amplified by unequal alignment coverage.

3. **FastML Posterior Probability Audit — Deep Uncertainty in `AncMerbeco` (`N1`) & `AncRVBG` (`N1`):**
   - Every deposited `Anc*.fasta` matches its FastML `*_outFile_seq_marginal.txt` ungapped node **100.0% identically** (`AncEmbeco=N1`, `AncMerbeco=N1`, `AncRVA=N1`, `AncRVBG=N1`, `AncToV=N1`). Critically, in **all 5 clades**, FastML reconstructed `N1` as a **trifurcating root with `NM_018747` attached directly as a daughter branch**.
   - In **`AncMerbeco` (`N1`, 246 aa)**, mean marginal PP is only **`0.6703`** (median `0.6816`): only **`23.2%`** of residues reach PP ≥ 0.90, **`48.8%`** reach PP ≥ 0.70, and **`30.5%` (75/246 residues)** fall **below PP 0.50** (more likely wrong than right!). Catalytic His residues are well supported (`H96 = 0.958`, `H179 = 0.958`), while FastML PP correlates significantly with AF2 pLDDT (`ρ = +0.2415, p = 1.31 × 10⁻⁴`; `pLDDT < 70` mean PP = `0.630` vs `≥ 70` = `0.689`, Mann-Whitney `p = 0.030`), yet deep uncertainty persists across the folded core (residues 61–246 mean PP = `0.669`).
   - In **`AncRVBG` (`N1`, 115 aa)**, mean marginal PP is **`0.7727`** (`48.7%` ≥ 0.90, **`19.1%` [22/115] < 0.50**), while catalytic motifs are well resolved (`H16 = 0.985`, `H88 = 0.985`, **`T90 = 0.882`**). Shallower clade ancestors are far better resolved (`AncMERS N13 = 0.979`, `AncHKU25 N16 = 0.939`, `AncHKU4 N5 = 0.910`, `AncRVG_Chicken N4 = 0.917`, `AncRVG_Waterbird N3 = 1.000`).
   - `Merbeco_outFile_seq_marginal.txt` has **337 columns** vs **314** in `Merbeco_AKAP.fasta` (all 28 tip real sequences identical); the 28 all-`'X'`/gap columns collapse to the exact JTT stationary equilibrium prior (`max PP = p(L) = 0.091904`), though FastML's indel reconstruction stripped all 28 from ungapped `N1` (`0` leaked into `AncMerbeco.fasta`).

4. **ASR Rooting-Circularity Experiment (IQ-TREE 3 `-m MFP -asr` WITH vs WITHOUT AKAP7 Outgroup):**
   - Using a mathematically verified zero-information root probe (`max|ΔPP| ≤ 3.6 × 10⁻⁴` across all shared internal viral nodes) to reconstruct the exact basal viral MRCA **completely without AKAP7**, we find that **BOTH genuine viral evolutionary rewind AND systematic outgroup-pull circularity are real**:
     - **Pure Outgroup-Pull Circularity (same viral topology & basal split):** In **Track I (deposited alignments, 578 sites across 5 clades)**, adding `NM_018747` pulls **`18` sites TO match AKAP7 vs `0` sites away (`18 vs 0`, exact binomial `p = 7.63 × 10⁻⁶`)**, inflating root identity by **`+2.4` to `+3.6 pp`** in every clade (mean **`+3.03 pp`** out of **`+5.98 pp`** total apparent gain = **`50.7%`** of the published deep-node jump; **`57.3%`** in Merbeco [`p = 0.031`], **`46.8%`** in RVBG, **`43.0%`** in Embeco, **`36.4%`** in RVA, **`94.7%`** in ToV). In **Track II (clean de novo full-length 205-aa `2VFK`, 711 sites)**, adding `2VFK` still pulls **`9 vs 0` sites** (`p = 0.0039`, **`30.0%`** of total gain; **`10 vs 0`**, `p = 0.0020`, **`36.8%`** when scored against true Human `NP_057461.2`). Pull concentrates sharply at the root node `N1` (`0.0 pp` across almost all shallow clades; ≤`+0.58–0.90 pp` at immediate depth-1/2 nodes including `AncHKU4 +0.59 pp`).
     - **Genuine Viral Evolutionary Signal Preserved Without AKAP7:** Even with AKAP7 completely absent, viral-only ancestral reconstruction still recovers a real **`+2.6` to `+4.3 pp`** gain over extant viral means in 4 of 5 clades on Track I fixed topology (mean **`+2.94 pp`**; **`+2.44 pp`** under blind midpoint rooting) and **`+3.23 pp`** mean on Track II fixed topology (**`+2.61 pp`** free midpoint; strongest in `RVBG +4.7 to +5.7 pp`, `RVA +3.8 pp`, `ToV +4.6 pp` fixed).
     - **Outgroup Long-Branch Attraction (LBA) Misrooting:** Under ModelFinder BIC (`LG+G4`), the divergent AKAP7 outgroup misroots `RVBG` inside the 2-taxon Waterbird RVG branch (`[26, 2]` split in both Track I & Track II), whereas viral-only midpoint rooting cleanly recovers the biological **RVG (8) | RVB (20)** basal split on both tracks (and likewise recovers the **HKU4/5 (8) | MERS/Euro/HKU25 (19)** basal split in `Merbeco` on both tracks, whereas Track II `2VFK` suffered `[26, 1]` LBA!).

---

## 1. Forensic Audit of AKAP7 Provenance, Claude's `'X' == 'X'` Bug & Unequal Slicing

### 1.1 Canonical Mammalian AKAP7 205-aa Reference Provenance & Four-Way Live Triple-Check
Verified live on **2026-11-21** across **four independent primary sources** ([ws2_5_akap7_ncbi_triple_check.py](../../scripts/ws2_5_akap7_ncbi_triple_check.py), [akap7_ncbi_triple_check.json](akap7_ncbi_triple_check.json), [akap7_all_isoforms_alignment_check.csv](akap7_all_isoforms_alignment_check.csv), [akap7_provenance_audit.json](akap7_provenance_audit.json), [reference_akap7_sequences.fasta](reference_akap7_sequences.fasta)):

1. **Live RCSB PDB API, mmCIF & PDBe SIFTS Self-Contradiction (`2VFK`, `2VFY`, `2VFL`):** All three crystal structures from Gold et al. (2008) (deposited `2007-11-05`) share the identical 205-aa `SEQRES` (`YQPNYFL...IGEKD`; `2VFK` & `2VFL` chain A `ATOM` = 205 aa res 88–292; `2VFY` apo chain A `ATOM` = 203 aa res 88–290, missing 2 C-terminal disordered residues `KD`). Today (2026), `_entity_src_gen.pdbx_gene_src_scientific_name` / `rcsb_entity_source_organism` in RCSB PDB still carries the depositor-entered error **`HOMO SAPIENS` (`ncbi_taxonomy_id: 9606`)** — **yet in the very same RCSB PDB API JSON (`rcsb_polymer_entity_container_identifiers.uniprot_ids`) and PDBe SIFTS mapping, all three entries (`2VFK`, `2VFY`, `2VFL`) map strictly to `Q6JP77` (`AKA7G_RAT`, *Rattus norvegicus*, TaxID `10116`)**. Local `2VFK.pdb` matches live RCSB `2VFK` chain A `ATOM` 205/205 identically.
2. **Exhaustive Live NCBI RefSeq + UniProt Isoform Check (98 total sequences across Rat, Mouse, Human):**
   - **Rat (*Rattus norvegicus*, NCBI GeneID `361458`, 14 isoforms: 8 RefSeq + 6 UniProt):** **5 isoforms match `2VFK`/`2VFL` `205/205` (`100.00%`, `0` diffs, res `88–292`) and `2VFY` `203/203` (`100.00%`, res `88–290`)**, led by canonical **`NP_001001801.1`** / **`Q6JP77`** (353 aa).
   - **Mouse (*Mus musculus*, NCBI GeneID `432442`, 26 isoforms: 16 RefSeq + 10 UniProt):** `0` exact matches; best match is **`NP_061217.3`** / **`Q7TN79`** (314 aa, live-verified CDS translation of **`NM_018747.5`**) at **`197/205` (`96.10%`, `8` diffs, res `49–253`)**.
   - **Human (*Homo sapiens*, NCBI GeneID `9465`, all 58 isoforms: 33 RefSeq + 25 UniProt splice variants):** **`0` exact matches** — no human isoform or splice variant in NCBI RefSeq or UniProt exceeds **`171/205` (`83.41%`, `34` diffs)** (e.g., canonical isoform γ **`NP_057461.2`** / **`Q9P0M2`** res `83–287`, 348 aa; **`NP_001374789.1`** res `39–243`, 304 aa), definitively ruling out any rare human splice isoform or SNP.
3. **Original Crystallography Paper Confirmation (Gold et al. 2008, *J. Mol. Biol.* 375(5):1329–1343, DOI: [10.1016/j.jmb.2007.11.037](https://doi.org/10.1016/j.jmb.2007.11.037), PMID `18082768`, PMCID `PMC3188456`):** Both Results and Materials & Methods explicitly report cloning and expressing **rat AKAP18δ** (*"Three constructs of **rat AKAP18δ (IMAGE I.D. 7315112)** spanning the full-length protein (**1–353**), central domain (**76–292**, AKAP18 CD) and an N-terminal truncate (76–353) were cloned into pGEX6P1 ... PDB accession codes: **2VFY** (APO), **2VFK** (5'AMP complex), **2VFL** (5'CMP complex)"*). *(Note: `PMID 18155726` is an unrelated penicillin-binding protein paper; Gold et al. 2008 is `PMID 18082768`.)*

| Reference Pair (205-aa 2H-PE Core Domain) | Identical / 205 | % Identity | Substitutions |
|---|---:|---:|---:|
| **`2VFK` / `2VFL` chain A (res 88–292) vs Rat `Q6JP77` / `NP_001001801.1` (res 88–292)** | **205 / 205** | **100.00%** | **0** |
| `2VFK` chain A vs Mouse `NP_061217.3` / `NM_018747.5` (res 49–253) | 197 / 205 | 96.10% | 8 |
| `2VFK` chain A vs Human `NP_057461.2` / `Q9P0M2` (res 83–287) | 171 / 205 | 83.41% | 34 |
| Mouse `NP_061217.3` vs Human `NP_057461.2` | 171 / 205 | 83.41% | 34 |

### 1.2 Unequal Slicing & Manual `ADD`/`ADQ`/`PKYF` Edits in Deposited `*_AKAP.fasta`
Mapping every non-`X`, non-gap residue of `NM_018747_-_Akap7_FL` in the 5 deposited clade alignments onto canonical full-length Mouse `NP_061217.3` (**314 aa**; PDE domain = res 49–253):

| Deposited File | Cols | AKAP Real aa | AKAP `'X'` | Raw MAFFT Mouse Span* | Exact Match to Mouse | Raw Internal Mouse Res Deleted* | Extends Past PDE (res >253) | Manual N-Term Edit / Graft |
|---|---:|---:|---:|---|---:|---:|---:|---|
| `Embeco_AKAP.fasta` | 306 | 115 | 174 | 51–193 | 115 / 115 | 28 | 0 | None (clean start `PNYFL`) |
| `Merbeco_AKAP.fasta` | 314 | 177 | 119 | 50–281 | 177 / 177 | 55 | 25 aa (PKA helix) | None (clean start `QPNYFL`) |
| `RVA_AKAP.fasta` | 142 | **82** | 11 | 1–314* (PDE core 51–188) | 77 / 82 | **232*** (185 excl. res 3–49) | 6 aa (`LSFNNRK`) | **Prepended `ADD`** (`ADDPNYFL...`; viral cons `ADD` 34/34) |
| `RVBG_AKAP.fasta` | 116 | 112 | 0 | 1–262* (PDE core 64–253) | 106 / 112 | 150* (92 excl. res 2–59) | 9 aa (`RREPEDAEL`) | **Grafted `ADDPKYF`** (`ADD` + `N→K` matching RVB/G `ADDPK`) |
| `ToV_AKAP.fasta` | 141 | 103 | 4 | 1–231* (PDE core 51–231) | 91 / 103 | 128* (81 excl. res 3–49) | 0 | **Prepended `ADQ`** (`ADQPNYFL...`; viral cons `ADQ` 13/18) |

*\*Note on raw MAFFT spans: In `RVA_AKAP`, `RVBG_AKAP`, and `ToV_AKAP`, global MAFFT-L-INS-i aligns the non-native manually prepended N-terminal `ADD`/`ADQ` motif onto Mouse N-terminal residues `M1`/`P2`, expanding the raw span to `1–314` / `1–262` / `1–231` and inflating `Internal Mouse Res Deleted` by 47–58 non-PDE N-terminal residues (res `3–49` in RVA/ToV; res `2–59` in RVBG). The true homologous PDE core begins at Mouse res `51` (`PNYFL`) in RVA/ToV and res `64` (`TGIKV`, immediately after grafted `ADDPKYF`) in RVBG.*

### 1.3 Forensic Reproduction of Claude's `'X' == 'X'` Identity Bug
From [ws2_1_claude_bug_forensics.csv](ws2_1_claude_bug_forensics.csv):

| Clade | AKAP Real aa (`'X'`) | Claude Mean / Max | Reproduced Naive `'X'=='X'` Mean / Max (Max Taxon; False `'X'=='X'`) | Clean Non-`X` Deposited Mean / Max (Max Taxon) | Bug Shift (Mean / Max) |
|---|---:|---:|---|---:|---:|
| **Embeco** (n=55) | 115 (174) | 17% / 47% | **17.42% / 46.69%** (`OM937885`; **96 false `'X'=='X'`**) | **25.13% / 28.57%** (`KY370052`) | −7.71 / +18.12 pp |
| **Merbeco** (n=27) | 177 (119) | 19% / 26% | **19.28% / 26.55%** (`MERS-CoV`; **42 false `'X'=='X'`**) | **17.33% / 19.41%** (`ON325307`) | +1.96 / +7.13 pp |
| **RVA** (n=34) | 82 (11) | 44% / 53% | **43.80% / 52.69%** (`MT815944`; 8 false `'X'=='X'`) | **49.39% / 51.22%** (`JN903523`) | −5.59 / +1.47 pp |
| **RVBG** (n=28) | 112 (0) | 26% / 31% | **26.29% / 31.25%** (`KR052716`; 0 false `'X'=='X'`) | **26.48% / 31.53%** (`KR052716`) | −0.19 / −0.28 pp |
| **ToV** (n=18) | 103 (4) | 48% / 49% | **47.51% / 49.06%** (`PToV_15211`; 0 false `'X'=='X'`) | **49.35% / 50.98%** (`PToV_15211`) | −1.85 / −1.92 pp |

*Smoking gun (`OM937885_-_NS2_CDS`):* `127/272 = 46.69%` under naive `'X' == 'X'` includes **96 false `'X' == 'X'` matches**; stripping `'X'` yields **`31/112 = 27.68%`**.

### 1.4 Honest Apples-to-Apples Cross-Clade Identity (All 174 Extant Viral PDEs & All Ancestral Roots)
Strictly separating **Rodent α-CoV (`n=10`, `AncAlphaCoV`)** from **Shrew α-CoV ORF4 (`n=1`, `KY370053`, degraded)** (AM-05), projected onto the 205-aa `2VFK` coordinate frame via US-align + intra-clade MAFFT-L-INS-i (and independently verified with pure sequence MAFFT-L-INS-i; [ws2_1_clade_summary.csv](ws2_1_clade_summary.csv), [ws2_1_ancestral_divergence.csv](ws2_1_ancestral_divergence.csv), [ws2_1_universal_core_columns.csv](ws2_1_universal_core_columns.csv)):

| Viral Lineage (Extant) | n | Clean Dep. Sliced | Full Overlap vs `2VFK` (Rat) | Full Overlap vs Mouse | Full Overlap vs Human | **79-aa Core (`d<5Å`) vs `2VFK`** | **79-aa Core vs Human** | `/205` vs `2VFK` | Pure MAFFT vs `2VFK` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **ToV** | 18 | 49.35% | **21.18%** | 21.87% | 19.79% | **24.70 ± 1.57%** | **24.70%** | 14.04% | 24.26% |
| **RVA** (all 35 incl. `MH285839`) | 35 | 49.39%† | **18.08%** | 18.08% | 18.53% | **22.28 ± 1.31%** | **22.28%** | 12.42% | 24.37% |
| **Embeco** | 55 | 25.13% | **17.10%** | 17.42% | 18.25% | **21.28 ± 2.43%** | **20.29%** | 14.78% | 21.89% |
| **Rodent α-CoV (active NS2)** | 10 | — | **17.37%** | 16.99% | 17.15% | **21.01 ± 0.66%** | **21.01%** | 15.41% | 21.62% |
| **Shrew α-CoV ORF4 (degraded)** | 1 | — | **14.65%** | 14.01% | 17.83% | **20.51%** | **20.51%** | 11.22% | 27.68%‡ |
| **RVB/G** (RVB 20 / RVG 8) | 28 | 26.48% | **15.21%** (15.1/15.6) | 15.77% | 14.45% | **17.95 ± 1.72%** (17.8/18.4) | **17.95%** | 8.01% | 21.68% |
| **Merbeco** | 27 | 17.33% | **14.26%** | 14.22% | 14.07% | **15.20 ± 1.78%** | **14.35%** | 12.34% | 17.69% |

*†RVA clean deposited mean is over the 34 taxa in `RVA_AKAP.fasta` (on full structural overlap, n=34 is `18.03%`, 79-aa core `22.19%`). ‡Pure pairwise MAFFT on single degraded `ShrewOrf4` over-aligns gaps into a shorter local window; structural anchoring (157 aa aligned, 14.65%) is the reliable metric.*

**Key Ancestral Models vs Paper Published Values ([ws2_1_ancestral_divergence.csv](ws2_1_ancestral_divergence.csv)):**
- `AncToV` (141 aa, 136 aligned): Paper **`39.4%`** → Full overlap `2VFK`/`Mouse`/`Human` = **`22.8% / 23.5% / 21.3%`**; 79-aa Universal Core = **`26.6% / 27.9% / 26.6%`** (`/205` = `15.1%`).
- `AncRVA` (142 aa, 141 aligned): Paper **`35.9%`** → Full overlap = **`21.3% / 21.3% / 22.0%`**; 79-aa Universal Core = **`26.6% / 26.6% / 26.6%`** (`/205` = `14.6%`).
- `AncEmbeco` (278 aa, 181 aligned): Paper **`27.3%`** → Full overlap = **`20.4% / 20.4% / 21.0%`**; 79-aa Universal Core = **`26.6% / 26.6% / 25.3%`** (`/205` = `18.1%`).
- `AncAlphaCoV` (Rodent α-CoV, 275 aa, 182 aligned): Paper **`27.3%`** → Full overlap = **`20.9% / 20.9% / 20.9%`**; 79-aa Universal Core = **`26.6% / 26.6% / 26.6%`** (`/205` = `18.5%`).
- `AncRVBG` (115 aa, 108 aligned): Paper **`34.8%`** → Full overlap = **`19.4% / 20.4% / 17.6%`**; 79-aa Universal Core = **`21.5% / 22.8% / 21.5%`** (`/205` = `10.2%`).
- `AncMerbeco` (246 aa, 179 aligned): Paper **`21.7%`** → Full overlap = **`16.2% / 16.8% / 16.2%`**; 79-aa Universal Core = **`20.2% / 21.5% / 19.0%`** (`/205` = `14.2%`).
- `ShrewOrf4` (Extant degraded, 249 aa, 157 aligned): Full overlap = **`14.7% / 14.0% / 17.8%`**; 79-aa Universal Core = **`20.5%`** (`/205` = `11.2%`).

![Forensic AKAP7 Divergence Audit](fig_ws2_1_akap7_divergence_audit.png)

---

## 2. FastML Marginal Posterior Probability Audit

Verified all **8,762** rows of `Merbeco_outFile_prob_marginal.txt` (`max|sum(PP) − 1| = 1.32 × 10⁻⁶`, `max|log(mp) − ll| = 5.41 × 10⁻⁵`) and all **3,132** rows of `RVBG_outFile_prob_marginal.txt` (`max|sum(PP) − 1| = 1.18 × 10⁻⁶`, `max|log(mp) − ll| = 5.35 × 10⁻⁵`), and confirmed **100% exact sequence match** between all 15 FastML-deposited `Anc*.fasta` models and their `*_outFile_seq_marginal.txt` ungapped nodes ([ws2_2_fastml_node_mapping.csv](ws2_2_fastml_node_mapping.csv), [ws2_2_fastml_pp_summary.csv](ws2_2_fastml_pp_summary.csv), [ws2_2_fastml_motif_pp.csv](ws2_2_fastml_motif_pp.csv), [ws2_2_fastml_audit_summary.json](ws2_2_fastml_audit_summary.json)).

| Clade | FastML Node | Named Ancestor (`Anc*.fasta`) | Ungapped Len | Mean PP | Median PP | % ≥ 0.90 | % ≥ 0.70 | **% < 0.50 (n)** | Cat HxS/T #1 / #2 Mean PP | AF2 pLDDT (<70 / ≥70 PP) | Spearman ρ (p) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Merbeco** | **`N1`** | **`AncMerbeco`** (root) | 246 | **0.6703** | 0.6816 | **23.2%** | 48.8% | **30.5% (75)** | 0.804 / 0.822 | 75.7 (0.630 / 0.689) | **+0.242 (1.31e-4)** |
| Merbeco | `N5` | `AncHKU4` | 265 | 0.9103 | 0.9880 | 74.7% | 86.0% | 2.3% (6) | 0.872 / 0.996 | 73.2 (0.882 / 0.923) | +0.211 (5.47e-4) |
| Merbeco | `N25` | `AncEuro` | 252 | 0.9245 | 0.9885 | 79.4% | 89.7% | 2.8% (7) | 0.959 / 0.993 | — | — |
| Merbeco | `N16` | `AncHKU25` | 251 | 0.9389 | 0.9957 | 82.9% | 92.8% | 2.8% (7) | 0.999 / 0.982 | 77.4 (0.905 / 0.953) | +0.171 (6.75e-3) |
| Merbeco | `N3` | `AncHKU5` | 257 | 0.9710 | 0.9994 | 90.7% | 95.3% | 0.4% (1) | 0.989 / 1.000 | — | — |
| Merbeco | `N13` | `AncMERS` | 258 | 0.9789 | 0.9996 | 93.4% | 97.7% | 0.8% (2) | 1.000 / 0.998 | 77.7 (0.963 / 0.986) | +0.158 (1.08e-2) |
| **RVBG** | **`N1`** | **`AncRVBG`** (root) | 115 | **0.7727** | 0.8937 | **48.7%** | 67.8% | **19.1% (22)** | 0.948 / 0.876 | 95.1 (0.790 / 0.773) | −0.078 (0.41) |
| RVBG | `N2` | `AncRVG` | 115 | 0.7902 | 0.9134 | 53.9% | 70.4% | 18.3% (21) | 0.950 / 0.874 | 94.5 (0.801 / 0.790) | −0.062 (0.51) |
| RVBG | `N9` | `AncRVB` | 115 | 0.8322 | 0.9311 | 55.6% | 75.6% | 8.7% (10) | 0.974 / 0.905 | 95.5 (0.783 / 0.833) | −0.151 (0.11) |
| RVBG | `N4` | `AncRVG_chicken` | 116 | 0.9168 | 0.9900 | 77.6% | 86.2% | 4.3% (5) | 0.995 / 0.916 | 94.9 (0.986 / 0.916) | −0.067 (0.47) |
| RVBG | `N17` | `AncRVB_Bovine` | 115 | 0.9774 | 0.9993 | 93.9% | 98.3% | 0.0% (0) | 1.000 / 0.923 | — | — |
| RVBG | `N20` | `AncRVB_Human` | 115 | 0.9855 | 0.9998 | 93.9% | 98.3% | 0.0% (0) | 1.000 / 0.884 | — | — |
| RVBG | `N3` | `AncRVG_Waterbird` | 114 | 1.0000 | 1.0000 | 100.0% | 100.0% | 0.0% (0) | 1.000 / 1.000 | 94.1 (1.000 / 1.000) | +0.040 (0.68) |

- **Catalytic sites vs variable flanking sites:** In `AncMerbeco` (`N1`), catalytic histidines (`H96 = 0.9576`, `H179 = 0.9576`) and Ser/Thr (`T98 = 0.8883`, `S181 = 0.8551`) are well supported, while variable hydrophobic positions (`I97 = 0.5978` [2nd `V 0.351`], `L182 = 0.5333` [2nd `I 0.204`]) are ambiguous. In `AncRVBG` (`N1`), catalytic `H16 = 0.9852`, `T18 = 0.9405`, `H88 = 0.9852`, and **`T90 = 0.8815`** confirm ancestral T90 prior to the `T90N` loss in `RVGinactive`.
- **FastML behavior on `'X'`-padded sites:** In `Merbeco` (337 FastML columns vs 314 in `Merbeco_AKAP.fasta`), 28 all-`'X'`/gap columns (cols 1–27, 337) collapse to the exact **JTT stationary equilibrium frequency prior (`max PP = p(L) = 0.091904`)**. FastML's indel reconstruction correctly gapped out all 28 columns in `N1` (`0` leaked into `AncMerbeco.fasta`), so the `0.6703` mean PP reflects genuine deep sequence divergence rather than all-`'X'` column leakage.

![FastML Marginal Posterior Probability Audit](fig_ws2_2_fastml_posterior_audit.png)

---

## 3. ASR Rooting-Circularity Experiment (IQ-TREE 3 `-m MFP -asr` WITH vs WITHOUT AKAP7)

All 5 clades were re-inferred with **IQ-TREE 3.1.4 (`-m MFP -asr -T 2`)** across **two tracks** — **Track I** (deposited clade alignment columns cleaned of `'X'`/`'*'`, directly comparable to FastML `N1`) and **Track II** (clean de novo MAFFT-L-INS-i alignments with full-length 205-aa `2VFK`, zero unequal slicing and zero manual `ADD`/`ADQ`/`PKYF` grafting). To isolate pure outgroup-state pull without confounding topology or root-position shifts, the exact basal viral MRCA split `(L | R)` was reconstructed purely from viral sequences using a zero-information all-gap root probe under locked `-blfix` viral-only parameters (mathematically verified across every shared internal viral node: `max|ΔPP| ≤ 3.6 × 10⁻⁴`; [ws2_3_circularity_summary.csv](ws2_3_circularity_summary.csv), [ws2_3_node_trajectories.csv](ws2_3_node_trajectories.csv), [ws2_3_pulled_sites.csv](ws2_3_pulled_sites.csv), [ws2_3_circularity_full.json](ws2_3_circularity_full.json)).

### 3.1 Clade-by-Clade Decomposition (Fixed-Topology Same-Split Isolation & Free Midpoint Control)

| Track & Clade | BIC Model (`+AKAP` / `VOnly-Free`) | Valid Sites | FastML `N1` | IQ-TREE 3 `+AKAP` [95% CI] | Viral-Only Fixed Topo [95% CI] | Viral-Only Free Midpt | Extant Mean | Total Gain `Δ_tot` | **Genuine Rewind `Δ_gen`** | **Pure Pull `Δ_pull` [95% CI]** | Pull Share | Pulled (`n₁₀:n₀₁`, McNemar `p`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Track I: Embeco** | `Q.INSECT+G4` / `JTTDCMUT+F+R3` | 111 | 32.1% | 31.5% [23.4–40.5] | 28.8% [20.7–37.8] | 24.3% | 25.2% | +6.3 pp | **+3.6 pp** | **+2.7 pp** [0.0–6.3] | 43.0% | `3:0` (`p=0.25`) |
| **Track I: Merbeco** | `JTT+I+G4` / `JTT+I+G4` | 171 | 23.4% | 23.4% [17.0–29.8] | 19.9% [14.0–25.7] | 18.7% | 17.3% | +6.1 pp | **+2.6 pp** | **+3.5 pp** [1.2–6.4] | **57.3%** | **`6:0` (`p=0.031`)** |
| **Track I: RVA** | `FLU+G4` / `FLU+G4` | 82 | 57.3% | 56.1% [45.1–67.1] | 53.7% [42.7–64.6] | 54.9% | 49.4% | +6.7 pp | **+4.3 pp** | **+2.4 pp** [0.0–6.1] | 36.4% | `2:0` (`p=0.50`) |
| **Track I: RVBG** | `LG+G4` / `LG+G4` | 111 | 36.0% | 34.2% [25.2–43.2] | 30.6% [22.5–39.6] | 30.6% | 26.5% | +7.7 pp | **+4.1 pp** | **+3.6 pp** [0.9–7.2] | 46.8% | `4:0` (`p=0.125`) |
| **Track I: ToV** | `LG+G4` / `JTTDCMUT+G4` | 103 | 52.4% | 52.4% [42.7–62.1] | 49.5% [39.8–59.2] | 51.5% | 49.4% | +3.1 pp | +0.2 pp | **+2.9 pp** [0.0–6.8] | **94.7%** | `3:0` (`p=0.25`) |
| **Track I POOLED** | *(5 clades combined)* | **578** | — | — | — | — | — | **+5.98 pp** | **+2.94 pp** | **+3.03 pp** | **50.7%** | **`18:0` (`p=7.63e-6`)** |
| **Track II: Embeco** | `Q.INSECT+G4` / `Q.INSECT+G4` | 164 | — | 24.4% [17.7–31.1] | 22.6% [16.5–29.3] | 23.2% | 22.0% | +2.4 pp | +0.5 pp | +1.8 pp [0.0–4.3] | 77.2% | `3:0` (`p=0.25`) |
| **Track II: Merbeco** | `JTT+G4` / `JTT+I+G4` | 176 | — | 19.3% [13.6–25.0] | 19.3% [13.6–25.0] | 20.5% | 17.8% | +1.5 pp | +1.5 pp | +0.0 pp [0.0–0.0] | 0.0% | `0:0` (`p=1.00`) |
| **Track II: RVA** | `FLU+R2` / `FLU+G4` | 138 | — | 31.9% [23.9–39.9] | 29.7% [22.5–37.7] | 29.7% | 25.9% | +6.0 pp | **+3.8 pp** | +2.2 pp [0.0–5.1] | 36.2% | `3:0` (`p=0.25`) |
| **Track II: RVBG** | `LG+G4` / `LG+G4` | 103 | — | 32.0% [23.3–41.8] | 29.1% [20.4–37.9] | 28.2% | 23.5% | +8.6 pp | **+5.7 pp** | +2.9 pp [0.0–6.8] | 34.0% | `3:0` (`p=0.25`) |
| **Track II: ToV** | `LG+G4` / `Q.INSECT+G4` | 130 | — | 31.5% [23.9–40.0] | 31.5% [23.9–40.0] | 27.7% | 26.9% | +4.6 pp | **+4.6 pp** | +0.0 pp [0.0–0.0] | 0.0% | `0:0` (`p=1.00`) |
| **Track II POOLED (`2VFK`)** | *(5 clades combined)* | **711** | — | — | — | — | — | **+4.61 pp** | **+3.23 pp** | **+1.38 pp** | **30.0%** | **`9:0` (`p=3.91e-3`)** |
| **Track II POOLED (Human)** | *(scored vs `NP_057461.2`)* | **711** | — | — | — | — | — | **+4.09 pp** | **+2.58 pp** | **+1.50 pp** | **36.8%** | **`10:0` (`p=1.95e-3`)** |

### 3.2 Mechanistic Takeaways & Concrete Site-Level Forensics
1. **Unidirectional Outgroup Pull (`18:0` in Track I, `9:0` in Track II; zero anti-pulled sites):** Every single site that flipped identity upon including AKAP7 on the fixed viral topology flipped **toward** AKAP7 — never away (`p = 7.63 × 10⁻⁶` pooled Track I; `p = 3.91 × 10⁻³` pooled Track II; `24:2`, `p = 1.05 × 10⁻⁵` vs Track I blind midpoint rooting). Concrete examples from [ws2_3_pulled_sites.csv](ws2_3_pulled_sites.csv):
   - **`RVBG` col 76 (`AKAP7_GILAG_pos1`, reproduced on Track II col 129):** 20/26 viral sequences carry `D` (`ViralOnly = D, PP=0.309`), while 2 waterbird RVG sequences share `G` with AKAP7; attaching AKAP7 flips `N1` to **`G` (`PP=0.406`)**.
   - **`RVBG` col 3 (manually grafted `ADD` 3rd residue!):** Viral-only reconstructs `K` (`PP=0.198`), while the manually grafted `D` on `NM_018747` pulls `N1` to **`D` (`PP=0.199`)**. Even excluding all manually grafted columns (`Track I NoManualGraft`, 568 sites), pooled pull remains **`17:0` (`p = 1.53 × 10⁻⁵`, `48.1%` share)**.
   - **`Merbeco` cols 176, 179, 220, 226, 287, 296:** Across all 6 pulled sites, the 8-taxon HKU4/HKU5 subtree carries the AKAP7 residue while the 19-taxon MERS/Euro/HKU25 subtree carries an alternative state (`ViralOnly` favors the MERS-clade state at 0.31–0.55 PP); attaching `NM_018747` breaks all 6 ties toward AKAP7 (`p = 0.0312` within Merbeco alone).
   - **Concentrated sharply at `N1`:** Across almost all shallow named ancestors (`AncEqCoV`, `AncOC43`, `AncGrimso`, `AncHKU24`, `AncMHV`, `AncHKU5`, `AncMERS`, `AncHKU25`, `AncEuro`, `AncRVB`, `AncRVG_Waterbird`, `AncRVG_Chicken`, `AncRVA_CladeA/B`, `AncToV` subclades), `pull_delta = 0.0 pp`, with minor `+0.58–0.90 pp` spillover restricted to immediate depth-1/2 nodes (`AncOC43+Rodent +0.90 pp`, `AncHKU4+HKU5 +0.59 pp`, `AncHKU4 +0.59 pp` [`17.06%` vs `16.47%`], and `AncMERS+Euro+HKU25 +0.58 pp`).
2. **Genuine Evolutionary Rewind Signal Holds Up (Half the Published Magnitude):** Removing AKAP7 completely still preserves a statistically supported **~+2.5 to +3.2 pp** mean deep-node identity increase over extant tips (and **+3.8 to +5.7 pp** in rotaviruses `RVA` and `RVBG`), validating Goldstein & Elde's qualitative inference that deep viral ancestors retain ancestral AKAP7-like character states — while showing that outgroup-rooted ASR systematically **overstates that gradient by ~1.5–2×**.
3. **Outgroup LBA Root Misplacement:** Under BIC best-fit `LG+G4`, the hyper-divergent AKAP7 outgroup suffered long-branch attraction into the 2-taxon Waterbird RVG branch (`[26, 2]` split) in both tracks, and into a single merbecovirus tip (`[26, 1]`) in Track II, whereas outgroup-free **midpoint rooting** cleanly recovered the canonical **RVG (8) | RVB (20)** and **HKU4/5 (8) | MERS/Euro/HKU25 (19)** basal splits on both tracks.

![ASR Rooting-Circularity Experiment](fig_ws2_3_asr_rooting_circularity.png)

---

## 4. Complete File & Artifact Inventory

### Scripts (`scripts/ws2_*.py`)
- [ws2_1_akap7_audit.py](../../scripts/ws2_1_akap7_audit.py) — Canonical 3-species AKAP7 provenance, `AD(D/K/Q)` & manual slicing audit, exact Claude `'X'=='X'` forensics, US-align 79-aa universal core & 174-sequence extant/ancestral divergence benchmarks.
- [ws2_2_fastml_audit.py](../../scripts/ws2_2_fastml_audit.py) — Full FastML node-to-`Anc*.fasta` verification, Merbeco 337-vs-314 & `'X'`-padding JTT-prior audit, per-node & motif marginal PP statistics, and PP-vs-AF2 pLDDT correlations.
- [ws2_3_asr_circularity.py](../../scripts/ws2_3_asr_circularity.py) — IQ-TREE 3.1.4 `-m MFP -asr -T 2` Track I & Track II rooting-circularity experiment with verified zero-info root probe, 10,000-replicate site bootstrap CIs, exact McNemar's tests, and site-by-site pull ledger.
- [ws2_4_make_figures.py](../../scripts/ws2_4_make_figures.py) — Publication-grade PNG (300 DPI) + SVG figure generator reading 100% strictly from saved CSV/JSON outputs.
- [ws2_5_akap7_ncbi_triple_check.py](../../scripts/ws2_5_akap7_ncbi_triple_check.py) — Live RCSB PDB API/mmCIF, PDBe SIFTS, NCBI E-utilities (GeneIDs `9465`/`361458`/`432442` + `NM_018747`), UniProt (98 isoforms), and PubMed/PMC (`PMID 18082768`, `PMC3188456`) provenance triple-check.

### Data Outputs (`results/ws2_asr_divergence/`)
- [reference_akap7_sequences.fasta](reference_akap7_sequences.fasta), [akap7_provenance_audit.json](akap7_provenance_audit.json), [akap7_ncbi_triple_check.json](akap7_ncbi_triple_check.json), [akap7_all_isoforms_alignment_check.csv](akap7_all_isoforms_alignment_check.csv)
- [ws2_1_claude_bug_forensics.csv](ws2_1_claude_bug_forensics.csv), [ws2_1_extant_divergence_per_seq.csv](ws2_1_extant_divergence_per_seq.csv), [ws2_1_clade_summary.csv](ws2_1_clade_summary.csv), [ws2_1_ancestral_divergence.csv](ws2_1_ancestral_divergence.csv), [ws2_1_universal_core_columns.csv](ws2_1_universal_core_columns.csv)
- [ws2_2_fastml_node_mapping.csv](ws2_2_fastml_node_mapping.csv), [ws2_2_fastml_pp_summary.csv](ws2_2_fastml_pp_summary.csv), [ws2_2_fastml_site_profiles.csv](ws2_2_fastml_site_profiles.csv), [ws2_2_fastml_motif_pp.csv](ws2_2_fastml_motif_pp.csv), [ws2_2_fastml_audit_summary.json](ws2_2_fastml_audit_summary.json)
- [ws2_3_circularity_summary.csv](ws2_3_circularity_summary.csv), [ws2_3_node_trajectories.csv](ws2_3_node_trajectories.csv), [ws2_3_pulled_sites.csv](ws2_3_pulled_sites.csv), [ws2_3_circularity_full.json](ws2_3_circularity_full.json)
- Raw IQ-TREE 3 `.iqtree`, `.treefile`, `.state`, `.log` outputs in `iqtree3_asr/track1_dep_aln/{Embeco,Merbeco,RVA,RVBG,ToV}/` and `iqtree3_asr/track2_denovo_2vfk/{Embeco,Merbeco,RVA,RVBG,ToV}/`

### Publication-Grade Figures (PNG 300 DPI + SVG)
- [fig_ws2_1_akap7_divergence_audit.png](fig_ws2_1_akap7_divergence_audit.png) / [fig_ws2_1_akap7_divergence_audit.svg](fig_ws2_1_akap7_divergence_audit.svg)
- [fig_ws2_2_fastml_posterior_audit.png](fig_ws2_2_fastml_posterior_audit.png) / [fig_ws2_2_fastml_posterior_audit.svg](fig_ws2_2_fastml_posterior_audit.svg)
- [fig_ws2_3_asr_rooting_circularity.png](fig_ws2_3_asr_rooting_circularity.png) / [fig_ws2_3_asr_rooting_circularity.svg](fig_ws2_3_asr_rooting_circularity.svg)

---

## 5. Methods & Reproducibility Record

- **Compute Environment:** Conda environment `pnas2024_reanalysis` (macOS ARM64): `Python 3.11.18`, `IQ-TREE 3.1.4`, `MAFFT v7.526 (2024/Apr/26)`, `US-align 20241108`, `NumPy 2.4.6`, `SciPy 1.17.1`, `Biopython 1.88`, `DendroPy 5.1.3`, `Matplotlib 3.11.2`.
- **Exact Input Files & Live Database Queries:**
  - Read-only FigShare project 164854 inputs: `original_data/phylogenetics/{ViralPDEs,ViralPDEs_Shrew,Embeco_AKAP,Merbeco_AKAP,RVA_AKAP,RVBG_AKAP,ToV_AKAP}.fasta`; `original_data/ancestral_reconstructions/{Embeco,Merbeco,RVA,RVBG,ToV}_outFile_seq_marginal.txt`, `*_outTreeFileAncestor.txt`, `{Merbeco,RVBG}_outFile_prob_marginal.txt`; `original_data/structural_models/*_ranked_0.pdb` (23 models) & `Anc*.fasta` (16 ancestral + `ShrewCoV_KY370053_Orf4.fasta`); `claude_reanalysis/PNAS_2024_reanalysis/rerun/struct/2VFK.pdb`.
  - Live API queries executed `2026-11-21`: RCSB PDB REST API & mmCIF/PDB (`2VFK`, `2VFY`, `2VFL`), PDBe SIFTS (`2vfk`, `2vfy`, `2vfl`), NCBI E-utilities RefSeq (`GeneID 9465`, `361458`, `432442`; `NM_018747.5` -> `NP_061217.3`; PubMed `PMID 18082768`, `18155726`; PMC `PMC3188456`), UniProtKB REST API (`gene_exact:AKAP7`, taxids `9606`, `10116`, `10090`, `includeIsoform=true`).
- **Exact CLI Invocations & Seeds:**
  - Structure anchoring (`ws2_1_akap7_audit.py`): `USalign <model_ranked_0.pdb> <2VFK.pdb> -outfmt 0`.
  - Sequence MSA (`ws2_1_akap7_audit.py`, `ws2_3_asr_circularity.py`): `mafft --localpair --maxiterate 1000 --quiet <in.fa>`.
  - IQ-TREE 3 ASR (`ws2_3_asr_circularity.py`, 55 completed runs across 5 clades × 2 tracks):
    - Outgroup-rooted (`A1`/`A2`): `iqtree3 -s <aln.fa> -st AA -m MFP -asr -T 2 -pre <prefix> -redo -quiet`
    - Viral-only fixed topology (`B1_fixed_base`/`B2_fixed_base`): `iqtree3 -s <viral.fa> -st AA -te <pruned_topo.nwk> -m <A_BIC_model> -asr -T 2 -pre <prefix> -redo -quiet`
    - Viral-only free tree (`B1_free_base`/`B2_free_base`): `iqtree3 -s <viral.fa> -st AA -m MFP -asr -T 2 -pre <prefix> -redo -quiet`
    - Zero-information root probe (`*_probed`): `iqtree3 -s <probed.fa> -st AA -te <probed.nwk> -blfix -m <locked_model_params> -asr -T 2 -pre <prefix> -redo -quiet` (verified `max|ΔPP| ≤ 3.6e-4` across all shared internal viral nodes; exact `DendroPy.reroot_at_edge(edge, length1=len_to_tail, length2=len_to_head)` orientation asserted to `<1e-3`).
  - Site-resampling bootstrap (`ws2_3_asr_circularity.py`): `np.random.default_rng(20240126)`, `N_BOOT = 10000` replicates; paired discordant-site tests via `scipy.stats.binomtest(..., 0.5, alternative="two-sided")`.
- **Figure-to-CSV/JSON Lineage (`scripts/ws2_4_make_figures.py`, zero `np.random`):**
  - `fig_ws2_1_akap7_divergence_audit.{png,svg}` ← `ws2_1_claude_bug_forensics.csv`, `ws2_1_clade_summary.csv`, `ws2_1_ancestral_divergence.csv`, `akap7_provenance_audit.json`.
  - `fig_ws2_2_fastml_posterior_audit.{png,svg}` ← `ws2_2_fastml_pp_summary.csv`, `ws2_2_fastml_site_profiles.csv`, `ws2_2_fastml_audit_summary.json`.
  - `fig_ws2_3_asr_rooting_circularity.{png,svg}` ← `ws2_3_circularity_summary.csv`, `ws2_3_node_trajectories.csv`.
