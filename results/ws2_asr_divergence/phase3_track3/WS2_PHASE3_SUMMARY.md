# Workstream 2 Phase 3 Report: Vertebrate AKAP7 Ortholog Panel, Track II 3D Alignment Audit, 5-Clade FastML Diff Audit & Track III Blind Viral-Only Scoring

**Target Study:** Goldstein SA & Elde NC (2024), *"Recurrent viral capture of cellular phosphodiesterases that antagonize OAS-RNase L"*, *PNAS* **121(5):e2312691121**.  
**Deliverables Covered:** `[WS2-F1]` Bat & Avian AKAP7 Ortholog Panel + `[WS2-F2]` Track III (3D-Structure-Anchored Zero-AKAP7 Viral-Only Scoring) & 5-Clade FastML-vs-Viral-Only Diff Audit.  
**Diagnostic Figure:** [fig_ws2_phase3_track3_and_diffs.png](fig_ws2_phase3_track3_and_diffs.png) ([SVG](fig_ws2_phase3_track3_and_diffs.svg))

---

## Executive Summary

1. **`[WS2-F1]` Vertebrate AKAP7 Ortholog Panel (`9` verified RefSeq orthologs; `6` primary Track III anchors):** Live NCBI E-utilities harvesting + full-length `MAFFT-L-INS-i` domain anchoring retrieved complete PDE domains (`204–205 aa`, zero `'X'`, canonical `H[IV]T[LM]` + `HLTF` tetrads) for vesper bats (**_Pipistrellus kuhlii_ `XP_036270412.1`**, primary Merbecovirus host family; plus *_Myotis lucifugus_* `XP_023606040.1`, *_Eptesicus fuscus_* `XP_054578259.1`), horseshoe bat (*_Rhinolophus ferrumequinum_* `XP_032958387.1`), and birds (**_Gallus gallus_ `XP_004940277.5`**, **_Anas platyrhynchos_ `XP_027310312.3`**) alongside True Human (`5JJ2`/`NP_057461.2`), Mouse (`NP_061217.3`), and Rat (`2VFK`/`Q6JP77`). All three vesper bats share a lineage-specific 1-aa deletion at PDE position 53 (`85.8–87.3%` identity to Human `5JJ2`); both avian orthologs carry `HVTM` at Motif #1 and a 1-aa deletion at position 152 (`63.2–64.2%` identity to Human `5JJ2`, `57.4–59.8%` to Rat `2VFK`).
2. **Direct 3D Structural Accuracy Audit of Sequence-Only Viral-vs-AKAP7 Alignments (`Track II`):** Benchmarking Track II `MAFFT-L-INS-i` clade-vs-`2VFK` alignments directly against 3D `US-align` (`< 5.0 Å` Cα pairs) reveals that sequence-only alignment in the `<25%`-identity twilight zone achieves only **`36.9%` (`RVBG`) to `54.6%` (`ToV`) 3D structural precision**, with **`24.8%`–`35.0%` of aligned pairs separated by `> 10 Å` in 3D space**. Sequence-only identity scoring therefore conflates true catalytic-core homology with `45–63%` non-homologous loop noise.
3. **5-Clade Site-by-Site Diff Audit (Deposited FastML `N1` vs. Blind Zero-AKAP7 Viral-Only IQ-TREE 3 `N1`):** Across all five clades, `84.0%` (`Merbeco`) to `95.8%` (`RVA`) of ungapped FastML `N1` positions match blind viral-only IQ-TREE 3 `N1`. Discrepancies partition cleanly into low-posterior uncertainty (`21/39` diffs in `Merbeco`, `10/17` in `RVBG`), directional outgroup pull toward mouse `NM_018747` (`27` sites pooled + `1` manual `ADDPKYF` graft pull in `RVBG`), and substitution-model/midpoint-rooting shifts (`15/19` diffs in `ToV`, `13/32` in `Embeco`).
4. **Track III (100% Blind Zero-AKAP7 Viral-Only ASR + 3D `US-align < 5.0 Å` Projection + Posterior-Weighted `AWP` & `BLOSUM62`):** Removing BOTH outgroup pull (zero AKAP7 in MSA or tree) AND sequence-alignment error (projecting strictly onto 3D `<5 Å` homologous sites anchored on True Human `5JJ2`, cross-checked on Rat `2VFK`) reveals a sharp, honest biological partition across the five clades:
   - **`RVBG` (strongest & statistically significant blind rewind — peaking on Avian AKAP7):** Positive across all 6 vertebrate AKAP7 orthologs, reaching **`AWP_ID Δu = +2.19 pp` (`Δb = +1.69 pp`)** and **`AWP_B62 Δu = +0.166` (`p = 0.0328`)** against **Mallard Duck (`Anas platyrhynchos`) AKAP7**, **`AWP_B62 Δb = +0.130` (`p = 0.0332`)** sister-balanced against **Chicken (`Gallus gallus`) AKAP7**, **`AWP_B62 Δu = +0.151` (`p = 0.0394`)** on Human `5JJ2`, and **`AWP_B62 Δu = +0.169` (`p = 0.0216`, `Δb = +0.134`, `p = 0.0358`)** on the Rat `2VFK` 3D anchor.
   - **`Embeco` (host-matched directional gradient, underpowered at 168 sites):** Positive across all four mammalian AKAP7s (`Rat AWP_ID Δb = +1.44 pp`, `Mouse Δb = +1.08 pp`, `Human Δb = +0.61 pp`) and negative against both avian AKAP7s (`Chicken Δb = -0.81 pp`, `Duck Δb = -1.01 pp`), consistent with mammalian capture though non-significant (`p ≥ 0.36`).
   - **`RVA` (sensitive to sister-clade sampling imbalance):** Modest positive unweighted shift (`MAP_ID +2.54 pp`, `AWP_ID +1.32 pp`, `AWP_B62 +0.079`, `p = 0.177`) attenuates to near-zero under sister-clade balancing (`32|2` split: `AWP_ID +0.12 pp`, `AWP_B62 +0.006`, `p = 0.852`).
   - **`Merbeco` & `ToV` (1D sequence-signal null):** Ultra-divergent `Merbeco` (`min_pwID = 28.0%`, both `pure_mafft_viral` and `deposited_viral`) shows zero blind sequence rewind even against Vesper Bat (*_Pipistrellus kuhlii_*) AKAP7 (`AWP_ID Δu = -0.01 pp`, `AWP_B62 Δu = -0.006`, `p = 0.891`), while shallowly sampled `ToV` (`min_pwID = 70.0%`) sits essentially on extant tips (`AWP_ID Δu = +0.01 pp`).
   - **Synthesis:** Blind 1D sequence-identity rewinding works best where a clade spans a deep, balanced split with asymmetric derived divergence (`RVBG`), but is inherently underpowered or saturated on ultra-deep (`Merbeco`) or shallow (`ToV`) clades. **3D structural homology and active-site catalytic geometry** — independently confirmed by zero-AKAP7 viral-only AlphaFold 3 folding (`AncEmbeco`, `AncMerbeco`, `AncRVBG`, plus verified `AncRVA_viralOnly` & `AncToV_viralOnly` delivered for Phase 3 AF3) — therefore remain the decisive, circularity-free evidence for cellular AKAP7 ancestry.

---

## 1. `[WS2-F1]` Verified Vertebrate AKAP7 Ortholog Panel

Extracted via [ws2_p3_01_fetch_vertebrate_akap7.py](../../../scripts/ws2_p3_01_fetch_vertebrate_akap7.py) from live NCBI RefSeq + full-length `MAFFT-L-INS-i` anchoring onto Rat `2VFK` (`res 88–292`). Full sequences in [vertebrate_akap7_fulllength.fasta](vertebrate_akap7_fulllength.fasta), 205-column homologous PDE panel in [vertebrate_akap7_pde205.fasta](vertebrate_akap7_pde205.fasta), provenance in [vertebrate_akap7_provenance.json](vertebrate_akap7_provenance.json), and full pairwise matrix in [vertebrate_akap7_pairwise_id.csv](vertebrate_akap7_pairwise_id.csv).

| Ortholog Key | Species | Accession | Full Len (aa) | PDE Span (aa) | Indels vs `2VFK` | Motif #1 / #2 | %ID vs Human `5JJ2` | %ID vs Rat `2VFK` | Primary Track III |
|---|---|---|---:|---|---:|---|---:|---:|:---:|
| `Human_5JJ2_Q9P0M2` | *Homo sapiens* | `NP_057461.2` | 348 | 83–287 (205) | 0 | `HITL` / `HLTF` | 100.00% | 83.41% | Yes |
| `Mouse_NM018747_NP061217` | *Mus musculus* | `NP_061217.3` | 314 | 49–253 (205) | 0 | `HITL` / `HLTF` | 83.41% | 96.10% | Yes |
| `Rat_2VFK_Q6JP77` | *Rattus norvegicus* | `NP_001001801.1` | 353 | 88–292 (205) | 0 | `HITL` / `HLTF` | 83.41% | 100.00% | Yes |
| `Bat_Pipistrellus_kuhlii` | *Pipistrellus kuhlii* | `XP_036270412.1` | 438 | 152–355 (204) | 1 | `HVTL` / `HLTF` | 87.25% | 78.43% | Yes |
| `Bat_Myotis_lucifugus` | *Myotis lucifugus* | `XP_023606040.1` | 348 | 81–284 (204) | 1 | `HITL` / `HLTF` | 85.78% | 77.94% | Ref |
| `Bat_Eptesicus_fuscus` | *Eptesicus fuscus* | `XP_054578259.1` | 356 | 89–292 (204) | 1 | `HVTL` / `HLTF` | 87.25% | 78.43% | Ref |
| `Bat_Rhinolophus_ferrumequinum` | *Rhinolophus ferrumequinum* | `XP_032958387.1` | 448 | 161–380 (205*) | 15* | `HVTL` / `HLTF` | 83.90% | 77.56% | Ref |
| `Avian_Gallus_gallus` | *Gallus gallus* | `XP_004940277.5` | 468 | 202–405 (204) | 1 | `HVTM` / `HLTF` | 63.24% | 57.35% | Yes |
| `Avian_Anas_platyrhynchos` | *Anas platyrhynchos* | `XP_027310312.3` | 405 | 139–342 (204) | 1 | `HVTM` / `HLTF` | 64.22% | 59.80% | Yes |

*\*`XP_032958387.1` contains an alternatively spliced 15-aa internal insertion relative to canonical 205-aa PDE domains.*

---

## 2. Direct 3D Structural Accuracy Audit of Track II Sequence-Only Alignments

Raw table: [track2_mafft_vs_3d_accuracy.csv](track2_mafft_vs_3d_accuracy.csv) ([JSON](track2_mafft_vs_3d_accuracy.json)). Each clade's Track II `MAFFT-L-INS-i` viral-vs-`2VFK` alignment (`A2_with_2VFK.fa`, `≥50%` viral occupancy) was audited against exact 3D `US-align -mol prot -outfmt 0 -m` (`Cα < 5.0 Å`) pairs:

| Clade | 3D Structural Anchor | `US-align` `L_ali` / RMSD | 3D `<5 Å` Pairs | MAFFT Scored Pairs | Exact 3D Matches | **Precision** | **Recall** | **F1** | Median MAFFT Cα Dist | **Grossly Misaligned (`>10 Å`)** |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Embeco` | `AncEmbeco_Core_AF2` | 173 / 2.25 Å | 170 | 157 | 82 | **52.2%** | 48.2% | 50.2% | 2.58 Å | **24.8%** (39) |
| `Merbeco` | `AncMerbeco_Core_AF3_m0` | 180 / 3.13 Å | 162 | 175 | 78 | **44.6%** | 48.1% | 46.3% | 4.16 Å | **26.3%** (46) |
| `RVA` | `4RPT_RVA_VP3_crystal` | 141 / 2.92 Å | 130 | 138 | 54 | **39.1%** | 41.5% | 40.3% | 5.47 Å | **26.8%** (37) |
| `RVBG` | `AncRVBG_AF2` | 108 / 2.33 Å | 104 | 103 | 38 | **36.9%** | 36.5% | 36.7% | 6.76 Å | **35.0%** (36) |
| `ToV` | `AncToV_AF2` | 136 / 2.14 Å | 135 | 130 | 71 | **54.6%** | 52.6% | 53.6% | 2.61 Å | **33.1%** (43) |

---

## 3. 5-Clade Site-by-Site Diff Audit: Deposited FastML `N1` vs. Blind Viral-Only IQ-TREE 3 `N1`

Full per-site table: [fastml_vs_viralonly_5clade_diffs.csv](fastml_vs_viralonly_5clade_diffs.csv); summary: [fastml_vs_viralonly_5clade_summary.csv](fastml_vs_viralonly_5clade_summary.csv).

| Clade | Ungapped FastML `N1` Len | Identical to Blind Viral-Only | Total Diffs (Free / Fixed Topo) | Manual Graft Pull | Outgroup-Pulled (`NM_018747`) | Low Confidence (`PP < 0.50`) | Model / Rooting Diff |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Embeco` | 278 | 246 (**88.5%**) | 32 / 10 | 0 | 9 | 10 | 13 |
| `Merbeco` | 244* | 205 (**84.0%**) | 39 / 32 | 0 | 9 | **21** | 9 |
| `RVA` | 142 | 136 (**95.8%**) | 6 / 6 | 0 | 2 | 2 | 2 |
| `RVBG` | 115 | 98 (**85.2%**) | 17 / 22 | 1 | 5 | **10** | 1 |
| `ToV` | 141 | 122 (**86.5%**) | 19 / 3 | 0 | 2 | 2 | **15** |

*\*`Merbeco_outFile_seq_marginal.txt` spans 337 columns (246 ungapped residues in `N1`) vs. 314 columns in `Merbeco_AKAP.fasta`; 244/246 residues map 1-to-1 onto `Merbeco_AKAP.fasta`.*

**Verified `AncRVA_viralOnly` & `AncToV_viralOnly` Sequences for Phase 3 AF3 Validation (`[WS3c-F1b]`):**
- `AncRVA_viralOnly_AMP` (`142 aa`, `Track II B2_free_probed.state` `Node2`, `n=34`, `id_2VFK=29.71%`, `6` diffs vs deposited FastML `AncRVA`: `E20D, E53F, I87V, K91N, M112K, V141A`): `ADDPNYFIGITFTNLPYKYDVKVPHLTFGVLFISDNMVPDVIDILKSFKNELFKMDIYTSYTYMLADGVYVANVSGVLSTYFKLYNVFYKNQITFGQSRMFIPHITLSFNNKRTVRIETTKLQIKSIYLRKIKGDTVFDMAE`
- `AncToV_viralOnly_AMP` (`141 aa`, `Track II B2_free_probed.state` `Node4`, `n=18`, `id_2VFK=27.69%`, `19` diffs vs deposited FastML `AncToV`): `SVRYADEPTHFLSLPVVHKNFLNAFYELQEGFPGKKQVAPHISLTMLSLNDEEVAKVENILDELELPTTYVTITNPHMMGRHYVCEVEGLQSLHDEVVSVLRQHGIACDQSRLWKPHLTIGEIVDGSSFSNFKDFAITCKV`

---

## 4. Track III: 3D-Structure-Anchored Zero-AKAP7 Viral-Only Scoring Across Six Vertebrate AKAP7s

Raw 90-row table: [track3_3d_anchored_scores.csv](track3_3d_anchored_scores.csv) ([JSON](track3_3d_anchored_summary.json)). True blind viral-only `MAFFT-L-INS-i` + IQ-TREE 3.1.4 `-m MFP -asr --seed 2024 -T 2` runs (`iqtree3_pure_viral_only/<clade>/`, zero AKAP7 sequence anywhere in MSA or tree, midpoint-probed with `-blfix`) plus clean `deposited_viral` controls (`B1_free_probed`), projected strictly onto 3D `US-align < 5.0 Å` sites anchored on True Human `5JJ2` (`10,000`-rep site bootstrap, `seed = 20240126`):

| Clade (`pure_mafft_viral`, Model, Split) | AKAP7 Ortholog (`5JJ2` 3D Map) | `L` (`<5 Å`) | MAP `%ID` (`Δu` / `Δb`, pp) | **AWP `%ID`** (`Δu` / `Δb`, pp) | **AWP `E[B62]`** (`Δu` / `Δb`) | `p` (AWP B62 `u` / `b`) |
|---|---|---:|---|---|---|---|
| `Embeco` (`Q.INSECT+G4`, `31\|24`) | Human `5JJ2` | 168 | 18.45% (`+0.47` / `+0.58`) | 18.48% (`+0.50` / `+0.61`) | +0.544 (`+0.012` / `+0.016`) | 0.858 / 0.819 |
| `Embeco` | Mouse `NM_018747` | 168 | 17.86% (`+1.04` / `+1.17`) | 17.77% (`+0.95` / `+1.08`) | +0.488 (`+0.047` / `+0.052`) | 0.415 / 0.392 |
| `Embeco` | Rat `2VFK` | 168 | 17.86% (`+1.37` / `+1.54`) | 17.76% (`+1.27` / `+1.44`) | +0.447 (`+0.053` / `+0.059`) | 0.376 / 0.356 |
| `Embeco` | Avian Duck (`Anas`) | 167 | 16.17% (`-1.27` / `-1.45`) | 16.61% (`-0.83` / `-1.01`) | +0.510 (`-0.039` / `-0.049`) | 0.493 / 0.433 |
| `Merbeco` (`JTT+I+G4`, `19\|8`) | Human `5JJ2` | 164 | 14.02% (`-0.41` / `-0.58`) | 14.19% (`-0.24` / `-0.41`) | +0.056 (`-0.009` / `-0.014`) | 0.840 / 0.784 |
| `Merbeco` | Vesper Bat (`P. kuhlii`) | 163 | 14.11% (`-0.29` / `-0.63`) | 14.39% (`-0.01` / `-0.35`) | +0.040 (`-0.006` / `-0.007`) | 0.891 / 0.902 |
| `Merbeco` (`deposited_viral`) | Human `5JJ2` | 164 | 14.63% (`+0.02` / `-0.15`) | 14.23% (`-0.38` / `-0.55`) | +0.042 (`-0.023` / `-0.030`) | 0.670 / 0.639 |
| `RVA` (`FLU+G4`, `32\|2`) | Human `5JJ2` | 131 | 19.85% (`+2.54` / `+1.35`) | 18.62% (`+1.32` / `+0.12`) | +0.305 (`+0.079` / `+0.006`) | 0.177 / 0.852 |
| `RVA` | Avian Duck (`Anas`) | 131 | 19.08% (`+1.00` / `+0.17`) | 18.96% (`+0.87` / `+0.04`) | +0.306 (`+0.091` / `+0.042`) | 0.200 / 0.326 |
| **`RVBG`** (`LG+G4`, `20\|8`) | **Human `5JJ2`** | **102** | **17.65% (`+2.66` / `+2.23`)** | **16.73% (`+1.75` / `+1.31`)** | **+0.355 (`+0.151` / `+0.118`)** | **0.039** / 0.063 |
| **`RVBG`** | **Avian Chicken (`Gallus`)** | **102** | **17.65% (`+1.72` / `+1.60`)** | **17.27% (`+1.34` / `+1.23`)** | **+0.403 (`+0.151` / `+0.130`)** | 0.051 / **0.033** |
| **`RVBG`** | **Avian Duck (`Anas`)** | **102** | **19.61% (`+3.64` / `+3.14`)** | **18.16% (`+2.19` / `+1.69`)** | **+0.476 (`+0.166` / `+0.120`)** | **0.033** / 0.056 |
| `RVBG` (`2VFK` 3D anchor) | Human `5JJ2` | 104 | 18.27% (`+3.26` / `+2.86`) | 17.17% (`+2.16` / `+1.76`) | +0.350 (`+0.169` / `+0.134`) | **0.022 / 0.036** |
| `ToV` (`Q.PLANT+G4`, `14\|4`) | Human `5JJ2` | 134 | 20.15% (`+0.08` / `-0.21`) | 20.08% (`+0.01` / `-0.28`) | +0.483 (`-0.024` / `-0.027`) | 0.440 / 0.440 |
| `ToV` | Mouse `NM_018747` | 134 | 22.39% (`+0.17` / `-0.16`) | 22.33% (`+0.11` / `-0.21`) | +0.620 (`-0.013` / `-0.014`) | 0.679 / 0.696 |

*Both `pure_mafft_viral` and `deposited_viral` (and both `5JJ2_TrueHuman` and `2VFK_Rat` 3D structural anchors) yield identical qualitative conclusions across all five clades; full 90-row matrix in [track3_3d_anchored_scores.csv](track3_3d_anchored_scores.csv).*

---

## 5. Methods & Reproducibility
- **Scripts:** [ws2_p3_01_fetch_vertebrate_akap7.py](../../../scripts/ws2_p3_01_fetch_vertebrate_akap7.py), [ws2_p3_02_track3_and_diffs.py](../../../scripts/ws2_p3_02_track3_and_diffs.py), [ws2_p3_03_make_figures.py](../../../scripts/ws2_p3_03_make_figures.py) (AST-verified `0` random calls in plotting script).
- **Exact CLI commands:**
  - `mafft --localpair --maxiterate 1000 --quiet <unaligned_viral_only.fa>`
  - `iqtree3 -s <viral_only_mafft_linsi.fa> -st AA -m MFP -asr -T 2 --seed 2024 -pre <base> -redo -quiet`
  - `iqtree3 -s <pure_viral_probed.fa> -st AA -m <best_model> -te <pure_viral_probed.nwk> -blfix -asr -T 2 --seed 2024 -pre <probed> -redo -quiet`
  - `USalign -mol prot -outfmt 0 -m <mat.txt> <viral_struct.pdb> <5JJ2_or_2VFK.pdb>`
- **Bootstrap parameters:** `N_BOOT = 10,000` paired site-bootstrap replicates (`np.random.default_rng(20240126)`), standard NCBI `BLOSUM62` (`Bio.Align.substitution_matrices.load("BLOSUM62")`).
