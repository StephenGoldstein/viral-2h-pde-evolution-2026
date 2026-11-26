# Phase 3 AlphaFold 3 Mini-Batch Analysis (`7 Jobs = 35 Models`): 2026 *Sobecovirus* 2H-PDE Confirmation, Unified 5/5 Outgroup-Free Symmetry & *Soracovirus* `ShrewOrf4` Controls

**Reanalysis target:** Goldstein SA & Elde NC (2024), *"Recurrent viral capture of cellular phosphodiesterases that antagonize OAS-RNase L"*, *PNAS* **121(5):e2312691121**.  
**Companion experimental crystal benchmark:** [WS3C_PHASE3_4YE2_BENCHMARK.md](WS3C_PHASE3_4YE2_BENCHMARK.md) (`4YE2`, `3.098 Å` RVA VP3 + `2′,5′-ADP`, Ogden et al. 2015, PMID `25878106`).  
**Uploaded AF3 Server batch:** `output/af3_upload/pnas2024_phase3_minibatch.json` (`MD5: b98dc038cf97088c45da4e478a6e4bd6`), `7` jobs × `5` diffusion models = **`35` CIF models** unpacked in `results/ws3c_af3_validation/phase3_af3_raw/`.

---

## 1. Executive Summary of Verified Findings

1. **October 2026 Shrew *Betacoronavirus* (`PX207553.1`, subgenus *Sobecovirus*, `ORF3a` / `XZP31214.1`, `250 aa`) Is a Genuine, Folded 2H-Phosphoesterase With Intact Active-Site `5′-AMP` Recognition:**
   - **Domain architecture mirrors Merbecovirus NS4b:** Across both holo (`FL_AMP`) and apo (`FL_apo`) full-length models, `PX207553 ORF3a` partitions sharply into a low-confidence disordered N-terminal extension (`res 1–78`, `m0` mean Cα `pLDDT = 48.08` holo / `46.75` apo), a **high-confidence 2H-phosphoesterase core (`res 79–232`, `154 aa`)** (`m0` mean Cα `pLDDT = 86.15` FL holo / `86.17` FL apo; isolated `core79_232_AMP` `m0 = 88.63`, 5-model mean `89.20 ± 0.68`, **`93.3 ± 1.6%` ≥ 70**), and a short disordered C-terminal tail (`res 233–250`, `36.18` holo / `49.25` apo).
   - **Ligand-independent folding & high-confidence `5′-AMP` co-folding:** `core79_232_AMP` achieves `pTM = 0.84` (`0.832 ± 0.013`) and `ipTM = 0.85` (`0.798 ± 0.039`, cleft↔AMP `PAE = 2.70 Å` / `3.24 ± 0.40 Å`); `FL_AMP` achieves `pTM = 0.68` (`0.664 ± 0.011`) and **`ipTM = 0.87` (`0.842 ± 0.022`, `PAE = 2.98 Å` / `3.40 ± 0.34 Å`)**; `FL_apo` reaches `pTM = 0.64` (`0.636 ± 0.005`). Superimposing `pLDDT ≥ 70`-masked `FL_AMP_m0` onto `FL_apo_m0` yields **`RMSD = 0.40 Å`, `TM_q = 0.9599`, `TM_t = 0.9474` (`L_ali = 146`)**, proving that the 2H-PDE fold is intrinsic and not induced by ligand docking (`FL_AMP_m0_p70` vs. `core79_232_AMP_m0`: `RMSD = 1.40 Å`, `TM_q = 0.9147`, `TM_t = 0.8976`).
   - **Canonical catalytic `HΦ(S/T)Φ` tetrad (`H115-L116-T117` / `H193-I194-T195`) & upstream `R-loop` (`Q186-K187-R188-G189-Y190-K191`) directly engage `5′-AMP`:** The **inter-motif Thr hydroxyl spacing** (`T117 Oγ1–T195 Oγ1`) sits squarely inside the experimental crystal window (`2VFK` `6.667 Å` to `5AF2`/`4YE2-B` `7.373 Å`): `6.856 ± 0.105 Å` (`FL_apo`), `6.962 ± 0.145 Å` (`FL_AMP`), and `7.054 ± 0.238 Å` (`core79_232_AMP`). Both catalytic threonines form direct hydrogen bonds to the `5′-phosphate` oxygens (`T117 Oγ1 → AMP O_P = 2.759 ± 0.262 Å` FL / `2.439 ± 0.145 Å` core; `T195 Oγ1 → AMP O_P = 2.485 ± 0.203 Å` FL / `2.452 ± 0.174 Å` core), placing the `5′-P` within **`0.569 ± 0.069 Å` (core; `0.607 ± 0.202 Å` FL)** of `4YE2` `A2P` `5′-P` in the local 15-atom catalytic frame (`0.864` / `0.872 Å` from `2VFK` `AMP` `P`). Upstream of Motif #2, the **R-loop (`Q186-K187-R188-G189-Y190-K191`)** directly contacts the adenine base across all 5 diffusion models (`FL_AMP` 5-model heavy-atom min distances to adenine: `R188 = 2.51 ± 0.72 Å`, `K191 = 2.99 ± 0.28 Å`, `Y190 = 3.19 ± 0.39 Å`, `G189 = 3.29 ± 0.39 Å`, `Q186 = 3.74 ± 0.76 Å`; `core79_232_AMP`: `G189 = 2.79 ± 0.14 Å`, `R188 = 2.71 ± 0.32 Å` to AMP / `3.03 Å` to adenine, `K191 = 3.07 ± 0.17 Å`, `Q186 = 3.43 ± 0.21 Å`, reproducing `4YE2` adenine to **`2.842 ± 0.503 Å` global / `1.783 Å` `m0` loc15**).
   - **Complete 3D structural neighborhood:** Under `pLDDT ≥ 70` masking (`FL_AMP_m0_p70`), `PX207553` shares the canonical 2H-PDE fold with every viral and cellular lineage (`TM_max = 0.755–0.841`), peaking with **Torovirus (`AncToV` AF2 `TM_t = 0.8405`, `TM_q = 0.7906`, `RMSD = 2.27 Å`, `27.0%` struct ID; `AncToV_viralOnly` AF3 `TM_t = 0.8403`, `RMSD = 2.04 Å`)** and **Merbecovirus (`AncMerbeco_Core` `TM_q = 0.8083`, `TM_t = 0.7389`, `RMSD = 2.07 Å`)**, followed by **True Human AKAP7 `5JJ2`** (`TM_q = 0.7976`, `TM_t = 0.5971`, `RMSD = 2.82 Å`; `core79_232_AMP` 5-model `pLDDT ≥ 70` mean `TM_q = 0.814`, `RMSD = 2.56 Å`) and **Rat AKAP7 `2VFK`** (`TM_q = 0.7976`, `TM_t = 0.6108`, `RMSD = 2.42 Å`), and ranking **dead last** against the shrew *Alphacoronavirus* *Soracovirus* **`ShrewOrf4` (`KY370053`, AF2 core `1–125`: `TM_q = 0.5978`, `TM_t = 0.7008`, `RMSD = 2.81 Å`, `15.3%` ID)** — confirming that *Sobecovirus* `ORF3a` is phylogenetically and structurally independent of *Soracovirus* `ORF4`.

2. **Unified 5/5 Clade Outgroup-Free Viral-Only AF3 Symmetry Achieved (Zero AKAP7 Sequence, Zero AKAP7 Outgroup Rooting):**
   - Adding **`AncRVA_viralOnly_AMP`** (`Node2`, `142 aa`) and **`AncToV_viralOnly_AMP`** (`Node4`, `141 aa`) to Phase 2's `AncEmbeco_viralOnly_AMP`, `AncMerbeco_viralOnly_AMP`, and `AncRVBG_viralOnly_AMP` completes all five independent viral PDE clades under strict zero-AKAP7 ancestral reconstruction.
   - **`AncRVA_viralOnly_AMP`** (`pTM = 0.87` / `0.858 ± 0.008`, `ipTM = 0.75` / `0.722 ± 0.031`, `pLDDT = 93.78`, `95.8% ≥ 70`) superimposes onto the experimental **`4YE2` RVA VP3 crystal** at **`RMSD = 0.930 ± 0.042 Å` (`TM_q = TM_t = 0.964 ± 0.005`; `m0 = 0.88 Å`, `TM = 0.9701`, `142/142` aa)**, matches deposited AF2 `AncRVA` at **`0.87 Å` (`TM = 0.9780`)**, matches True Human `5JJ2` (`pLDDT ≥ 70`) at **`TM_q = 0.795` / `TM_t = 0.544` (`RMSD = 2.64 Å`)**, and places `5′-P` within **`0.564 ± 0.388 Å` (`m0 = 0.473 Å`)** of `4YE2` `5′-P` (`T27 → O_P = 2.534 Å`, `T106 → O_P = 2.399 Å`, inter-motif spacing `5.981 ± 0.301 Å`).
   - **`AncToV_viralOnly_AMP`** (`pTM = 0.89` / `0.880 ± 0.010`, **`ipTM = 0.90` / `0.872 ± 0.023`**, `pLDDT = 95.75`, **`100.0% ≥ 70`**) matches deposited AF2 `AncToV` at **`RMSD = 0.97 Å` (`TM = 0.9569`, `141/141` aa)**, matches True Human `5JJ2` at **`TM_q = 0.811` / `TM_t = 0.571` (`RMSD = 2.47 Å`)** and Rat `2VFK` at **`TM_q = 0.818` / `TM_t = 0.588` (`RMSD = 2.02 Å`)**, and reproduces `4YE2` `5′-P` to **`0.709 ± 0.044 Å`** and adenine to **`2.278 ± 0.131 Å`** (`S43 → O_P = 2.632 Å`, `T119 → O_P = 2.534 Å`).
   - Across **5/5 clades**, outgroup-free viral-only ancestors match their outgroup-rooted/deposited counterparts to `0.74–1.82 Å` (`TM_max = 0.884–0.978`), adopt the True Human AKAP7 `5JJ2` 2H-PDE fold (`TM_max = 0.712–0.811`, all far above `0.50`), and dock `5′-AMP` cleanly (`ipTM = 0.722–0.926`, `m0` `loc15 5′-P = 0.47–0.68 Å` vs. `4YE2`).

3. **`ShrewOrf4` (`KY370053`, *Soracovirus*) Apo & Trimmed-Core Controls Resolve the AF2-vs-AF3 Divergence and Contrast Sharply With *Sobecovirus* `PX207553`:**
   - Removing `5′-AMP` (`ShrewOrf4_KY370053_FL_apo`, `249 aa`: `pTM = 0.206 ± 0.005`, `pLDDT = 32.93 ± 0.50`, **`0.0% ≥ 70`**, `5JJ2 TM_q/TM_t = 0.231 / 0.259`) and additionally trimming the disordered C-terminal tail (`ShrewOrf4_KY370053_core160_apo`, `160 aa`: `pTM = 0.206 ± 0.005`, `pLDDT = 34.79 ± 0.49`, **`0.0% ≥ 70`**, `5JJ2 TM_q/TM_t = 0.272 / 0.220`) both reproduce the exact collapse seen in Phase 2 `ShrewOrf4_FL_AMP` (`pTM = 0.202`, `pLDDT = 32.49`, `0.0% ≥ 70`).
   - This eliminates both ligand-forcing and C-terminal disorder artifacts as causes of AF3 collapse. Instead, it reflects a genuine **singleton-MSA/template-search failure in AlphaFold 3** on the motif-degraded (`HVTL` / `HLKI`), unannotated *Soracovirus* singleton (`KY370053`), whereas AF2 v2.1.2's deeper BFD/MGnify MSA recovered a folded N-terminal core (`res 1–125`, `pLDDT = 82.27`, `86.4% ≥ 70`, `5JJ2 TM_q = 0.6992`). By stark contrast, the 2026 shrew *Sobecovirus* `PX207553` — despite also being represented by a single complete GenBank genome — retains intact `HLTF` / `HITL` motifs and detectable remote 2H-PDE sequence homology (`HMMER E = 2.6e-15`), enabling high-confidence AF3 folding both apo and holo.

---

## 2. Table 1: Complete Phase 3 Mini-Batch Ensemble Summary (`7 Jobs = 35 Models`)

*(Sources: [phase3_minibatch_ensemble_summary.csv](phase3_minibatch_ensemble_summary.csv) and [phase3_minibatch_all_models.csv](phase3_minibatch_all_models.csv). Both `model_0` [`m0`] and 5-model `mean ± SD` across `model_0..4` are reported.)*

| Job Name (`len`, Seed) | Motifs (`#1`/`#2`) | `pTM` `m0` (`mean ± SD`) | `ipTM` `m0` (`mean ± SD`) | Prot Cα `pLDDT` `m0` (`mean ± SD`) | `% ≥ 70` `m0` (`mean ± SD`) | Cleft / AMP `pLDDT` (`m0`) | Inter-Motif Spacing `mean ± SD` (Å) | `T1` / `T2 → AMP O_P` `mean` (Å) | `loc15 5′-P → 4YE2` `mean ± SD` (Å) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`PX207553_Sobecovirus_ORF3a_FL_AMP`** (`250 aa`, `1310650507`) | `HLT` / `HIT` | `0.68` (`0.664 ± 0.011`) | **`0.87`** (`0.842 ± 0.022`) | `70.67` (`70.46 ± 0.62`) | `60.4%` (`60.0 ± 1.0%`) | `91.09` / `71.33` | `6.962 ± 0.145` | `2.759` / `2.485` | **`0.607 ± 0.202`** |
| **`PX207553_Sobecovirus_ORF3a_core79_232_AMP`** (`154 aa`, `1448868125`) | `HLT` / `HIT` | **`0.84`** (`0.832 ± 0.013`) | `0.85` (`0.798 ± 0.039`) | **`88.63`** (`89.20 ± 0.68`) | **`92.9%`** (`93.3 ± 1.6%`) | `93.19` / `77.79` | `7.054 ± 0.238` | `2.439` / `2.452` | **`0.569 ± 0.069`** |
| **`PX207553_Sobecovirus_ORF3a_FL_apo`** (`250 aa`, `742692261`) | `HLT` / `HIT` | `0.64` (`0.636 ± 0.005`) | — | `71.21` (`70.67 ± 0.55`) | `61.2%` (`60.6 ± 1.1%`) | `91.26` / — | `6.856 ± 0.105` | — | — |
| **`AncRVA_viralOnly_AMP`** (`142 aa`, `375550762`) | `HLT` / `HIT` | `0.87` (`0.858 ± 0.008`) | `0.75` (`0.722 ± 0.031`) | `93.78` (`93.45 ± 0.26`) | `95.8%` (`95.2 ± 0.3%`) | `90.70` / `62.36` | `5.981 ± 0.301` | `2.534` / `2.399` | **`0.564 ± 0.388`** |
| **`AncToV_viralOnly_AMP`** (`141 aa`, `1521536229`) | `HIS` / `HLT` | **`0.89`** (`0.880 ± 0.010`) | **`0.90`** (`0.872 ± 0.023`) | **`95.75`** (`95.48 ± 0.21`) | **`100.0%`** (`100.0 ± 0.0%`) | `97.40` / `88.76` | `7.477 ± 0.084` | `2.632` / `2.534` | **`0.709 ± 0.044`** |
| **`ShrewOrf4_KY370053_FL_apo`** (`249 aa`, `1074856291`) | `HVT` / `HLK` | `0.21` (`0.206 ± 0.005`) | — | `33.44` (`32.93 ± 0.50`) | `0.0%` (`0.0 ± 0.0%`) | `32.67` / — | `32.221 ± 6.646` | — | — |
| **`ShrewOrf4_KY370053_core160_apo`** (`160 aa`, `1363569480`) | `HVT` / `HLK` | `0.20` (`0.206 ± 0.005`) | — | `34.30` (`34.79 ± 0.49`) | `0.0%` (`0.0 ± 0.0%`) | `31.69` / — | `26.967 ± 5.064` | — | — |

---

## 3. Table 2: `PX207553` *Sobecovirus* `ORF3a` Complete 3D Structural Neighborhood

*(Source: [phase3_sobecovirus_3d_neighborhood.csv](phase3_sobecovirus_3d_neighborhood.csv). Both `TM_norm_query` and `TM_norm_target` are reported per `AGENTS.md` Guardrail #5 for `pLDDT ≥ 70`-masked `FL_AMP_m0` [`151 aa`] and isolated `core79_232_AMP_m0` [`154 aa`], sorted by `FL_AMP_m0_p70` `TM_max`.)*

| Target Structure | Clade / Source | `FL_AMP_p70` `L_ali` | `FL_AMP_p70` `RMSD` (Å) | `FL_AMP_p70` `Seq ID` | `FL_AMP_p70` `TM_q` / `TM_t` | `core79_232` `RMSD` (Å) | `core79_232` `TM_q` / `TM_t` |
|---|---|---:|---:|---:|---:|---:|---:|
| **`AncToV_AF2_deposited`** (`141 aa`) | Torovirus (AF2) | `137` | `2.27` | `27.0%` | `0.7906` / **`0.8405`** | `2.43` | `0.7222` / `0.7792` |
| **`AncToV_viralOnly_AF3_m0`** (`141 aa`) | Torovirus (AF3 viralOnly) | `135` | **`2.04`** | `24.4%` | `0.7898` / **`0.8403`** | `2.40` | `0.7303` / `0.7888` |
| **`AncMerbeco_Core_AF3_p70`** (`167 aa`) | Merbecovirus (AF3 `pLDDT ≥ 70`) | `141` | `2.07` | `17.0%` | **`0.8083`** / `0.7389` | **`2.11`** | **`0.8029`** / `0.7476` |
| **`5JJ2_TrueHuman_AKAP7`** (`211 aa`, `1.25 Å`) | Host True Human AKAP7 | `149` | `2.82` | `18.1%` | **`0.7976`** / `0.5971` | `2.74` | **`0.7971`** / `0.6071` |
| **`2VFK_Rat_AKAP7`** (`205 aa`, `1.50 Å`) | Host Rat AKAP7 | `145` | `2.42` | `17.2%` | **`0.7976`** / `0.6108` | `2.83` | `0.7770` / `0.6092` |
| `AncRVBG_AF2_deposited` (`115 aa`) | RVB/RVG (AF2) | `108` | `2.50` | `18.5%` | `0.6190` / `0.7897` | `2.61` | `0.6016` / `0.7742` |
| `4Z5V_MHV_NS2` (`161 aa`, `3.05 Å`) | Embecovirus (X-ray) | `138` | `2.38` | `20.3%` | `0.7717` / `0.7297` | `2.55` | `0.7436` / `0.7157` |
| `4YE2_RVA_VP3_A2P` (`142 aa`, `3.10 Å`) | RVA (X-ray + `A2P`) | `126` | `2.26` | `27.0%` | `0.7198` / `0.7602` | `2.37` | `0.7188` / `0.7726` |
| `AncAlphaCoV_Core_AF3_p70` (`171 aa`) | Rodent α-CoV (AF3 `pLDDT ≥ 70`) | `142` | `2.76` | `17.6%` | `0.7546` / `0.6795` | `2.89` | `0.7403` / `0.6778` |
| `4RPT_RVA_VP3_apo` (`144 aa`, `1.35 Å`) | RVA (X-ray apo) | `128` | `2.58` | `26.6%` | `0.7081` / `0.7381` | `2.50` | `0.7014` / `0.7434` |
| `AncRVBG_N1_AF3_m0` (`115 aa`) | RVB/RVG (AF3) | `106` | `2.98` | `17.0%` | `0.5669` / `0.7133` | `3.21` | `0.5517` / `0.7005` |
| **`ShrewOrf4_AF2_res1_125`** (`125 aa`) | **Shrew *Soracovirus* (AF2 `1–125`)** | `111` | `2.81` | **`15.3%`** | `0.5978` / **`0.7008`** | `2.94` | `0.5827` / **`0.6920`** |

*Self-consistency checks:* `PX207553_FL_AMP_m0_p70` vs. `PX207553_FL_apo_m0_p70`: **`RMSD = 0.40 Å`, `TM_q = 0.9599`, `TM_t = 0.9474`, `L_ali = 146`**. `PX207553_FL_AMP_m0_p70` vs. `PX207553_core79_232_AMP_m0`: **`RMSD = 1.40 Å`, `TM_q = 0.9147`, `TM_t = 0.8976`, `L_ali = 146`**. Full-length unmasked `PX207553_FL_AMP_m0_full` (`250 aa`) vs. `AncToV_viralOnly_AF3_m0` reaches `TM_t = 0.8571` (`RMSD = 1.91 Å`, `L_ali = 137`) and vs. `4YE2` reaches `TM_t = 0.8256` (`RMSD = 2.09 Å`, `L_ali = 136`), demonstrating that the `78`-aa disordered N-terminal tail inflates `TM_norm_query` length-dilution exactly as observed in Merbecovirus NS4b (`AM-03`), which `pLDDT ≥ 70` masking cleanly removes.

---

## 4. Table 3: Unified 5/5 Clade Outgroup-Free Viral-Only AF3 Symmetry

*(Sources: [phase3_5of5_viral_only_summary.csv](phase3_5of5_viral_only_summary.csv) and [4ye2_af3_all_models_overlay.csv](4ye2_af3_all_models_overlay.csv). Every construct was reconstructed strictly from viral sequences with zero AKAP7 sequence and zero AKAP7 outgroup rooting, then co-folded blind with `5′-AMP`.)*

| Clade | AF3 Construct (`ASR Node`, `len`) | `pTM` `m0` (`mean ± SD`) | `ipTM` `m0` (`mean ± SD`) | Cleft / AMP `pLDDT` (`m0`) | `5JJ2` `pLDDT ≥ 70` (`RMSD` / `TM_q` / `TM_t`) | `4YE2` (`RMSD` / `TM_q` / `TM_t`) | `loc15 5′-P → 4YE2` (Å) | `Ade → 4YE2 Ade` (Å) | Outgroup / AF2 Counterpart (`RMSD` / `TM_max`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Embeco** | `AncEmbeco_viralOnly_AMP` (`Node24`, `264 aa`) | `0.90` (`0.892 ± 0.004`) | `0.92` (`0.906 ± 0.017`) | `98.72` / `86.55` | `2.76 Å` / `0.605` / **`0.732`** | `2.12 Å` / `0.484` / `0.853` | **`0.54`** | **`1.70`** | `AF2_AncEmbeco_Core` (`0.74 Å` / **`0.960`**) |
| **Merbeco** | `AncMerbeco_viralOnly_AMP` (`Node8`, `249 aa`) | `0.73` (`0.724 ± 0.005`) | `0.94` (`0.926 ± 0.015`) | `96.83` / `87.29` | `3.18 Å` / **`0.731`** / `0.634` | `2.25 Å` / `0.491` / `0.810` | **`0.59`** | `6.09` | `AF3_AncMerbeco_Core_m0` (`1.82 Å` / **`0.884`**) |
| **RVA** | `AncRVA_viralOnly_AMP` (`Node2`, `142 aa`) | `0.87` (`0.858 ± 0.008`) | `0.75` (`0.722 ± 0.031`) | `90.70` / `62.36` | `2.64 Å` / **`0.795`** / `0.544` | **`0.93 Å`** / **`0.964`** / **`0.964`** | **`0.56`** | `5.57` | `AncRVA_AF2_deposited` (`0.87 Å` / **`0.978`**) |
| **RVBG** | `AncRVBG_viralOnly_AMP` (`Node20`, `115 aa`) | `0.87` (`0.856 ± 0.013`) | `0.84` (`0.774 ± 0.045`) | `90.54` / `76.56` | `2.84 Å` / **`0.712`** / `0.424` | `2.57 Å` / `0.742` / `0.620` | `2.06` (`m0 = 0.58`*) | `7.84` | `AF3_AncRVBG_N1_AMP_m0` (`0.99 Å` / **`0.957`**) |
| **ToV** | `AncToV_viralOnly_AMP` (`Node4`, `141 aa`) | `0.89` (`0.880 ± 0.010`) | `0.90` (`0.872 ± 0.023`) | `97.40` / `88.76` | `2.47 Å` / **`0.811`** / `0.571` | `1.76 Å` / `0.754` / `0.749` | **`0.71`** | **`2.28`** | `AncToV_AF2_deposited` (`0.97 Å` / **`0.957`**) |

*\*For `AncRVBG_viralOnly_AMP` (`115 aa`), `model_0` places `5′-P` at `0.584 Å` (`loc15`) from `4YE2 5′-P` (`m0–m3` = `0.584, 1.601, 1.695, 0.790 Å`, mean `1.17 Å`), while `model_4` samples an alternate outward pose (`5.637 Å`), raising the 5-model mean to `2.061 Å`.*

---

## 5. Table 4: Strict Taxonomic Separation — Shrew *Soracovirus* (`KY370053`) vs. Shrew *Sobecovirus* (`PX207553`)

*(Source: [phase3_shrew_vs_sobecovirus_comparison.csv](phase3_shrew_vs_sobecovirus_comparison.csv). Both viruses infect shrews [Eulipotyphla: Soricidae] and carry ~`250`-aa accessory ORFs, yet belong to different genera [*Alphacoronavirus* vs. *Betacoronavirus*] and exhibit diametrically opposite motif integrity and AF3 folding outcomes.)*

| Construct | Subgenus (Genus) | Engine / State | `len` | Catalytic Motifs | Mean `pTM` | Mean `ipTM` | Prot `pLDDT` | `% ≥ 70` | `5JJ2` `RMSD` / `TM_q` / `TM_t` | `4YE2` `TM_t` |
|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|
| `ShrewOrf4_KY370053 (AF2 v2.1.2 FL)` | *Soracovirus* (α-CoV) | AF2 apo | `249` | `HVTL` / `HLKI` (broken) | — | — | `65.38` | `50.2%` | `4.05 Å` / `0.492` / `0.564` | — |
| `ShrewOrf4_KY370053 (AF2 res 1–125)` | *Soracovirus* (α-CoV) | AF2 apo core | `125` | `HVTL` / `HLKI` (broken) | — | — | `82.27` | `86.4%` | `3.24 Å` / `0.699` / `0.456` | `0.658` |
| `ShrewOrf4_KY370053_FL_AMP` (Phase 2) | *Soracovirus* (α-CoV) | AF3 + `AMP` | `249` | `HVTL` / `HLKI` (broken) | `0.202` | `0.220` | `32.49` | `0.0%` | `5.69 Å` / `0.249` / `0.281` | `0.293` |
| `ShrewOrf4_KY370053_FL_apo` (Phase 3) | *Soracovirus* (α-CoV) | AF3 apo | `249` | `HVTL` / `HLKI` (broken) | `0.206` | — | `32.93` | `0.0%` | `6.14 Å` / `0.231` / `0.259` | `0.282` |
| `ShrewOrf4_KY370053_core160_apo` (Phase 3) | *Soracovirus* (α-CoV) | AF3 apo core160 | `160` | `HVTL` / `HLKI` (broken) | `0.206` | — | `34.79` | `0.0%` | `5.52 Å` / `0.272` / `0.220` | `0.252` |
| **`PX207553_Sobecovirus_ORF3a_FL_apo`** | ***Sobecovirus* (β-CoV)** | **AF3 apo** | `250` | **`HLTF` / `HITL` (intact)** | **`0.636`** | — | **`70.67`** | **`60.6%`** | `2.79 Å` / **`0.809`** / `0.608` | **`0.771`** |
| **`PX207553_Sobecovirus_ORF3a_FL_AMP`** | ***Sobecovirus* (β-CoV)** | **AF3 + `AMP`** | `250` | **`HLTF` / `HITL` (intact)** | **`0.664`** | **`0.842`** | **`70.46`** | **`60.0%`** | `2.76 Å` / **`0.809`** / `0.601` | **`0.757`** |
| **`PX207553_Sobecovirus_ORF3a_core79_232_AMP`** | ***Sobecovirus* (β-CoV)** | **AF3 + `AMP` core** | `154` | **`HLTF` / `HITL` (intact)** | **`0.832`** | **`0.798`** | **`89.20`** | **`93.3%`** | `2.56 Å` / **`0.814`** / `0.583` | **`0.755`** |

---

## 6. Summary Figure

![Phase 3 AlphaFold 3 Mini-Batch Validation](figures/fig_phase3_minibatch_af3.png)

*Figure ([fig_phase3_minibatch_af3.png](figures/fig_phase3_minibatch_af3.png) / [SVG](figures/fig_phase3_minibatch_af3.svg)): **(A)** Per-residue Cα `pLDDT` profiles (`model_0`) showing `PX207553` *Sobecovirus* `ORF3a` cleanly folding its `79–232` 2H-PDE core (`pLDDT 86 FL / 89 core`) both apo and with `5′-AMP` around intact `HLTF (115)` / `HITL (193)` motifs, contrasted against `ShrewOrf4` (`KY370053`) collapsing across all three AF3 regimes (`FL+AMP`, `FL apo`, `core160 apo`, `0% ≥ 70`) versus deposited AF2 v2.1.2 (`res 1–125`). **(B)** Complete 3D structural neighborhood of `PX207553` (`FL+AMP pLDDT ≥ 70` solid vs. `core79_232` hatched) showing top congruence with Torovirus `AncToV`, Merbecovirus `AncMerbeco_Core`, and True Human AKAP7 `5JJ2`, and weakest alignment to `ShrewOrf4`. **(C)** Unified 5/5 clade outgroup-free viral-only AF3 symmetry (`Embeco`, `Merbeco`, `RVA`, `RVBG`, `ToV`) showing near-identity to outgroup-rooted/deposited counterparts (`0.74–1.82 Å`), strong True Human `5JJ2` fold match, and high-confidence `5′-AMP` docking onto `4YE2` `5′-P`. **(D)** Head-to-head AF3 separation between Shrew *Soracovirus* (`KY370053`) and Shrew *Sobecovirus* (`PX207553`).*

---

## 7. Machine-Verified Methods & Reproducibility

- **Compute environment (`pnas2024_reanalysis`):** `Python 3.11.18`, `US-align 20241108`, `Biopython 1.88`, `NumPy 2.4.6`, `pandas 3.1.1`, `Matplotlib 3.11.2`. Zero `random` / `numpy.random` calls across `scripts/ws3c_phase3_04_analyze_minibatch.py` and `scripts/ws3c_phase3_05_plot_minibatch.py`.
- **AF3 Server inputs & raw outputs:** `output/af3_upload/pnas2024_phase3_minibatch.json` (`MD5: b98dc038cf97088c45da4e478a6e4bd6`), `7` job folders (`35` `*_model_{0..4}.cif` files, `35` `*_summary_confidences_{0..4}.json`, `35` `*_full_data_{0..4}.json`, and `7` `*_job_request.json` files containing exact server-assigned seeds) stored read-only in `results/ws3c_af3_validation/phase3_af3_raw/`.
- **Analysis pipeline (`scripts/ws3c_phase3_04_analyze_minibatch.py`):**
  - Clean Chain A export & `pLDDT ≥ 70` masking (`L161–L185`) into `pdb_chainA/` (`36` PDBs including `ShrewOrf4_AF2_res1_125.pdb`, `L188–L200`) and `pdb_chainA_plddt70/` (`25` PDBs; `ShrewOrf4` AF3 models have `0` residues ≥ 70).
  - Structural superposition (`L84–L115`): verbatim `USalign -mol prot <mob_pdb> <ref_pdb>` (with `-m <mat_path>` for global rigid-body ligand transfer), always recording both `TM_norm_query` and `TM_norm_target`.
  - Strict local 15-atom catalytic-motif Kabsch alignment (`L71–L81`, `L157–L158`, `L324–L334`): backbone `N, CA, C` atoms of Motif #1 (`H-X-T/S`) + Motif #2 (`H-X`) onto `4YE2` Chain A `H718-L719-T720 + H797-I798` (`L210`) and `2VFK` Chain A `H132-I133-T134 + H224-L225` (`L214`).
  - Symmetry-optimal `5′-AMP` vs. `4YE2 A2P` / `2VFK AMP` heavy-atom RMSD (`L118–L135`): exact minimization over all `3! = 6` terminal phosphate oxygen permutations (`O1P/O2P/O3P` vs. `OP1/OP2/OP3`) across the 23 shared heavy atoms.
  - Active-site cleft definition (`L236`): `±5` residues flanking Motif #1 and Motif #2 for cleft Cα `pLDDT` and cleft↔`AMP` `PAE` (`L277–L287`).
- **Saved empirical CSV tables & figure script:**
  - [phase3_minibatch_all_models.csv](phase3_minibatch_all_models.csv) (`35` model rows)
  - [phase3_minibatch_ensemble_summary.csv](phase3_minibatch_ensemble_summary.csv) (`7` job summary rows)
  - [phase3_sobecovirus_and_shrew_plddt_profiles.csv](phase3_sobecovirus_and_shrew_plddt_profiles.csv) (per-residue `pLDDT` curves)
  - [phase3_sobecovirus_3d_neighborhood.csv](phase3_sobecovirus_3d_neighborhood.csv) (`52` `USalign` comparisons)
  - [phase3_5of5_viral_only_summary.csv](phase3_5of5_viral_only_summary.csv) (`5` unified outgroup-free clades)
  - [phase3_shrew_vs_sobecovirus_comparison.csv](phase3_shrew_vs_sobecovirus_comparison.csv) (`8`-row *Soracovirus* vs. *Sobecovirus* table)
  - Plotting script (`scripts/ws3c_phase3_05_plot_minibatch.py`, reads strictly from the saved CSVs above + [4ye2_af3_all_models_overlay.csv](4ye2_af3_all_models_overlay.csv) for `AncRVBG_viralOnly_AMP` `m0` `0.584 Å`) → [fig_phase3_minibatch_af3.png](figures/fig_phase3_minibatch_af3.png) and [fig_phase3_minibatch_af3.svg](figures/fig_phase3_minibatch_af3.svg).
