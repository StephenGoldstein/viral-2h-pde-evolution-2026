# Workstream 4 — 3D Structural & Crystallographic Audit of Conserved 2H-PDE Motifs and the Upstream `[−3, −2, −1]` ↔ R-loop Interface

**Reproducible script:** `scripts/ws4_02_motif_3d_audit.py`  
**Quantitative outputs (`results/ws4_motif_coevolution/struct/`):**
- `ramachandran_audit.csv` — Exact `(φ, ψ)` angles across all 8 experimental structures (17 chains), 23 five-model AF3 ensembles (115 models; circular mean ± SD), and 13 AF2 models.
- `motif_contacts_experimental.csv` — Heavy-atom H-bonds (`≤ 3.5 Å`), hydrophobic/π-stacking (`≤ 3.8 Å`), and ligand contacts across all 4 AKAP7-derived motifs in all experimental structures.
- `upstream_rloop_experimental.csv` — Atom-level `[−3, −2, −1]` ↔ R-loop distances, mean B-factors, direct H-bonds, and crystallographic water bridges across all experimental chains.
- `upstream_rloop_af3_ensembles.csv` — Per-construct 5-model AF3 ensemble distances (mean ± SD, min–max, `k/5` occupancy at `≤ 3.5 Å`, mean pLDDT).
- `upstream_rloop_af2_models.csv` — Single-model AF2 comparison distances and pLDDTs.
- `akap7_fl_plddt_profile.csv` — Per-residue AF2 pLDDT profile of full-length Human AKAP7δ (`Q9P0M2`, AA 1–95) paired with `5JJ2` crystal B-factors (AA 76–95).
- `motif_3d_audit_summary.json` — Machine-readable summary including PDB header provenance and `4RPT` crystallographic symmetry-mate audit.
- `pdb_downloads/` — Raw RCSB downloads of `4RPT` (`.pdb`/`.cif`), `5AF2` (`.pdb`/`.cif`), and `6O6B` (`.pdb`/`.cif`).

---

## Executive Summary (Experimental vs. Predicted Evidence Strictly Separated)

1. **All four conserved AKAP7-derived motifs perform invariant, experimentally verified 3D structural roles across vertebrate AKAP7 (`5JJ2`, `2VFK`, `2VFY`), MHV NS2 (`4Z5V`), and RVA VP3 (`4RPT`, `5AF2`, `4YE2`, `6O6B`):**
   - **Motif 1 (`PxxF`)** nucleates β1 and staples the N-terminal strand between **Catalytic Motif 1 (`H-Φ-T/S-Φ`)** and the **C-terminal β-strand** (`2.80–3.24 Å` antiparallel β-sheet H-bonds; `Phe` packs directly at `3.59–4.00 Å` against Catalytic `His1` and the C-terminal strand; `Asn` at pos 2 forms a 4-way H-bond staple in `2VFK`, `5JJ2`, `4RPT`, and `4Z5V`).
   - **Motif 2 (Mid β-hairpin `LG..V`)** forms the **base of the adenine/ribose pocket** (`2VFK F179` / `4YE2 L758` pack at `3.25–3.45 Å` against the adenine ring; `2VFK V183` / `4YE2 I762` contact ribose `O4'` at `3.30–3.83 Å`) and hydrogen-bonds antiparallel directly onto **Catalytic Motif 2 (`H-Φ-T/S-Φ`)** (`2.69–3.07 Å`).
   - **Motif 3 (`(R/Q)xxG` Schellman helix C-cap)** terminates the pre-R-loop α-helix via an **obligate positive-φ residue** (`+69.4°` to `+99.9°` for Gly in `5JJ2`, `2VFK`, `2VFY`, `4Z5V`; `+52.5°` to `+67.0°` α_L exception for **`RVA Q785`** in `4RPT`/`5AF2`/`4YE2`/`6O6B`, stabilized in `4RPT:A`, `4YE2:A`, and `D2`-symmetrized `6O6B` by an internal `i → i−2` `Q785.NE2–K783.O` H-bond of `2.72–3.01 Å`). Its pos 1 `R/Q` sidechain reaches forward to tether the R-loop pos 1 carbonyl (`2VFK Q209–A215.O = 3.08 Å`; `2VFY = 2.96 Å`; `4Z5V:A R111–A117.O = 3.04 Å`; AF3 Embeco/ToV/Sobeco `2.53–2.94 Å`).
   - **Motif 4 (R-loop `x-G-[E/Q]-S-R`)** pivots on an **obligate positive-φ conformational hinge** at pos 2 (`G211/G216` in AKAP7 `+83.3°` to `+86.2°`; non-Gly `D118` in `4Z5V:A` `+76.9°`; `G789` in nucleotide-bound `4YE2:A` `+100.8°, +164.9°` and full-length cryo-EM `6O6B` `+92.8°, +153.6°`, flipping to `-64.6°, +127.4°` in apo/open `4YE2:B`). Pos 3 (`E` in AKAP7, `Q` in viral clades) buttresses the adenine-stacking `Arg` (`2VFK E217.OE1–R219.NH2 = 2.83 Å`; `4Z5V:A Q119.OE1–R121.NH2 = 3.18 Å`), while pos 5 `Arg` cation–π stacks parallel onto adenine (`3.18–3.52 Å` in `2VFK` and `4YE2:A`) and the `R+1` carbonyl recognizes adenine `N6` (`2VFK T220.O–AMP.N6 = 3.49 Å`; `4YE2:A M793.O–A2P.N6 = 3.53 Å`).

2. **Experimental vs. Predicted Audit of the Upstream `[−3, −2, −1]` ↔ R-loop H-Bond Interface Reveals State-Dependent Experimental Geometry and a Sharp Construct-Truncation Effect:**
   - **Vertebrate AKAP7 (experimental `5JJ2`, `2VFK`, `2VFY`):** Uses **`Tyr(−2).OH` → `Gly(R2).O/N`** (`2.65–2.72 Å` / `3.13–3.24 Å`). Position `−3` (`D82` in `5JJ2`) does **not** touch the R-loop (`11.26 Å`); instead `D82.OD2` forms an NLS-helix cap salt bridge with `K78.NZ` (`2.71 Å`). Full-length Human AKAP7δ (`AF_Q9P0M2`) is intrinsically disordered across AA 1–48 (`mean pLDDT = 38.7`, range `27.2–55.3`) and AA 49–75 (`mean = 40.0`), transitions through the `R76–K81` NLS (`mean = 58.5`; elevated `5JJ2` B-factors `39.4–60.5 Å²`), and snaps to high order across `D82-Y83-Q84` (`mean pLDDT = 84.0`; `5JJ2` B = `19.9–25.2 Å²`) into `P85-N86-Y87-F88` (`mean pLDDT = 96.5`).
   - **No single experimental viral structure exhibits a simultaneous three-contact upstream–R-loop H-bond network — experimental structures span four distinct states depending on construct boundaries, crystal packing, and nucleotide binding:**
     1. **`4Z5V` (MHV NS2 apo, 3.05 Å):** PDB `COMPND`/`SEQRES` proves `A2-F3-A4-D5-K6` **was present in the expressed construct** (`UNP 2–199` + C-term `GSGSHHHHHH`), **not** engineered away. Yet `A2-F3-A4-D5` are completely disordered (`REMARK 465`) in both chains (`K6` also missing in Chain A; `B = 95.7 Å²` in Chain B), proving that in apo MHV NS2 crystals `ADK` does not form an ordered upstream–R-loop H-bond interface.
     2. **`5AF2` (RVA VP3 apo, 1.39 Å, 4 chains):** PDB `SEQADV` proves native `A694-D695` were **truncated from the construct** and replaced by expression-tag `S693-N694-A695` (`693–694` missing). Consequently, all 4 chains lack any upstream–R-loop H-bond interface (`A695.O–Q790.NE2 = 10.05–12.85 Å`).
     3. **`4RPT` (RVA VP3 + malonate, 1.35 Å, 2 chains):** Chain A resolves native `A694-D695-D696` and exhibits a high-resolution **`D695.O–Q790.NE2 = 2.74 Å`** H-bond (`B = 18.9 Å²`) plus **two crystallographic water bridges from `D696.OD1`** (`HOH:A:1204` to `S791.OG`, `3.09 / 3.00 Å`; `HOH:A:1224` to `Q790.O`, `2.91 / 3.33 Å`), while `A694.N–G789.O` (`9.52 Å`) is not formed. Crucially, our crystallographic symmetry audit reveals **why `D695`'s carboxylate points outward (`11.61 / 11.95 Å` from `S791.OG`) in `4RPT:A`**: `D695.OD1` is pulled away by a **`2.92 Å` intermolecular crystal-packing H-bond to symmetry-mate `A:GLU711.N`** (sym op 2, cell shift `[+1,0,0]`) while `D695.OD2` H-bonds to solvent `HOH:A:1173` (`2.65 Å`). In Chain B, `A694-D695` are disordered (`REMARK 465`).
     4. **`6O6B` (Full-length RVA VP3 tetramer cryo-EM, 2.70 Å, `D2`-symmetrized) & `4YE2` (RVA VP3 + `A2P` nucleotide, 3.10 Å):** Free of crystal packing and with the full native upstream linker (`...T692-Y693-A694-D695-D696`), **`6O6B`** (`D2`-symmetrized, `n_unique = 1` unique monomer with flat PDE-domain `B = 58.7 Å²`) holds `G789` in the active positive-φ state (`+92.8°, +153.6°`) and forms **both `A694.N–G789.O = 3.05 Å`** and **`D695.O–Q790.NE2 = 3.36 Å`**, rotating `D695.OD1` inward to `3.66 Å` from `S791.N` (`5.34 Å` from `S791.OG`; no direct `D695–S791` H-bond). In **`4YE2` Chain A** (`3.10 Å`, `R_work = 0.261`, `R_free = 0.272`, bound to `A2P`), the R-loop closes over the nucleotide (`G789 = +100.8°, +164.9°`) and places `D695.OD2` `2.50 Å` from `S791.OG` (whereas `SO4`-bound Chain B is wide open at `20.04 Å` with `G789 = -64.6°`); however, **`D695.OD2` has elevated `B = 67.2 Å²` (>90th percentile of Chain A; `S791.OG B = 56.0 Å²`)**, making the `2.50 Å` O–O distance marginally tight / poorly constrained in rotamer geometry, AND neither `A694.N–G789.O` (`5.10 Å`) nor `D695.O–Q790.NE2` (`5.56 Å`; `3.89 Å` to `OE1`) is formed in `4YE2:A`.
   - **AlphaFold 3 5-model ensembles reveal construct-boundary dependence and exact per-leg occupancy (strictly predicted, not experimental):**
     - **Upstream-extended AF3 constructs** (`ancembeco_viralonly_amp`, `anctov_viralonly_amp`, `px207553_sobeco_fl_amp`, `px207553_sobeco_fl_apo`) consistently predict **`A(−3).N–R2.O`** (`2.57–2.75 Å`, `5/5`) and **`D/E(−2).SC–R4.N`** (`2.62–2.87 Å`, `5/5`) with sub-0.15 Å SD. However, **`D(−2).O–Q(R3).NE2 ≤ 3.5 Å` occurs in `0/5` models of `AncEmbeco`** (`4.01 ± 0.08 Å`; `A6.O–Q121.NE2 = 3.38 ± 0.04 Å`, `5/5`) and **`0/5` models of `AncToV`** (`3.62 ± 0.07 Å`), hitting `5/5` only in `Sobecovirus FL` (`E80.O–Q186.NE2 = 3.35–3.44 Å`, where `K187.NZ` faces solvent at `6.45–7.03 Å`). Although `AncEmbeco` and `AncToV` AF3 also predict `D(−2).SC–S(R4).OG` (`2.77–2.86 Å`, `5/5`), published MHV-A59 `S120A` mutagenesis (`Roth-Cross et al. 2009`) proves the `Ser.OG` hydroxyl contact is dispensable in vivo, focusing functional attention on the backbone-mediated `A(−3).N–R2.O` and `D/E(−2).SC–R4.N` tethers.
     - **Truncated-at-`−3` AF3 constructs** (`px207553_sobeco_core_amp`, `ancrva_viralonly_amp`, and all 11 truncated `RVB/G` constructs) **lose the native upstream–R-loop H-bond interface** (`0/5`–`1/5` models for `u3N–rl2O`; `0/5` for `u2SC–rl4N/SC`; `2/5` for `D2.O–Q97.NE2` in `AncRVA`). Comparing `sobeco_fl_amp` (`5/5`) vs `sobeco_core_amp` (`0/5`–`1/5`) on the exact same protein proves that **N-terminal truncation right at position `−3` destabilizes the interface in AF3**. Accordingly, **3D confirmation of an upstream–R-loop H-bond interface in `RVB/G` is explicitly withheld** pending VP3-linker-extended AF3 models.
     - **Merbecovirus (`ELQ`/`HPQ`/`VTQ`/`VQK`/`CEK` + remodeled `YNSGL`/`YNSHL`):** `0/5` models across all 5 AF3 ensembles (`10.33–10.94 Å`) and `0/4` AF2 models (`10.08–11.16 Å`) form any `[−3, −2, −1]` ↔ R-loop H-bond.
     - **Steric basis for `Ala(−3)` conservation:** In `6O6B:A` (experimental) and full-length AF3 models (Embeco, ToV, Sobeco), when `A(−3).N` H-bonds to `R2.O`, the `A(−3).CB` methyl packs tightly (`3.33–3.87 Å`) into a restricted pocket walled by `Cat1+4..+6` (`L724-Y725` in `6O6B`; `M53-L54-D55` in Embeco; `M46-L47-S48` in ToV; `V120-M121-K122` in Sobeco) and the R-loop hinge carbonyl, sterically excluding bulky sidechains.

---

## 1. Provenance of Experimental Crystal & Cryo-EM Structures

| PDB | Organism / Protein | Method & Res. | Chains (Waters) | Ligand(s) | Expressed Construct (`COMPND`/`SEQRES`/`SEQADV`) | Resolved N-terminus & Missing (`REMARK 465`) |
|---|---|---|---|---|---|---|
| `5JJ2` | Human AKAP7γ/δ | X-ray, **1.25 Å** | A (255) | 6 × `MLI` | UNP 76–286 (`RKKKRKDYQPNYF...`) | Full `R76–K286` resolved (no missing residues); NLS B = `39.4–60.5 Å²`, `DYQ` B = `19.9–25.2 Å²` |
| `2VFK` | Rat AKAP7δ | X-ray, **1.50 Å** | A (217) | **`5'-AMP`** | Fragment 88–292 (`YQPNYF...`; `D87` not in construct) | `Y88–D292` resolved (`Y88` B = `15.5 Å²`) |
| `2VFY` | Rat AKAP7δ | X-ray, **1.80 Å** | A (98) | Apo | Fragment 88–292 (`YQPNYF...`) | `Y88–E290` resolved (`K291–D292` missing) |
| `4Z5V` | MHV NS2 | X-ray, **3.05 Å** | A, B (0) | Apo | UNP `P19738` **2–199** (`AFADKPNHF...`) + C-term `GSGSHHHHHH` (200–209) | **Ch A:** `A2–K6` & `168–209` missing (coords start `P7`, B = `95.9 Å²`). **Ch B:** `A2–D5`, `R121–H122`, `135–139`, `152–159`, `169–209` missing (coords start `K6`, B = `95.7 Å²`) |
| `4RPT` | RVA VP3 PDE | X-ray, **1.35 Å** | A, B (170 / 158) | `MLI`, `EDO` | UNP `B3F2X4` **694–835** (`ADDPNYF...`) + N-term `S692-G693` tag | **Ch A:** `S692–E835` all resolved (`ADD` B = `18.0–19.2 Å²`). **Ch B:** `S692–D695` missing (starts `D696`, B = `45.6 Å²`) |
| `5AF2` | RVA VP3 PDE | X-ray, **1.39 Å** | A–D (168/187/143/99) | `15P`, `K⁺` (Ch A) | UNP `A2T3S1` **696–835** (`DPNYF...`) + **expression tag `S693-N694-A695`** (`SEQADV`) | All 4 chains: `S693–N694` missing; starts at tag **`A695`** (replacing native `D695`, B = `36.7–47.4 Å²`) |
| `4YE2` | RVA VP3 PDE | X-ray, **3.10 Å** | A, B (0 / 3) | **`A2P`** (Ch A), `SO4` (Ch B) | RVA VP3 PDE (`ADDPNYF...`) | **Ch A:** `A694–E835` resolved (`ADD` mean B = `48.7–58.0 Å²`; `D695.OD2` atom B = `67.2 Å²`, >90th pct). **Ch B:** `A694` missing (starts `D695`) |
| `6O6B` | Full-length RVA VP3 tetramer | Cryo-EM, **2.70 Å** | A–D (`D2`, `n_unique = 1`) (0) | `5GP` (GMP in N-term capping domain) | Full-length UNP **1–835** (`...T692-Y693-A694-D695-D696-P697...`) | Only `A640–K646` missing; `D2`-symmetrized tetramer (`n_unique = 1` monomer, flat PDE-domain `B = 58.7 Å²`); **entire native inter-domain linker into `ADD-PNYF` resolved** |

*(Internal geometry of `results/ws3_structures/superposed_rvbg/4RPT_RVA_VP3_on_2VFK.pdb` and `5AF2_RVA_VP3_on_2VFK.pdb` was cross-checked against raw RCSB `4RPT.pdb`/`5AF2.pdb`: e.g., `4RPT:A D695.O–Q790.NE2` = `2.743 Å` superposed vs `2.742 Å` raw.)*

---

## 2. Ramachandran `(φ, ψ)` Audit of the Two Obligate Positive-φ Positions

### 2A. Experimentally Determined Structures (Crystal & Cryo-EM)

| Structure | Chain | Clade | `[−3..−1]` | C-cap Motif | C-cap pos 4 | **C-cap `φ` (°)** | **C-cap `ψ` (°)** | R-loop Motif | R-hinge pos 2 | **R-hinge `φ` (°)** | **R-hinge `ψ` (°)** | Conformational State |
|---|---|---|---|---|---|---:|---:|---|---|---:|---:|---|
| `5JJ2` | A | AKAP7 | `DYQ` | `QEKG` | `G207` | **+92.06** | +6.78 | `VGESR` | `G211` | **+83.92** | −176.72 | Closed / active-like |
| `2VFK` | A | AKAP7 | `−YQ` | `QEKG` | `G212` | **+99.93** | +13.27 | `AGESR` | `G216` | **+86.24** | +178.34 | Closed (`5'-AMP` bound) |
| `2VFY` | A | AKAP7 | `−YQ` | `QEKG` | `G212` | **+96.58** | +12.95 | `AGESR` | `G216` | **+83.31** | +178.30 | Closed (apo) |
| `4Z5V` | A | Embeco | `---` | `RRRG` | `G114` | **+69.38** | +19.22 | `ADQSR` | **`D118`** | **+76.93** | −172.04 | Closed (non-Gly `D` in +φ!) |
| `4Z5V` | B | Embeco | `--K` | `RRRG` | `G114` | **+75.74** | +35.31 | `ADQS-` | **`D118`** | **+56.14** | +99.97 | Partially disordered (`R121` missing) |
| `4RPT` | A | RVA | `ADD` | `YKSQ` | **`Q785`** | **+52.80** | +45.05 | `FGQSR` | `G789` | **+68.40** | +30.23 | Half-open (malonate; `D695` sym-pinned) |
| `4RPT` | B | RVA | `--D` | `YKSQ` | **`Q785`** | **+52.53** | +45.58 | `FGQSR` | `G789` | **+77.06** | −104.49 | Half-open (`A694–D695` disordered) |
| `5AF2` | A–D | RVA | `-AD`*(tag)* | `YKNQ` | **`Q785`** | **+56.88 to +65.43** | +33.33 to +41.11 | `FGQSR` | `G789` | **+60.46 to +66.40** | +22.64 to +29.48 | Apo, tag-truncated (`A695` tag) |
| `4YE2` | **A** | RVA | `ADD` | `YKSQ` | **`Q785`** | **+67.04** | +38.98 | `FGQSR` | `G789` | **+100.78** | **+164.94** | **Closed (`A2P` nucleotide bound)** |
| `4YE2` | **B** | RVA | `-DD` | `YKSQ` | **`Q785`** | **+58.74** | +47.76 | `FGQSR` | `G789` | **−64.63** | +127.36 | **Flipped wide open (`SO4` bound)** |
| `6O6B` | A–D (`D2`, `n=1`) | RVA (FL) | `ADD` | `YKNQ` | **`Q785`** | **+60.85** | +46.24 | `FGQSR` | `G789` | **+92.81** | **+153.57** | **Closed (native FL linker; `D2` `n_unique=1`)** |

**Key Experimental Findings on Positive-φ Exceptions:**
1. **`RVA Q785` (Schellman C-cap α_L exception):** Across all experimental RVA structures (`4RPT` A/B, `5AF2` A–D, `4YE2` A/B, `D2`-symmetrized `6O6B`), `Q785` is **constitutively locked in the left-handed α_L positive-φ basin** (`φ = +52.5°` to `+67.0°`, `ψ = +33.3°` to `+47.8°`). In `4RPT:A` (`2.83 Å`), `4YE2:A` (`3.01 Å`), and `6O6B` (`2.72 Å`), `Q785.NE2` donates an internal `i → i−2` H-bond to `K783.O`, directly offsetting the steric penalty of a non-Gly α_L backbone, while maintaining canonical Schellman `Q785.N–Y782.O` (`2.53–3.42 Å`) and `Q785.N–F781.O` (`2.92–3.23 Å`) helix-capping H-bonds.
2. **`MHV D118` (R-loop hinge non-Gly positive-φ exception):** In `4Z5V:A`, `D118` (in `A117-D118-Q119-S120-R121`) adopts the exact mirror-β positive-φ basin (`φ = +76.93°, ψ = −172.04°`) of AKAP7 `G216` (`+86.24°, +178.34°`), stabilized by sidechain H-bonds `D118.OD2–H103.NE2` (`3.12 Å`) and `D118.OD1–T50.OG1` (`3.24 Å`).
3. **`G789` as a Nucleotide-Gated Hinge:** Comparing `4YE2:B` (`SO4`, `φ = −64.6°`, open) → `4RPT:A`/`5AF2` (`φ = +60–68°, ψ = +23–30°`, half-open) → `6O6B` (`+92.8°, +153.6°`) and `4YE2:A` (`A2P`-bound, `+100.8°, +164.9°`) directly proves experimentally that `G789` flips its `ψ` (and in apo `4YE2:B`, its `φ`) to open and close the R-loop over the adenine pocket.

### 2B. Predicted AlphaFold 3 Five-Model Ensembles (Circular Mean ± SD) & AF2 Comparisons

| Source | Construct | Clade | C-cap pos 4 | **C-cap `φ` (°)** | **C-cap `ψ` (°)** | R-hinge pos 2 | **R-hinge `φ` (°)** | **R-hinge `ψ` (°)** |
|---|---|---|---|---:|---:|---|---:|---:|
| AF3 (5) | `ancembeco_viralonly_amp` | Embeco | `G116` | +84.87 ± 2.69 | +10.73 ± 1.77 | **`D120`** | **+65.99 ± 2.15** | +164.94 ± 0.89 |
| AF3 (5) | `ancalphacov_core_amp` | α-CoV | `G107` | +84.12 ± 0.92 | +16.80 ± 0.32 | `G111` | +75.94 ± 17.49 | +146.48 ± 83.22 |
| AF3 (5) | `anctov_viralonly_amp` | ToV | `G105` | +81.86 ± 1.59 | +15.18 ± 1.25 | **`D109`** | **+63.50 ± 0.49** | +175.51 ± 3.13 |
| AF3 (5) | `ancrva_viralonly_amp` | RVA | **`Q92`** | **+57.40 ± 0.95** | +39.99 ± 0.61 | `G96` | +83.81 ± 17.54 | +126.31 ± 54.48 |
| AF3 (5) | `ancrvbg_n1_amp` | RVBG | `G76` | +70.69 ± 1.58 | +25.03 ± 3.37 | **`Q80`** | **−79.40 ± 21.50** | +130.83 ± 55.05 |
| AF3 (5) | `ancrvbg_viralonly_amp` | RVBG | **`D76`** | **+54.44 ± 0.22** | +41.02 ± 0.86 | **`Q80`** | **−67.90 ± 1.60** | +129.98 ± 1.74 |
| AF3 (5) | `rvbactive_gu391303_amp` | RVB | **`D76`** | **+56.05 ± 1.65** | +41.18 ± 0.68 | **`Q80`** | **−69.39 ± 10.99** | +148.96 ± 9.75 |
| AF3 (5) | `rvg_avocet_mh453852_amp` | RVG | **`H76`** | **+55.52 ± 0.84** | +41.96 ± 0.96 | **`Q80`** | **−73.62 ± 9.06** | +126.38 ± 7.91 |
| AF3 (5) | `rvg_duck_mt894415_amp` | RVG | `G76` | +74.60 ± 0.96 | +23.88 ± 1.28 | **`Q80`** | **−65.27 ± 4.66** | +125.02 ± 6.27 |
| AF3 (5) | `rvg_gull_pp239051_amp` | RVG | **`N76`** | **+58.61 ± 0.25** | +42.09 ± 0.53 | **`Q80`** | **−77.00 ± 4.15** | +123.10 ± 14.68 |
| AF3 (5) | `px207553_sobeco_fl_amp` | Sobeco | `G181` | +82.89 ± 2.66 | +13.73 ± 3.31 | `G185` | **+76.74 ± 3.35** | +168.55 ± 1.66 |
| AF3 (5) | `px207553_sobeco_fl_apo` | Sobeco | `G181` | +76.43 ± 1.98 | +12.61 ± 0.94 | `G185` | **+71.98 ± 0.88** | +168.90 ± 1.53 |
| AF3 (5) | `px207553_sobeco_core_amp` | Sobeco | `G103` | +84.11 ± 0.71 | +16.42 ± 2.39 | `G107` | +107.12 ± 7.53 | −178.30 ± 3.25 |
| AF3 (5) | `ancmerbeco_fl_amp` | Merbeco | `G168` | **+85.95 ± 0.32** | +5.36 ± 0.91 | `N173`*(div.)* | −88.12 ± 0.71 | +101.66 ± 0.30 |
| AF2 (1) | `AF2_Human_AKAP7_FL` | AKAP7 | `G207` | +83.12 | +8.35 | `G211` | +83.31 | +169.62 |
| AF2 (1) | `AF2_AncAlphaCoV` (FL) | α-CoV | `G113` | +78.10 | +13.52 | `G117` | +71.57 | +158.32 |
| AF2 (1) | `AF2_AncRVBG` | RVBG | `G76` | +68.10 | +19.12 | `Q80` | −90.01 | +144.81 |

**Key Predicted Observations:**
- The **Schellman helix C-cap (pos 4)** is **100% universally positive-φ (`+52.8°` to `+88.5°`) across all 23 AF3 ensembles (115/115 models) and all 13 AF2 models** — including non-Gly substitutions (`RVA Q92`, `RVB D76`, `RVG H76/N76/R76/K76`, all adopting `+52.8°` to `+58.6°` α_L geometry).
- **RVB/G `C-Q-Q-(H/S)-R`** uniformly converts the R-loop pos 2 hinge to **negative-φ `Q80`** (`−58.9°` to `−100.8°` across all 11 AF3 ensembles), while **Merbecovirus** retains the Schellman C-cap `G` (`+85.2°` to `+88.5°`) but completely remodels the R-loop (`N173` at `−88.1°`; a shifted `G175` sits at `+68.4°, +0.9°` in the `YNSGL` turn).

---

## 3. Atom-Level 3D Structural Audit of the Four AKAP7-Derived Motifs (Experimental Structures)

All distances below are directly measured from experimental coordinates (`motif_contacts_experimental.csv`):

### Motif 1: `PxxF` (β1 N-terminal Cap & Core Staple)
- **Anchoring onto Catalytic Motif 1 (`H-Φ-T/S-Φ`) and α1:**
  - `2VFK` (`P90-N91-Y92-F93`): `P90.CB–V137.CB = 3.65 Å`; `N91` forms a **4-way H-bond staple** (`N91.N–M138.O = 2.95 Å`, `N91.ND2–L140.O = 2.95 Å`, `N91.OD1–L140.N = 2.95 Å`, plus `N91.O–M270.N = 2.88 Å` to C-term β-strand); `Y92` β-bridges to `M138` (`2.93 / 3.08 Å`); **`F93.CE1–H132.CD2 = 3.62 Å`** (direct aromatic packing against Catalytic `His1`).
  - `4RPT:A` (`P697-N698-Y699-F700`): `P697.CB–V723.CB = 3.74 Å`; `N698` forms the identical **4-way staple** (`N698.N–L724.O = 2.92 Å`, `N698.OD1–I726.N = 2.83 Å`, `N698.ND2–I726.O = 3.02 Å`, `N698.O–I825.N = 2.80 Å`); **`F700.CE2–H718.CD2 = 3.59 Å`** (packing against Catalytic `His1`).
  - `4Z5V:A` (`P7-N8-H9-F10`): `N8.ND2–D53.OD1 = 2.58 Å`, `N8.ND2–I54.O = 2.67 Å`, `N8.O–I167.N = 3.24 Å`; `H9` β-bridges to `L52` (`2.64 / 2.90 Å`); **`F10.CE1–H46.CD2 = 4.00 Å`** and `F10.CD1–S48.CB = 3.99 Å` (packing against Cat-1 `H46-V47-S48-I49`).
- **Anchoring onto the C-terminal β-strand:**
  - `2VFK`: `F93.O–C268.N = 2.85 Å`, `F93.N–C268.O = 2.91 Å`, `F93.CD2–M270.CG = 3.47 Å`, `F93.CZ–Y280.CD2 = 3.71 Å`.
  - `4RPT:A`: `F700.N–R823.O = 2.80 Å`, `F700.O–R823.N = 2.96 Å`, `F700.CZ–R823.CD = 3.72 Å`, `P697.CB–I825.CD1 = 3.86 Å`.
  - `4Z5V:A`: `F10.O–V165.N = 3.01 Å`, `F10.N–V165.O = 3.24 Å`, `F10.CZ–V165.CG2 = 3.27 Å`.

### Motif 2: Mid β-Hairpin (`LG..V` / `I-G-T-F-Q-G-Q-V-G-F-V`)
- **Direct nucleotide recognition (adenine floor & ribose shelf):**
  - `2VFK` (+ `5'-AMP`): **`F179`** stacks directly against the underside of adenine (`F179.CD2–AMP.N3 = 3.40 Å`, `F179.CE2–AMP.C4 = 3.45 Å`, `F179.CG–AMP.C2 = 3.59 Å`, `F179.CE2–AMP.N9 = 3.62 Å`) and **`V183`** cradles ribose `O4'` (`V183.CG1–AMP.O4' = 3.83 Å`, `V183.CG2–AMP.O4' = 3.88 Å`).
  - `4YE2:A` (+ `A2P`): The exact 3D-equivalent viral hairpin residues **`L758`** (`L758.CD2–A2P.C4 = 3.25 Å`, `A2P.O4' = 3.28 Å`, `A2P.N3 = 3.38 Å`, `A2P.N9 = 3.44 Å`) and **`I762`** (`I762.CD1–A2P.O4' = 3.30 Å`, `A2P.C1' = 3.69 Å`) form the identical hydrophobic adenine/ribose floor.
- **Direct antiparallel β-sheet backing of Catalytic Motif 2 (`H-Φ-T/S-Φ`):**
  - `2VFK`: `G184.O–F227.N = 2.83 Å`, `G184.N–M228.O = 2.89 Å`, `V186.N–L225.O = 2.78 Å`, `V186.O–L225.N = 3.07 Å`; `F185.CD1–H224.CB = 3.55 Å` and `F179.CE2–H224.CE1 = 3.75 Å` directly buttress Catalytic `H224`.
  - `4RPT:A`: `Y763.O–L800.N = 2.80 Å`, `Y763.N–S801.O = 2.88 Å`, `A765.N–I798.O = 2.72 Å`, `A765.O–I798.N = 2.96 Å`; `V764.CG1–H797.CD2 = 3.75 Å` buttresses Catalytic `H797`.
  - `4Z5V:A`: `L92.N–A130.O = 2.69 Å`, `L92.O–V129.N = 2.70 Å`; `V93.CG1–H126.CB = 3.64 Å` buttresses Catalytic `H126`.

### Motif 3: `(R/Q)xxG` Schellman Helix C-cap & R-loop Anchor
- **Schellman `i → i+3` helix C-cap H-bond:**
  - `5JJ2`: `Q204.O–G207.N = 2.92 Å`; `2VFK`: `Q209.O–G212.N = 2.91 Å` (and `F208.O–G212.N = 3.28 Å`); `2VFY`: `2.88 Å`; `4Z5V:A`: `R111.O–G114.N = 2.50 Å` (`Ch B: 2.82 Å`); `4RPT:A`: `Y782.O–Q785.N = 2.94 Å`; `6O6B` (`D2` monomer): `2.53 Å`.
- **Pos 1 `R/Q` forward tether to R-loop pos 1 carbonyl:**
  - `2VFK`: `Q209.OE1/NE2–A215.O = 3.08 Å` (`2VFY`: `2.96 Å`; relaxed in `5JJ2` MLI complex to `5.25 Å`, bridged via `HOH:A:581` `Q204.OE1[3.15]–HOH–V210.N[3.05]`).
  - `4Z5V:A`: `R111.NH2–A117.O = 3.04 Å` (plus `R112.NH2–E68.OE2 = 2.30 Å` and `R113.NH1–E68.OE1 = 2.47 Å` inter-helix salt bridges).
  - Predicted AF3 (all `5/5` models): `AncEmbeco R113.NH2–A119.O = 2.94 Å`, `AncToV R102.NH2–C108.O = 2.65 Å`, `Sobeco R178.NH2–F184.O = 2.53 Å`.

### Motif 4: R-loop (`x-G-[E/Q]-S-R`) Adenine-Binding Loop
- **Pos 2 hinge tethered to post-Cat-1 backbone:** `2VFK G216.N–V137.O = 2.78 Å`; `4RPT:A G789.N–V723.O = 2.84 Å`; `4YE2:A G789.N–V723.O = 3.20 Å`; `4Z5V:A D118.N–L51.O = 2.69 Å`.
- **Pos 3 (`E` → `Q`) internal buttress of pos 5 `Arg`:**
  - `2VFK` (AKAP7 `G-E-S-R`): `E217.OE1–R219.NH2 = 2.83 Å`, `E217.OE1–R219.NE = 3.03 Å`.
  - `4Z5V:A` (MHV `D-Q-S-R`): `Q119.OE1–R121.NH2 = 3.18 Å`, `Q119.OE1–R121.NE = 3.29 Å` (proving experimentally that viral `Q.OE1` retains the `R`-buttressing acceptor role of AKAP7 `E`, while freeing `Q.NE2` as an H-bond donor to the upstream `[−2]` carbonyl).
  - AF3 ensembles confirm `Q.OE1–R.NH2/NE ≤ 3.5 Å` in `5/5` models of `AncEmbeco` (`3.01 ± 0.04 Å`), `AncToV` (`2.75 ± 0.17 Å`), and `Sobecovirus FL apo` (`3.01 ± 0.06 Å`).
- **Pos 5 `Arg` cation–π stacking & `R+1` carbonyl recognition of adenine `N6`:**
  - `2VFK` (+ `5'-AMP`): `R219` stacks parallel onto adenine (`R219.CZ–AMP.C5 = 3.51 Å`, `R219.NH2–AMP.C8 = 3.52 Å`, `R219.NH1–AMP.C4 = 3.52 Å`, `R219.NH1–AMP.N3 = 3.54 Å`); **`T220.O–AMP.N6 = 3.49 Å`** (plus water `HOH:2132–AMP.N6 = 2.82 Å`).
  - `4YE2:A` (+ `A2P`): `R792` stacks parallel onto adenine (`R792.NH2–A2P.N7 = 3.07 Å`, `R792.NH2–A2P.C8 = 3.18 Å`, `R792.NH2–A2P.C5 = 3.25 Å`, `R792.CZ–A2P.C5 = 3.35 Å`) AND salt-bridges the 2'-phosphate (`R792.NH1–A2P.O4P = 2.76 Å`); **`M793.O–A2P.N6 = 3.53 Å`**.
  - AF3 `+AMP` ensembles reproduce both `R–adenine` stacking (`3.12 ± 0.18 Å` Embeco `5/5`; `3.21 ± 0.12 Å` ToV `5/5`; `2.51 ± 0.72 Å` Sobeco FL `5/5`) and `R+1.O–AMP.N6` (`3.09 ± 0.20 Å` Embeco `5/5`; `2.95 ± 0.00 Å` ToV `5/5`; `2.79 ± 0.14 Å` Sobeco core `5/5`).

---

## 4. Upstream `[−3, −2, −1]` ↔ R-loop Interface: Experimental Reality vs. AF3/AF2 Predictions

### 4A. Experimentally Determined Structures (All Chains & Crystallographic Waters)

| PDB:Chain | `[−3..−1]` | R-loop | Mean B (`u3 / u2 / u1` Å²) | `u3.N–R2.O` (Å) | `u2.O–R3.SC` (Å) | `u2.SC–R2.O` (Å) | `u2.SC–R4.N` (Å) | `u2.SC–R4.SC` (Å) | Direct H-bonds (`≤ 3.5 Å`) & Water Bridges (`≤ 3.5 Å` both legs) |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| **`5JJ2:A`** | `DYQ` | `VGESR` | `25.2 / 20.9 / 19.9` | 11.26 | 9.62 (`OE1`) | **2.65** | 7.52 | 10.01 | **`Y83.OH–G211.O` (2.65)**, **`Y83.OH–G211.N` (3.24)**; `D82.OD2–K78.NZ` (2.71, NLS cap) |
| **`2VFK:A`** | `-YQ` | `AGESR` | `— / 15.5 / 17.8` | — | 5.88 (`OE2`) | **2.68** | 7.32 | 9.34 | **`Y88.OH–G216.O` (2.68)**, **`Y88.OH–G216.N` (3.13)**, `Y88.OH–V137.O` (3.26) |
| **`2VFY:A`** | `-YQ` | `AGESR` | `— / 26.1 / 29.7` | — | 7.08 (`OE2`) | **2.72** | 7.51 | 9.41 | **`Y88.OH–G216.O` (2.72)**, **`Y88.OH–G216.N` (3.14)**, `Y88.OH–V137.O` (3.35) |
| **`4Z5V:A`** | `---` | `ADQSR` | Missing | — | — | — | — | — | `A2–K6` expressed (`SEQRES`) but disordered (`REMARK 465`); no contacts |
| **`4Z5V:B`** | `--K` | `ADQS-` | `— / — / 95.7` | — | — | — | — | — | `A2–D5` disordered; `K6.N–D53.OD1` (3.50, post-Cat1); no R-loop contact |
| **`4RPT:A`** | `ADD` | `FGQSR` | `19.2 / 18.9 / 18.0` | 9.52 | **2.74 (`NE2`)** | 12.66 | 11.10 | 11.61 | **`D695.O–Q790.NE2` (2.74)**; **`HOH:A:1204`** bridges `D696.OD1` (3.09) ↔ `S791.OG` (3.00); **`HOH:A:1224`** bridges `D696.OD1` (2.91) ↔ `Q790.O` (3.33). *Note: `D695.OD1` pinned by crystal contact to sym `E711.N` (2.92 Å); `D695.OD2–HOH:A:1173` (2.65 Å).* |
| **`4RPT:B`** | `--D` | `FGQSR` | `— / — / 45.6` | — | — | — | — | — | `A694–D695` disordered (`REMARK 465`); no ordered R-loop contacts |
| **`5AF2:A–D`** | `-AD`*(tag)* | `FGQSR` | `— / 36.7–47.4 / 29.8–37.0` | — | 10.05–12.85 | — | — | — | Native `A694–D695` truncated (`A695` is expression tag); zero R-loop contacts (`D696.O–H725.ND1 = 2.55–3.43 Å`) |
| **`4YE2:A`** | `ADD` | `FGQSR` | `48.7 / 58.0 / 48.7` | 5.10 | 3.89 (`OE1`) *(5.56 `NE2`)* | 5.27 | 3.89 | **2.50** | **`A2P`-bound (`3.10 Å`):** **`D695.OD2–S791.OG` (2.50)** at elevated `D695.OD2 B = 67.2 Å²` (>90th pct); `A694.N–G789.O` (`5.10 Å`) and `D695.O–Q790.NE2` (`5.56 Å`) absent |
| **`4YE2:B`** | `-DD` | `FGQSR` | `— / 42.7 / 46.9` | — | 10.38 (`NE2`) | 16.06 | 18.67 | 20.04 | `SO4`-bound, R-loop flipped wide open (`G789 φ = −64.6°`) |
| **`6O6B`** (`D2`, `n=1`) | `ADD` (FL) | `FGQSR` | `58.7 / 58.7 / 58.7` *(flat)* | **3.05** | **3.36 (`NE2`)** | 5.28 | **3.66** | 5.34 | **Full-length cryo-EM (`D2`, `n_unique = 1` monomer):** **`A694.N–G789.O` (3.05)** + **`D695.O–Q790.NE2` (3.36)** + `Y693.O–D695.N` (3.00); `D695.OD1` oriented toward `S791.N` (3.66 Å, no direct `D695–S791` H-bond) |

### 4B. AlphaFold 3 Five-Model Ensembles (Mean ± SD & `k/5` Occupancy at `≤ 3.5 Å`) and AF2 Comparisons

| Construct (Source) | Clade | `[−3..−1]` | R-loop | pLDDT (`u3 / RL`) | **`u3.N–R2.O` (Å, occ)** | **`u2.O–R3.SC` (Å, occ)** | **`u2.SC–R4.N` (Å, occ)** | **`u2.SC–R4.SC` (Å, occ)** | Notes / Upstream Context |
|---|---|---|---|---:|---:|---:|---:|---:|---|
| `ancembeco_viralonly_amp` (AF3×5) | Embeco | `ADK` | `ADQSR` | `98.4 / 98.3` | **2.60 ± 0.00 (5/5)** | **4.01 ± 0.08 (0/5)*** | **2.87 ± 0.03 (5/5)** | **2.77 ± 0.06 (5/5)** | Native `MAVAF-` upstream; *`D7.O–Q121.NE2` is `0/5` (`A6.O–Q121.NE2 = 3.38 ± 0.04`, `5/5`) |
| `anctov_viralonly_amp` (AF3×5) | ToV | `ADE` | `CDQSR` | `96.2 / 96.0` | **2.57 ± 0.05 (5/5)** | **3.62 ± 0.07 (0/5)** | **2.73 ± 0.03 (5/5)** | **2.86 ± 0.12 (5/5)** | Native `SVRY-` upstream (`D6.O–Q110.NE2` is `0/5`, range `3.56–3.72 Å`) |
| `px207553_sobeco_fl_amp` (AF3×5) | Sobeco | `AEV` | `FGQKR` | `87.9 / 88.8` | **2.71 ± 0.02 (5/5)** | **3.44 ± 0.07 (5/5)** | **2.71 ± 0.11 (5/5)** | 7.03 ± 0.20 (0/5) | Full-length (`1–250`); `E80` tethers `K187.N` (`K187.NZ` solvent) |
| `px207553_sobeco_fl_apo` (AF3×5) | Sobeco | `AEV` | `FGQKR` | `88.2 / 87.1` | **2.75 ± 0.03 (5/5)** | **3.35 ± 0.08 (5/5)** | **2.62 ± 0.07 (5/5)** | 6.45 ± 0.79 (0/5) | Full-length apo — identical `5/5` predicted interface without AMP |
| **`px207553_sobeco_core_amp`** (AF3×5) | Sobeco | `AEV` | `FGQKR` | `70.1 / 89.4` | **8.81 ± 5.04 (1/5)** | **8.69 ± 0.98 (0/5)** | **9.89 ± 1.75 (0/5)** | 9.49 ± 2.42 (0/5) | **Truncated at `A1` (`−3`): interface collapses in 4/5–5/5 models** |
| `ancrva_viralonly_amp` (AF3×5) | RVA | `ADD` | `FGQSR` | `65.7 / 72.0` | 10.17 ± 1.21 (0/5) | **5.85 ± 3.08 (2/5)** | 12.56 ± 0.88 (0/5) | 14.04 ± 2.55 (0/5) | Truncated at `A1`; 2/5 models mimic `4RPT:A` (`D2.O–Q97.NE2 = 2.48 Å`) |
| `ancrvbg_n1_amp` (AF3×5) | RVBG | `ADD` | `CQQHR` | `72.1 / 75.3` | 8.08 ± 2.59 (0/5) | 12.88 ± 2.22 (0/5) | 12.56 ± 2.87 (0/5) | 13.78 ± 2.18 (0/5) | Truncated at `A1` + neg-φ `Q80`; all 11 RVB/G AF3 ensembles `0/5` (withheld) |
| `rvbactive_gu391303_amp` (AF3×5) | RVB | `ADD` | `CQQHR` | `73.6 / 78.4` | 4.66 ± 0.36 (0/5) | 11.00 ± 1.28 (0/5) | 11.30 ± 1.29 (0/5) | 14.03 ± 1.86 (0/5) | Truncated at `A1`: free N-term `A1.N–C79.O` (`2.54 ± 0.35 Å`, non-native) |
| `rvg_avocet_mh453852_amp` (AF3×5) | RVG | `ADD` | `CQQSR` | `76.5 / 86.6` | 6.51 ± 1.82 (0/5) | 12.38 ± 1.48 (0/5) | 9.92 ± 0.78 (0/5) | 9.73 ± 0.93 (0/5) | Truncated at `A1`; `0/5` native H-bond interface |
| `ancmerbeco_fl_amp` (AF3×5) | Merbeco | `ELQ` | `YNSGL` | `78.3 / 93.8` | 10.33 ± 0.12 (0/5) | — | — | — | **0/5 across all 5 Merbeco AF3 ensembles** (`10.33–10.94 Å`) |
| `AF2_Human_AKAP7_FL` (AF2) | AKAP7 | `DYQ` | `VGESR` | `84.0 / 77.1` | 11.20 | 8.20 | 7.50 | 9.62 | Reproduces crystal `Y83.OH–G211.O = 2.79 Å` |
| `AF2_AncEmbeco` / `AncMHV` (AF2) | Embeco | `ADK` | `AG/DQSR` | `96.1 / 96.3` | **2.78 / 2.83** | 4.01 / 5.35 | **2.83 / 2.95** | **2.70 / 2.63** | Full-length; predicts `D(−2)–S(R4)` H-bonds |
| `AF2_AncAlphaCoV` (AF2 FL) | α-CoV | `ADK` | `CGQSR` | `95.5 / 96.0` | **2.73** | 4.15 | **2.84** | **2.79** | Full-length (`MAF-ADK-PNYF`); matches AF3 Embeco/ToV |
| `AF2_AncToV` (AF2) | ToV | `ADD` | `CGQSR` | `96.0 / 95.5` | **2.78** | **3.50** | **2.80** | **2.88** | Native `SVRY-ADD-PTHF` |
| `AF2_AncRVBG` / `AncRVB` / `AncRVG` | RVB/G | `ADD` | `CQQHR` | `85–86 / 87–88` | **2.66–2.68** | 3.32–4.23 | **2.86–2.90** | **2.78–2.79** *(4.30 RVG)* | **AF2 vs AF3 divergence:** AF2 tethers truncated RVB/G (`2.66–2.90 Å`), whereas AF3 (`0/5` across 11 constructs) does not; **RVB/G 3D confirmation withheld** |
| `AF2_AncMerbeco/MERS/HKU4/25` | Merbeco | `ELQ/VTQ/VQK/HPQ` | `YNS(G/H/Q)L` | `70–75 / 88–90` | 10.08–11.16 | — | 12.93–17.04 | 11.72–17.67 | Zero upstream–R-loop H-bond interface in any Merbecovirus model |

---

## 5. Explicit Reconciliation of Experimental vs. AlphaFold Discrepancies

To prevent over-interpreting AlphaFold predictions as experimental fact, four concrete discrepancies must be stated explicitly:

1. **No Single Experimental Structure Exhibits a Simultaneous Three-Contact Upstream–R-loop H-Bond Network:**
   - In **`4RPT:A` (1.35 Å)**, `D695` carboxylate does **not** contact `S791` (`11.61 / 11.95 Å`) and `A694.N–G789.O` is absent (`9.52 Å`); instead **`D695.O–Q790.NE2` (`2.74 Å`)** and `D696.OD1–HOH1204–S791.OG` mediate the bridge, because **`D695.OD1` is captured by a `2.92 Å` crystallographic symmetry contact to `E711.N`**.
   - In **`6O6B` (2.70 Å full-length cryo-EM, `D2`-symmetrized, `n_unique = 1` unique monomer, flat PDE-domain `B = 58.7 Å²`)**, removing crystal packing restores both **`A694.N–G789.O` (`3.05 Å`)** and **`D695.O–Q790.NE2` (`3.36 Å`)** and swings `D695.OD1` inward to `3.66 Å` from `S791.N` (`5.34 Å` from `S791.OG`) — still outside a canonical `≤ 3.5 Å` direct carboxylate H-bond.
   - Only in **`4YE2:A` (3.10 Å, `R_work = 0.261, R_free = 0.272`, `A2P`-nucleotide-bound)** does an experimental structure place `D695.OD2` `2.50 Å` from `S791.OG` (vs wide-open `SO4`-bound `4YE2:B` at `20.04 Å`), **but** `D695.OD2` has elevated atom `B = 67.2 Å²` (>90th percentile of Chain A; `S791.OG B = 56.0 Å²`), making the `2.50 Å` contact marginally tight and poorly constrained, AND both `A694.N–G789.O` (`5.10 Å`) and `D695.O–Q790.NE2` (`5.56 Å`; `3.89 Å` to `OE1`) are absent in `4YE2:A`.
   - Furthermore, even in upstream-extended AF3 ensembles, `D(−2).O–Q(R3).NE2 ≤ 3.5 Å` is **`0/5` in `AncEmbeco`** (`4.01 ± 0.08 Å`, substituting `A6.O–Q121.NE2 = 3.38 ± 0.04 Å`, `5/5`) and **`0/5` in `AncToV`** (`3.62 ± 0.07 Å`), hitting `5/5` only in `Sobecovirus FL` (`3.35–3.44 Å`). And in vivo MHV-A59 `S120A` mutagenesis (`Roth-Cross et al. 2009`) shows the `Ser.OG` side-chain leg is dispensable.
   - Thus, experimental structures provide **state-dependent, partial support** (`A694.N–G789.O` and `D695.O–Q790.NE2` in `6O6B` / `4RPT:A`, and ligand-gated R-loop closure bringing `D695` adjacent to `S791` in `4YE2:A`) rather than a single rigid, constitutively locked network.
2. **Apo `4Z5V` MHV NS2 (`A4–D5` disordered) vs. AF3/AF2 `AncEmbeco` (`pLDDT = 98.4`, `5/5` ordered):**
   - `4Z5V` expressed `A2-F3-A4-D5-K6` intact (`UNP 2–199`), yet `A4–D5` lacked electron density in both chains of the 3.05 Å apo crystal (with `P7`/`K6` B-factors `89–96 Å²`). This shows either apo flexibility (ligand-gated ordering) in MHV NS2 or AF3/AF2 over-ordering (`pLDDT > 96`).
3. **Construct-Boundary Sensitivity in AF3 (`Sobecovirus FL` `5/5` vs `Sobecovirus Core` `0/5–1/5`):**
   - Removing native residues upstream of `A(−3)` leaves a charged N-terminus (`NH3+`) right at position `−3`, which abolishes the predicted upstream–R-loop H-bond interface in AF3 for `Sobecovirus core`, `AncRVA`, and all 11 truncated `RVB/G` constructs.
4. **AF2 vs. AF3 Divergence in Truncated `RVB/G` — 3D Confirmation Explicitly Withheld:**
   - Single-model AF2 (`AncRVBG`, `AncRVB`, `AncRVG`) predicts tight `A1.N–Q80.O` (`2.66–2.68 Å`) and `D2.OD–H82.N/SC` (`2.78–2.90 Å`) H-bonds even on truncated sequences, whereas AF3 (`0/5` across all 11 truncated RVB/G constructs) rejects them and instead forms non-native free-N-terminal `A1.N–C79.O` (`2.54 Å`) contacts with negative-φ `Q80`. **We therefore explicitly withhold `RVB/G` 3D confirmation** (neither confirming nor excluding an upstream–R-loop H-bond interface in full-length VP3) until VP3-linker-extended `RVB/G` AF3 ensembles are modeled.

---

## 6. Full-Length Human AKAP7δ (`Q9P0M2`) N-terminal Order Profile

From `akap7_fl_plddt_profile.csv` (`AF_Q9P0M2_Human_AKAP7_FL.pdb` vs `5JJ2` 1.25 Å crystal):

| Region (Human AKAP7δ) | Sequence Motif | AF2 pLDDT Mean (Min–Max) | `5JJ2` Crystal Mean B (Å²) | Structural Interpretation |
|---|---|---:|---:|---|
| AA 1–48 | N-terminal tail | **38.7** (27.2–55.3) | Not in construct | Intrinsically disordered |
| AA 49–75 | Pre-NLS linker | **40.0** (25.8–54.8) | Not in construct | Intrinsically disordered |
| AA 76–81 | `RKKKRK` (NLS) | **58.5** (53.0–67.1) | 39.4–60.5 (mean 48.5) | Nascent α-helical turn; flexible |
| AA 82–84 | **`D82-Y83-Q84`** (`[−3..−1]`) | **84.0** (78.2–88.9) | 19.9–25.2 (mean 22.0) | Sharp folding transition; `D82` caps NLS (`2.71 Å`), `Y83.OH` tethers `G211.O` (`2.65 Å`) |
| AA 85–88 | **`P85-N86-Y87-F88`** (`PxxF`) | **96.5** (93.6–98.1) | 14.6–18.2 (mean 16.2) | Folded β1 core boundary |
| AA 89–95 | β1 core | **97.9** (96.8–98.4) | 14.3–17.9 (mean 16.1) | Rigid hydrophobic core |
