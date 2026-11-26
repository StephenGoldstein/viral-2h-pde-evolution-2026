# Workstream 3b (Structure Deep Dive): Node-by-Node 3D Structural Trajectory & Mechanistic Dissection of Rotavirus B/G PDE Functional Loss

**Reanalysis target:** Goldstein SA & Elde NC (2024), *"Recurrent viral capture of cellular phosphodiesterases that antagonize OAS-RNase L"*, *PNAS* **121(5):e2312691121** (Fig. 7C–F, Fig. 8, and Ogden et al. 2015 *RVGinactive* `N90T` rescue failure).  
**Scope:** Strictly structural and biophysical half of the RVB/RVG deep dive (`scripts/ws3b_struct_01..03*.py` → `results/ws3b_rvbg_deep_dive/structure/`). Parallel evolutionary/GenBank analyses live in `../evolution/`.

---

## 1. Executive Synthesis: The Two-Stage Structural Decay Model

Goldstein & Elde (2024) observed that global AlphaFold2 v2.1.2 fold comparisons between active Rotavirus B PDE (`RVBactive_GU_391303`) and inactive Rotavirus G PDE (`RVGinactive_NC_021589`) overlay tightly (published FATCAT RMSD `0.72 Å`; our WS3 US-align `RMSD = 0.72 Å`, `TM = 0.970 / 0.962`, `L_ali = 115` in `A_full` and `114` in `B_plddt70`), concluding that *"no obvious structural changes can explain the RVG PDE loss of function"* and why reverting `T90N` alone fails to rescue enzymatic activity (Ogden et al. 2015).

Tracing **all 7 deposited RVB/RVG AF2 models** node-by-node alongside **4 experimental X-ray crystal anchors** — Rat AKAP7 + AMP (`2VFK`, 1.50 Å, PDB-misannotated as human; UniProt `Q6JP77`), **True Human AKAP7 + malonate** (`5JJ2`, 1.25 Å; UniProt `Q9P0M2`), AlphaFoldDB Human AKAP7 (`AF-Q9P0M2`), and **Rotavirus A VP3 PDE** in closed (`4RPT`, 1.35 Å) and open apo (`5AF2`, 1.39 Å) states — uncovers a **high-confidence, two-stage structural trajectory** along the chicken RVG lineage that resolves the `N90T` rescue paradox while exposing clear, testable experimental predictions:

1. **Stage 1 — Epistatic Pre-Conditioning on the `AncRVG (N2) → AncRVG_chicken (N4)` Stem (BEFORE `T90N`):**
   - **Provenance catch in the 2024 paper prose:** Goldstein & Elde (2024, p. 9) describe `AncChicken RVG` as encoding *"threonines at position 90 (T90)"*, whereas the actual deposited FastML marginal node `N4` (`AncRVG_chicken_ranked_0.pdb`, 116 aa) encodes **Ser90 (`H88-M89-S90`)** — still a canonical `HxS/T` motif matching basal chicken RVG isolate `MH453852` (`HMS`) — and already carries the complete derived trailing loop **`93-EDGDDK-98`** (identical in sequence and length to `RVGinactive_NC_021589`).
   - **95% of the `93–98` trailing-loop backbone remodeling occurs on this pre-terminal stem, NOT on the terminal `RVGinactive` branch:** In the common rigid-core Kabsch frame (excluding loop `93–100` and termini), `col 94` Cα shifts **`3.230 Å`** from `AncRVG` to `AncRVG_chicken` (`2.949 Å` cumulative vs. `AncRVBG`; loop `93–98` mean step **`1.782 Å`**), whereas `AncRVG_chicken → RVGinactive` adds only **`0.175 Å`** at `col 94` (`0.110 Å` loop mean).
   - **Superposition-free intrinsic widening of the catalytic hydroxyl pincer:** Coupled to the `93–98` loop shift, `M89 φ` twists by **`-31.0°`** (`-96.03° → -127.04°`; retained at `-124.74°` in `RVGinactive`) and `pos 90 φ` twists by `-10°` (`-74.40° → -84.28° / -86.03°`), splaying the Motif #2 exit outward while Motif #1 remains compact and does not splay open (`H16.NE2–T18.OG1 = 3.44–3.57 Å` in `RVGinactive`/`AncRVG_chicken` vs. `3.71–3.98 Å` in active RVB/RVG ancestors and `3.01–3.41 Å` in crystal anchors). Purely internal, frame-independent `CB18–CB90` spacing widens from **`7.804 Å`** (`AncRVG`) / **`7.954 Å`** (`RVBactive`) / **`8.274–8.325 Å`** (`5JJ2`/`2VFK`) to **`9.371 Å`** (`AncRVG_chicken`) and **`9.336 Å`** (`RVGinactive`), and the symmetric catalytic hydroxyl pincer `T18.OG1 ↔ Thr90(g−).OG1` widens from **`6.153–6.675 Å`** (active RVB/RVG ancestors and host AKAP7 crystals) to **`8.098 Å`** (`AncRVG_chicken`) and **`8.271 Å`** (`RVGinactive`) — **`+0.75 to +0.92 Å` wider than even open apo RVA VP3 `5AF2` (`7.352 Å`)**.
   - At `AncRVG_chicken`, all structural clamps remain intact (`D3–R115 = 2.643 Å`, `R105–D35 = 2.808 Å`, `K14–E93 = 2.622 Å`, `S15–D96 = 2.567 Å`) and `S90` stays in canonical `g−` (`χ1 = -48.17°`), yet `S90.OG` has already retreated to **`3.537 Å`** (`3.817 Å` local motif frame) from `2VFK` AMP O_P (`3.975 Å` to `5JJ2` MLI O), and the local Coulombic potential at `Thr90(g−).OG1` has already dropped `3–4×` (`+0.391 → +0.102 e/Å`).

2. **Stage 2 — Terminal Catalytic Knock-Out & Multi-Clamp Collapse on `AncRVG_chicken (N4) → RVGinactive (NC_021589)`:**
   - **Unique 130° side-chain flip into the `N54.O` trap:** Across **11 of 12 structures** (all 5 host/RVA reference structures plus 6 RVB/RVG nodes through `AncRVG_chicken`), position 90 occupies the strict canonical **`g− (−60°)`** rotamer (`-48.17°` to `-63.60°`). **Only `RVGinactive_NC_021589` (`S90N`)** flips **`130°` into `trans` (`χ1 = -177.96°`)**, locking `N90.OD1` **`3.304 Å`** from `N54.O` (vs. `4.726–5.395 Å` in all other nodes) and exploding native `T18.OG1–N90.OD1` to **`10.992 Å`** (`5.614 Å` global / `6.812 Å` local from `2VFK` AMP O_P; `5.963 Å` from `5JJ2` MLI O).
   - **Simultaneous failure of three peripheral/scaffold polar clamps + hydrophobic core erosion on the same terminal branch:** `D3Y` breaks the N/C-terminal lock (`D3–R115`: `2.643 → 7.403 Å`); `R105E + D35F` destroys the β-sheet salt bridge (`R105–D35`: `2.808 Å → none`), exposing hydrophobic `F35` by **`+94.58 Å²`** (`59.77 → 154.35 Å²`); `K14M` removes the `K14–E93` polar link (`2.622 Å → none`; note active `RVBactive` carries nonpolar `V14`, so `K14M` is secondary); and hydrophobic packing drops at direct ribose-wall site `col 53` (`M53: 5 → L53: 1` contacts) and `col 78` (`P78: 6 → A78: 3`).

3. **Resolution of Why `N90T` Alone Failed to Rescue `RVGinactive` (and Honest Static-Model Caveats):**
   - Calibrated in silico L-Threonine reconstruction (`0.031 Å` error on native `RVBactive T90`, `0.086 Å` on `2VFK T226`) shows that **`N90T` inside `RVGinactive` experiences ZERO steric clashes at canonical `g− (−60°)`** (`min dist = 3.557 Å` to `V55.CG1`; `0` hard clashes across all `360°`, because `M53L` relieves the `M53.SD` crowding present in `AncRVG_chicken`!).
   - **Yet `N90T(g−)` STILL stops `3.695 Å` (`4.006 Å` in the strict 15-atom catalytic-motif local Kabsch frame; `4.094 Å` to `5JJ2` MLI O) short of the scissile phosphate**, leaving the intrinsic `T18.OG1–Thr90(g−).OG1` pincer splayed at **`8.271 Å`** (`+1.83 Å` wider than `RVBactive`, `+1.60 Å` wider than `2VFK`). The hydroxyl can only dip below `3.0 Å` (`2.876 Å`) by adopting the energetically eclipsed `χ1 = 0°` rotamer.
   - **Direct substrate pocket conservation isolates the lesion:** Exact 1-to-1 `US-align` mapping of all `14` direct substrate-contacting residues in `2VFK` (`≤ 5.5 Å` AMP / `≤ 5.0 Å` `5JJ2` MLI:A301) onto `5JJ2`, `4RPT`, `5AF2`, and RVB/RVG shows **10 of 12 mapped viral pocket contacts are 100% conserved** (`H16, I17, T18, F50, Q81, R83, P84, Y85, I86, H88`); **only `T90N` (phosphate) and `I53L` (ribose wall)** mutate between `AncRVBG` and `RVGinactive`.
   - **AF2 confidence sanity check rules out disorder:** `AncRVG_chicken` (`loop 93–98` mean pLDDT `92.58`, `pos 90` pLDDT `94.48`) and `RVGinactive` (`93.08`, `94.91`) have **higher** AlphaFold2 confidence than `RVBactive` (`86.92`, `89.50`) and `AncRVG_waterbird` (`81.03`, `94.04`).
   - **Critical caveat:** Static unliganded AF2 models cannot directly quantify ligand-induced cleft closure (`4RPT` closed `5.15 Å` vs. `5AF2` open `7.35 Å` demonstrates `2.2 Å` of natural crystallographic breathing in RVA VP3) or cellular protein stability/expression loss from `D3Y`/`D35F`/`R105E`. Section 6 therefore specifies four concrete, decisive wet-lab and MD experiments (starting with assaying `AncRVG_chicken` / `MH453852`!) to distinguish Stage 1 lock-out from Stage 2 destabilization.

---

## 2. Node Provenance & Complete 12-Structure Trajectory Table

Exact mapping of the 5 deposited ancestral AF2 models (`original_data/structural_models/AncRV*.pdb`) to FastML marginal nodes in `original_data/ancestral_reconstructions/RVBG_outFile_seq_marginal.txt` (verified by exact 100% sequence identity):
- `AncRVBG` = FastML **`N1`** (115 aa, `HMT`, `93-DDSDIP-98`)
- `AncRVB` = FastML **`N9`** (115 aa, `HMT`, `93-DESDIP-98`)
- `AncRVG` = FastML **`N2`** (115 aa, `HMT`, `93-DDGDIP-98`)
- `AncRVG_waterbird` = FastML **`N3`** (114 aa, identical to `MW388695`, `HMT`, `93-DD-DMP-98` with verified 1-aa deletion at `RVBG_AKAP.fasta` col 95)
- `AncRVG_chicken` = FastML **`N4`** (116 aa, **`HMS`**, `93-EDGDDK-98`, +1 trailing `T116` matching chicken RVG isolates)

### Table 1. Node-by-Node 3D Structural Trajectory Across All 7 RVB/RVG Models & 5 Experimental/AFDB Anchors
*(Source: [node_trajectory_metrics.csv](node_trajectory_metrics.csv); polar-only `N/O` atom filter applied strictly to all clamps — nonpolar side chains report `none`.)*

| Structure / Node | Parent | M1/M2 | H1–H2 Cα / Nε2 (Å) | Pos 90 χ1 (°) & Rot. | Native Pos 90 → 2VFK O_P / 5JJ2 MLI (Å) | Col 94 Δ vs. AncRVBG / Parent (Å) | Loop 93–98 Mean Step vs. Parent (Å) | N/C Lock (`3–115`) | β-Clamp (`105–35`) | M1–Loop (`14–93`) | M1–Loop (`15–96`) | Trap `54.O–90` (Å) | Global / Loop / Pos 90 pLDDT |
|---|---|---|---|---:|---:|---:|---:|---|---|---|---|---:|---|
| **`AncRVBG` (`N1`)** | root | `HIT/HMT` | `8.455 / 7.948` | `-63.10` (`g−`) | `2.174 / 2.526` | `0.000 / 0.000` | `0.000` | `D3–R115` `2.64 Å` | `R105–N35` `2.83 Å` | `K14–D93` `2.77 Å` | `N15–D96` `2.76 Å` | `5.019` | `95.10 / 94.94 / 94.32` |
| **`AncRVB` (`N9`)** | `AncRVBG` | `HIT/HMT` | `8.437 / 7.711` | `-63.60` (`g−`) | `2.215 / 2.670` | `0.303 / 0.303` | `0.254` | `D3–R115` `2.57 Å` | `R105–N35` `2.83 Å` | `K14–D93` `2.77 Å` | `N15–D96` `2.75 Å` | `4.984` | `95.48 / 96.01 / 94.31` |
| **`RVBactive` (`GU391303`)** | `AncRVB` | `HIT/HMT` | `8.583 / 8.039` | `-54.66` (`g−`) | `2.045 / 2.384` | `0.879 / 0.596` | `1.052` | `D3–R115` `2.73 Å` | `R105–N35` `3.43 Å` | `V14–T93` *(none)* | `N15–N96` `3.63 Å` | `5.222` | `94.33 / 86.92 / 89.50` |
| **`AncRVG` (`N2`)** | `AncRVBG` | `HIT/HMT` | `8.428 / 7.838` | `-57.23` (`g−`) | `1.862 / 2.198` | `0.409 / 0.409` | `0.315` | `D3–R115` `2.66 Å` | `R105–D35` `2.66 Å` | `I14–D93` *(none)* | `N15–D96` `2.77 Å` | `5.395` | `94.48 / 90.59 / 90.22` |
| **`AncRVG_waterbird` (`N3`)** | `AncRVG` | `HIT/HMT` | `8.571 / 7.932` | `-57.00` (`g−`) | `2.939 / 3.276` | `1.906 / 2.049` | `1.588` | `R3–A115` *(none)* | `R105–E35` `2.77 Å` | `I14–D93` *(none)* | `N15–D96` `4.49 Å` | `4.866` | `94.09 / 81.03 / 94.04` |
| **`AncRVG_chicken` (`N4`)** | `AncRVG` | `HIT/HMS` | `8.481 / 8.064` | `-48.17` (`g−`) | **`3.537 / 3.975`** | **`2.949 / 3.230`** | **`1.782`** | `D3–R115` `2.64 Å` | `R105–D35` `2.81 Å` | `K14–E93` `2.62 Å` | `S15–D96` `2.57 Å` | `4.726` | `94.89 / 92.58 / 94.48` |
| **`RVGinactive` (`NC_021589`)** | `AncRVG_chk` | `HIT/HMN` | `8.439 / 7.767` | **`-177.96` (`t`)** | **`5.614 / 5.963`** | **`3.108 / 0.175`** | **`0.110`** | **`Y3–R115` `7.40 Å`** | **`E105–F35` *(none)*** | **`M14–E93` *(none)*** | `S15–D96` `2.55 Å` | **`3.304`** | `94.99 / 93.08 / 94.91` |
| **Rat AKAP7 (`2VFK`, AMP)** | crystal | `HIT/HLT` | `8.665 / 7.119` | `-57.70` (`g−`) | `2.701 / 2.964` | — | — | — | — | — | — | — | X-ray 1.50 Å |
| **Human AKAP7 (`5JJ2`, MLI)** | crystal | `HIT/HLT` | `8.354 / 7.010` | `-63.28` (`g−`) | `2.614 / 2.878` | — | — | — | — | — | — | — | X-ray 1.25 Å |
| **Human AKAP7 (`AF-Q9P0M2`)** | AFDB | `HIT/HLT` | `8.455 / 7.303` | `-52.81` (`g−`) | `2.516 / 2.856` | — | — | — | — | — | — | — | AFDB PDE205 |
| **RVA VP3 (`4RPT`, closed)** | crystal | `HLT/HIT` | `8.298 / 7.074` | `-60.11` (`g−`) | `2.249 / 2.420` | — | — | — | — | — | — | — | X-ray 1.35 Å |
| **RVA VP3 (`5AF2`, open)** | crystal | `HLT/HIT` | `8.460 / 7.552` | `-60.82` (`g−`) | `3.401 / 3.868` | — | — | — | — | — | — | — | X-ray 1.39 Å |

![Two-Stage RVB/RVG Structural Trajectory](figures/fig1_rvbg_node_trajectory.png)
*Figure 1 ([fig1_rvbg_node_trajectory.png](figures/fig1_rvbg_node_trajectory.png) / [SVG](figures/fig1_rvbg_node_trajectory.svg)): Branch-resolved `93–98` loop remodeling (A), position 90 rotamer & phosphate reach across all 12 structures (B), polar-only clamp collapse matrix (C), and AF2 per-residue pLDDT confidence profile (D).*

### Key Branch-Specific Packing & Exposure Changes (from `node_trajectory_metrics.csv`)
- **Hydrophobic exposure (`col 35`, β-clamp partner of `R105`):** SASA stays buried/moderate across `AncRVBG` (`N35: 106.84 Å²`), `RVBactive` (`N35: 78.98 Å²`), `AncRVG` (`D35: 95.18 Å²`), `AncRVG_waterbird` (`E35: 91.55 Å²`), and `AncRVG_chicken` (`D35: 59.77 Å²`), then **jumps `+94.58 Å²` on `AncRVG_chicken → RVGinactive`** (`F35: 154.35 Å²`) as `R105E + D35F` destroys the β-sheet salt bridge.
- **Direct ribose-wall packing (`col 53`):** Heavy-atom nonpolar contacts (`< 4.5 Å`) drop from `4–6` in `AncRVBG` (`I53: 4`), `AncRVG` (`M53: 6`), and `AncRVG_chicken` (`M53: 5`) to just **`1` contact** in `RVGinactive` (`L53: 1`) and `AncRVG_waterbird` (`N53: 1`).
- **Distal loop-packing (`col 78`):** `P78A` on `AncRVG_chicken → RVGinactive` halves hydrophobic packing (`P78: 6 → A78: 3` contacts; SASA `61.75 → 50.23 Å²`) while backbone `T23/E23–P78/A78` remains `3.20–3.23 Å`.
- **Catalytic Histidine & Pos 90 exposure:** `cat_His_SASA` increases steadily from `57.54 Å²` (`AncRVBG`) and `70.26 Å²` (`RVBactive`) to `82.29 Å²` (`AncRVG_chicken`) and **`94.44 Å²`** (`RVGinactive`), while `pos 90` SASA jumps from `37.18 Å²` (`AncRVG_chicken S90`) to **`66.13 Å²`** (`RVGinactive N90`, flipped outward).

---

## 3. In Silico `N90T` Rotamer Scan & Superposition-Free Local Catalytic-Frame Verification

To rigorously test whether `N90T` reversion inside `RVGinactive` fails due to (a) steric blocking of the catalytic `g− (−60°)` rotamer, (b) global US-align superposition tilt, or (c) genuine local backbone widening of Motif #2, we performed a calibrated L-Threonine `360°` (`5°` step) `χ1` scan (`scripts/ws3b_struct_02_in_silico_N90T_and_substrate_pocket.py`) AND verified every distance in both a **strict local 15-atom catalytic-motif Kabsch frame** (`N, CA, C` of Motif #1 `HxT` + Motif #2 `Hx` → `2VFK H132-I133-T134 + H224-L225`) and **100% superposition-free intrinsic internal coordinates**.

### Table 2. Superposition-Free Intrinsic Pincer Geometry, Strict Local 15-Atom Motif Frame & In Silico `Thr90(g−)` Scan
*(Sources: [local_catalytic_frame_control.csv](local_catalytic_frame_control.csv), [in_silico_N90T_canonical_rotamers.csv](in_silico_N90T_canonical_rotamers.csv), [in_silico_N90T_rotamer_scan_360.csv](in_silico_N90T_rotamer_scan_360.csv), and [active_site_electrostatic_potential.csv](active_site_electrostatic_potential.csv).)*

| Model | Pos 90 | Local 15-Atom Fit RMSD (Å) | Global `Thr90(g−) → AMP O_P` (Å) | Local 15-Atom `Thr90(g−) → AMP O_P` (Å) | **Intrinsic `T18.OG1–Thr90(g−).OG1` (Å)** | **Intrinsic `CB18–CB90` (Å)** | `M89 φ / pos90 φ` (°) | `g−` Clashes (Hard / Mild) | Best Clash-Free `OG1→O_P` (`χ1`) | Coulomb Pot. `AMP P` / `Thr90.OG1` (`e/Å`) |
|---|---|---:|---:|---:|---:|---:|---:|---|---|---:|
| `AncRVBG` (`N1`) | `T` | `0.412` | `2.108` | `2.297` | `6.622` | `8.034` | `-98.6 / -75.4` | `0 / 0` | `1.729 Å (-25°)` | `+0.505 / +0.391` |
| `AncRVB` (`N9`) | `T` | `0.438` | `2.125` | `2.065` | `6.226` | `7.924` | `-100.8 / -76.3` | `0 / 0` | `1.805 Å (-25°)` | `+0.430 / +0.389` |
| `RVBactive` (`GU391303`) | `T` | `0.401` | `2.119` | `2.243` | `6.439` | `7.954` | `-103.7 / -73.8` | `0 / 0` | `1.790 Å (-25°)` | `+0.270 / +0.304` |
| `AncRVG` (`N2`) | `T` | `0.439` | `1.889` | `1.930` | `6.153` | `7.804` | `-96.0 / -74.4` | `0 / 0` | `1.683 Å (-35°)` | `+0.404 / +0.153` |
| `AncRVG_waterbird` (`N3`) | `T` | `0.279` | `2.978` | `3.269` | `7.496` | `8.990` | `-116.6 / -71.1` | `0 / 0` | `2.562 Å (-20°)` | `+0.263 / +0.307` |
| **`AncRVG_chicken` (`N4`)** | **`S`** | **`0.280`** | **`3.781`** | **`4.066`** | **`8.098`** *(nat S90: `7.837`)* | **`9.371`** | **`-127.0 / -84.3`** | `0 / 1` (`M53.SD`) | `3.136 Å (-25°)` | `+0.330 / +0.102` |
| **`RVGinactive` (`NC_021589`)** | **`N`** | **`0.275`** | **`3.695`** | **`4.006`** | **`8.271`** *(nat N90: `10.992`)* | **`9.336`** | **`-124.7 / -86.0`** | **`0 / 0`** (`V55.CG1`) | `2.876 Å (0° ecl.)` | `+0.406 / +0.095` |
| `2VFK` (Rat AKAP7 + AMP) | `T` | `0.000` | `2.672` | `2.672` | `6.675` | `8.325` | `-116.5 / -66.1` | `0 / 0` | `2.155 Å (-5°)` | `+0.443 / +0.423` |
| `5JJ2` (Human AKAP7 + MLI) | `T` | `0.177` | `2.527` | `2.812` | `6.771` | `8.274` | `-112.3 / -70.6` | `0 / 0` | `2.019 Å (-5°)` | `+0.466 / +0.536` |
| `4RPT` (RVA VP3, closed) | `T` | `0.887` | `2.245` | `2.526` | `5.145` | `6.925` | `-107.4 / -69.7` | `0 / 0` | `1.970 Å (-30°)` | `+0.113 / +0.088` |
| `5AF2` (RVA VP3, open) | `T` | `0.245` | `3.379` | `3.086` | `7.352` | `8.693` | `-123.1 / -68.1` | `0 / 0` | `2.741 Å (-10°)` | `+0.430 / +0.049` |

### Three Mechanistic Insights Revealed by Table 2
1. **No global alignment artifact — the retreat is *stronger* in the strict local 15-atom catalytic-motif frame!** When superposed strictly on the 15 backbone atoms of `H16-I17-T18 + H88-M89` (fit RMSD = `0.275–0.280 Å`), `Thr90(g−) → AMP O_P` is **`4.066 Å`** in `AncRVG_chicken` and **`4.006 Å`** in `RVGinactive` — `+1.76 to +1.82 Å` farther from the phosphate than `RVBactive` (`2.243 Å`) and `+1.33 to +1.39 Å` farther than `2VFK` (`2.672 Å`).
2. **Steric evolution of `col 53` (`I53 → M53 → L53`) explains `T90S` vs. clash-free `N90T`:** In `AncRVG_chicken` (`M53` + splayed `89–98` backbone), `M53.SD` creates **28 hard steric clashes** across the `360°` Thr90 scan (`-120°..-75°` and `-20°..+65°`, including `OG1–M53.SD = 2.69 Å` and a `2.868 Å` mild clash at `χ1 = -60°`), fitting the presence of smaller **`S90` (`HMS`)** at `AncRVG_chicken`. Subsequent `M53L` on the terminal branch removes those clashes (`0` hard, `0` mild clashes across all `360°` in `RVGinactive`), **proving that `N90T` rescue failure is NOT caused by steric blockage of the `g−` rotamer** — rather, the splayed `89–98` backbone leaves even a completely unhindered `Thr90(g−)` side chain out of catalytic reach (`8.271 Å` pincer; `4.006 Å` local reach to `AMP O_P`).
3. **Nuanced electrostatic shift (not simple global charge loss):** At the AMP phosphorus (`P`), `RVGinactive` retains strong positive Coulombic potential (`+0.4059 e/Å`, `5` positive / `1` negative charges within `14 Å`) because `G51K` adds `+1` near the cleft; in contrast, at the `Thr90(g−).OG1` hydroxyl site itself, local electrostatic potential drops `3–4×` from `+0.391 e/Å` (`AncRVBG`) and `+0.304 e/Å` (`RVBactive`) down to **`+0.102 e/Å`** (`AncRVG_chicken`) and **`+0.095 e/Å`** (`RVGinactive`) (compared to `+0.423 / +0.536 e/Å` in `2VFK` / `5JJ2`, though note RVA VP3 crystals `4RPT`/`5AF2` also show lower `+0.088 / +0.049 e/Å` at `T799.OG1`).

![In Silico N90T Mechanics, Intrinsic Pincer Widening & Pocket Conservation](figures/fig2_in_silico_N90T_and_substrate_cleft.png)
*Figure 2 ([fig2_in_silico_N90T_and_substrate_cleft.png](figures/fig2_in_silico_N90T_and_substrate_cleft.png) / [SVG](figures/fig2_in_silico_N90T_and_substrate_cleft.svg)): Continuous 360° in silico `Thr90` rotamer scan (A), superposition-free intrinsic hydroxyl pincer vs. strict 15-atom local catalytic frame (B), active-site electrostatic potential at `AMP P` vs. `Thr90.OG1` (C), and exact 1-to-1 `US-align` direct substrate-binding pocket conservation matrix (D).*

---

## 4. Exhaustive 2-5A / AMP / Malonate Direct Substrate-Binding Pocket Audit

Every residue in `2VFK` within `≤ 5.5 Å` of bound `AMP:A1293` (or `≤ 5.0 Å` of True Human `5JJ2` active-site malonate `MLI:A301` transformed into the `2VFK` frame) was mapped 1-to-1 via `US-align` onto `5JJ2`, `4RPT`, `5AF2`, all 7 RVB/RVG models, and exact clade counts in `RVBG_AKAP.fasta` (excluding `'X'`/`'-'` per AM-02).

### Table 3. All 14 Direct Substrate-Binding Pocket Contacts (`2VFK` AMP / `5JJ2` MLI) Mapped Across Host, RVA & RVB/RVG Clades
*(Source: [substrate_binding_pocket_audit.csv](substrate_binding_pocket_audit.csv); exact `RVBG_AKAP.fasta` clade sizes: `RVB n=20`, `Waterbird RVG n=2`, `Basal Chicken RVG MH453852 n=1`, `HMR RVG n=2`, `HMN RVG n=3`. Note: `RVBact → RVGinact AMP Dist (Å)` measures minimum **all-heavy-atom** residue-to-AMP distance — e.g., `2.05 → 4.31 Å` at col 90 — distinct from Table 1's catalytic polar atom `N90.OD1 → AMP O_P = 5.614 Å`.)*

| `2VFK` (Rat) | `5JJ2` (Hum) | `4RPT` / `5AF2` | RVBG Col | Primary AMP Moiety | `2VFK` → AMP / MLI301 (Å) | `AncRVBG` | `RVBact` | `AncRVG_wb` | `AncRVG_chk` | `RVGinact` | `RVBact` → `RVGinact` AMP Dist (Å) | `RVB` (`n=20`) | `Waterbird` (`n=2`) | `BasalChk` (`n=1`) | `HMR` (`n=2`) | `HMN` (`n=3`) |
|---|---|---|---:|---|---:|---|---|---|---|---|---:|---|---|---|---|---|
| **`T226`** | **`T221`** | **`T799`** | **90** | **phosphate** | `2.70 / 2.96` | `T` | `T` | `T` | **`S`** | **`N`** | **`2.05 → 4.31`** | `T:20` | `T:2` | `S:1` | `R:2` | **`N:3`** |
| `T134` | `T129` | `T720` | 18 | phosphate | `2.71 / 2.67` | `T` | `T` | `T` | `T` | `T` | `3.11 → 3.20` | `T:20` | `T:2` | `T:1` | `T:2` | `T:3` |
| `H224` | `H219` | `H797` | 88 | ribose | `2.81 / 2.93` | `H` | `H` | `H` | `H` | `H` | `2.35 → 2.27` | `H:20` | `H:2` | `H:1` | `H:2` | `H:3` |
| `F179` | `F174` | `L758` | 50 | adenine | `3.40 / 5.18` | `F` | `F` | `L` | `F` | `F` | `3.66 → 3.88` | `F:20` | `L:2` | `F:1` | `F:2` | `F:3` |
| `T220` | `S215` | `M793` | 84 | adenine | `3.49 / 11.15` | `P` | `P` | `P` | `P` | `P` | `2.74 → 2.55` | `P:19/Q:1` | `P:2` | `P:1` | `P:2` | `P:3` |
| `R219` | `R214` | `R792` | 83 | adenine | `3.51 / 6.65` | `R` | `R` | `R` | `R` | `R` | `2.01 → 1.96` | `R:20` | `R:2` | `R:1` | `R:2` | `R:3` |
| `K222` | `K217` | `I795` | 86 | adenine | `3.60 / 7.52` | `I` | `I` | `I` | `I` | `I` | `3.01 → 2.85` | `I:20` | `I:2` | `V:1` | `I:2` | `I:3` |
| **`V183`** | **`V178`** | **`I762`** | **53** | **ribose** | `3.83 / 4.20` | `I` | `I` | **`N`** | **`M`** | **`L`** | **`4.44 → 4.78`** | `I:13/M:5/L:2` | `N:2` | `R:1` | `M:2` | **`L:3`** |
| `H132` | `H127` | `H718` | 16 | phosphate | `4.02 / 3.25` | `H` | `H` | `H` | `H` | `H` | `4.77 → 4.54` | `H:20` | `H:2` | `H:1` | `H:2` | `H:3` |
| `K229` | `K224` | `F802` | *(loop)* | ribose | `4.46 / 4.15` | `-` | `-` | `-` | `-` | `-` | — | — | — | — | — | — |
| `E217` | `E212` | `Q790` | 81 | adenine | `4.85 / 8.48` | `Q` | `Q` | `Q` | `Q` | `Q` | `5.46 → 5.24` | `Q:20` | `Q:2` | `Q:1` | `Q:2` | `Q:3` |
| `F221` | `F216` | `F794` | 85 | adenine | `5.12 / 8.01` | `Y` | `Y` | `Y` | `Y` | `Y` | `4.21 → 3.91` | `Y:20` | `Y:2` | `Y:1` | `Y:2` | `Y:3` |
| `I133` | `I128` | `L719` | 17 | phosphate | `5.47 / 5.40` | `I` | `I` | `I` | `I` | `I` | `5.37 → 5.34` | `I:20` | `I:2` | `I:1` | `I:2` | `I:3` |
| `S231` | `S226` | `-` | *(loop)* | ribose | `5.48 / 6.24` | `-` | `-` | `-` | `-` | `-` | — | — | — | — | — | — |

**Key structural takeaway from Table 3:**
- The **adenine base-stacking floor (`F50`, `Y85`), phosphate-guiding arginine (`R83`), and Motif #1 catalytic triad (`H16–I17–T18`)** are completely intact (`10/12` direct contacts invariant) in `RVGinactive` — ruling out destruction of the nucleotide-binding floor as the cause of loss of function.
- Notice also **`2VFK K229` / `5JJ2 K224` / `4RPT F802`** (`pos 90 + 3`, `4.46 Å` to AMP ribose, `4.15 Å` to `5JJ2` MLI:A301) and **`2VFK S231` / `5JJ2 S226`** (`pos 90 + 5`): in host AKAP7, the exact post-Motif #2 loop (`+3` to `+5`) directly caps the ribose/phosphate exit channel — the exact structural element (`cols 93–98`) that shifts `3.23 Å` on `AncRVG → AncRVG_chicken`!
- *(Note on crystal ligand availability: `2VFK` carries actual bound `AMP:A1293`, `5JJ2` carries active-site malonate `MLI:A301` + `MLI:A302`, whereas `4RPT` and `5AF2` are apo/PEG/malonate-bound RVA VP3 crystals without 2-5A oligomer coordinates; thus 2-5A oligomer contacts beyond the AMP/MLI mononucleotide footprint remain inferred via the conserved `R83/Y85/F50` channel.)*

---

## 5. AlphaFold2 Confidence & Template-Bias Sanity Audit

Could the `93–98` loop shift (`3.230 Å`) or `N90` `trans` flip be an AlphaFold2 modeling artifact or low-confidence loop noise?
1. **Per-residue pLDDT rejects disorder ([node_key_sites_plddt.csv](node_key_sites_plddt.csv)):** Both `AncRVG_chicken` (`loop 93–98` mean pLDDT `92.58`, min `87.69`; `pos 90 = 94.48`) and `RVGinactive` (`93.08`, min `88.19`; `pos 90 = 94.91`) are modeled in AF2's **"very high confidence" (`> 90`)** regime — *higher* than active `RVBactive` (`loop mean 86.92`, min `80.51`; `pos 90 = 89.50`) and `AncRVG_waterbird` (`loop mean 81.03`, min `75.53`).
2. **Template-bias check favors genuine sequence-driven remodeling:** All 7 RVB/RVG models were generated by Goldstein & Elde (2024) with identical AF2 v2.1.2 pipelines sharing the same PDB template universe (`2VFK`/`4RPT`/`5AF2`, all of which hold `g−` at pos 90 and compact `6.67–7.35 Å` pincers). The fact that AF2 overrides the template prior to place **both** `AncRVG_chicken` and `RVGinactive` into the exact same high-confidence `93-EDGDDK-98` splayed geometry (`col 94` difference between them = only `0.175 Å`!) — and flips **only** `N90` (`RVGinactive`) into `trans` while keeping `S90` (`AncRVG_chicken`) in `g−` — reflects a strong sequence-encoded MSA/evoformer signal rather than random template drift.
3. **Honest limitation (static prediction vs. conformational dynamics):** AF2 predicts a single dominant unliganded conformer (`ranked_0`). Because real RVA VP3 crystals exhibit `2.21 Å` of natural apo/closed pincer breathing (`4RPT = 5.145 Å` vs. `5AF2 = 7.352 Å`), our static AF2 analysis **cannot by itself prove** that `RVGinactive + N90T` is sterically *incapable* of closing upon 2-5A binding — only that its equilibrium unliganded pincer (`8.271 Å`) is splayed `+0.92 Å` beyond even open apo `5AF2` and `+1.83 Å` beyond `RVBactive`, imposing a substantial energetic reorganization penalty compounded by simultaneous Stage 2 scaffold-clamp loss (`D3Y`, `D35F`, `R105E`, `M53L`, `P78A`).

---

## 6. Concrete, Falsifiable Experimental & MD Roadmap

To definitively separate **Stage 1 pre-conditioning** (`AncRVG_chicken` loop/pincer splay) from **Stage 2 terminal collapse** (`D3Y`/`D35F`/`R105E`/`M53L`/`K54N`/`P78A`), we propose four direct experiments:

1. **Decisive Test 1 — Assay `AncRVG_chicken` (`N4`, `HMS`) & basal chicken isolate `MH453852` (`HMS`):**
   - *Prediction A (Stage 1 dominant):* If `AncRVG_chicken` and `MH453852` are already catalytically impaired/inactive despite retaining canonical `HMS` and intact `D3–R115` / `R105–D35` / `K14–E93` clamps, then Stage 1 `93-EDGDDK-98` loop remodeling & pincer splay (`8.10 Å`) is sufficient to cripple PDE catalysis before `S90N`.
   - *Prediction B (Stage 1 + Stage 2 synergy):* If `AncRVG_chicken` retains robust 2-5A cleavage, then `RVGinactive + N90T` failure requires the terminal Stage 2 clamp/packing hits (`D3Y`, `D35F`, `R105E`, `M53L`, `K54N`, `P78A`) acting on the sensitized Stage 1 background.
2. **Decisive Test 2 — Loop-Swap Rescue in `RVGinactive + N90T`:** Replace `93-EDGDDK-98` (optionally with `V91I`) in `RVGinactive + N90T` with ancestral `93-DDSDIP-98` (`AncRVBG`) or `93-DDGDIP-98` (`AncRVG`) and measure both 2-5A cleavage (FRET/HPLC/RNase L rescue) and soluble expression.
3. **Decisive Test 3 — Stage 2 Scaffold-Clamp Restoration in `RVGinactive + N90T`:** Combine `Y3D + F35D + E105R` (restoring both `D3–R115` and `R105–D35` clamps and burying `col 35`) ± `L53I/M + N54K + A78P`, paired with thermal shift (DSF) and Western blot quantification to separate enzymatic `k_cat/K_m` loss from cellular misfolding/degradation.
4. **Decisive Test 4 — Explicit-Solvent MD with Bound 2-5A & Waterbird Arm Control:** Run `≥ 500 ns` all-atom MD (AMBER/OpenMM) of `RVBactive`, `AncRVG_waterbird`, `AncRVG_chicken`, `RVGinactive`, and `RVGinactive + N90T` bound to `2′,5′-ApApA`, directly measuring free-energy barriers (`PMF`) to close `T18.OG1–Thr90.OG1` from `8.27 Å → 6.5 Å` and testing `AncRVG_waterbird` (`7.50 Å`) as an intermediate-arm enzymatic control.

---

## 7. Machine-Verified Methods & Reproducibility

### Software & Environment (`pnas2024_reanalysis`)
All scripts were executed deterministically inside conda environment `pnas2024_reanalysis` with **zero stochastic/random calls** (verified: zero `random` or `numpy.random` imports or function calls in `scripts/ws3b_struct_*.py`):
- **Python:** `3.11.18`
- **US-align:** `20241108` — exact verbatim CLI invocations:
  - `USalign -mol prot <mob.pdb> <ref.pdb> -m <mat.txt>` (`scripts/ws3b_struct_01_node_trajectory.py`, line 94) for global structural superposition onto `2VFK` and `5JJ2`.
  - `USalign <mob.pdb> <ref.pdb>` (`scripts/ws3b_struct_02_in_silico_N90T_and_substrate_pocket.py`, line 268) for 1-to-1 structural residue-pair extraction across `5JJ2`, `4RPT`, `5AF2`, and `RVBactive` vs. `2VFK`.
- **Biopython:** `1.88` (`PDBParser`, `ShrakeRupley` SASA with default probe `1.4 Å`, `SeqIO`, `seq1`)
- **NumPy:** `2.4.6` | **SciPy:** `1.17.1` | **pandas:** `3.1.1` | **Matplotlib:** `3.11.2`

### Reference Coordinate & Geometry Verification
- **Experimental crystal anchors (`results/ws3_structures/pdb_refs/`):** `2VFK_raw.pdb` (Rat AKAP7 + `AMP:A1293`, `1.50 Å`), `5JJ2_raw.pdb` (True Human AKAP7 + `MLI:A301/A302`, `1.25 Å`), `4RPT_raw.pdb` (RVA VP3 closed, `1.35 Å`), `5AF2_raw.pdb` (RVA VP3 open, `1.39 Å`), plus `AF_Q9P0M2_Human_AKAP7_PDE205.pdb` (AlphaFoldDB v6 human AKAP7 PDE domain).
- **L-Threonine side-chain builder calibration (`scripts/ws3b_struct_02_in_silico_N90T_and_substrate_pocket.py`):** Engh & Huber internal coordinates (`CB–OG1 = 1.433 Å`, `109.6°`; `CB–CG2 = 1.521 Å`, `110.5°`; empirical L-Thr `OG1→CG2` dihedral offset = `-120.11°`) calibrated directly against native Thr coordinates with `err(OG1) = 0.0312 Å, err(CG2) = 0.0326 Å` on `RVBactive T90` and `err(OG1) = 0.0857 Å, err(CG2) = 0.0506 Å` on `2VFK T226` (strict assertion `< 0.12 Å`).
- **Common core-Kabsch alignment frame (`scripts/ws3b_struct_01_node_trajectory.py`, line 325):** Exact **`100` invariant-scaffold Cα columns** (`list(range(6, 93)) + list(range(101, 114))`), explicitly excluding N-terminus (`1–5`), mobile trailing loop (`93–100`), and C-terminus (`114–116`) so loop remodeling is measured without circular distortion.
- **Strict local catalytic-motif Kabsch frame (`scripts/ws3b_struct_02_in_silico_N90T_and_substrate_pocket.py`):** Optimal proper rotation (`det(R) = +1`) over the 15 backbone atoms (`N, CA, C`) of Motif #1 (`HxT`, 3 res) + Motif #2 (`Hx`, 2 res) onto `2VFK H132-I133-T134 + H224-L225`.
- **Polar-only salt-bridge/H-bond filter:** Strictly restricted to `N` and `O` side-chain heteroatoms (`OD1/OD2, OE1/OE2, ND2, NE2, NZ, NH1/NH2/NE, OG/OG1, OH`); nonpolar side chains (`V14, I14, M14, A115, F35`) yield `NaN` (`none`).

### Exact File & Figure-to-Data Lineage
| Script | Raw Outputs Generated | Figures Driven (Zero `np.random`) |
|---|---|---|
| `scripts/ws3b_struct_01_node_trajectory.py` | [node_trajectory_metrics.csv](node_trajectory_metrics.csv), [node_per_residue_trajectory.csv](node_per_residue_trajectory.csv), [node_key_sites_plddt.csv](node_key_sites_plddt.csv), `superposed/*_on_{2VFK,5JJ2}.pdb` | Figure 1 (Panels A–D) |
| `scripts/ws3b_struct_02_in_silico_N90T_and_substrate_pocket.py` | [in_silico_N90T_rotamer_scan_360.csv](in_silico_N90T_rotamer_scan_360.csv), [in_silico_N90T_canonical_rotamers.csv](in_silico_N90T_canonical_rotamers.csv), [local_catalytic_frame_control.csv](local_catalytic_frame_control.csv), [active_site_electrostatic_potential.csv](active_site_electrostatic_potential.csv), [substrate_binding_pocket_audit.csv](substrate_binding_pocket_audit.csv), [in_silico_N90T_and_pocket_summary.json](in_silico_N90T_and_pocket_summary.json) | Figure 2 (Panels A–D) |
| `scripts/ws3b_struct_03_make_figures.py` | [fig1_rvbg_node_trajectory.png](figures/fig1_rvbg_node_trajectory.png) / [.svg](figures/fig1_rvbg_node_trajectory.svg), [fig2_in_silico_N90T_and_substrate_cleft.png](figures/fig2_in_silico_N90T_and_substrate_cleft.png) / [.svg](figures/fig2_in_silico_N90T_and_substrate_cleft.svg) | Reads exclusively from the CSVs above |
