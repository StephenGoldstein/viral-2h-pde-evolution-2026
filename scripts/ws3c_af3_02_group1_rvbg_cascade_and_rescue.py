#!/usr/bin/env python3
"""
Workstream 3c (AlphaFold 3 Validation) - Step 2:
Group 1 — RVB/RVG 4-Phase Evolutionary Cascade & 4-Step Rescue Ladder across ALL 5 AF3 models
per job (15 Group 1 jobs + AncRVBG_viralOnly_AMP = 16 jobs x 5 models = 80 structures),
benchmarked directly against Rat AKAP7 (2VFK+AMP), True Human AKAP7 (5JJ2+MLI),
and deposited AF2 v2.1.2 models.
Deterministic; zero random calls.
"""

import itertools
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
AF3_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "af3_predictions"
ORIG_STRUCT = REPO_ROOT / "original_data" / "structural_models"
PDB_REF_DIR = REPO_ROOT / "results" / "ws3_structures" / "pdb_refs"
OUT_DIR = REPO_ROOT / "results" / "ws3c_af3_validation"
PDB_A_DIR = OUT_DIR / "pdb_chainA"

GROUP1_JOBS = [
    ("rvbactive_gu391303_apo", "RVBactive_GU391303_apo", "Baseline_Active", "RVBactive_GU_391303_ranked_0.pdb"),
    ("rvbactive_gu391303_amp", "RVBactive_GU391303_AMP", "Baseline_Active", "RVBactive_GU_391303_ranked_0.pdb"),
    ("ancrvbg_n1_amp", "AncRVBG_N1_AMP", "Ancestral_Intact", "AncRVBG_ranked_0.pdb"),
    ("ancrvbg_viralonly_amp", "AncRVBG_viralOnly_AMP", "Ancestral_ViralOnly", "AncRVBG_ranked_0.pdb"),
    ("ancrvg_n2_amp", "AncRVG_N2_AMP", "Ancestral_Intact", "AncRVG_ranked_0.pdb"),
    ("rvg_duck_mt894415_amp", "RVG_Duck_MT894415_AMP", "Waterbird_HMT", "AncRVG_waterbird_ranked_0.pdb"),
    ("rvg_gull_pp239051_amp", "RVG_Gull_PP239051_AMP", "SteppingStone_HMT", None),
    ("rvg_avocet_mh453852_amp", "RVG_Avocet_MH453852_AMP", "Phase1_HMS", "AncRVG_chicken_ranked_0.pdb"),
    ("ancrvg_phase2_n5_hmrhmn_amp", "AncRVG_Phase2_N5_HMRHMN_AMP", "Phase2_HMS_6hits", "AncRVG_chicken_ranked_0.pdb"),
    ("rvg_pigeon_kc876012_amp", "RVG_Pigeon_KC876012_AMP", "Phase3a_HMR", None),
    ("rvginactive_nc021589_apo", "RVGinactive_NC021589_apo", "Phase3b4_HMN", "RVGinactive_NC_021589_ranked_0.pdb"),
    ("rvginactive_nc021589_amp", "RVGinactive_NC021589_AMP", "Phase3b4_HMN", "RVGinactive_NC_021589_ranked_0.pdb"),
    ("rvginact_mut1_n90t_amp", "RVGinact_mut1_N90T_AMP", "Rescue_mut1", "RVGinactive_NC_021589_ranked_0.pdb"),
    ("rvginact_mut2_n90t_k98p_amp", "RVGinact_mut2_N90T_K98P_AMP", "Rescue_mut2", "RVGinactive_NC_021589_ranked_0.pdb"),
    ("rvginact_mut3_n90t_loopddgdip_amp", "RVGinact_mut3_N90T_LoopDDGDIP_AMP", "Rescue_mut3", "RVGinactive_NC_021589_ranked_0.pdb"),
    ("rvginact_mut4_n90t_loop_clamps_amp", "RVGinact_mut4_N90T_Loop_Clamps_AMP", "Rescue_mut4", "RVGinactive_NC_021589_ranked_0.pdb"),
]

# Strict polar-only sidechain heteroatoms (N and O ONLY — zero nonpolar C/S!)
POLAR_SC_ATOMS = {
    "D": ("OD1", "OD2"),
    "E": ("OE1", "OE2"),
    "N": ("OD1", "ND2"),
    "Q": ("OE1", "NE2"),
    "K": ("NZ",),
    "R": ("NH1", "NH2", "NE"),
    "H": ("ND1", "NE2"),
    "S": ("OG",),
    "T": ("OG1",),
    "Y": ("OH",),
    "W": ("NE1",),
}

AMP_PHOS_O = ("O1P", "O2P", "O3P")
AMP_RIB_ATOMS = ("O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'")
AMP_ADE_ATOMS = ("N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4")
AMP_FIXED_ATOMS = ("P",) + AMP_RIB_ATOMS + AMP_ADE_ATOMS
CORE_100_COLS = list(range(6, 93)) + list(range(101, 114))  # exact 100 invariant-scaffold cols from WS3b!


def kabsch_transform(P: np.ndarray, Q: np.ndarray):
    cP, cQ = P.mean(axis=0), Q.mean(axis=0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    S = np.diag([1.0, 1.0, np.sign(d) if d != 0 else 1.0])
    R = Vt.T @ S @ U.T
    t = cQ - R @ cP
    aligned = (P @ R.T) + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - Q) ** 2, axis=1))))
    return R, t, rmsd


def dihedral_deg(p0, p1, p2, p3) -> float:
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def classify_rotamer(chi1: float) -> str:
    if -120.0 <= chi1 <= 0.0:
        return "g- (-60)"
    if 0.0 < chi1 <= 120.0:
        return "g+ (+60)"
    return "t (180)"


def get_chi1_pos90(res) -> float:
    aa = seq1(res.get_resname())
    gamma_map = {"T": "OG1", "S": "OG", "N": "CG", "R": "CG", "I": "CG1", "V": "CG1"}
    ga = gamma_map.get(aa, "CG")
    if ga not in res:
        return np.nan
    return dihedral_deg(
        res["N"].get_coord().astype(np.float64),
        res["CA"].get_coord().astype(np.float64),
        res["CB"].get_coord().astype(np.float64),
        res[ga].get_coord().astype(np.float64),
    )


def get_pos90_polar_coords(res) -> tuple[np.ndarray, str]:
    aa = seq1(res.get_resname())
    anames = POLAR_SC_ATOMS.get(aa, ())
    coords = [res[a].get_coord().astype(np.float64) for a in anames if a in res]
    return (np.array(coords, dtype=np.float64), "/".join(anames)) if coords else (np.empty((0, 3)), "none")


def polar_min_dist(r1, r2) -> float:
    aa1, aa2 = seq1(r1.get_resname()), seq1(r2.get_resname())
    a1 = [r1[a].get_coord().astype(np.float64) for a in POLAR_SC_ATOMS.get(aa1, ()) if a in r1]
    a2 = [r2[a].get_coord().astype(np.float64) for a in POLAR_SC_ATOMS.get(aa2, ()) if a in r2]
    if not a1 or not a2:
        return np.nan
    c1, c2 = np.array(a1), np.array(a2)
    return float(np.min(np.linalg.norm(c1[:, None, :] - c2[None, :, :], axis=-1)))


def load_2vfk_amp(raw_pdb: Path) -> dict[str, np.ndarray]:
    atoms = {}
    with open(raw_pdb) as fh:
        for line in fh:
            if line.startswith("HETATM") and line[17:20].strip() == "AMP" and line[21] == "A" and line[16] in (" ", "A"):
                el = line[76:78].strip()
                if el != "H":
                    atoms[line[12:16].strip()] = np.array(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                        dtype=np.float64,
                    )
    return atoms


def run_usalign_matrix(mob_pdb: Path, ref_pdb: Path, mat_path: Path):
    """Run USalign -mol prot <mob> <ref> -m <mat> and parse R, t, RMSD, TM_q, TM_t, L_ali."""
    out = subprocess.check_output(
        ["USalign", "-mol", "prot", str(mob_pdb), str(ref_pdb), "-m", str(mat_path)],
        text=True,
    )
    rmsd = float(re.search(r"RMSD=\s*([0-9.]+)", out).group(1))
    l_ali = int(re.search(r"Aligned length=\s*(\d+)", out).group(1))
    tms = [float(x) for x in re.findall(r"TM-score=\s*([0-9.]+)", out)]
    t = np.zeros(3, dtype=np.float64)
    U = np.zeros((3, 3), dtype=np.float64)
    with open(mat_path) as fh:
        for line in fh:
            ps = line.strip().split()
            if len(ps) == 5 and ps[0] in ("0", "1", "2"):
                ri = int(ps[0])
                t[ri] = float(ps[1])
                U[ri] = [float(ps[2]), float(ps[3]), float(ps[4])]
    return U, t, rmsd, l_ali, tms[0], tms[1]


def symmetry_optimal_amp_rmsd(amp_mob: dict[str, np.ndarray], amp_ref: dict[str, np.ndarray]) -> tuple[float, float, float, float]:
    """Compute symmetry-optimal heavy-atom RMSD (over all 6 permutations of O1P/O2P/O3P)
    plus exact P displacement, ribose centroid displacement, and adenine centroid displacement."""
    fixed_sq = sum(float(np.sum((amp_mob[a] - amp_ref[a]) ** 2)) for a in AMP_FIXED_ATOMS)
    best_o_sq = np.inf
    for perm in itertools.permutations(AMP_PHOS_O):
        sq = sum(float(np.sum((amp_mob[a_m] - amp_ref[a_r]) ** 2)) for a_m, a_r in zip(perm, AMP_PHOS_O))
        if sq < best_o_sq:
            best_o_sq = sq
    n_atoms = len(AMP_FIXED_ATOMS) + len(AMP_PHOS_O)
    rmsd = float(np.sqrt((fixed_sq + best_o_sq) / n_atoms))
    p_disp = float(np.linalg.norm(amp_mob["P"] - amp_ref["P"]))
    rib_mob = np.mean([amp_mob[a] for a in AMP_RIB_ATOMS], axis=0)
    rib_ref = np.mean([amp_ref[a] for a in AMP_RIB_ATOMS], axis=0)
    ade_mob = np.mean([amp_mob[a] for a in AMP_ADE_ATOMS], axis=0)
    ade_ref = np.mean([amp_ref[a] for a in AMP_ADE_ATOMS], axis=0)
    return rmsd, p_disp, float(np.linalg.norm(rib_mob - rib_ref)), float(np.linalg.norm(ade_mob - ade_ref))


def build_rvbg_col_map(seq_len: int, is_duck_114: bool) -> dict[int, int]:
    """Map RVBG alignment column (1..115/116) -> 1-based PDB residue index."""
    if not is_duck_114:
        return {c: c for c in range(1, seq_len + 1)}
    # MT894415 (114 aa): verified gap at RVBG alignment col 95!
    cmap = {}
    ri = 1
    for col in range(1, 116):
        if col == 95:
            continue
        cmap[col] = ri
        ri += 1
    assert ri - 1 == 114
    return cmap


def load_pdb_rmap(path: Path):
    st = PDBParser(QUIET=True).get_structure("s", str(path))
    ch = next(next(st.get_models()).get_chains())
    res = [r for r in ch if r.id[0] == " " and "CA" in r]
    return {r.id[1]: r for r in res}


def main():
    cif_parser = MMCIFParser(QUIET=True)
    amp_2vfk = load_2vfk_amp(PDB_REF_DIR / "2VFK_raw.pdb")
    ref_2vfk_pdb = PDB_REF_DIR / "2VFK_cleanA.pdb"
    if not ref_2vfk_pdb.exists():
        ref_2vfk_pdb = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "structure" / "superposed" / "2VFK_Rat_AKAP7_AMP_on_2VFK.pdb"
    ref_5jj2_pdb = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "structure" / "superposed" / "5JJ2_TrueHuman_AKAP7_MLI_on_2VFK.pdb"
    rmap_2vfk = load_pdb_rmap(ref_2vfk_pdb)
    Q_local15 = np.array([
        rmap_2vfk[rn][an].get_coord().astype(np.float64)
        for rn in (132, 133, 134, 224, 225)
        for an in ("N", "CA", "C")
    ])

    # Load deposited AF2 v2.1.2 reference coordinates
    af2_anc_rmap = load_pdb_rmap(ORIG_STRUCT / "AncRVBG_ranked_0.pdb")
    af2_anc_core100 = np.array([af2_anc_rmap[c]["CA"].get_coord().astype(np.float64) for c in CORE_100_COLS])
    af2_cache = {}
    for _, _, _, af2_fn in GROUP1_JOBS:
        if af2_fn and af2_fn not in af2_cache:
            af2_cache[af2_fn] = load_pdb_rmap(ORIG_STRUCT / af2_fn)

    # Pre-load AF3 RVBactive_GU391303_AMP model_0 as AF3 holo active baseline for loop shift comparisons
    rvb_af3_cif = AF3_DIR / "rvbactive_gu391303_amp" / "fold_rvbactive_gu391303_amp_model_0.cif"
    rvb_af3_st = cif_parser.get_structure("rvb_m0", str(rvb_af3_cif))
    rvb_af3_rmap = {r.id[1]: r for r in next(rvb_af3_st.get_models())["A"] if r.id[0] == " " and "CA" in r}
    rvb_af3_core100 = np.array([rvb_af3_rmap[c]["CA"].get_coord().astype(np.float64) for c in CORE_100_COLS])

    mat_tmp = OUT_DIR / "_tmp_usalign.mat"
    all_metrics_df = pd.read_csv(OUT_DIR / "af3_all_models_metrics.csv")
    m_lookup = all_metrics_df.set_index(["job_name", "model_idx"]).to_dict(orient="index")

    rows = []
    h2h_rows = []

    for folder, job_name, phase, af2_fn in GROUP1_JOBS:
        jdir = AF3_DIR / folder
        jr_file = next(jdir.glob("*_job_request.json"))
        prefix = jr_file.name.replace("_job_request.json", "")
        is_duck = ("duck" in folder)

        for m_idx in range(5):
            cif_path = jdir / f"{prefix}_model_{m_idx}.cif"
            pdb_path = PDB_A_DIR / f"{job_name}_m{m_idx}.pdb"
            st = cif_parser.get_structure(f"{job_name}_m{m_idx}", str(cif_path))
            mod = next(st.get_models())
            chA = mod["A"]
            res_list = [r for r in chA if r.id[0] == " " and "CA" in r]
            rmap = {r.id[1]: r for r in res_list}
            cmap = build_rvbg_col_map(len(res_list), is_duck)
            has_amp = "B" in mod

            # Sanity-verify catalytic histidines
            assert seq1(rmap[cmap[16]].get_resname()) == "H"
            assert seq1(rmap[cmap[18]].get_resname()) == "T"
            assert seq1(rmap[cmap[88]].get_resname()) == "H"

            # 1. Global US-align onto 2VFK (and 5JJ2 for model_0 / all models)
            U_2vfk, t_2vfk, rmsd_2vfk, lali_2vfk, tm_q_2vfk, tm_t_2vfk = run_usalign_matrix(pdb_path, ref_2vfk_pdb, mat_tmp)
            _, _, rmsd_5jj2, lali_5jj2, tm_q_5jj2, tm_t_5jj2 = run_usalign_matrix(pdb_path, ref_5jj2_pdb, mat_tmp)

            # 2. Local 15-atom catalytic motif Kabsch onto 2VFK
            P_loc15 = np.array([
                rmap[cmap[c]][an].get_coord().astype(np.float64)
                for c in (16, 17, 18, 88, 89)
                for an in ("N", "CA", "C")
            ])
            R_loc15, t_loc15, fit_loc15 = kabsch_transform(P_loc15, Q_local15)

            # 3. Co-folded AF3 5'-AMP docking metrics (global & local 15-atom frame + intrinsic in-complex contacts!)
            amp_rmsd_glob = amp_P_glob = amp_rib_glob = amp_ade_glob = np.nan
            amp_rmsd_loc = amp_P_loc = np.nan
            d_h16_P = d_h16_OP = d_h88_P = d_h88_OP = d_t18_OP = d_p90_OP = d_p90_P = d_r83_amp = np.nan

            r16, r18, r83, r88, r89, r90 = (rmap[cmap[c]] for c in (16, 18, 83, 88, 89, 90))
            pos90_aa = seq1(r90.get_resname())
            p90_polar, p90_polar_lbl = get_pos90_polar_coords(r90)

            if has_amp:
                amp_res = next(iter(mod["B"]))
                amp_raw = {a.get_name(): a.get_coord().astype(np.float64) for a in amp_res.get_atoms() if (a.element or "").strip().upper() != "H"}
                amp_in_2vfk_glob = {k: (U_2vfk @ v + t_2vfk) for k, v in amp_raw.items()}
                amp_in_2vfk_loc = {k: (R_loc15 @ v + t_loc15) for k, v in amp_raw.items()}
                amp_rmsd_glob, amp_P_glob, amp_rib_glob, amp_ade_glob = symmetry_optimal_amp_rmsd(amp_in_2vfk_glob, amp_2vfk)
                amp_rmsd_loc, amp_P_loc, _, _ = symmetry_optimal_amp_rmsd(amp_in_2vfk_loc, amp_2vfk)

                # Intrinsic in-complex distances (ZERO superposition!)
                amp_P = amp_raw["P"]
                amp_OP = np.array([amp_raw[k] for k in AMP_PHOS_O])
                amp_all = np.array(list(amp_raw.values()))
                h16_ne2 = r16["NE2"].get_coord().astype(np.float64)
                h88_ne2 = r88["NE2"].get_coord().astype(np.float64)
                t18_og1 = r18["OG1"].get_coord().astype(np.float64)
                d_h16_P = float(np.linalg.norm(h16_ne2 - amp_P))
                d_h16_OP = float(np.min(np.linalg.norm(amp_OP - h16_ne2, axis=1)))
                d_h88_P = float(np.linalg.norm(h88_ne2 - amp_P))
                d_h88_OP = float(np.min(np.linalg.norm(amp_OP - h88_ne2, axis=1)))
                d_t18_OP = float(np.min(np.linalg.norm(amp_OP - t18_og1, axis=1)))
                if len(p90_polar):
                    d_p90_P = float(np.min(np.linalg.norm(p90_polar - amp_P, axis=1)))
                    d_p90_OP = float(np.min(np.linalg.norm(p90_polar[:, None, :] - amp_OP[None, :, :], axis=-1)))
                r83_hc = np.array([a.get_coord().astype(np.float64) for a in r83.get_atoms() if (a.element or "").strip().upper() != "H"])
                d_r83_amp = float(np.min(np.linalg.norm(r83_hc[:, None, :] - amp_all[None, :, :], axis=-1)))

            # 4. Intrinsic catalytic geometry & polar-only clamps
            h1_h2_ca = float(np.linalg.norm(r16["CA"].get_coord() - r88["CA"].get_coord()))
            h1_h2_ne2 = float(np.linalg.norm(r16["NE2"].get_coord() - r88["NE2"].get_coord()))
            chi1_90 = get_chi1_pos90(r90)
            rot_90 = classify_rotamer(chi1_90) if np.isfinite(chi1_90) else "unknown"
            phi89 = dihedral_deg(r88["C"].get_coord(), r89["N"].get_coord(), r89["CA"].get_coord(), r89["C"].get_coord())
            phi90 = dihedral_deg(r89["C"].get_coord(), r90["N"].get_coord(), r90["CA"].get_coord(), r90["C"].get_coord())
            cb18_cb90 = float(np.linalg.norm(r18["CB"].get_coord() - r90["CB"].get_coord()))
            t18_p90 = float(np.min(np.linalg.norm(p90_polar - r18["OG1"].get_coord().astype(np.float64), axis=1))) if len(p90_polar) else np.nan
            r54 = rmap[cmap[54]]
            trap_54O_90 = float(np.min(np.linalg.norm(p90_polar - r54["O"].get_coord().astype(np.float64), axis=1))) if len(p90_polar) else np.nan

            lock_3_115 = polar_min_dist(rmap[cmap[3]], rmap[cmap[115]])
            lock_105_35 = polar_min_dist(rmap[cmap[105]], rmap[cmap[35]])
            lock_14_93 = polar_min_dist(rmap[cmap[14]], rmap[cmap[93]])
            lock_15_96 = polar_min_dist(rmap[cmap[15]], rmap[cmap[96]])

            # 5. Common 100-col invariant-scaffold Kabsch -> loop 93-98 CA displacement vs AF2 AncRVBG & vs AF3 RVBactive
            mob_core100 = np.array([rmap[cmap[c]]["CA"].get_coord().astype(np.float64) for c in CORE_100_COLS])
            R_anc, t_anc, core_rmsd_anc = kabsch_transform(mob_core100, af2_anc_core100)
            R_act, t_act, core_rmsd_act = kabsch_transform(mob_core100, rvb_af3_core100)

            loop_cols = [c for c in range(93, 99) if c in cmap]
            d_loop_anc = [
                float(np.linalg.norm((R_anc @ rmap[cmap[c]]["CA"].get_coord().astype(np.float64) + t_anc) - af2_anc_rmap[c]["CA"].get_coord().astype(np.float64)))
                for c in loop_cols
            ]
            d_loop_act = [
                float(np.linalg.norm((R_act @ rmap[cmap[c]]["CA"].get_coord().astype(np.float64) + t_act) - rvb_af3_rmap[c]["CA"].get_coord().astype(np.float64)))
                for c in loop_cols
            ]
            col94_anc = d_loop_anc[loop_cols.index(94)]
            col94_act = d_loop_act[loop_cols.index(94)]
            loop_plddt = float(np.mean([rmap[cmap[c]]["CA"].get_bfactor() for c in loop_cols]))
            pos90_plddt = float(r90["CA"].get_bfactor())

            em = m_lookup[(job_name, m_idx)]
            rows.append({
                "job_name": job_name,
                "phase": phase,
                "model_idx": m_idx,
                "has_amp": has_amp,
                "motif2": "".join(seq1(rmap[cmap[c]].get_resname()) for c in (88, 89, 90)),
                "loop93_98": "".join(seq1(rmap[cmap[c]].get_resname()) if c in cmap else "-" for c in range(93, 99)),
                "ranking_score": em["ranking_score"],
                "ptm": em["ptm"],
                "iptm": em["iptm"],
                "amp_plddt_mean": em["amp_plddt_mean"],
                "pae_cleft_to_amp_mean": em["pae_cleft_to_amp_mean"],
                "RMSD_2VFK_A": round(rmsd_2vfk, 3),
                "TM_norm_q_2VFK": round(tm_q_2vfk, 4),
                "TM_norm_t_2VFK": round(tm_t_2vfk, 4),
                "RMSD_5JJ2_A": round(rmsd_5jj2, 3),
                "TM_norm_q_5JJ2": round(tm_q_5jj2, 4),
                "TM_norm_t_5JJ2": round(tm_t_5jj2, 4),
                "local15_fit_RMSD_A": round(fit_loc15, 3),
                "AF3_AMP_sym_RMSD_2VFK_glob_A": round(amp_rmsd_glob, 3) if np.isfinite(amp_rmsd_glob) else np.nan,
                "AF3_AMP_P_disp_2VFK_glob_A": round(amp_P_glob, 3) if np.isfinite(amp_P_glob) else np.nan,
                "AF3_AMP_rib_disp_2VFK_glob_A": round(amp_rib_glob, 3) if np.isfinite(amp_rib_glob) else np.nan,
                "AF3_AMP_ade_disp_2VFK_glob_A": round(amp_ade_glob, 3) if np.isfinite(amp_ade_glob) else np.nan,
                "AF3_AMP_sym_RMSD_2VFK_loc15_A": round(amp_rmsd_loc, 3) if np.isfinite(amp_rmsd_loc) else np.nan,
                "AF3_AMP_P_disp_2VFK_loc15_A": round(amp_P_loc, 3) if np.isfinite(amp_P_loc) else np.nan,
                "H16_NE2_to_AMP_P_A": round(d_h16_P, 3) if np.isfinite(d_h16_P) else np.nan,
                "H16_NE2_to_AMP_OP_A": round(d_h16_OP, 3) if np.isfinite(d_h16_OP) else np.nan,
                "H88_NE2_to_AMP_P_A": round(d_h88_P, 3) if np.isfinite(d_h88_P) else np.nan,
                "H88_NE2_to_AMP_OP_A": round(d_h88_OP, 3) if np.isfinite(d_h88_OP) else np.nan,
                "T18_OG1_to_AMP_OP_A": round(d_t18_OP, 3) if np.isfinite(d_t18_OP) else np.nan,
                "pos90_polar_to_AMP_OP_A": round(d_p90_OP, 3) if np.isfinite(d_p90_OP) else np.nan,
                "pos90_polar_to_AMP_P_A": round(d_p90_P, 3) if np.isfinite(d_p90_P) else np.nan,
                "R83_to_AMP_min_A": round(d_r83_amp, 3) if np.isfinite(d_r83_amp) else np.nan,
                "H1_H2_CA_A": round(h1_h2_ca, 3),
                "H1_H2_NE2_A": round(h1_h2_ne2, 3),
                "pos90_aa": pos90_aa,
                "pos90_chi1_deg": round(chi1_90, 2) if np.isfinite(chi1_90) else np.nan,
                "pos90_rotamer": rot_90,
                "phi89_deg": round(phi89, 2),
                "phi90_deg": round(phi90, 2),
                "intrinsic_T18OG1_pos90polar_A": round(t18_p90, 3) if np.isfinite(t18_p90) else np.nan,
                "intrinsic_CB18_CB90_A": round(cb18_cb90, 3),
                "trap_54O_pos90_A": round(trap_54O_90, 3) if np.isfinite(trap_54O_90) else np.nan,
                "lock_3_115_pair": f"{seq1(rmap[cmap[3]].get_resname())}3-{seq1(rmap[cmap[115]].get_resname())}115",
                "lock_3_115_A": round(lock_3_115, 3) if np.isfinite(lock_3_115) else np.nan,
                "lock_105_35_pair": f"{seq1(rmap[cmap[105]].get_resname())}105-{seq1(rmap[cmap[35]].get_resname())}35",
                "lock_105_35_A": round(lock_105_35, 3) if np.isfinite(lock_105_35) else np.nan,
                "lock_14_93_pair": f"{seq1(rmap[cmap[14]].get_resname())}14-{seq1(rmap[cmap[93]].get_resname())}93",
                "lock_14_93_A": round(lock_14_93, 3) if np.isfinite(lock_14_93) else np.nan,
                "lock_15_96_pair": f"{seq1(rmap[cmap[15]].get_resname())}15-{seq1(rmap[cmap[96]].get_resname())}96",
                "lock_15_96_A": round(lock_15_96, 3) if np.isfinite(lock_15_96) else np.nan,
                "core100_RMSD_vs_AF2_AncRVBG_A": round(core_rmsd_anc, 3),
                "col94_disp_vs_AF2_AncRVBG_A": round(col94_anc, 3),
                "loop93_98_mean_vs_AF2_AncRVBG_A": round(float(np.mean(d_loop_anc)), 3),
                "col94_disp_vs_AF3_RVBact_A": round(col94_act, 3),
                "loop93_98_mean_vs_AF3_RVBact_A": round(float(np.mean(d_loop_act)), 3),
                "loop93_98_pLDDT_mean": round(loop_plddt, 2),
                "pos90_pLDDT": round(pos90_plddt, 2),
            })

            # 6. Direct AF3 vs AF2 v2.1.2 head-to-head on exact same constructs!
            exact_overlaps = {
                "RVBactive_GU391303_apo": "RVBactive_GU_391303_ranked_0.pdb",
                "RVBactive_GU391303_AMP": "RVBactive_GU_391303_ranked_0.pdb",
                "AncRVBG_N1_AMP": "AncRVBG_ranked_0.pdb",
                "AncRVG_N2_AMP": "AncRVG_ranked_0.pdb",
                "RVGinactive_NC021589_apo": "RVGinactive_NC_021589_ranked_0.pdb",
                "RVGinactive_NC021589_AMP": "RVGinactive_NC_021589_ranked_0.pdb",
            }
            if job_name in exact_overlaps:
                af2_rm = af2_cache[exact_overlaps[job_name]]
                shared_cols = sorted(set(cmap.keys()) & set(af2_rm.keys()))
                P_all = np.array([rmap[cmap[c]]["CA"].get_coord().astype(np.float64) for c in shared_cols])
                Q_all = np.array([af2_rm[c]["CA"].get_coord().astype(np.float64) for c in shared_cols])
                _, _, full_rmsd_af2 = kabsch_transform(P_all, Q_all)

                Q_core = np.array([af2_rm[c]["CA"].get_coord().astype(np.float64) for c in CORE_100_COLS])
                R_c, t_c, core_rmsd_af2 = kabsch_transform(mob_core100, Q_core)
                d_lp_af2 = [
                    float(np.linalg.norm((R_c @ rmap[cmap[c]]["CA"].get_coord().astype(np.float64) + t_c) - af2_rm[c]["CA"].get_coord().astype(np.float64)))
                    for c in range(93, 99)
                ]
                lp_rmsd_af2 = float(np.sqrt(np.mean(np.square(d_lp_af2))))
                af2_r90 = af2_rm[90]
                af2_chi1 = get_chi1_pos90(af2_r90)
                af2_p90_pol, _ = get_pos90_polar_coords(af2_r90)
                af2_pincer = float(np.min(np.linalg.norm(af2_p90_pol - af2_rm[18]["OG1"].get_coord().astype(np.float64), axis=1)))
                af2_trap = float(np.min(np.linalg.norm(af2_p90_pol - af2_rm[54]["O"].get_coord().astype(np.float64), axis=1)))

                h2h_rows.append({
                    "job_name": job_name,
                    "af2_model": exact_overlaps[job_name],
                    "model_idx": m_idx,
                    "full_CA_RMSD_AF3_vs_AF2_A": round(full_rmsd_af2, 3),
                    "core100_CA_RMSD_AF3_vs_AF2_A": round(core_rmsd_af2, 3),
                    "loop93_98_CA_RMSD_AF3_vs_AF2_A": round(lp_rmsd_af2, 3),
                    "col94_CA_diff_AF3_vs_AF2_A": round(d_lp_af2[1], 3),
                    "pos90_chi1_AF2_deg": round(af2_chi1, 2),
                    "pos90_chi1_AF3_deg": round(chi1_90, 2),
                    "pos90_rot_AF2": classify_rotamer(af2_chi1),
                    "pos90_rot_AF3": rot_90,
                    "pincer_T18_pos90_AF2_A": round(af2_pincer, 3),
                    "pincer_T18_pos90_AF3_A": round(t18_p90, 3),
                    "trap_54O_pos90_AF2_A": round(af2_trap, 3),
                    "trap_54O_pos90_AF3_A": round(trap_54O_90, 3),
                })

    if mat_tmp.exists():
        mat_tmp.unlink()

    df = pd.DataFrame(rows)
    h2h_df = pd.DataFrame(h2h_rows)
    df.to_csv(OUT_DIR / "group1_rvbg_all_models.csv", index=False)
    h2h_df.to_csv(OUT_DIR / "af3_vs_af2_head_to_head.csv", index=False)

    # Aggregate 5-model ensemble summary for Group 1
    num_cols = [
        "iptm", "ptm", "amp_plddt_mean", "pae_cleft_to_amp_mean",
        "AF3_AMP_sym_RMSD_2VFK_glob_A", "AF3_AMP_P_disp_2VFK_glob_A", "AF3_AMP_sym_RMSD_2VFK_loc15_A",
        "AF3_AMP_P_disp_2VFK_loc15_A", "H16_NE2_to_AMP_P_A", "H88_NE2_to_AMP_P_A",
        "T18_OG1_to_AMP_OP_A", "pos90_polar_to_AMP_OP_A", "R83_to_AMP_min_A",
        "H1_H2_CA_A", "pos90_chi1_deg", "phi89_deg", "intrinsic_T18OG1_pos90polar_A",
        "intrinsic_CB18_CB90_A", "trap_54O_pos90_A", "lock_3_115_A", "lock_105_35_A",
        "col94_disp_vs_AF2_AncRVBG_A", "loop93_98_mean_vs_AF2_AncRVBG_A", "loop93_98_pLDDT_mean",
        "RMSD_2VFK_A", "TM_norm_q_2VFK", "RMSD_5JJ2_A", "TM_norm_q_5JJ2",
    ]
    ens_rows = []
    for _, job_name, phase, _ in GROUP1_JOBS:
        sub = df[df["job_name"] == job_name].sort_values("model_idx")
        m0 = sub.iloc[0]
        rot_counts = sub["pos90_rotamer"].value_counts().to_dict()
        rot_str = "/".join(f"{k.split()[0]}:{v}" for k, v in rot_counts.items())
        n_amp_good = int((sub["AF3_AMP_sym_RMSD_2VFK_loc15_A"] <= 3.0).sum()) if m0["has_amp"] else 0
        erow = {
            "job_name": job_name,
            "phase": phase,
            "motif2": m0["motif2"],
            "loop93_98": m0["loop93_98"],
            "has_amp": bool(m0["has_amp"]),
            "pos90_rot_5models": rot_str,
            "n_models_AMP_locRMSD_le3A": n_amp_good,
            "lock_3_115_pair": m0["lock_3_115_pair"],
            "lock_105_35_pair": m0["lock_105_35_pair"],
        }
        for c in num_cols:
            vals = sub[c].dropna().values
            erow[f"m0_{c}"] = round(float(m0[c]), 3) if pd.notna(m0[c]) else np.nan
            erow[f"mean_{c}"] = round(float(np.mean(vals)), 3) if len(vals) else np.nan
            erow[f"sd_{c}"] = round(float(np.std(vals, ddof=1)), 3) if len(vals) > 1 else np.nan
        ens_rows.append(erow)

    ens_df = pd.DataFrame(ens_rows)
    ens_df.to_csv(OUT_DIR / "group1_rvbg_ensemble_summary.csv", index=False)

    pd.set_option("display.width", 300)
    pd.set_option("display.max_columns", 25)
    print("\n=== GROUP 1: 4-PHASE RVB/RVG CASCADE & 4-STEP RESCUE LADDER (AF3 5-MODEL ENSEMBLE) ===")
    show_c = [
        "job_name", "motif2", "loop93_98", "mean_iptm", "mean_AF3_AMP_sym_RMSD_2VFK_loc15_A",
        "mean_AF3_AMP_P_disp_2VFK_loc15_A", "mean_pos90_polar_to_AMP_OP_A", "pos90_rot_5models",
        "mean_intrinsic_T18OG1_pos90polar_A", "mean_trap_54O_pos90_A", "mean_col94_disp_vs_AF2_AncRVBG_A",
        "mean_lock_3_115_A", "mean_lock_105_35_A",
    ]
    print(ens_df[show_c].to_string(index=False))

    print("\n=== AF3 VS AF2 v2.1.2 HEAD-TO-HEAD (MEAN ACROSS 5 AF3 MODELS) ===")
    h2h_sum = h2h_df.groupby(["job_name", "af2_model"], sort=False).agg(
        full_RMSD_mean=("full_CA_RMSD_AF3_vs_AF2_A", "mean"),
        core100_RMSD_mean=("core100_CA_RMSD_AF3_vs_AF2_A", "mean"),
        loop_RMSD_mean=("loop93_98_CA_RMSD_AF3_vs_AF2_A", "mean"),
        col94_diff_mean=("col94_CA_diff_AF3_vs_AF2_A", "mean"),
        chi1_AF2=("pos90_chi1_AF2_deg", "first"),
        chi1_AF3_m0=("pos90_chi1_AF3_deg", "first"),
        pincer_AF2=("pincer_T18_pos90_AF2_A", "first"),
        pincer_AF3_mean=("pincer_T18_pos90_AF3_A", "mean"),
        trap_AF2=("trap_54O_pos90_AF2_A", "first"),
        trap_AF3_mean=("trap_54O_pos90_AF3_A", "mean"),
    ).reset_index()
    print(h2h_sum.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
