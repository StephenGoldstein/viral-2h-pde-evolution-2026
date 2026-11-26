#!/usr/bin/env python3
"""
Workstream 3b (Structure Deep Dive) - Step 2:
1. In Silico N90T / S90T / T90 Canonical & Continuous 360-deg chi1 Rotamer Scan
   inside RVGinactive (NC_021589) vs. all 6 comparator RVB/RVG nodes, Rat 2VFK, and True Human 5JJ2.
   (Chirality & Engh-Huber bond geometry verified against native Thr90 in RVBactive & T226 in 2VFK!)
2. Local Coulombic Electrostatic Potential at the AMP Phosphate & Thr90.OG1 position.
3. Exhaustive 2-5A / AMP / Malonate Substrate-Binding Pocket Audit mapping EVERY
   direct substrate contact in 2VFK (AMP), 5JJ2 (MLI), 4RPT & 5AF2 (RVA VP3)
   onto all 7 RVB/RVG models + RVBG_AKAP.fasta clade conservation.
"""

import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
ORIG_STRUCT_DIR = REPO_ROOT / "original_data" / "structural_models"
RVBG_FASTA = REPO_ROOT / "original_data" / "phylogenetics" / "RVBG_AKAP.fasta"
PDB_REF_DIR = REPO_ROOT / "results" / "ws3_structures" / "pdb_refs"
WS3B_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "structure"
SUP_DIR = WS3B_DIR / "superposed"

# Standard Engh & Huber / Bondi van der Waals radii (A)
VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
CHARGE_PH74 = {"K": 1.0, "R": 1.0, "D": -1.0, "E": -1.0}  # His tracked separately

AMP_PHOS = {"P", "O1P", "O2P", "O3P"}
AMP_RIB = {"O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"}
AMP_ADE = {"N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"}

RVBG_MODELS = [
    "AncRVBG", "AncRVB", "RVBactive_GU_391303",
    "AncRVG", "AncRVG_waterbird", "AncRVG_chicken", "RVGinactive_NC_021589",
]

RVBG_FASTA_CLADES = {
    "RVB": {
        "NC_021551", "GU391303", "EU490417", "JQ904184", "GU377226", "JQ904185",
        "KP753136", "GU377215", "EU490416", "MK379278", "KR052716", "KU744406",
        "MG272129", "LC185664", "LC185667", "LC185665", "KY689689", "LC185668",
        "LC185660", "MZ327690",
    },
    "Waterbird_RVG": {"MT894415", "MW388695"},
    "BasalChk_RVG": {"MH453852"},
    "HMR_RVG": {"KC876012", "MF768266"},
    "HMN_RVG": {"NC_021589", "KJ752086", "KY689678"},
}


def load_std_residues(pdb_path: Path):
    parser = PDBParser(QUIET=True)
    st = parser.get_structure("s", str(pdb_path))
    ch = next(next(st.get_models()).get_chains())
    residues = [r for r in ch if r.id[0] == " " and "CA" in r]
    return residues, {r.id[1]: r for r in residues}


def load_ligand_atoms(raw_pdb: Path, resname: str, chain_id: str = "A", resseq_filter: int | None = None):
    atoms = {}
    with open(raw_pdb) as fh:
        for line in fh:
            if line.startswith("HETATM"):
                rn = line[17:20].strip()
                ch = line[21]
                alt = line[16]
                rseq = int(line[22:26].strip())
                an = line[12:16].strip()
                el = line[76:78].strip()
                if rn == resname and ch == chain_id and alt in (" ", "A") and el != "H":
                    if resseq_filter is not None and rseq != resseq_filter:
                        continue
                    atoms[an] = np.array(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                        dtype=np.float64,
                    )
    return atoms


def place_atom_internal(p0, p1, p2, bond_len: float, bond_angle_deg: float, dihedral_deg_val: float) -> np.ndarray:
    """Place atom p3 given (p0, p1, p2), |p2-p3|=bond_len, angle(p1-p2-p3), dihedral(p0-p1-p2-p3)."""
    u1 = p2 - p1
    u1 = u1 / np.linalg.norm(u1)
    v = p0 - p1
    n = np.cross(u1, v)
    n = n / np.linalg.norm(n)
    m = np.cross(n, u1)
    # Note: dihedral=0 places p3 in same half-plane as p0 (cis to p0-p1)
    # Verify vector direction: dot(m, v) > 0 since m = (u1 x v) x u1 = v - (v.u1)u1!
    theta = math.radians(180.0 - bond_angle_deg)
    phi = math.radians(dihedral_deg_val)
    # Since b0 = p0-p1 -> v_perp = +m and cross(u1, m) = +n,
    # w = m*cos(phi) + n*sin(phi) satisfies atan2(dot(n, w), dot(m, w)) == phi identically!
    direction = u1 * math.cos(theta) + (m * math.cos(phi) + n * math.sin(phi)) * math.sin(theta)
    return p2 + bond_len * direction


def dihedral_deg(p0, p1, p2, p3) -> float:
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1_u = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1_u) * b1_u
    w = b2 - np.dot(b2, b1_u) * b1_u
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1_u, v), w), np.dot(v, w))))


def reconstruct_thr_sidechain(res, chi1_og1_deg: float, og1_cg2_offset_deg: float = -121.0):
    """Build exact L-Threonine (OG1, CG2) coordinates onto residue's (N, CA, CB) frame.
    Standard Engh & Huber geometry: CB-OG1=1.433A (109.6 deg), CB-CG2=1.521A (110.5 deg).
    L-Thr (2S, 3R) has chi1(CG2) ~= chi1(OG1) - 121 deg (verified empirically against native Thr!).
    """
    N = res["N"].get_coord().astype(np.float64)
    CA = res["CA"].get_coord().astype(np.float64)
    CB = res["CB"].get_coord().astype(np.float64)
    og1 = place_atom_internal(N, CA, CB, bond_len=1.433, bond_angle_deg=109.6, dihedral_deg_val=chi1_og1_deg)
    cg2 = place_atom_internal(N, CA, CB, bond_len=1.521, bond_angle_deg=110.5, dihedral_deg_val=chi1_og1_deg + og1_cg2_offset_deg)
    return og1, cg2


def calibrate_and_verify_thr_geometry(rvb_res90, vfk_res226):
    """Verify exact sign & OG1-CG2 offset of L-Threonine against native Thr90 (RVBactive) and T226 (2VFK)."""
    errors = []
    for lbl, r in [("RVBactive_T90", rvb_res90), ("2VFK_T226", vfk_res226)]:
        N, CA, CB = r["N"].get_coord(), r["CA"].get_coord(), r["CB"].get_coord()
        true_og1 = r["OG1"].get_coord()
        true_cg2 = r["CG2"].get_coord()
        c1_og1 = dihedral_deg(N, CA, CB, true_og1)
        c1_cg2 = dihedral_deg(N, CA, CB, true_cg2)
        diff_ang = ((c1_cg2 - c1_og1 + 180.0) % 360.0) - 180.0
        rec_og1, rec_cg2 = reconstruct_thr_sidechain(r, c1_og1, og1_cg2_offset_deg=diff_ang)
        e_og1 = float(np.linalg.norm(rec_og1 - true_og1))
        e_cg2 = float(np.linalg.norm(rec_cg2 - true_cg2))
        print(f"[CALIBRATE L-Thr] {lbl}: chi1(OG1)={c1_og1:.2f}°, chi1(CG2)={c1_cg2:.2f}° (offset={diff_ang:.2f}°) | err(OG1)={e_og1:.4f}A, err(CG2)={e_cg2:.4f}A")
        assert e_og1 < 0.12 and e_cg2 < 0.12, f"L-Thr reconstruction failed calibration on {lbl}!"
        errors.append((diff_ang, e_og1, e_cg2))
    mean_offset = float(np.mean([x[0] for x in errors]))
    return mean_offset


def evaluate_thr_pose(residues, target_resnum: int, og1: np.ndarray, cg2: np.ndarray, amp_OP: np.ndarray, mli_O: np.ndarray):
    """Evaluate steric clashes, nearest neighbors, and catalytic phosphate/malonate distances for a Thr pose."""
    min_d_og1 = np.inf
    min_d_cg2 = np.inf
    nearest_og1 = ""
    nearest_cg2 = ""
    hard_clashes = 0     # non-H-bond overlap > 0.6A (d < r1 + r2 - 0.6)
    mild_clashes = 0     # overlap > 0.4A (d < r1 + r2 - 0.4)
    clash_details = []

    for r in residues:
        rnum = r.id[1]
        if rnum == target_resnum:
            continue
        aa = seq1(r.get_resname())
        for atom in r.get_atoms():
            el = (atom.element or "").strip().upper()
            if el == "H":
                continue
            an = atom.get_name()
            # Exclude immediate covalent backbone peptide linkage atoms (i-1: C, O; i+1: N)
            if (rnum == target_resnum - 1 and an in ("C", "O")) or (rnum == target_resnum + 1 and an == "N"):
                continue
            coord = atom.get_coord().astype(np.float64)
            r_el = VDW_RADII.get(el, 1.70)

            d_o = float(np.linalg.norm(og1 - coord))
            if d_o < min_d_og1:
                min_d_og1 = d_o
                nearest_og1 = f"{aa}{rnum}.{an}"
            # Allow polar H-bond for OG1 with N/O down to 2.40A; penalize closer or nonpolar C/S clash
            thresh_hard_o = 2.25 if el in ("N", "O") else (VDW_RADII["O"] + r_el - 0.60)
            thresh_mild_o = 2.45 if el in ("N", "O") else (VDW_RADII["O"] + r_el - 0.40)
            if d_o < thresh_hard_o:
                hard_clashes += 1
                clash_details.append(f"OG1-{aa}{rnum}.{an}({d_o:.2f}A)")
            elif d_o < thresh_mild_o:
                mild_clashes += 1

            d_c = float(np.linalg.norm(cg2 - coord))
            if d_c < min_d_cg2:
                min_d_cg2 = d_c
                nearest_cg2 = f"{aa}{rnum}.{an}"
            thresh_hard_c = VDW_RADII["C"] + r_el - 0.60  # e.g. C-C < 2.80A, C-O < 2.62A
            thresh_mild_c = VDW_RADII["C"] + r_el - 0.40  # e.g. C-C < 3.00A, C-O < 2.82A
            if d_c < thresh_hard_c:
                hard_clashes += 1
                clash_details.append(f"CG2-{aa}{rnum}.{an}({d_c:.2f}A)")
            elif d_c < thresh_mild_c:
                mild_clashes += 1

    d_amp_op = float(np.min(np.linalg.norm(amp_OP - og1, axis=1)))
    d_mli_o = float(np.min(np.linalg.norm(mli_O - og1, axis=1))) if mli_O is not None else np.nan
    return {
        "OG1_to_AMP_OP_A": round(d_amp_op, 3),
        "OG1_to_5JJ2_MLI_O_A": round(d_mli_o, 3) if np.isfinite(d_mli_o) else np.nan,
        "min_dist_OG1_prot_A": round(min_d_og1, 3),
        "nearest_OG1": nearest_og1,
        "min_dist_CG2_prot_A": round(min_d_cg2, 3),
        "nearest_CG2": nearest_cg2,
        "hard_clashes": hard_clashes,
        "mild_clashes": mild_clashes,
        "clash_list": ";".join(clash_details[:4]),
    }


def coulomb_potential_at_point(residues, point: np.ndarray, cutoff: float = 14.0):
    """Compute simple formal-charge Coulomb potential proxy sum(q_i / r_i) (units e/A, eps=1)
    at `point` from charged sidechain terminal atoms within `cutoff` A (excluding His; tracked separately)."""
    charge_atoms = {
        "K": ("NZ", +1.0),
        "R": ("CZ", +1.0),
        "D": ("CG", -1.0),
        "E": ("CD", -1.0),
    }
    pot_total = 0.0
    pot_pos = 0.0
    pot_neg = 0.0
    n_pos = 0
    n_neg = 0
    for r in residues:
        aa = seq1(r.get_resname())
        if aa not in charge_atoms:
            continue
        aname, q = charge_atoms[aa]
        if aname not in r:
            continue
        dist = float(np.linalg.norm(r[aname].get_coord() - point))
        if dist <= cutoff and dist > 0.5:
            val = q / dist
            pot_total += val
            if q > 0:
                pot_pos += val
                n_pos += 1
            else:
                pot_neg += val
                n_neg += 1
    return {
        "pot_total_e_per_A": round(pot_total, 4),
        "pot_pos_e_per_A": round(pot_pos, 4),
        "pot_neg_e_per_A": round(pot_neg, 4),
        "n_pos_14A": n_pos,
        "n_neg_14A": n_neg,
    }


def heavy_coords(res):
    return np.array(
        [a.get_coord() for a in res.get_atoms() if (a.element or "").strip().upper() != "H"],
        dtype=np.float64,
    )


def min_dist_sets(a, b):
    d = a[:, None, :] - b[None, :, :]
    return float(np.sqrt(np.min(np.sum(d * d, axis=-1))))


def usalign_residue_map(mob_pdb: Path, ref_pdb: Path) -> dict[int, str]:
    """Run US-align and return exact 1-to-1 mapping {ref_resnum: 'AA<mob_resnum>'}."""
    out = subprocess.check_output(["USalign", str(mob_pdb), str(ref_pdb)], text=True)
    lines = out.splitlines()
    idx = [i for i, l in enumerate(lines) if "denotes residue pairs" in l][0]
    s_mob = lines[idx + 1].strip()
    s_ref = lines[idx + 3].strip()
    r_mob, _ = load_std_residues(mob_pdb)
    r_ref, _ = load_std_residues(ref_pdb)
    im = ir = 0
    mapping = {}
    for cm, cr in zip(s_mob, s_ref):
        rm = r_mob[im] if cm != "-" else None
        rr = r_ref[ir] if cr != "-" else None
        if cm != "-":
            im += 1
        if cr != "-":
            ir += 1
        if rr is not None and rm is not None:
            mapping[rr.id[1]] = f"{seq1(rm.get_resname())}{rm.id[1]}"
    return mapping


def kabsch_transform(P: np.ndarray, Q: np.ndarray):
    """Find optimal proper rotation R and translation t minimizing ||(P @ R.T + t) - Q||_F."""
    cP = P.mean(axis=0)
    cQ = Q.mean(axis=0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    S = np.diag([1.0, 1.0, np.sign(d) if d != 0 else 1.0])
    R = Vt.T @ S @ U.T
    t = cQ - R @ cP
    aligned = (P @ R.T) + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - Q) ** 2, axis=1))))
    return R, t, rmsd


def main():
    amp_atoms = load_ligand_atoms(PDB_REF_DIR / "2VFK_raw.pdb", "AMP", "A")
    amp_all = np.array(list(amp_atoms.values()))
    amp_P = amp_atoms["P"]
    amp_OP = np.array([amp_atoms[k] for k in ("O1P", "O2P", "O3P")])
    amp_phos_c = np.array([v for k, v in amp_atoms.items() if k in AMP_PHOS])
    amp_rib_c = np.array([v for k, v in amp_atoms.items() if k in AMP_RIB])
    amp_ade_c = np.array([v for k, v in amp_atoms.items() if k in AMP_ADE])

    # Transform 5JJ2 MLI:A301 into 2VFK frame using the saved 5JJ2_to_2VFK_matrix.txt from ws3_05
    mli301_raw = load_ligand_atoms(PDB_REF_DIR / "5JJ2_raw.pdb", "MLI", "A", resseq_filter=301)
    mli302_raw = load_ligand_atoms(PDB_REF_DIR / "5JJ2_raw.pdb", "MLI", "A", resseq_filter=302)
    t5 = np.zeros(3)
    U5 = np.zeros((3, 3))
    with open(REPO_ROOT / "results" / "ws3_structures" / "superposed_rvbg" / "5JJ2_to_2VFK_matrix.txt") as fh:
        for line in fh:
            ps = line.strip().split()
            if len(ps) == 5 and ps[0] in ("0", "1", "2"):
                ri = int(ps[0])
                t5[ri] = float(ps[1])
                U5[ri] = [float(ps[2]), float(ps[3]), float(ps[4])]
    mli301_O_in_2vfk = np.array([t5 + U5 @ v for k, v in mli301_raw.items() if k.startswith("O")])

    # Load all superposed PDBs (in 2VFK frame from Step 1)
    models_scan = [
        ("AncRVBG", SUP_DIR / "AncRVBG_on_2VFK.pdb", 90),
        ("AncRVB", SUP_DIR / "AncRVB_on_2VFK.pdb", 90),
        ("RVBactive_GU_391303", SUP_DIR / "RVBactive_GU_391303_on_2VFK.pdb", 90),
        ("AncRVG", SUP_DIR / "AncRVG_on_2VFK.pdb", 90),
        ("AncRVG_waterbird", SUP_DIR / "AncRVG_waterbird_on_2VFK.pdb", 90),
        ("AncRVG_chicken", SUP_DIR / "AncRVG_chicken_on_2VFK.pdb", 90),
        ("RVGinactive_NC_021589", SUP_DIR / "RVGinactive_NC_021589_on_2VFK.pdb", 90),
        ("2VFK_Rat_AKAP7_AMP", SUP_DIR / "2VFK_Rat_AKAP7_AMP_on_2VFK.pdb", 226),
        ("5JJ2_TrueHuman_AKAP7_MLI", SUP_DIR / "5JJ2_TrueHuman_AKAP7_MLI_on_2VFK.pdb", 221),
        ("4RPT_RVA_VP3", SUP_DIR / "4RPT_RVA_VP3_on_2VFK.pdb", 799),
        ("5AF2_RVA_VP3", SUP_DIR / "5AF2_RVA_VP3_on_2VFK.pdb", 799),
    ]

    loaded = {}
    for m, p, pos in models_scan:
        rlist, rmap = load_std_residues(p)
        loaded[m] = (rlist, rmap, pos)

    # 1. Calibrate & verify L-Threonine sidechain builder against native Thr90 & T226
    og1_cg2_offset = calibrate_and_verify_thr_geometry(
        loaded["RVBactive_GU_391303"][1][90],
        loaded["2VFK_Rat_AKAP7_AMP"][1][226],
    )

    # 2. Continuous 360-deg (5-deg step) + Canonical Dunbrack (-60, +60, 180) Thr90 rotamer scan!
    scan_rows = []
    canon_rows = []
    pot_rows = []

    for m, _, pos in models_scan:
        rlist, rmap, _ = loaded[m]
        target_r = rmap[pos]
        nat_aa = seq1(target_r.get_resname())

        # Local Coulombic electrostatic potential at AMP phosphorus & at native/reconstructed catalytic g- OG1
        p_amp = coulomb_potential_at_point(rlist, amp_P, cutoff=14.0)
        og1_gminus, _ = reconstruct_thr_sidechain(target_r, -60.0, og1_cg2_offset)
        p_og1 = coulomb_potential_at_point(rlist, og1_gminus, cutoff=14.0)
        pot_rows.append({
            "model": m,
            "native_pos90_aa": nat_aa,
            "AMP_P_pot_total_eA": p_amp["pot_total_e_per_A"],
            "AMP_P_pot_pos_eA": p_amp["pot_pos_e_per_A"],
            "AMP_P_pot_neg_eA": p_amp["pot_neg_e_per_A"],
            "AMP_P_n_pos_14A": p_amp["n_pos_14A"],
            "AMP_P_n_neg_14A": p_amp["n_neg_14A"],
            "Thr90_OG1_pot_total_eA": p_og1["pot_total_e_per_A"],
        })

        for chi1 in range(-180, 180, 5):
            og1, cg2 = reconstruct_thr_sidechain(target_r, float(chi1), og1_cg2_offset)
            ev = evaluate_thr_pose(rlist, pos, og1, cg2, amp_OP, mli301_O_in_2vfk)
            row = {"model": m, "native_aa": nat_aa, "target_resnum": pos, "chi1_deg": chi1, **ev}
            scan_rows.append(row)
            if chi1 in (-60, 60, -180):
                canon_rows.append({**row, "rotamer": "g- (-60)" if chi1 == -60 else ("g+ (+60)" if chi1 == 60 else "t (180)")})

    scan_df = pd.DataFrame(scan_rows)
    canon_df = pd.DataFrame(canon_rows)
    pot_df = pd.DataFrame(pot_rows)

    scan_df.to_csv(WS3B_DIR / "in_silico_N90T_rotamer_scan_360.csv", index=False)
    canon_df.to_csv(WS3B_DIR / "in_silico_N90T_canonical_rotamers.csv", index=False)
    pot_df.to_csv(WS3B_DIR / "active_site_electrostatic_potential.csv", index=False)

    # 3. Strict Local Catalytic-Motif Kabsch Frame Control + Superposition-Free Intrinsic Pincer Geometry
    # Superpose ONLY the 15 backbone atoms (N, CA, C) of Motif #1 (HxT: 3 res) + Motif #2 (Hx: 2 res)
    # onto Rat 2VFK (H132-I133-T134 + H224-L225) to rule out global superposition tilt, AND record
    # 100% frame-independent intrinsic Euclidean distances & backbone (phi, psi) around pos 89-91.
    motif_defs = {
        "AncRVBG": (16, 17, 18, 88, 89, 90),
        "AncRVB": (16, 17, 18, 88, 89, 90),
        "RVBactive_GU_391303": (16, 17, 18, 88, 89, 90),
        "AncRVG": (16, 17, 18, 88, 89, 90),
        "AncRVG_waterbird": (16, 17, 18, 88, 89, 90),
        "AncRVG_chicken": (16, 17, 18, 88, 89, 90),
        "RVGinactive_NC_021589": (16, 17, 18, 88, 89, 90),
        "2VFK_Rat_AKAP7_AMP": (132, 133, 134, 224, 225, 226),
        "5JJ2_TrueHuman_AKAP7_MLI": (127, 128, 129, 219, 220, 221),
        "4RPT_RVA_VP3": (718, 719, 720, 797, 798, 799),
        "5AF2_RVA_VP3": (718, 719, 720, 797, 798, 799),
    }
    rmap_2vfk_ref = loaded["2VFK_Rat_AKAP7_AMP"][1]
    Q_local = np.array([
        rmap_2vfk_ref[rn][an].get_coord().astype(np.float64)
        for rn in (132, 133, 134, 224, 225)
        for an in ("N", "CA", "C")
    ])
    vfk_t226_ca = rmap_2vfk_ref[226]["CA"].get_coord().astype(np.float64)
    vfk_t226_cb = rmap_2vfk_ref[226]["CB"].get_coord().astype(np.float64)

    local_rows = []
    for m, _, pos in models_scan:
        _, rmap, _ = loaded[m]
        r16, r17, r18, r88, r89, r90 = motif_defs[m]
        P_local = np.array([
            rmap[rn][an].get_coord().astype(np.float64)
            for rn in (r16, r17, r18, r88, r89)
            for an in ("N", "CA", "C")
        ])
        R_loc, t_loc, fit_rmsd = kabsch_transform(P_local, Q_local)
        res90 = rmap[r90]
        nat_aa = seq1(res90.get_resname())
        nat_atom = "OG1" if "OG1" in res90 else ("OG" if "OG" in res90 else "OD1")

        # Local-frame transformed positions
        ca90_loc = R_loc @ res90["CA"].get_coord().astype(np.float64) + t_loc
        cb90_loc = R_loc @ res90["CB"].get_coord().astype(np.float64) + t_loc
        nat_polar_loc = R_loc @ res90[nat_atom].get_coord().astype(np.float64) + t_loc
        og1_gminus, _ = reconstruct_thr_sidechain(res90, -60.0, og1_cg2_offset)
        og1_gminus_loc = R_loc @ og1_gminus + t_loc

        d_nat_op_loc = float(np.min(np.linalg.norm(amp_OP - nat_polar_loc, axis=1)))
        d_thr_op_loc = float(np.min(np.linalg.norm(amp_OP - og1_gminus_loc, axis=1)))
        d_thr_mli_loc = float(np.min(np.linalg.norm(mli301_O_in_2vfk - og1_gminus_loc, axis=1)))
        d_thr_op_glob = float(canon_df[(canon_df["model"] == m) & (canon_df["chi1_deg"] == -60)]["OG1_to_AMP_OP_A"].iloc[0])

        # 100% Frame-independent intrinsic distances & backbone dihedrals
        t18og = rmap[r18]["OG1"].get_coord().astype(np.float64)
        h16ne = rmap[r16]["NE2"].get_coord().astype(np.float64)
        h88ne = rmap[r88]["NE2"].get_coord().astype(np.float64)
        d_ca16_88 = float(np.linalg.norm(rmap[r16]["CA"].get_coord() - rmap[r88]["CA"].get_coord()))
        d_ca16_90 = float(np.linalg.norm(rmap[r16]["CA"].get_coord() - res90["CA"].get_coord()))
        d_ca18_90 = float(np.linalg.norm(rmap[r18]["CA"].get_coord() - res90["CA"].get_coord()))
        d_cb18_90 = float(np.linalg.norm(rmap[r18]["CB"].get_coord() - res90["CB"].get_coord()))
        d_t18og_cb90 = float(np.linalg.norm(t18og - res90["CB"].get_coord()))
        d_t18og_nat90 = float(np.linalg.norm(t18og - res90[nat_atom].get_coord()))
        d_t18og_thr90g = float(np.linalg.norm(t18og - og1_gminus))
        d_h16ne_thr90g = float(np.linalg.norm(h16ne - og1_gminus))
        d_h88ne_thr90g = float(np.linalg.norm(h88ne - og1_gminus))
        d_h16ne_t18og = float(np.linalg.norm(h16ne - t18og))

        phi89 = dihedral_deg(rmap[r88]["C"].get_coord(), rmap[r89]["N"].get_coord(), rmap[r89]["CA"].get_coord(), rmap[r89]["C"].get_coord())
        psi89 = dihedral_deg(rmap[r89]["N"].get_coord(), rmap[r89]["CA"].get_coord(), rmap[r89]["C"].get_coord(), res90["N"].get_coord())
        phi90 = dihedral_deg(rmap[r89]["C"].get_coord(), res90["N"].get_coord(), res90["CA"].get_coord(), res90["C"].get_coord())
        psi90 = dihedral_deg(res90["N"].get_coord(), res90["CA"].get_coord(), res90["C"].get_coord(), rmap[r90 + 1]["N"].get_coord())
        phi91 = dihedral_deg(res90["C"].get_coord(), rmap[r90 + 1]["N"].get_coord(), rmap[r90 + 1]["CA"].get_coord(), rmap[r90 + 1]["C"].get_coord())
        psi91 = dihedral_deg(rmap[r90 + 1]["N"].get_coord(), rmap[r90 + 1]["CA"].get_coord(), rmap[r90 + 1]["C"].get_coord(), rmap[r90 + 2]["N"].get_coord())

        local_rows.append({
            "model": m,
            "native_pos90_aa": nat_aa,
            "local_fit_RMSD_15atoms_A": round(fit_rmsd, 3),
            "local_CA90_to_2VFK_T226_A": round(float(np.linalg.norm(ca90_loc - vfk_t226_ca)), 3),
            "local_CB90_to_2VFK_T226_A": round(float(np.linalg.norm(cb90_loc - vfk_t226_cb)), 3),
            "local_native90_to_AMP_OP_A": round(d_nat_op_loc, 3),
            "local_Thr90_gminus_to_AMP_OP_A": round(d_thr_op_loc, 3),
            "local_Thr90_gminus_to_5JJ2_MLI_O_A": round(d_thr_mli_loc, 3),
            "global_USalign_Thr90_gminus_to_AMP_OP_A": round(d_thr_op_glob, 3),
            "intrinsic_CA16_CA88_A": round(d_ca16_88, 3),
            "intrinsic_CA16_CA90_A": round(d_ca16_90, 3),
            "intrinsic_CA18_CA90_A": round(d_ca18_90, 3),
            "intrinsic_CB18_CB90_A": round(d_cb18_90, 3),
            "intrinsic_T18OG1_CB90_A": round(d_t18og_cb90, 3),
            "intrinsic_T18OG1_native90_A": round(d_t18og_nat90, 3),
            "intrinsic_T18OG1_Thr90_gminus_A": round(d_t18og_thr90g, 3),
            "intrinsic_H16NE2_Thr90_gminus_A": round(d_h16ne_thr90g, 3),
            "intrinsic_H88NE2_Thr90_gminus_A": round(d_h88ne_thr90g, 3),
            "intrinsic_H16NE2_T18OG1_A": round(d_h16ne_t18og, 3),
            "phi89_deg": round(phi89, 2),
            "psi89_deg": round(psi89, 2),
            "phi90_deg": round(phi90, 2),
            "psi90_deg": round(psi90, 2),
            "phi91_deg": round(phi91, 2),
            "psi91_deg": round(psi91, 2),
        })

    local_df = pd.DataFrame(local_rows)
    local_df.to_csv(WS3B_DIR / "local_catalytic_frame_control.csv", index=False)

    # 4. Exhaustive 2-5A / AMP / Malonate Substrate-Binding Pocket Audit
    # Find EVERY residue in 2VFK within <= 5.5A of AMP:A1293, OR <= 5.0A of 5JJ2 MLI:A301,
    # and map each 1-to-1 structurally onto 5JJ2, 4RPT, 5AF2, and ALL 7 RVB/RVG models using exact US-align residue pairs!
    rlist_2vfk, _, _ = loaded["2VFK_Rat_AKAP7_AMP"]
    ref_2vfk_pdb = SUP_DIR / "2VFK_Rat_AKAP7_AMP_on_2VFK.pdb"
    map_5jj2 = usalign_residue_map(SUP_DIR / "5JJ2_TrueHuman_AKAP7_MLI_on_2VFK.pdb", ref_2vfk_pdb)
    map_4rpt = usalign_residue_map(SUP_DIR / "4RPT_RVA_VP3_on_2VFK.pdb", ref_2vfk_pdb)
    map_5af2 = usalign_residue_map(SUP_DIR / "5AF2_RVA_VP3_on_2VFK.pdb", ref_2vfk_pdb)
    map_rvbact = usalign_residue_map(SUP_DIR / "RVBactive_GU_391303_on_2VFK.pdb", ref_2vfk_pdb)

    # Cross-reference RVBG_AKAP.fasta clade conservation
    fasta_recs = {r.id: str(r.seq) for r in SeqIO.parse(RVBG_FASTA, "fasta")}

    # Identify all 2VFK pocket residues (<= 5.5A of AMP OR <= 5.0A of 5JJ2 MLI:A301)
    mli301_all_2vfk = np.array([t5 + U5 @ v for v in mli301_raw.values()])
    mli302_all_2vfk = np.array([t5 + U5 @ v for v in mli302_raw.values()])

    # Load RVBG waterbird col map (gap at col 95, X at col 116 — verified against FastML N3)
    mt_seq = fasta_recs["MT894415"]
    wb_gaps = {i + 1 for i, c in enumerate(mt_seq) if c in ("-", "X")}
    wb_c2r = {}
    ri = 1
    for col in range(1, 117):
        if col not in wb_gaps:
            wb_c2r[col] = ri
            ri += 1

    pocket_rows = []
    for r2 in rlist_2vfk:
        hc = heavy_coords(r2)
        d_amp = min_dist_sets(hc, amp_all)
        d_pho = min_dist_sets(hc, amp_phos_c)
        d_rib = min_dist_sets(hc, amp_rib_c)
        d_ade = min_dist_sets(hc, amp_ade_c)
        d_m301 = min_dist_sets(hc, mli301_all_2vfk)
        d_m302 = min_dist_sets(hc, mli302_all_2vfk)
        if d_amp > 5.5 and d_m301 > 5.0:
            continue

        # Classify primary nucleotide moiety contacted
        d_map = {"phosphate": d_pho, "ribose": d_rib, "adenine": d_ade}
        moiety = min(d_map, key=d_map.get)

        rnum_2vfk = r2.id[1]
        rvb_tok = map_rvbact.get(rnum_2vfk, "-")
        aln_col = int(rvb_tok[1:]) if rvb_tok != "-" else None

        prow = {
            "2VFK_res": f"{seq1(r2.get_resname())}{rnum_2vfk}",
            "5JJ2_res": map_5jj2.get(rnum_2vfk, "-"),
            "4RPT_res": map_4rpt.get(rnum_2vfk, "-"),
            "5AF2_res": map_5af2.get(rnum_2vfk, "-"),
            "RVBG_aln_col": aln_col if aln_col is not None else np.nan,
            "primary_AMP_moiety": moiety,
            "2VFK_dist_AMP_A": round(d_amp, 2),
            "2VFK_dist_phos_A": round(d_pho, 2),
            "2VFK_dist_ribose_A": round(d_rib, 2),
            "2VFK_dist_adenine_A": round(d_ade, 2),
            "2VFK_dist_5JJ2_MLI301_A": round(d_m301, 2),
            "2VFK_dist_5JJ2_MLI302_A": round(d_m302, 2),
        }

        if aln_col is not None:
            for m in RVBG_MODELS:
                rnum = wb_c2r.get(aln_col) if m == "AncRVG_waterbird" else aln_col
                rm = loaded[m][1].get(rnum)
                prow[f"aa_{m}"] = seq1(rm.get_resname()) if rm else "-"
            # Measure actual heavy-atom distance to AMP in RVBactive vs RVGinactive
            ra = loaded["RVBactive_GU_391303"][1].get(aln_col)
            ri_res = loaded["RVGinactive_NC_021589"][1].get(aln_col)
            prow["RVBact_dist_AMP_A"] = round(min_dist_sets(heavy_coords(ra), amp_all), 2) if ra else np.nan
            prow["RVGinact_dist_AMP_A"] = round(min_dist_sets(heavy_coords(ri_res), amp_all), 2) if ri_res else np.nan
            prow["mutated_AncRVBG_to_RVGinact"] = (prow["aa_AncRVBG"] != prow["aa_RVGinactive_NC_021589"])
            prow["mutated_AncRVGchk_to_RVGinact"] = (prow["aa_AncRVG_chicken"] != prow["aa_RVGinactive_NC_021589"])

            # Exact clade distribution from RVBG_AKAP.fasta
            for cname, sids in RVBG_FASTA_CLADES.items():
                cnts = {}
                for sid in sids:
                    ch = fasta_recs[sid][aln_col - 1]
                    if ch not in ("-", "X"):
                        cnts[ch] = cnts.get(ch, 0) + 1
                prow[f"dist_{cname}"] = "/".join(f"{k}:{v}" for k, v in sorted(cnts.items(), key=lambda x: (-x[1], x[0])))
        else:
            for m in RVBG_MODELS:
                prow[f"aa_{m}"] = "-"
            prow["RVBact_dist_AMP_A"] = np.nan
            prow["RVGinact_dist_AMP_A"] = np.nan
            prow["mutated_AncRVBG_to_RVGinact"] = False
            prow["mutated_AncRVGchk_to_RVGinact"] = False
            for cname in RVBG_FASTA_CLADES:
                prow[f"dist_{cname}"] = "-"

        pocket_rows.append(prow)

    pocket_df = pd.DataFrame(pocket_rows).sort_values("2VFK_dist_AMP_A").reset_index(drop=True)
    pocket_df.to_csv(WS3B_DIR / "substrate_binding_pocket_audit.csv", index=False)

    # Print crisp summaries
    pd.set_option("display.width", 300)
    pd.set_option("display.max_columns", 30)
    print("\n=== STRICT LOCAL CATALYTIC-MOTIF FRAME & SUPERPOSITION-FREE INTRINSIC PINCER GEOMETRY ===")
    lcols = ["model", "native_pos90_aa", "local_fit_RMSD_15atoms_A", "local_Thr90_gminus_to_AMP_OP_A",
             "global_USalign_Thr90_gminus_to_AMP_OP_A", "intrinsic_T18OG1_native90_A",
             "intrinsic_T18OG1_Thr90_gminus_A", "intrinsic_CB18_CB90_A", "phi89_deg", "phi90_deg"]
    print(local_df[lcols].to_string(index=False))

    print("\n=== DIRECT SUBSTRATE-BINDING POCKET AUDIT (EXACT 1-to-1 US-ALIGN MAPPING) ===")
    pcols = ["2VFK_res", "5JJ2_res", "4RPT_res", "5AF2_res", "RVBG_aln_col", "primary_AMP_moiety", "2VFK_dist_AMP_A",
             "aa_AncRVBG", "aa_RVBactive_GU_391303", "aa_AncRVG_waterbird", "aa_AncRVG_chicken", "aa_RVGinactive_NC_021589",
             "RVBact_dist_AMP_A", "RVGinact_dist_AMP_A", "dist_RVB", "dist_HMN_RVG"]
    print(pocket_df[pcols].to_string(index=False))

    # Save concise JSON summary
    inact_gminus = canon_df[(canon_df["model"] == "RVGinactive_NC_021589") & (canon_df["chi1_deg"] == -60)].iloc[0].to_dict()
    act_gminus = canon_df[(canon_df["model"] == "RVBactive_GU_391303") & (canon_df["chi1_deg"] == -60)].iloc[0].to_dict()
    chk_gminus = canon_df[(canon_df["model"] == "AncRVG_chicken") & (canon_df["chi1_deg"] == -60)].iloc[0].to_dict()
    loc_by_m = local_df.set_index("model").to_dict(orient="index")
    summary = {
        "L_Thr_calibration_OG1_CG2_offset_deg": round(og1_cg2_offset, 2),
        "RVGinactive_N90T_gminus": inact_gminus,
        "RVBactive_T90_gminus": act_gminus,
        "AncRVG_chicken_S90T_gminus": chk_gminus,
        "local_and_intrinsic_controls": {
            m: loc_by_m[m] for m in ["AncRVBG", "RVBactive_GU_391303", "AncRVG", "AncRVG_waterbird",
                                     "AncRVG_chicken", "RVGinactive_NC_021589", "2VFK_Rat_AKAP7_AMP",
                                     "5JJ2_TrueHuman_AKAP7_MLI", "4RPT_RVA_VP3", "5AF2_RVA_VP3"]
        },
        "n_direct_substrate_pocket_residues": int(len(pocket_df)),
        "n_pocket_residues_mapped_to_RVBG": int(pocket_df["RVBG_aln_col"].notna().sum()),
        "n_pocket_residues_mutated_AncRVBG_to_RVGinact": int(pocket_df["mutated_AncRVBG_to_RVGinact"].sum()),
        "pocket_mutated_cols": [int(x) for x in pocket_df[pocket_df["mutated_AncRVBG_to_RVGinact"]]["RVBG_aln_col"].tolist()],
    }
    with open(WS3B_DIR / "in_silico_N90T_and_pocket_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
