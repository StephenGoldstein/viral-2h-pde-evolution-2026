#!/usr/bin/env python3
"""
Workstream 3b (Structure Deep Dive) - Step 1: Node-by-Node 3D Structural Trajectory
Across All 7 Deposited RVB/RVG AF2 Models + True Human 5JJ2 & Rat 2VFK + RVA Crystals.

Traces every structural, catalytic, conformational, electrostatic, SASA, hydrophobic-packing,
and pLDDT observable along ALL THREE evolutionary arms:
  - Active RVB arm: AncRVBG -> AncRVB -> RVBactive (GU_391303)
  - Early-branching Waterbird RVG arm: AncRVBG -> AncRVG -> AncRVG_waterbird
  - Chicken RVG arm (to loss-of-function): AncRVBG -> AncRVG -> AncRVG_chicken -> RVGinactive (NC_021589)

Strictly writes ONLY to results/ws3b_rvbg_deep_dive/structure/ (never modifies ws1/ws2/ws3).
"""

import json
import math
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
ORIG_STRUCT_DIR = REPO_ROOT / "original_data" / "structural_models"
RVBG_FASTA = REPO_ROOT / "original_data" / "phylogenetics" / "RVBG_AKAP.fasta"
PDB_REF_DIR = REPO_ROOT / "results" / "ws3_structures" / "pdb_refs"

OUT_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "structure"
SUP_DIR = OUT_DIR / "superposed"
OUT_DIR.mkdir(parents=True, exist_ok=True)
SUP_DIR.mkdir(parents=True, exist_ok=True)

RVBG_NODES = [
    ("AncRVBG", None, "root"),
    ("AncRVB", "AncRVBG", "RVB_arm"),
    ("RVBactive_GU_391303", "AncRVB", "RVB_arm"),
    ("AncRVG", "AncRVBG", "RVG_stem"),
    ("AncRVG_waterbird", "AncRVG", "RVG_waterbird_arm"),
    ("AncRVG_chicken", "AncRVG", "RVG_chicken_arm"),
    ("RVGinactive_NC_021589", "AncRVG_chicken", "RVG_chicken_arm"),
]

CRYSTAL_REFS = [
    ("2VFK_Rat_AKAP7_AMP", PDB_REF_DIR / "2VFK_HsAKAP7_AMP.pdb", "crystal_host_rat"),
    ("5JJ2_TrueHuman_AKAP7_MLI", PDB_REF_DIR / "5JJ2_TrueHuman_AKAP7_MLI.pdb", "crystal_host_human"),
    ("AF_Q9P0M2_Human_AKAP7_PDE205", PDB_REF_DIR / "AF_Q9P0M2_Human_AKAP7_PDE205.pdb", "afdb_host_human"),
    ("4RPT_RVA_VP3", PDB_REF_DIR / "4RPT_RVA_VP3.pdb", "crystal_RVA"),
    ("5AF2_RVA_VP3", PDB_REF_DIR / "5AF2_RVA_VP3.pdb", "crystal_RVA"),
]

AMP_PHOS_O = ("O1P", "O2P", "O3P", "OP1", "OP2", "OP3")
CHARGE_PH74 = {"K": 1.0, "R": 1.0, "D": -1.0, "E": -1.0}


def dihedral_deg(p0, p1, p2, p3) -> float:
    """Compute signed dihedral angle in degrees (-180, 180] using Praxeolitic formula."""
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1_u = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1_u) * b1_u
    w = b2 - np.dot(b2, b1_u) * b1_u
    x = np.dot(v, w)
    y = np.dot(np.cross(b1_u, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def rotamer_bin(chi1_deg: float) -> str:
    if np.isnan(chi1_deg):
        return "none"
    if -120.0 <= chi1_deg < 0.0:
        return "g- (-60)"
    if 0.0 <= chi1_deg < 120.0:
        return "g+ (+60)"
    return "t (180)"


def load_std_residues(pdb_path: Path):
    parser = PDBParser(QUIET=True)
    st = parser.get_structure("s", str(pdb_path))
    ch = next(next(st.get_models()).get_chains())
    residues = [r for r in ch if r.id[0] == " " and "CA" in r]
    return st, residues


def run_usalign_transform(mob_pdb: Path, ref_pdb: Path, mat_path: Path):
    """Run USalign -mol prot -m and return (t, U, seq1_aln, mid_aln, seq2_aln, rmsd)."""
    res = subprocess.run(
        ["USalign", "-mol", "prot", str(mob_pdb), str(ref_pdb), "-m", str(mat_path)],
        capture_output=True, text=True, check=True,
    )
    out = res.stdout
    lines = out.splitlines()
    aln_idx = next(i + 1 for i, l in enumerate(lines) if l.startswith('(":" denotes residue pairs'))
    s1, mid, s2 = lines[aln_idx].strip(), lines[aln_idx + 1], lines[aln_idx + 2].strip()
    rmsd = float(re.search(r"RMSD=\s*([0-9.]+)", out).group(1))
    t = np.zeros(3, dtype=np.float64)
    U = np.zeros((3, 3), dtype=np.float64)
    with open(mat_path) as fh:
        for line in fh:
            ps = line.strip().split()
            if len(ps) == 5 and ps[0] in ("0", "1", "2"):
                ri = int(ps[0])
                t[ri] = float(ps[1])
                U[ri] = [float(ps[2]), float(ps[3]), float(ps[4])]
    return t, U, s1, mid, s2, rmsd


def apply_transform(struct, t, U):
    for atom in struct.get_atoms():
        c = atom.get_coord().astype(np.float64)
        atom.set_coord((t + U @ c).astype(np.float32))


def map_aligned(mob_res, ref_res, s1, mid, s2):
    i1 = i2 = 0
    pairs = []
    for c1, m, c2 in zip(s1, mid, s2):
        r1 = mob_res[i1] if c1 != "-" else None
        if c1 != "-":
            i1 += 1
        r2 = ref_res[i2] if c2 != "-" else None
        if c2 != "-":
            i2 += 1
        if r1 is not None and r2 is not None:
            pairs.append((r1, r2, m))
    assert i1 == len(mob_res) and i2 == len(ref_res)
    return pairs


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


def heavy_coords(res):
    return np.array(
        [a.get_coord() for a in res.get_atoms() if (a.element or "").strip().upper() != "H"],
        dtype=np.float64,
    )


def min_dist(a: np.ndarray, b: np.ndarray) -> float:
    d = a[:, None, :] - b[None, :, :]
    return float(np.sqrt(np.min(np.sum(d * d, axis=-1))))


def kabsch_superpose(mob_struct, mob_pts: np.ndarray, ref_pts: np.ndarray):
    """Exact Kabsch rigid superposition of mob_pts onto ref_pts, applied to mob_struct in place."""
    cm = np.mean(mob_pts, axis=0)
    cr = np.mean(ref_pts, axis=0)
    P = mob_pts - cm
    Q = ref_pts - cr
    H = P.T @ Q
    V, _, Wt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Wt.T @ V.T))
    D = np.diag([1.0, 1.0, d])
    R = Wt.T @ D @ V.T
    t = cr - R @ cm
    apply_transform(mob_struct, t, R)
    aligned = (R @ mob_pts.T).T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - ref_pts) ** 2, axis=1))))
    return t, R, rmsd


def build_col_maps(fasta_records, model_seqs):
    """Exact column map (resnum_1based <-> aln_col_1based 1..116) for all 7 RVB/G models."""
    mt_seq = str(fasta_records["MT894415"].seq)
    wb_gaps = {i + 1 for i, c in enumerate(mt_seq) if c in ("-", "X")}
    col_to_res = {}
    for m, seq in model_seqs.items():
        if len(seq) == 116:
            col_to_res[m] = {i + 1: i + 1 for i in range(116)}
        elif len(seq) == 115:
            col_to_res[m] = {i + 1: i + 1 for i in range(115)}
        elif m == "AncRVG_waterbird":
            c2r = {}
            ri = 1
            for col in range(1, 117):
                if col not in wb_gaps:
                    c2r[col] = ri
                    ri += 1
            assert ri - 1 == len(seq)
            col_to_res[m] = c2r
        else:
            raise ValueError(f"Unexpected length {len(seq)} for {m}")
    return col_to_res


def get_sidechain_dihedrals(res):
    """Return (chi1, chi2) in degrees for His, Thr, Ser, Asn, etc."""
    aa = seq1(res.get_resname())
    chi1 = np.nan
    chi2 = np.nan
    if all(a in res for a in ("N", "CA", "CB")):
        N, CA, CB = res["N"].get_coord(), res["CA"].get_coord(), res["CB"].get_coord()
        if aa == "T" and "OG1" in res:
            chi1 = dihedral_deg(N, CA, CB, res["OG1"].get_coord())
            if "CG2" in res:
                chi2 = dihedral_deg(N, CA, CB, res["CG2"].get_coord())  # track CG2 angle too
        elif aa == "S" and "OG" in res:
            chi1 = dihedral_deg(N, CA, CB, res["OG"].get_coord())
        elif aa == "N" and "CG" in res:
            chi1 = dihedral_deg(N, CA, CB, res["CG"].get_coord())
            if "OD1" in res:
                chi2 = dihedral_deg(CA, CB, res["CG"].get_coord(), res["OD1"].get_coord())
        elif aa == "H" and "CG" in res:
            chi1 = dihedral_deg(N, CA, CB, res["CG"].get_coord())
            if "ND1" in res:
                chi2 = dihedral_deg(CA, CB, res["CG"].get_coord(), res["ND1"].get_coord())
    return (round(chi1, 2) if np.isfinite(chi1) else np.nan,
            round(chi2, 2) if np.isfinite(chi2) else np.nan)


def main():
    fasta_records = {r.id: r for r in SeqIO.parse(RVBG_FASTA, "fasta")}

    # Load reference crystals & ligands
    p_2vfk = PDB_REF_DIR / "2VFK_HsAKAP7_AMP.pdb"
    p_5jj2 = PDB_REF_DIR / "5JJ2_TrueHuman_AKAP7_MLI.pdb"
    amp_atoms = load_ligand_atoms(PDB_REF_DIR / "2VFK_raw.pdb", "AMP", "A")
    amp_all = np.array(list(amp_atoms.values()))
    amp_P = amp_atoms["P"]
    amp_OP = np.array([amp_atoms[k] for k in ("O1P", "O2P", "O3P")])

    mli301_atoms = load_ligand_atoms(PDB_REF_DIR / "5JJ2_raw.pdb", "MLI", "A", resseq_filter=301)
    mli301_O = np.array([v for k, v in mli301_atoms.items() if k.startswith("O")])
    mli301_all = np.array(list(mli301_atoms.values()))
    assert len(mli301_O) == 4, f"Expected 4 oxygens in 5JJ2 MLI:A301, got {list(mli301_atoms)}"

    # Load 2VFK and 5JJ2 residue lists + catalytic His indices
    _, res_2vfk = load_std_residues(p_2vfk)
    seq_2vfk = "".join(seq1(r.get_resname()) for r in res_2vfk)
    h1_2vfk = res_2vfk[seq_2vfk.index("HITL")].id[1]
    h2_2vfk = res_2vfk[seq_2vfk.index("HLTF")].id[1]

    _, res_5jj2 = load_std_residues(p_5jj2)
    seq_5jj2 = "".join(seq1(r.get_resname()) for r in res_5jj2)
    h1_5jj2 = res_5jj2[seq_5jj2.index("HITL")].id[1]
    h2_5jj2 = res_5jj2[seq_5jj2.index("HLTF")].id[1]

    # Build list of all 12 structures (7 RVB/G + 5 refs)
    all_entries = [
        (name, ORIG_STRUCT_DIR / f"{name}_ranked_0.pdb", arm, parent)
        for name, parent, arm in RVBG_NODES
    ] + [
        (name, path, arm, None)
        for name, path, arm in CRYSTAL_REFS
    ]

    # 1. Superimpose every structure onto BOTH 2VFK (Rat+AMP) and 5JJ2 (True Human+MLI), AND compute SASA
    sr = ShrakeRupley(probe_radius=1.40, n_points=100)
    data_2vfk = {}
    data_5jj2 = {}
    sasa_by_model = {}
    model_seqs_rvbg = {}

    io = PDBIO()
    for name, pdb_path, arm, parent in all_entries:
        # Compute deterministic Shrake-Rupley SASA on original native coordinates
        st_sasa, res_sasa = load_std_residues(pdb_path)
        sr.compute(st_sasa, level="R")
        sasa_by_model[name] = {r.id[1]: float(r.sasa) for r in res_sasa}
        if any(name == n for n, _, _ in RVBG_NODES):
            model_seqs_rvbg[name] = "".join(seq1(r.get_resname()) for r in res_sasa)

        # Frame A: Superpose onto 2VFK (Rat + AMP)
        stA, rA = load_std_residues(pdb_path)
        if name == "2VFK_Rat_AKAP7_AMP":
            alnA = [(r, r, ":") for r in rA]
            rmsdA = 0.0
        else:
            tA, UA, s1, mid, s2, rmsdA = run_usalign_transform(pdb_path, p_2vfk, SUP_DIR / f"{name}_on_2VFK.mat")
            apply_transform(stA, tA, UA)
            alnA = map_aligned(rA, res_2vfk, s1, mid, s2)
        io.set_structure(stA)
        io.save(str(SUP_DIR / f"{name}_on_2VFK.pdb"))
        data_2vfk[name] = {
            "struct": stA, "residues": rA, "by_num": {r.id[1]: r for r in rA},
            "ref_to_mob": {r2.id[1]: r1 for r1, r2, _ in alnA}, "rmsd": rmsdA,
        }

        # Frame B: Superpose onto 5JJ2 (True Human + MLI)
        stB, rB = load_std_residues(pdb_path)
        if name == "5JJ2_TrueHuman_AKAP7_MLI":
            alnB = [(r, r, ":") for r in rB]
            rmsdB = 0.0
        else:
            tB, UB, s1, mid, s2, rmsdB = run_usalign_transform(pdb_path, p_5jj2, SUP_DIR / f"{name}_on_5JJ2.mat")
            apply_transform(stB, tB, UB)
            alnB = map_aligned(rB, res_5jj2, s1, mid, s2)
        io.set_structure(stB)
        io.save(str(SUP_DIR / f"{name}_on_5JJ2.pdb"))
        data_5jj2[name] = {
            "struct": stB, "residues": rB, "by_num": {r.id[1]: r for r in rB},
            "ref_to_mob": {r2.id[1]: r1 for r1, r2, _ in alnB}, "rmsd": rmsdB,
        }

    col_to_res = build_col_maps(fasta_records, model_seqs_rvbg)

    # 2. Direct Catalytic-Core Kabsch Superposition across all 7 RVB/G nodes (onto AncRVBG & onto RVBactive)
    # Use conserved core columns EXCLUDING the mobile 93-100 trailing loop & termini (cols 6..92, 101..113)
    # so loop displacement at cols 93-98 is measured with zero circular distortion!
    core_cols = list(range(6, 93)) + list(range(101, 114))  # 100 invariant-scaffold columns!
    rvbg_core_on_anc = {}
    rvbg_core_on_act = {}
    rvbg_full_on_anc = {}

    _, ref_anc_res = load_std_residues(ORIG_STRUCT_DIR / "AncRVBG_ranked_0.pdb")
    anc_by_num = {r.id[1]: r for r in ref_anc_res}
    anc_core_pts = np.array([anc_by_num[col_to_res["AncRVBG"][c]]["CA"].get_coord() for c in core_cols], dtype=np.float64)

    _, ref_act_res = load_std_residues(ORIG_STRUCT_DIR / "RVBactive_GU_391303_ranked_0.pdb")
    act_by_num = {r.id[1]: r for r in ref_act_res}
    act_core_pts = np.array([act_by_num[col_to_res["RVBactive_GU_391303"][c]]["CA"].get_coord() for c in core_cols], dtype=np.float64)

    core_kabsch_rmsd = {}
    for m, _, _ in RVBG_NODES:
        mp = ORIG_STRUCT_DIR / f"{m}_ranked_0.pdb"
        st1, r1 = load_std_residues(mp)
        b1 = {r.id[1]: r for r in r1}
        pts1 = np.array([b1[col_to_res[m][c]]["CA"].get_coord() for c in core_cols], dtype=np.float64)
        _, _, r_anc = kabsch_superpose(st1, pts1, anc_core_pts)
        rvbg_core_on_anc[m] = b1
        core_kabsch_rmsd[m] = round(r_anc, 3)

        st2, r2 = load_std_residues(mp)
        b2 = {r.id[1]: r for r in r2}
        pts2 = np.array([b2[col_to_res[m][c]]["CA"].get_coord() for c in core_cols], dtype=np.float64)
        kabsch_superpose(st2, pts2, act_core_pts)
        rvbg_core_on_act[m] = b2

        # Also keep US-align full-domain superposition onto AncRVBG for direct cross-check
        st3, r3 = load_std_residues(mp)
        if m != "AncRVBG":
            t3, U3, _, _, _, _ = run_usalign_transform(mp, ORIG_STRUCT_DIR / "AncRVBG_ranked_0.pdb", SUP_DIR / f"{m}_on_AncRVBG.mat")
            apply_transform(st3, t3, U3)
        rvbg_full_on_anc[m] = {r.id[1]: r for r in r3}

    # 3. Per-residue CA displacement of cols 1..115 across ALL 7 nodes (vs AncRVBG, vs RVBactive, and vs parent!)
    disp_rows = []
    for m, parent, arm in RVBG_NODES:
        for col in range(1, 117):
            rnum = col_to_res[m].get(col)
            if rnum is None:
                continue
            r_anc_num = col_to_res["AncRVBG"].get(col)
            r_act_num = col_to_res["RVBactive_GU_391303"].get(col)
            r_par_num = col_to_res[parent].get(col) if parent else None

            res_cur = rvbg_core_on_anc[m][rnum]
            aa = seq1(res_cur.get_resname())
            plddt = round(float(res_cur["CA"].get_bfactor()), 2)
            sasa_val = round(sasa_by_model[m][rnum], 2)

            d_anc = (
                round(float(np.linalg.norm(res_cur["CA"].get_coord() - rvbg_core_on_anc["AncRVBG"][r_anc_num]["CA"].get_coord())), 3)
                if r_anc_num is not None else np.nan
            )
            d_anc_us = (
                round(float(np.linalg.norm(rvbg_full_on_anc[m][rnum]["CA"].get_coord() - rvbg_full_on_anc["AncRVBG"][r_anc_num]["CA"].get_coord())), 3)
                if r_anc_num is not None else np.nan
            )
            d_act = (
                round(float(np.linalg.norm(rvbg_core_on_act[m][rnum]["CA"].get_coord() - rvbg_core_on_act["RVBactive_GU_391303"][r_act_num]["CA"].get_coord())), 3)
                if r_act_num is not None else np.nan
            )
            d_par = (
                round(float(np.linalg.norm(res_cur["CA"].get_coord() - rvbg_core_on_anc[parent][r_par_num]["CA"].get_coord())), 3)
                if r_par_num is not None else np.nan
            )
            aa_par = seq1(rvbg_core_on_anc[parent][r_par_num].get_resname()) if r_par_num is not None else "-"

            disp_rows.append({
                "node": m, "parent": parent or "ROOT", "arm": arm,
                "aln_col": col, "resnum": rnum, "aa": aa, "parent_aa": aa_par,
                "mutated_on_branch": (parent is not None and aa != aa_par),
                "pLDDT": plddt, "SASA_A2": sasa_val,
                "CA_disp_vs_AncRVBG_coreframe_A": d_anc,
                "CA_disp_vs_AncRVBG_usalign_A": d_anc_us,
                "CA_disp_vs_RVBactive_coreframe_A": d_act,
                "CA_disp_vs_parent_coreframe_A": d_par,
            })
    disp_df = pd.DataFrame(disp_rows)
    disp_df.to_csv(OUT_DIR / "node_per_residue_trajectory.csv", index=False)

    # 4. Polar-only clamp distances across ALL 7 RVB/G nodes (mapped cleanly by aln_col so waterbird col95 gap is exact!)
    def polar_col_dist(m, c1, atoms1, c2, atoms2):
        r1n = col_to_res[m].get(c1)
        r2n = col_to_res[m].get(c2)
        if r1n is None or r2n is None:
            return "-", np.nan
        r1 = data_2vfk[m]["by_num"][r1n]
        r2 = data_2vfk[m]["by_num"][r2n]
        pair_lbl = f"{seq1(r1.get_resname())}{c1}-{seq1(r2.get_resname())}{c2}"
        best = np.inf
        for a1 in atoms1:
            if a1 not in r1:
                continue
            for a2 in atoms2:
                if a2 not in r2:
                    continue
                d = float(np.linalg.norm(r1[a1].get_coord() - r2[a2].get_coord()))
                if d < best:
                    best = d
        return pair_lbl, (round(best, 3) if np.isfinite(best) else np.nan)

    # Hydrophobic packing metric: count of nonpolar C/S heavy-atom contacts (<=4.5A, |i-j|>=2) & residue SASA
    def packing_stats(m, col):
        rnum = col_to_res[m].get(col)
        if rnum is None:
            return "-", np.nan, np.nan
        rb = data_2vfk[m]["by_num"]
        r0 = rb[rnum]
        aa = seq1(r0.get_resname())
        c0 = np.array([a.get_coord() for a in r0.get_atoms() if a.element in ("C", "S") and a.get_name() not in ("C", "CA")], dtype=np.float64)
        if len(c0) == 0:
            return aa, 0, round(sasa_by_model[m][rnum], 2)
        contacts = 0
        for rn2, r2 in rb.items():
            if abs(rn2 - rnum) <= 1:
                continue
            c2 = np.array([a.get_coord() for a in r2.get_atoms() if a.element in ("C", "S")], dtype=np.float64)
            if len(c2) > 0:
                diff = c0[:, None, :] - c2[None, :, :]
                contacts += int(np.sum(np.sqrt(np.sum(diff * diff, axis=-1)) <= 4.5))
        return aa, contacts, round(sasa_by_model[m][rnum], 2)

    # 5. Assemble master Node-by-Node Summary Table across ALL 12 structures
    traj_rows = []
    for name, pdb_path, arm, parent in all_entries:
        dA = data_2vfk[name]
        dB = data_5jj2[name]
        is_rvbg = any(name == n for n, _, _ in RVBG_NODES)

        # Catalytic motifs in 2VFK frame and 5JJ2 frame
        rH1_A = dA["ref_to_mob"][h1_2vfk]
        rH2_A = dA["ref_to_mob"][h2_2vfk]
        rM1_A = dA["by_num"][rH1_A.id[1] + 2]
        rM2_A = dA["by_num"][rH2_A.id[1] + 2]

        rH1_B = dB["ref_to_mob"][h1_5jj2]
        rH2_B = dB["ref_to_mob"][h2_5jj2]
        rM2_B = dB["by_num"][rH2_B.id[1] + 2]

        m1_str = "".join(seq1(dA["by_num"][rH1_A.id[1] + k].get_resname()) for k in range(3))
        m2_str = "".join(seq1(dA["by_num"][rH2_A.id[1] + k].get_resname()) for k in range(3))

        ca_hh = round(float(np.linalg.norm(rH1_A["CA"].get_coord() - rH2_A["CA"].get_coord())), 3)
        ne2_hh = round(float(np.linalg.norm(rH1_A["NE2"].get_coord() - rH2_A["NE2"].get_coord())), 3)

        h1_chi1, h1_chi2 = get_sidechain_dihedrals(rH1_A)
        h2_chi1, h2_chi2 = get_sidechain_dihedrals(rH2_A)
        m2_chi1, m2_chi2 = get_sidechain_dihedrals(rM2_A)

        def polar_atoms_of(res):
            return [res[a].get_coord() for a in ("OG", "OG1", "OD1", "ND2") if a in res]

        p_m2_A = polar_atoms_of(rM2_A)
        m2_to_ampOP = round(float(min(np.min(np.linalg.norm(amp_OP - pt, axis=1)) for pt in p_m2_A)), 3) if p_m2_A else np.nan
        m2_to_ampP = round(float(min(np.linalg.norm(amp_P - pt) for pt in p_m2_A)), 3) if p_m2_A else np.nan

        p_m2_B = polar_atoms_of(rM2_B)
        m2_to_mliO = round(float(min(np.min(np.linalg.norm(mli301_O - pt, axis=1)) for pt in p_m2_B)), 3) if p_m2_B else np.nan

        # Cleft electrostatics & SASA (residues <= 8A of AMP in 2VFK frame)
        amp8_res = [r for r in dA["residues"] if min_dist(heavy_coords(r), amp_all) <= 8.0]
        amp10_res = [r for r in dA["residues"] if min_dist(heavy_coords(r), amp_all) <= 10.0]
        cleft8_sasa = round(sum(sasa_by_model[name][r.id[1]] for r in amp8_res), 2)
        cleft8_netQ = int(sum(CHARGE_PH74.get(seq1(r.get_resname()), 0.0) for r in amp8_res))
        cleft10_netQ = int(sum(CHARGE_PH74.get(seq1(r.get_resname()), 0.0) for r in amp10_res))
        cat_his_sasa = round(sasa_by_model[name][rH1_A.id[1]] + sasa_by_model[name][rH2_A.id[1]], 2)
        m2_sasa = round(sasa_by_model[name][rM2_A.id[1]], 2)

        row = {
            "node": name,
            "parent": parent or "REF",
            "arm": arm,
            "motif1": m1_str,
            "motif2": m2_str,
            "H1_H2_CA_A": ca_hh,
            "H1_H2_NE2_A": ne2_hh,
            "H1_chi1_deg": h1_chi1,
            "H2_chi1_deg": h2_chi1,
            "M2_pos90_aa": seq1(rM2_A.get_resname()),
            "M2_pos90_chi1_deg": m2_chi1,
            "M2_pos90_chi2_deg": m2_chi2,
            "M2_pos90_rotamer": rotamer_bin(m2_chi1),
            "M2_to_2VFK_AMP_OP_A": m2_to_ampOP,
            "M2_to_2VFK_AMP_P_A": m2_to_ampP,
            "M2_to_5JJ2_MLI_O_A": m2_to_mliO,
            "cleft8_n_res": len(amp8_res),
            "cleft8_netQ": cleft8_netQ,
            "cleft10_netQ": cleft10_netQ,
            "cleft8_SASA_A2": cleft8_sasa,
            "cat_His_SASA_A2": cat_his_sasa,
            "M2_pos90_SASA_A2": m2_sasa,
        }

        if is_rvbg:
            # Polar clamps (strictly N/O polar atoms only!)
            p3, d3 = polar_col_dist(name, 3, ["OD1", "OD2", "OH", "NE", "NH1", "NH2"], 115, ["NH1", "NH2", "NE"])
            p105, d105 = polar_col_dist(name, 105, ["NH1", "NH2", "NE", "OE1", "OE2"], 35, ["OD1", "OD2", "ND2", "OE1", "OE2"])
            p14, d14 = polar_col_dist(name, 14, ["NZ", "NH1", "NH2", "NE", "ND2", "OD1"], 93, ["OD1", "OD2", "OE1", "OE2", "OG1"])
            p15, d15 = polar_col_dist(name, 15, ["ND2", "OD1", "OG"], 96, ["O", "OD1", "OD2", "ND2"])
            p54_O, d54_O = polar_col_dist(name, 54, ["O"], 90, ["OG1", "OG", "OD1", "ND2"])
            p54_sc, d54_sc = polar_col_dist(name, 54, ["NZ", "ND2", "OD1"], 90, ["OG1", "OG", "OD1", "ND2"])
            p23, d23 = polar_col_dist(name, 23, ["N"], 78, ["O"])

            # 93-98 loop displacement summaries (vs AncRVBG, vs RVBactive, and vs parent!)
            sub_node = disp_df[disp_df["node"] == name]
            loop93_98 = sub_node[sub_node["aln_col"].between(93, 98)]
            sub_p94 = sub_node[sub_node["aln_col"] == 94]
            sub_p95 = sub_node[sub_node["aln_col"] == 95]

            # pLDDT summaries (global, catalytic motifs, 93-98 loop, pos 90)
            p_global = round(float(sub_node["pLDDT"].mean()), 2)
            p_loop93_98 = round(float(loop93_98["pLDDT"].mean()), 2)
            p_loop93_98_min = round(float(loop93_98["pLDDT"].min()), 2)
            p_pos90 = float(sub_node[sub_node["aln_col"] == 90]["pLDDT"].iloc[0])
            p_pos54 = float(sub_node[sub_node["aln_col"] == 54]["pLDDT"].iloc[0])

            # Hydrophobic packing at cols 35, 53, 56, 78
            aa35, pk35, sa35 = packing_stats(name, 35)
            aa53, pk53, sa53 = packing_stats(name, 53)
            aa56, pk56, sa56 = packing_stats(name, 56)
            aa78, pk78, sa78 = packing_stats(name, 78)

            row.update({
                "core_Kabsch_RMSD_vs_AncRVBG_A": core_kabsch_rmsd[name],
                "loop93_98_mean_disp_vs_AncRVBG_A": round(float(loop93_98["CA_disp_vs_AncRVBG_coreframe_A"].mean()), 3),
                "loop93_98_max_disp_vs_AncRVBG_A": round(float(loop93_98["CA_disp_vs_AncRVBG_coreframe_A"].max()), 3),
                "col94_disp_vs_AncRVBG_A": float(sub_p94["CA_disp_vs_AncRVBG_coreframe_A"].iloc[0]),
                "col95_disp_vs_AncRVBG_A": float(sub_p95["CA_disp_vs_AncRVBG_coreframe_A"].iloc[0]) if len(sub_p95) else np.nan,
                "loop93_98_mean_disp_vs_RVBact_A": round(float(loop93_98["CA_disp_vs_RVBactive_coreframe_A"].mean()), 3),
                "col94_disp_vs_RVBact_A": float(sub_p94["CA_disp_vs_RVBactive_coreframe_A"].iloc[0]),
                "loop93_98_mean_disp_vs_parent_A": round(float(loop93_98["CA_disp_vs_parent_coreframe_A"].mean()), 3) if parent else 0.0,
                "loop93_98_max_disp_vs_parent_A": round(float(loop93_98["CA_disp_vs_parent_coreframe_A"].max()), 3) if parent else 0.0,
                "col94_disp_vs_parent_A": float(sub_p94["CA_disp_vs_parent_coreframe_A"].iloc[0]) if parent else 0.0,
                "lock_pos3_115_pair": p3, "lock_pos3_115_A": d3,
                "lock_pos105_35_pair": p105, "lock_pos105_35_A": d105,
                "lock_pos14_93_pair": p14, "lock_pos14_93_A": d14,
                "lock_pos15_96_pair": p15, "lock_pos15_96_A": d15,
                "trap_pos54O_pos90_pair": p54_O, "trap_pos54O_pos90_A": d54_O,
                "pos54sc_pos90_A": d54_sc,
                "loop_pos23_78_pair": p23, "loop_pos23_78_A": d23,
                "mean_pLDDT_global": p_global,
                "mean_pLDDT_loop93_98": p_loop93_98,
                "min_pLDDT_loop93_98": p_loop93_98_min,
                "pLDDT_pos90": p_pos90,
                "pLDDT_pos54": p_pos54,
                "pack_col35": f"{aa35}:{pk35}({sa35})",
                "pack_col53": f"{aa53}:{pk53}({sa53})",
                "pack_col56": f"{aa56}:{pk56}({sa56})",
                "pack_col78": f"{aa78}:{pk78}({sa78})",
                "pack_col53_contacts": pk53, "pack_col56_contacts": pk56,
                "pack_col78_contacts": pk78, "pack_col35_contacts": pk35,
            })

        traj_rows.append(row)

    traj_df = pd.DataFrame(traj_rows)
    traj_df.to_csv(OUT_DIR / "node_trajectory_metrics.csv", index=False)

    # 6. Focused pLDDT matrix at key forensic positions across all 7 nodes
    key_cols = [3, 14, 15, 16, 18, 23, 35, 50, 51, 53, 54, 56, 78, 81, 82, 83, 88, 90, 93, 94, 95, 96, 97, 98, 105, 109, 115]
    piv = disp_df[disp_df["aln_col"].isin(key_cols)].pivot(index="aln_col", columns="node", values="pLDDT")
    piv = piv[[n for n, _, _ in RVBG_NODES]]
    piv.to_csv(OUT_DIR / "node_key_sites_plddt.csv")

    # Print crisp verification tables
    pd.set_option("display.width", 300)
    pd.set_option("display.max_columns", 40)
    print("\n=== NODE-BY-NODE CATALYTIC & POS-90 ROTAMER TRAJECTORY ===")
    c1 = ["node", "arm", "motif2", "H1_H2_CA_A", "H1_H2_NE2_A", "M2_pos90_chi1_deg", "M2_pos90_rotamer",
          "M2_to_2VFK_AMP_OP_A", "M2_to_5JJ2_MLI_O_A", "trap_pos54O_pos90_A", "cleft8_netQ", "cleft8_SASA_A2"]
    print(traj_df[c1].to_string(index=False))

    print("\n=== BRANCH-BY-BRANCH 93-98 LOOP REMODELING & POLAR CLAMPS (ALL 7 RVB/G NODES) ===")
    rv_only = traj_df[traj_df["arm"].isin(["root", "RVB_arm", "RVG_stem", "RVG_waterbird_arm", "RVG_chicken_arm"])]
    c2 = ["node", "parent", "loop93_98_mean_disp_vs_AncRVBG_A", "col94_disp_vs_AncRVBG_A", "col94_disp_vs_RVBact_A",
          "loop93_98_mean_disp_vs_parent_A", "col94_disp_vs_parent_A",
          "lock_pos3_115_pair", "lock_pos3_115_A", "lock_pos105_35_pair", "lock_pos105_35_A",
          "lock_pos14_93_pair", "lock_pos14_93_A", "mean_pLDDT_global", "mean_pLDDT_loop93_98", "pLDDT_pos90"]
    print(rv_only[c2].to_string(index=False))

    print("\n=== HYDROPHOBIC PACKING AT COLS 35, 53, 56, 78 (aa:contacts(SASA)) ===")
    print(rv_only[["node", "pack_col35", "pack_col53", "pack_col56", "pack_col78"]].to_string(index=False))


if __name__ == "__main__":
    main()
