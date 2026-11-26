#!/usr/bin/env python3
"""
Workstream 3c Phase 3 Mini-Batch Analysis:
Comprehensive 35-model (7 jobs x 5 diffusion models) AlphaFold 3 structural &
5'-AMP co-folding evaluation covering:
  1. PX207553.1 Sobecovirus ORF3a (FL_AMP, core79_232_AMP, FL_apo) — 2026 shrew
     Betacoronavirus 2H-PDE fold, active-site tetrad, AMP docking & full 3D neighborhood.
  2. AncRVA_viralOnly_AMP & AncToV_viralOnly_AMP — completing unified 5/5 clade
     outgroup-free viral-only AF3 symmetry (with Embeco, Merbeco, RVBG).
  3. ShrewOrf4_KY370053 (FL_apo, core160_apo vs FL_AMP & deposited AF2 res 1-125) —
     proving AF3 singleton collapse persists apo & trimmed, contrasting with PX207553.

Canonical 2H-phosphoesterase nomenclature (#99), Option A locked (#103), zero random calls.
"""

from __future__ import annotations

import itertools
import json
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_AF3_DIR = REPO_ROOT / "results" / "ws3c_af3_validation" / "phase3_af3_raw"
P2_WS3C_DIR = REPO_ROOT / "results" / "ws3c_af3_validation"
REF_DIR = REPO_ROOT / "results" / "ws3_structures" / "pdb_refs"
ORIG_STRUCT = REPO_ROOT / "original_data" / "structural_models"
OUT_DIR = P2_WS3C_DIR / "phase3_controls"
PDB_A_DIR = OUT_DIR / "pdb_chainA"
PDB_P70_DIR = OUT_DIR / "pdb_chainA_plddt70"
PDB_A_DIR.mkdir(parents=True, exist_ok=True)
PDB_P70_DIR.mkdir(parents=True, exist_ok=True)

ADE_ATOMS = ("N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4")
RIB_ATOMS = ("O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'")
AMP_FIXED = ("P",) + RIB_ATOMS + ADE_ATOMS
AMP_PHOS_O = ("O1P", "O2P", "O3P")
A2P_PHOS5_O = ("OP1", "OP2", "OP3")

POLAR_SC_ATOMS = {
    "T": ("OG1",),
    "S": ("OG",),
    "N": ("OD1", "ND2"),
    "Q": ("OE1", "NE2"),
    "R": ("NH1", "NH2", "NE"),
    "H": ("ND1", "NE2"),
    "K": ("NZ",),
    "D": ("OD1", "OD2"),
    "E": ("OE1", "OE2"),
    "Y": ("OH",),
}

JOB_SPECS = [
    ("ShrewOrf4_KY370053_FL_apo", "shreworf4_ky370053_fl_apo", "Shrew_Soracovirus", False, [40, 41, 42, 121, 122, 123]),
    ("ShrewOrf4_KY370053_core160_apo", "shreworf4_ky370053_core160_apo", "Shrew_Soracovirus", False, [40, 41, 42, 121, 122, 123]),
    ("AncRVA_viralOnly_AMP", "ancrva_viralonly_amp", "ViralOnly_ASR", True, [25, 26, 27, 104, 105, 106]),
    ("AncToV_viralOnly_AMP", "anctov_viralonly_amp", "ViralOnly_ASR", True, [41, 42, 43, 117, 118, 119]),
    ("PX207553_Sobecovirus_ORF3a_FL_AMP", "px207553_sobecovirus_orf3a_fl_amp", "Sobecovirus_2026", True, [115, 116, 117, 193, 194, 195]),
    ("PX207553_Sobecovirus_ORF3a_core79_232_AMP", "px207553_sobecovirus_orf3a_core79_232_amp", "Sobecovirus_2026", True, [37, 38, 39, 115, 116, 117]),
    ("PX207553_Sobecovirus_ORF3a_FL_apo", "px207553_sobecovirus_orf3a_fl_apo", "Sobecovirus_2026", False, [115, 116, 117, 193, 194, 195]),
]


def kabsch_transform(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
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


def run_usalign(mob_pdb: Path, ref_pdb: Path, mat_path: Path | None = None) -> dict:
    cmd = ["USalign", "-mol", "prot", str(mob_pdb), str(ref_pdb)]
    if mat_path is not None:
        cmd += ["-m", str(mat_path)]
    out = subprocess.check_output(cmd, text=True)
    l1 = int(re.search(r"Length of Structure_1:\s*(\d+)", out).group(1))
    l2 = int(re.search(r"Length of Structure_2:\s*(\d+)", out).group(1))
    l_ali = int(re.search(r"Aligned length=\s*(\d+)", out).group(1))
    rmsd = float(re.search(r"RMSD=\s*([0-9.]+)", out).group(1))
    seq_id = float(re.search(r"Seq_ID=n_identical/n_aligned=\s*([0-9.]+)", out).group(1))
    tms = [float(x) for x in re.findall(r"TM-score=\s*([0-9.]+)", out)]
    res = {
        "len_query": l1,
        "len_target": l2,
        "L_ali": l_ali,
        "RMSD": round(rmsd, 3),
        "seq_id_struct": round(seq_id, 4),
        "TM_norm_query": round(tms[0], 4),
        "TM_norm_target": round(tms[1], 4),
    }
    if mat_path is not None:
        t = np.zeros(3, dtype=np.float64)
        U = np.zeros((3, 3), dtype=np.float64)
        for line in mat_path.read_text().splitlines():
            ps = line.strip().split()
            if len(ps) == 5 and ps[0] in ("0", "1", "2"):
                ri = int(ps[0])
                t[ri] = float(ps[1])
                U[ri] = [float(ps[2]), float(ps[3]), float(ps[4])]
        res["U"] = U
        res["t"] = t
    return res


def sym_amp_rmsd(amp_mob: dict[str, np.ndarray], ref_atoms: dict[str, np.ndarray], ref_phos_o: tuple[str, ...]) -> dict:
    fixed_sq = sum(float(np.sum((amp_mob[a] - ref_atoms[a]) ** 2)) for a in AMP_FIXED)
    best_phos_sq = min(
        sum(float(np.sum((amp_mob[a] - ref_atoms[b]) ** 2)) for a, b in zip(AMP_PHOS_O, perm))
        for perm in itertools.permutations(ref_phos_o)
    )
    full_rmsd = float(np.sqrt((fixed_sq + best_phos_sq) / 23.0))
    d_p = float(np.linalg.norm(amp_mob["P"] - ref_atoms["P"]))
    rib_m = np.mean([amp_mob[a] for a in RIB_ATOMS], axis=0)
    rib_r = np.mean([ref_atoms[a] for a in RIB_ATOMS], axis=0)
    ade_m = np.mean([amp_mob[a] for a in ADE_ATOMS], axis=0)
    ade_r = np.mean([ref_atoms[a] for a in ADE_ATOMS], axis=0)
    return {
        "symRMSD_A": round(full_rmsd, 3),
        "P_disp_A": round(d_p, 3),
        "rib_disp_A": round(float(np.linalg.norm(rib_m - rib_r)), 3),
        "ade_disp_A": round(float(np.linalg.norm(ade_m - ade_r)), 3),
    }


def min_polar_dist(r1, r2) -> float:
    aa1, aa2 = seq1(r1.get_resname()), seq1(r2.get_resname())
    c1 = [r1[a].get_coord().astype(np.float64) for a in POLAR_SC_ATOMS.get(aa1, ()) if a in r1]
    c2 = [r2[a].get_coord().astype(np.float64) for a in POLAR_SC_ATOMS.get(aa2, ()) if a in r2]
    if not c1 or not c2:
        return float("nan")
    a1, a2 = np.array(c1), np.array(c2)
    return float(np.min(np.linalg.norm(a1[:, None, :] - a2[None, :, :], axis=-1)))


def min_res_polar_to_atoms(res, coords: list[np.ndarray]) -> float:
    aa = seq1(res.get_resname())
    c1 = [res[a].get_coord().astype(np.float64) for a in POLAR_SC_ATOMS.get(aa, ()) if a in res]
    if not c1 or not coords:
        return float("nan")
    a1, a2 = np.array(c1), np.array(coords)
    return float(np.min(np.linalg.norm(a1[:, None, :] - a2[None, :, :], axis=-1)))


def extract_15atom_bb(chain, resnums5: list[int]) -> np.ndarray:
    return np.array([chain[rn][an].get_coord().astype(np.float64) for rn in resnums5 for an in ("N", "CA", "C")], dtype=np.float64)


def export_chainA_pdbs(struct, out_full: Path, out_p70: Path) -> int:
    class ChainAAll(Select):
        def accept_chain(self, chain):
            return chain.id == "A"

        def accept_residue(self, res):
            return res.id[0] == " "

    io = PDBIO()
    io.set_structure(struct)
    io.save(str(out_full), ChainAAll())

    kept = [r.id[1] for r in struct[0]["A"] if r.id[0] == " " and "CA" in r and r["CA"].get_bfactor() >= 70.0]
    if len(kept) >= 20:
        kept_set = set(kept)

        class ChainAP70(Select):
            def accept_chain(self, chain):
                return chain.id == "A"

            def accept_residue(self, res):
                return res.id[0] == " " and res.id[1] in kept_set

        io.save(str(out_p70), ChainAP70())
    return len(kept)


def export_shrew_af2_core125() -> Path:
    p = PDBParser(QUIET=True)
    s = p.get_structure("ShrewAF2", ORIG_STRUCT / "ShrewOrf4_ranked_0.pdb")
    out_p = PDB_A_DIR / "ShrewOrf4_AF2_res1_125.pdb"

    class Res1To125(Select):
        def accept_residue(self, res):
            return res.id[0] == " " and 1 <= res.id[1] <= 125

    io = PDBIO()
    io.set_structure(s)
    io.save(str(out_p), Res1To125())
    return out_p


def main() -> None:
    mp = MMCIFParser(QUIET=True)
    pp = PDBParser(QUIET=True)

    # Load experimental crystal anchors
    s4ye2 = pp.get_structure("4YE2", REF_DIR / "4YE2_RVA_VP3_25A.pdb")[0]["A"]
    a2p_atoms = {a.name: a.get_coord().astype(np.float64) for a in s4ye2[("H_A2P", 901, " ")] if a.element != "H"}
    bb15_4ye2 = extract_15atom_bb(s4ye2, [718, 719, 720, 797, 798])

    s2vfk = pp.get_structure("2VFK", REF_DIR / "2VFK_raw.pdb")[0]["A"]
    amp2vfk_atoms = {a.name: a.get_coord().astype(np.float64) for a in s2vfk[("H_AMP", 1293, " ")] if a.element != "H"}
    bb15_2vfk = extract_15atom_bb(s2vfk, [132, 133, 134, 224, 225])

    p4ye2_a = REF_DIR / "4YE2_RVA_VP3_chainA.pdb"
    p2vfk = REF_DIR / "2VFK_HsAKAP7_AMP.pdb"
    p5jj2 = REF_DIR / "5JJ2_TrueHuman_AKAP7_MLI.pdb"
    p4rpt = REF_DIR / "4RPT_RVA_VP3.pdb"
    p4z5v = REF_DIR / "4Z5V_MHV_NS2.pdb"
    shrew_af2_core125 = export_shrew_af2_core125()

    all_rows = []
    ens_rows = []
    plddt_profile_rows = []

    with tempfile.TemporaryDirectory() as td:
        mat_p = Path(td) / "mat.txt"

        for jname, folder, group, has_amp, m6 in JOB_SPECS:
            fdir = RAW_AF3_DIR / folder
            req = json.loads((fdir / f"fold_{folder}_job_request.json").read_text())[0]
            seed = req["modelSeeds"][0] if req.get("modelSeeds") else None
            per_mod = []

            cleft_set = set(range(m6[0] - 5, m6[2] + 6)) | set(range(m6[3] - 5, m6[5] + 6))

            for mi in range(5):
                cif_p = fdir / f"fold_{folder}_model_{mi}.cif"
                sum_p = fdir / f"fold_{folder}_summary_confidences_{mi}.json"
                full_p = fdir / f"fold_{folder}_full_data_{mi}.json"
                sc = mp.get_structure(jname, cif_p)
                sum_j = json.loads(sum_p.read_text())
                full_j = json.loads(full_p.read_text())

                out_full_pdb = PDB_A_DIR / f"{jname}_m{mi}.pdb"
                out_p70_pdb = PDB_P70_DIR / f"{jname}_m{mi}_p70.pdb"
                n_ge70 = export_chainA_pdbs(sc, out_full_pdb, out_p70_pdb)

                chA = sc[0]["A"]
                std_res = [r for r in chA if r.id[0] == " "]
                prot_len = len(std_res)
                ca_plddts = np.array([r["CA"].get_bfactor() for r in std_res], dtype=np.float64)
                cleft_plddts = np.array([r["CA"].get_bfactor() for r in std_res if r.id[1] in cleft_set], dtype=np.float64)

                # Save per-residue pLDDT for m0 of PX207553 & ShrewOrf4
                if mi == 0 and (jname.startswith("PX207553_") or jname.startswith("ShrewOrf4_")):
                    for r in std_res:
                        plddt_profile_rows.append(
                            {
                                "model": jname,
                                "resnum": int(r.id[1]),
                                "aa": seq1(r.resname),
                                "pLDDT": round(float(r["CA"].get_bfactor()), 2),
                            }
                        )

                # Domain-specific pLDDT for 250-aa PX207553 FL
                nterm_plddt = core_plddt = cterm_plddt = None
                if jname.startswith("PX207553_Sobecovirus_ORF3a_FL_"):
                    nterm_plddt = round(float(np.mean([r["CA"].get_bfactor() for r in std_res if 1 <= r.id[1] <= 78])), 2)
                    core_plddt = round(float(np.mean([r["CA"].get_bfactor() for r in std_res if 79 <= r.id[1] <= 232])), 2)
                    cterm_plddt = round(float(np.mean([r["CA"].get_bfactor() for r in std_res if 233 <= r.id[1] <= 250])), 2)

                # Ligand pLDDT & PAE
                amp_plddt = amp_P_plddt = pae_cleft_amp = None
                if has_amp:
                    amp_res = [r for r in sc[0]["B"]][0]
                    amp_plddt = round(float(np.mean([a.get_bfactor() for a in amp_res if a.element != "H"])), 2)
                    amp_P_plddt = round(float(amp_res["P"].get_bfactor()), 2)
                    pae_mat = np.array(full_j["pae"], dtype=np.float64)
                    tok_chains = full_j["token_chain_ids"]
                    tok_res = full_j["token_res_ids"]
                    cleft_toks = [idx for idx, (tc, tr) in enumerate(zip(tok_chains, tok_res)) if tc == "A" and tr in cleft_set]
                    amp_toks = [idx for idx, tc in enumerate(tok_chains) if tc == "B"]
                    sub_pae = pae_mat[np.ix_(cleft_toks, amp_toks)]
                    pae_cleft_amp = round(float(np.mean(sub_pae)), 2)

                # Active-site tetrad geometry
                h1, x1, t1, h2, x2, t2 = [chA[rn] for rn in m6]
                m1_str = "".join(seq1(r.resname) for r in (h1, x1, t1))
                m2_str = "".join(seq1(r.resname) for r in (h2, x2, t2))
                h1_h2_ca = round(float(np.linalg.norm(h1["CA"].coord - h2["CA"].coord)), 3)
                h1_h2_ne2 = round(float(np.linalg.norm(h1["NE2"].coord - h2["NE2"].coord)), 3)
                im_spacing = round(min_polar_dist(t1, t2), 3)
                cb1_cb2 = round(float(np.linalg.norm(t1["CB"].coord - t2["CB"].coord)), 3)

                # Structural alignments vs 4YE2, 5JJ2, 2VFK (full and pLDDT>=70 where available)
                us_4ye2_full = run_usalign(out_full_pdb, p4ye2_a, mat_p)
                us_2vfk_full = run_usalign(out_full_pdb, p2vfk, mat_p)
                us_5jj2_full = run_usalign(out_full_pdb, p5jj2)

                use_p70 = out_p70_pdb.exists() and n_ge70 >= 20
                us_4ye2_p70 = run_usalign(out_p70_pdb, p4ye2_a, mat_p) if use_p70 else None
                us_5jj2_p70 = run_usalign(out_p70_pdb, p5jj2) if use_p70 else None
                us_2vfk_p70 = run_usalign(out_p70_pdb, p2vfk) if use_p70 else None

                # Ligand contacts & overlays vs 4YE2 A2P and 2VFK AMP
                d_h1_o = d_t1_o = d_h2_o = d_t2_o = None
                ov4_glob = ov4_loc = ov2_glob = ov2_loc = {}
                if has_amp:
                    amp_res = [r for r in sc[0]["B"]][0]
                    phos_o = [amp_res[a].get_coord().astype(np.float64) for a in AMP_PHOS_O]
                    d_h1_o = round(min(float(np.linalg.norm(h1["NE2"].coord - o)) for o in phos_o), 3)
                    d_t1_o = round(min_res_polar_to_atoms(t1, phos_o), 3)
                    d_h2_o = round(min(float(np.linalg.norm(h2["NE2"].coord - o)) for o in phos_o), 3)
                    d_t2_o = round(min_res_polar_to_atoms(t2, phos_o), 3)

                    # Transform AMP via global USalign (p70 if available, else full) & loc15 Kabsch
                    u4_use = us_4ye2_p70 if us_4ye2_p70 is not None else us_4ye2_full
                    amp_4g = {a.name: (u4_use["U"] @ a.get_coord().astype(np.float64) + u4_use["t"]) for a in amp_res if a.element != "H"}
                    ov4_glob = sym_amp_rmsd(amp_4g, a2p_atoms, A2P_PHOS5_O)

                    bb15_mob = extract_15atom_bb(chA, m6[:5])
                    R4, t4, _ = kabsch_transform(bb15_mob, bb15_4ye2)
                    amp_4l = {a.name: (R4 @ a.get_coord().astype(np.float64) + t4) for a in amp_res if a.element != "H"}
                    ov4_loc = sym_amp_rmsd(amp_4l, a2p_atoms, A2P_PHOS5_O)

                    amp_2g = {a.name: (us_2vfk_full["U"] @ a.get_coord().astype(np.float64) + us_2vfk_full["t"]) for a in amp_res if a.element != "H"}
                    ov2_glob = sym_amp_rmsd(amp_2g, amp2vfk_atoms, AMP_PHOS_O)

                    R2, t2k, _ = kabsch_transform(bb15_mob, bb15_2vfk)
                    amp_2l = {a.name: (R2 @ a.get_coord().astype(np.float64) + t2k) for a in amp_res if a.element != "H"}
                    ov2_loc = sym_amp_rmsd(amp_2l, amp2vfk_atoms, AMP_PHOS_O)

                mrow = {
                    "job_name": jname,
                    "folder": folder,
                    "group": group,
                    "model_idx": mi,
                    "seed": seed,
                    "has_amp": has_amp,
                    "protein_len": prot_len,
                    "n_res_plddt_ge70": n_ge70,
                    "ranking_score": round(float(sum_j["ranking_score"]), 3),
                    "ptm": round(float(sum_j["ptm"]), 3),
                    "iptm": round(float(sum_j["iptm"]), 3) if has_amp and sum_j.get("iptm") is not None else None,
                    "fraction_disordered": round(float(sum_j["fraction_disordered"]), 3),
                    "has_clash": float(sum_j["has_clash"]),
                    "prot_ca_plddt_mean": round(float(np.mean(ca_plddts)), 2),
                    "prot_ca_frac_ge70_pct": round(100.0 * float(np.mean(ca_plddts >= 70.0)), 1),
                    "prot_ca_frac_ge90_pct": round(100.0 * float(np.mean(ca_plddts >= 90.0)), 1),
                    "cleft_ca_plddt_mean": round(float(np.mean(cleft_plddts)), 2),
                    "nterm_1_78_plddt": nterm_plddt,
                    "core_79_232_plddt": core_plddt,
                    "cterm_233_250_plddt": cterm_plddt,
                    "amp_plddt_mean": amp_plddt,
                    "amp_P_plddt": amp_P_plddt,
                    "pae_cleft_to_amp_mean": pae_cleft_amp,
                    "motif1": m1_str,
                    "motif2": m2_str,
                    "H1_H2_CA_A": h1_h2_ca,
                    "H1_H2_NE2_A": h1_h2_ne2,
                    "inter_motif_hydroxyl_spacing_A": im_spacing,
                    "CB1_CB2_A": cb1_cb2,
                    "H1_NE2_to_AMP_OP_A": d_h1_o,
                    "T1_OG_to_AMP_OP_A": d_t1_o,
                    "H2_NE2_to_AMP_OP_A": d_h2_o,
                    "pos2_polar_to_AMP_OP_A": d_t2_o,
                    "RMSD_4YE2_full_A": us_4ye2_full["RMSD"],
                    "TMq_4YE2_full": us_4ye2_full["TM_norm_query"],
                    "TMt_4YE2_full": us_4ye2_full["TM_norm_target"],
                    "L_ali_4YE2_full": us_4ye2_full["L_ali"],
                    "RMSD_4YE2_p70_A": us_4ye2_p70["RMSD"] if us_4ye2_p70 else None,
                    "TMq_4YE2_p70": us_4ye2_p70["TM_norm_query"] if us_4ye2_p70 else None,
                    "TMt_4YE2_p70": us_4ye2_p70["TM_norm_target"] if us_4ye2_p70 else None,
                    "RMSD_5JJ2_full_A": us_5jj2_full["RMSD"],
                    "TMq_5JJ2_full": us_5jj2_full["TM_norm_query"],
                    "TMt_5JJ2_full": us_5jj2_full["TM_norm_target"],
                    "RMSD_5JJ2_p70_A": us_5jj2_p70["RMSD"] if us_5jj2_p70 else None,
                    "TMq_5JJ2_p70": us_5jj2_p70["TM_norm_query"] if us_5jj2_p70 else None,
                    "TMt_5JJ2_p70": us_5jj2_p70["TM_norm_target"] if us_5jj2_p70 else None,
                    "RMSD_2VFK_full_A": us_2vfk_full["RMSD"],
                    "TMq_2VFK_full": us_2vfk_full["TM_norm_query"],
                    "TMt_2VFK_full": us_2vfk_full["TM_norm_target"],
                    "RMSD_2VFK_p70_A": us_2vfk_p70["RMSD"] if us_2vfk_p70 else None,
                    "TMq_2VFK_p70": us_2vfk_p70["TM_norm_query"] if us_2vfk_p70 else None,
                    "TMt_2VFK_p70": us_2vfk_p70["TM_norm_target"] if us_2vfk_p70 else None,
                    "AMP_P_to_4YE2_5P_glob_A": ov4_glob.get("P_disp_A"),
                    "AMP_ade_to_4YE2_ade_glob_A": ov4_glob.get("ade_disp_A"),
                    "AMP_symRMSD_4YE2_glob_A": ov4_glob.get("symRMSD_A"),
                    "AMP_P_to_4YE2_5P_loc15_A": ov4_loc.get("P_disp_A"),
                    "AMP_ade_to_4YE2_ade_loc15_A": ov4_loc.get("ade_disp_A"),
                    "AMP_symRMSD_4YE2_loc15_A": ov4_loc.get("symRMSD_A"),
                    "AMP_P_to_2VFK_P_glob_A": ov2_glob.get("P_disp_A"),
                    "AMP_P_to_2VFK_P_loc15_A": ov2_loc.get("P_disp_A"),
                    "AMP_symRMSD_2VFK_loc15_A": ov2_loc.get("symRMSD_A"),
                }
                per_mod.append(mrow)
                all_rows.append(mrow)

            pdf = pd.DataFrame(per_mod)
            m0 = per_mod[0]

            def ms(col):
                if col not in pdf or not pdf[col].notna().any():
                    return None, None
                return round(float(pdf[col].mean()), 3), (round(float(pdf[col].std(ddof=1)), 3) if pdf[col].notna().sum() > 1 else 0.0)

            erow = {
                "job_name": jname,
                "folder": folder,
                "group": group,
                "seed": seed,
                "has_amp": has_amp,
                "protein_len": m0["protein_len"],
                "motif1": m0["motif1"],
                "motif2": m0["motif2"],
                "m0_ranking_score": m0["ranking_score"],
                "m0_ptm": m0["ptm"],
                "m0_iptm": m0["iptm"],
                "m0_prot_plddt": m0["prot_ca_plddt_mean"],
                "m0_frac_ge70_pct": m0["prot_ca_frac_ge70_pct"],
                "m0_cleft_plddt": m0["cleft_ca_plddt_mean"],
                "m0_amp_plddt": m0["amp_plddt_mean"],
                "m0_pae_cleft_amp": m0["pae_cleft_to_amp_mean"],
                "m0_nterm_1_78_plddt": m0["nterm_1_78_plddt"],
                "m0_core_79_232_plddt": m0["core_79_232_plddt"],
                "m0_cterm_233_250_plddt": m0["cterm_233_250_plddt"],
            }
            for col in [
                "ranking_score", "ptm", "iptm", "prot_ca_plddt_mean", "prot_ca_frac_ge70_pct",
                "cleft_ca_plddt_mean", "amp_plddt_mean", "pae_cleft_to_amp_mean",
                "inter_motif_hydroxyl_spacing_A", "CB1_CB2_A", "H1_H2_NE2_A",
                "H1_NE2_to_AMP_OP_A", "T1_OG_to_AMP_OP_A", "H2_NE2_to_AMP_OP_A", "pos2_polar_to_AMP_OP_A",
                "RMSD_4YE2_full_A", "TMq_4YE2_full", "TMt_4YE2_full",
                "RMSD_4YE2_p70_A", "TMq_4YE2_p70", "TMt_4YE2_p70",
                "RMSD_5JJ2_full_A", "TMq_5JJ2_full", "TMt_5JJ2_full",
                "RMSD_5JJ2_p70_A", "TMq_5JJ2_p70", "TMt_5JJ2_p70",
                "RMSD_2VFK_full_A", "TMq_2VFK_full", "TMt_2VFK_full",
                "RMSD_2VFK_p70_A", "TMq_2VFK_p70", "TMt_2VFK_p70",
                "AMP_P_to_4YE2_5P_glob_A", "AMP_P_to_4YE2_5P_loc15_A", "AMP_ade_to_4YE2_ade_glob_A", "AMP_symRMSD_4YE2_glob_A",
                "AMP_P_to_2VFK_P_glob_A", "AMP_P_to_2VFK_P_loc15_A",
            ]:
                mn, sd = ms(col)
                erow[f"mean_{col}"] = mn
                erow[f"sd_{col}"] = sd
            ens_rows.append(erow)

    # Also add deposited AF2 ShrewOrf4 & Phase 2 AF3 ShrewOrf4_AMP per-residue pLDDT profiles
    s_af2_shrew = pp.get_structure("ShrewAF2", ORIG_STRUCT / "ShrewOrf4_ranked_0.pdb")[0]["A"]
    for r in s_af2_shrew:
        if r.id[0] == " ":
            plddt_profile_rows.append({"model": "ShrewOrf4_AF2_deposited", "resnum": int(r.id[1]), "aa": seq1(r.resname), "pLDDT": round(float(r["CA"].get_bfactor()), 2)})
    s_af3_shrew_amp = pp.get_structure("ShrewAF3AMP", P2_WS3C_DIR / "pdb_chainA" / "ShrewOrf4_KY370053_AMP_m0.pdb")[0]["A"]
    for r in s_af3_shrew_amp:
        if r.id[0] == " ":
            plddt_profile_rows.append({"model": "ShrewOrf4_KY370053_FL_AMP", "resnum": int(r.id[1]), "aa": seq1(r.resname), "pLDDT": round(float(r["CA"].get_bfactor()), 2)})

    all_df = pd.DataFrame(all_rows)
    ens_df = pd.DataFrame(ens_rows)
    prof_df = pd.DataFrame(plddt_profile_rows)

    all_df.to_csv(OUT_DIR / "phase3_minibatch_all_models.csv", index=False)
    ens_df.to_csv(OUT_DIR / "phase3_minibatch_ensemble_summary.csv", index=False)
    prof_df.to_csv(OUT_DIR / "phase3_sobecovirus_and_shrew_plddt_profiles.csv", index=False)

    # ------------------------------------------------------------------
    # 2. PX207553 Sobecovirus ORF3a Full 3D Structural Neighborhood (9 targets)
    # ------------------------------------------------------------------
    sobeco_targets = [
        ("4YE2_RVA_VP3_A2P", "RVA (X-ray 3.10 A)", p4ye2_a),
        ("4RPT_RVA_VP3_apo", "RVA (X-ray 1.35 A)", p4rpt),
        ("AncToV_AF2_deposited", "Torovirus (AF2)", ORIG_STRUCT / "AncToV_ranked_0.pdb"),
        ("AncToV_viralOnly_AF3_m0", "Torovirus (AF3 viralOnly)", PDB_A_DIR / "AncToV_viralOnly_AMP_m0.pdb"),
        ("4Z5V_MHV_NS2", "Embecovirus (X-ray 3.05 A)", p4z5v),
        ("AncMerbeco_Core_AF3_p70", "Merbecovirus (AF3 pLDDT>=70)", P2_WS3C_DIR / "pdb_chainA_plddt70" / "AncMerbeco_Core_AMP_m0_p70.pdb"),
        ("AncAlphaCoV_Core_AF3_p70", "Rodent AlphaCoV (AF3 pLDDT>=70)", P2_WS3C_DIR / "pdb_chainA_plddt70" / "AncAlphaCoV_Core_AMP_m0_p70.pdb"),
        ("AncRVBG_AF2_deposited", "RVB/RVG (AF2)", ORIG_STRUCT / "AncRVBG_ranked_0.pdb"),
        ("AncRVBG_N1_AF3_m0", "RVB/RVG (AF3)", P2_WS3C_DIR / "pdb_chainA" / "AncRVBG_N1_AMP_m0.pdb"),
        ("5JJ2_TrueHuman_AKAP7", "Host True Human AKAP7 (1.25 A)", p5jj2),
        ("2VFK_Rat_AKAP7", "Host Rat AKAP7 (1.50 A)", p2vfk),
        ("ShrewOrf4_AF2_res1_125", "Shrew Soracovirus (AF2 core 1-125)", shrew_af2_core125),
    ]
    sobeco_queries = [
        ("PX207553_core79_232_AMP_m0", "core_full", PDB_A_DIR / "PX207553_Sobecovirus_ORF3a_core79_232_AMP_m0.pdb"),
        ("PX207553_FL_AMP_m0_full", "FL_full", PDB_A_DIR / "PX207553_Sobecovirus_ORF3a_FL_AMP_m0.pdb"),
        ("PX207553_FL_AMP_m0_p70", "FL_pLDDT70", PDB_P70_DIR / "PX207553_Sobecovirus_ORF3a_FL_AMP_m0_p70.pdb"),
        ("PX207553_FL_apo_m0_p70", "FL_apo_pLDDT70", PDB_P70_DIR / "PX207553_Sobecovirus_ORF3a_FL_apo_m0_p70.pdb"),
    ]
    nb_rows = []
    for qname, qreg, qpdb in sobeco_queries:
        for tname, tlineage, tpdb in sobeco_targets:
            us = run_usalign(qpdb, tpdb)
            nb_rows.append(
                {
                    "query": qname,
                    "regime": qreg,
                    "target": tname,
                    "target_lineage": tlineage,
                    "len_query": us["len_query"],
                    "len_target": us["len_target"],
                    "L_ali": us["L_ali"],
                    "RMSD_A": us["RMSD"],
                    "seq_id_struct": us["seq_id_struct"],
                    "TM_norm_query": us["TM_norm_query"],
                    "TM_norm_target": us["TM_norm_target"],
                    "TM_max": max(us["TM_norm_query"], us["TM_norm_target"]),
                }
            )
    # Also self-consistency checks between PX207553 constructs
    for qn, qp, tn, tp in [
        ("PX207553_FL_AMP_m0_p70", PDB_P70_DIR / "PX207553_Sobecovirus_ORF3a_FL_AMP_m0_p70.pdb", "PX207553_core79_232_AMP_m0", PDB_A_DIR / "PX207553_Sobecovirus_ORF3a_core79_232_AMP_m0.pdb"),
        ("PX207553_FL_AMP_m0_p70", PDB_P70_DIR / "PX207553_Sobecovirus_ORF3a_FL_AMP_m0_p70.pdb", "PX207553_FL_apo_m0_p70", PDB_P70_DIR / "PX207553_Sobecovirus_ORF3a_FL_apo_m0_p70.pdb"),
        ("AncRVA_viralOnly_AMP_m0", PDB_A_DIR / "AncRVA_viralOnly_AMP_m0.pdb", "AncRVA_AF2_deposited", ORIG_STRUCT / "AncRVA_ranked_0.pdb"),
        ("AncToV_viralOnly_AMP_m0", PDB_A_DIR / "AncToV_viralOnly_AMP_m0.pdb", "AncToV_AF2_deposited", ORIG_STRUCT / "AncToV_ranked_0.pdb"),
    ]:
        us = run_usalign(qp, tp)
        nb_rows.append(
            {
                "query": qn,
                "regime": "self_or_counterpart",
                "target": tn,
                "target_lineage": "Self/Counterpart",
                "len_query": us["len_query"],
                "len_target": us["len_target"],
                "L_ali": us["L_ali"],
                "RMSD_A": us["RMSD"],
                "seq_id_struct": us["seq_id_struct"],
                "TM_norm_query": us["TM_norm_query"],
                "TM_norm_target": us["TM_norm_target"],
                "TM_max": max(us["TM_norm_query"], us["TM_norm_target"]),
            }
        )
    nb_df = pd.DataFrame(nb_rows)
    nb_df.to_csv(OUT_DIR / "phase3_sobecovirus_3d_neighborhood.csv", index=False)

    # ------------------------------------------------------------------
    # 3. Unified 5/5 Outgroup-Free Viral-Only AF3 Summary Table
    # ------------------------------------------------------------------
    p2_ens = pd.read_csv(P2_WS3C_DIR / "af3_ensemble_summary.csv").set_index("job_name")
    p2_b = pd.read_csv(P2_WS3C_DIR / "groups234_structural_benchmarks.csv")
    p2_pairs = pd.read_csv(P2_WS3C_DIR / "groups234_pairwise_cross_checks.csv")
    p3_4ye2 = pd.read_csv(OUT_DIR / "4ye2_crystal_active_site_benchmark.csv").set_index("structure")

    vo5_rows = []
    # Phase 2 viral-only 3 clades
    p2_vo_specs = [
        ("Embeco", "AncEmbeco_viralOnly_AMP", "Node24", "AF2_AncEmbeco_Core"),
        ("Merbeco", "AncMerbeco_viralOnly_AMP", "Node8", "AF3_AncMerbeco_Core_m0"),
        ("RVBG", "AncRVBG_viralOnly_AMP", "Node20", "AF3_AncRVBG_N1_AMP_m0"),
    ]
    for clade, jn, node_id, cp_tgt in p2_vo_specs:
        er = p2_ens.loc[jn]
        b5j = p2_b[(p2_b["job_name"] == jn) & (p2_b["target"] == "5JJ2_TrueHuman_AKAP7") & (p2_b["regime"] == "plddt70")]
        b2v = p2_b[(p2_b["job_name"] == jn) & (p2_b["target"] == "2VFK_Rat_AKAP7") & (p2_b["regime"] == "plddt70")]
        b4y = p3_4ye2.loc[jn]
        cp_row = p2_pairs[p2_pairs["target"] == cp_tgt].iloc[0]
        vo5_rows.append(
            {
                "clade": clade,
                "job_name": jn,
                "asr_node": node_id,
                "len_aa": int(er["protein_len"]),
                "m0_ptm": round(float(er["m0_ptm"]), 3),
                "mean_ptm": round(float(er["mean_ptm"]), 3),
                "sd_ptm": round(float(er["sd_ptm"]), 3),
                "m0_iptm": round(float(er["m0_iptm"]), 3),
                "mean_iptm": round(float(er["mean_iptm"]), 3),
                "sd_iptm": round(float(er["sd_iptm"]), 3),
                "m0_cleft_plddt": round(float(er["m0_cleft_ca_plddt_mean"]), 2),
                "m0_amp_plddt": round(float(er["m0_amp_plddt_mean"]), 2),
                "m0_pae_cleft_amp": round(float(er["m0_pae_cleft_to_amp_mean"]), 2),
                "RMSD_5JJ2_p70_A": round(float(b5j["RMSD"].mean()), 2),
                "TMq_5JJ2_p70": round(float(b5j["TM_norm_query"].mean()), 3),
                "TMt_5JJ2_p70": round(float(b5j["TM_norm_target"].mean()), 3),
                "RMSD_4YE2_A": round(float(b4y["USalign_RMSD_vs_4YE2_A"]), 2),
                "TMq_4YE2": round(float(b4y["USalign_TMq_vs_4YE2"]), 3),
                "TMt_4YE2": round(float(b4y["USalign_TMt_vs_4YE2"]), 3),
                "AMP_P_to_4YE2_5P_loc15_A": round(float(b4y["loc15_AMP_P_to_4YE2_5P_A"]), 2),
                "AMP_ade_to_4YE2_ade_A": round(float(b4y["AMP_ade_to_4YE2_ade_A"]), 2),
                "counterpart_name": cp_tgt,
                "counterpart_RMSD_A": round(float(cp_row["RMSD"]), 2),
                "counterpart_TM_max": round(float(max(cp_row["TM_norm_query"], cp_row["TM_norm_target"])), 3),
            }
        )

    # Phase 3 viral-only 2 clades (RVA & ToV)
    ens_idx = ens_df.set_index("job_name")
    for clade, jn, node_id, cp_q, cp_t in [
        ("RVA", "AncRVA_viralOnly_AMP", "Node2", "AncRVA_viralOnly_AMP_m0", "AncRVA_AF2_deposited"),
        ("ToV", "AncToV_viralOnly_AMP", "Node4", "AncToV_viralOnly_AMP_m0", "AncToV_AF2_deposited"),
    ]:
        er = ens_idx.loc[jn]
        cp_row = nb_df[(nb_df["query"] == cp_q) & (nb_df["target"] == cp_t)].iloc[0]
        vo5_rows.append(
            {
                "clade": clade,
                "job_name": jn,
                "asr_node": node_id,
                "len_aa": int(er["protein_len"]),
                "m0_ptm": er["m0_ptm"],
                "mean_ptm": er["mean_ptm"],
                "sd_ptm": er["sd_ptm"],
                "m0_iptm": er["m0_iptm"],
                "mean_iptm": er["mean_iptm"],
                "sd_iptm": er["sd_iptm"],
                "m0_cleft_plddt": er["m0_cleft_plddt"],
                "m0_amp_plddt": er["m0_amp_plddt"],
                "m0_pae_cleft_amp": er["m0_pae_cleft_amp"],
                "RMSD_5JJ2_p70_A": round(float(er["mean_RMSD_5JJ2_p70_A"]), 2),
                "TMq_5JJ2_p70": round(float(er["mean_TMq_5JJ2_p70"]), 3),
                "TMt_5JJ2_p70": round(float(er["mean_TMt_5JJ2_p70"]), 3),
                "RMSD_4YE2_A": round(float(er["mean_RMSD_4YE2_full_A"]), 2),
                "TMq_4YE2": round(float(er["mean_TMq_4YE2_full"]), 3),
                "TMt_4YE2": round(float(er["mean_TMt_4YE2_full"]), 3),
                "AMP_P_to_4YE2_5P_loc15_A": round(float(er["mean_AMP_P_to_4YE2_5P_loc15_A"]), 2),
                "AMP_ade_to_4YE2_ade_A": round(float(er["mean_AMP_ade_to_4YE2_ade_glob_A"]), 2),
                "counterpart_name": cp_t,
                "counterpart_RMSD_A": round(float(cp_row["RMSD_A"]), 2),
                "counterpart_TM_max": round(float(cp_row["TM_max"]), 3),
            }
        )
    vo5_df = pd.DataFrame(vo5_rows)
    vo5_df.to_csv(OUT_DIR / "phase3_5of5_viral_only_summary.csv", index=False)

    # ------------------------------------------------------------------
    # 4. ShrewOrf4 (Soracovirus) vs. PX207553 (Sobecovirus) Side-by-Side
    # ------------------------------------------------------------------
    af2_shrew_ca = np.array([r["CA"].get_bfactor() for r in s_af2_shrew if r.id[0] == " "], dtype=np.float64)
    af2_shrew_125_ca = np.array([r["CA"].get_bfactor() for r in s_af2_shrew if r.id[0] == " " and r.id[1] <= 125], dtype=np.float64)
    us_af2_shrew_5j = run_usalign(ORIG_STRUCT / "ShrewOrf4_ranked_0.pdb", p5jj2)
    us_af2_shrew125_5j = run_usalign(shrew_af2_core125, p5jj2)
    us_af2_shrew125_4y = run_usalign(shrew_af2_core125, p4ye2_a)

    p2_shrew = p2_ens.loc["ShrewOrf4_KY370053_AMP"]
    p2_shrew_5j = p2_b[(p2_b["job_name"] == "ShrewOrf4_KY370053_AMP") & (p2_b["target"] == "5JJ2_TrueHuman_AKAP7") & (p2_b["regime"] == "full")]
    us_shrew_amp_4y = run_usalign(P2_WS3C_DIR / "pdb_chainA" / "ShrewOrf4_KY370053_AMP_m0.pdb", p4ye2_a)

    shrew_vs_sobeco = [
        {
            "construct": "ShrewOrf4_KY370053 (AF2 v2.1.2 FL)",
            "taxon_subgenus": "Soracovirus (AlphaCoV)",
            "engine_ligand": "AF2 apo",
            "len_aa": 249,
            "motifs": "HVTL / HLKI (broken)",
            "mean_ptm": None,
            "mean_iptm": None,
            "prot_plddt": round(float(np.mean(af2_shrew_ca)), 2),
            "frac_ge70_pct": round(100.0 * float(np.mean(af2_shrew_ca >= 70.0)), 1),
            "RMSD_5JJ2_A": us_af2_shrew_5j["RMSD"],
            "TMq_5JJ2": us_af2_shrew_5j["TM_norm_query"],
            "TMt_5JJ2": us_af2_shrew_5j["TM_norm_target"],
            "TMt_4YE2": None,
        },
        {
            "construct": "ShrewOrf4_KY370053 (AF2 res 1-125)",
            "taxon_subgenus": "Soracovirus (AlphaCoV)",
            "engine_ligand": "AF2 apo core",
            "len_aa": 125,
            "motifs": "HVTL / HLKI (broken)",
            "mean_ptm": None,
            "mean_iptm": None,
            "prot_plddt": round(float(np.mean(af2_shrew_125_ca)), 2),
            "frac_ge70_pct": round(100.0 * float(np.mean(af2_shrew_125_ca >= 70.0)), 1),
            "RMSD_5JJ2_A": us_af2_shrew125_5j["RMSD"],
            "TMq_5JJ2": us_af2_shrew125_5j["TM_norm_query"],
            "TMt_5JJ2": us_af2_shrew125_5j["TM_norm_target"],
            "TMt_4YE2": us_af2_shrew125_4y["TM_norm_target"],
        },
        {
            "construct": "ShrewOrf4_KY370053_FL_AMP (AF3)",
            "taxon_subgenus": "Soracovirus (AlphaCoV)",
            "engine_ligand": "AF3 + AMP",
            "len_aa": 249,
            "motifs": "HVTL / HLKI (broken)",
            "mean_ptm": round(float(p2_shrew["mean_ptm"]), 3),
            "mean_iptm": round(float(p2_shrew["mean_iptm"]), 3),
            "prot_plddt": round(float(p2_shrew["mean_prot_ca_plddt_mean"]), 2),
            "frac_ge70_pct": round(float(p2_shrew["m0_prot_ca_frac_ge70"]), 1),
            "RMSD_5JJ2_A": round(float(p2_shrew_5j["RMSD"].mean()), 2),
            "TMq_5JJ2": round(float(p2_shrew_5j["TM_norm_query"].mean()), 3),
            "TMt_5JJ2": round(float(p2_shrew_5j["TM_norm_target"].mean()), 3),
            "TMt_4YE2": us_shrew_amp_4y["TM_norm_target"],
        },
    ]
    for jn, subg, eng, mot in [
        ("ShrewOrf4_KY370053_FL_apo", "Soracovirus (AlphaCoV)", "AF3 apo", "HVTL / HLKI (broken)"),
        ("ShrewOrf4_KY370053_core160_apo", "Soracovirus (AlphaCoV)", "AF3 apo core160", "HVTL / HLKI (broken)"),
        ("PX207553_Sobecovirus_ORF3a_FL_apo", "Sobecovirus (BetaCoV)", "AF3 apo", "HLTF / HITL (intact)"),
        ("PX207553_Sobecovirus_ORF3a_FL_AMP", "Sobecovirus (BetaCoV)", "AF3 + AMP", "HLTF / HITL (intact)"),
        ("PX207553_Sobecovirus_ORF3a_core79_232_AMP", "Sobecovirus (BetaCoV)", "AF3 + AMP core", "HLTF / HITL (intact)"),
    ]:
        er = ens_idx.loc[jn]
        use_p70 = pd.notna(er["mean_TMq_5JJ2_p70"])
        shrew_vs_sobeco.append(
            {
                "construct": jn,
                "taxon_subgenus": subg,
                "engine_ligand": eng,
                "len_aa": int(er["protein_len"]),
                "motifs": mot,
                "mean_ptm": er["mean_ptm"],
                "mean_iptm": er["mean_iptm"],
                "prot_plddt": er["mean_prot_ca_plddt_mean"],
                "frac_ge70_pct": er["mean_prot_ca_frac_ge70_pct"],
                "RMSD_5JJ2_A": round(float(er["mean_RMSD_5JJ2_p70_A" if use_p70 else "mean_RMSD_5JJ2_full_A"]), 2),
                "TMq_5JJ2": round(float(er["mean_TMq_5JJ2_p70" if use_p70 else "mean_TMq_5JJ2_full"]), 3),
                "TMt_5JJ2": round(float(er["mean_TMt_5JJ2_p70" if use_p70 else "mean_TMt_5JJ2_full"]), 3),
                "TMt_4YE2": round(float(er["mean_TMt_4YE2_p70" if use_p70 else "mean_TMt_4YE2_full"]), 3),
            }
        )
    svs_df = pd.DataFrame(shrew_vs_sobeco)
    svs_df.to_csv(OUT_DIR / "phase3_shrew_vs_sobecovirus_comparison.csv", index=False)

    print("=== Phase 3 Mini-Batch Ensemble Summary (7 jobs = 35 models) ===")
    print(ens_df[["job_name", "m0_ptm", "mean_ptm", "m0_iptm", "mean_iptm", "m0_prot_plddt", "m0_frac_ge70_pct", "mean_inter_motif_hydroxyl_spacing_A", "mean_pos2_polar_to_AMP_OP_A", "mean_AMP_P_to_4YE2_5P_loc15_A"]].to_string(index=False))
    print("\n=== PX207553 Sobecovirus 3D Neighborhood (core79_232_AMP_m0) ===")
    print(nb_df[nb_df["query"] == "PX207553_core79_232_AMP_m0"][["target", "target_lineage", "L_ali", "RMSD_A", "seq_id_struct", "TM_norm_query", "TM_norm_target", "TM_max"]].sort_values("TM_max", ascending=False).to_string(index=False))
    print("\n=== PX207553 Domain pLDDT (FL_AMP vs FL_apo) ===")
    print(ens_df[ens_df["job_name"].str.startswith("PX207553_Sobecovirus_ORF3a_FL_")][["job_name", "m0_nterm_1_78_plddt", "m0_core_79_232_plddt", "m0_cterm_233_250_plddt"]].to_string(index=False))
    print("\n=== Unified 5/5 Outgroup-Free Viral-Only AF3 Summary ===")
    print(vo5_df[["clade", "len_aa", "m0_ptm", "mean_iptm", "RMSD_5JJ2_p70_A", "TMq_5JJ2_p70", "TMt_5JJ2_p70", "RMSD_4YE2_A", "TMt_4YE2", "AMP_P_to_4YE2_5P_loc15_A", "counterpart_RMSD_A", "counterpart_TM_max"]].to_string(index=False))
    print("\n=== ShrewOrf4 (Soracovirus) vs PX207553 (Sobecovirus) ===")
    print(svs_df.to_string(index=False))


if __name__ == "__main__":
    main()
