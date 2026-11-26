#!/usr/bin/env python3
"""
Workstream 3c Phase 3 Control [WS3c-F1a]:
Benchmark Ogden et al. (2015) Experimental 2',5'-ADP (A2P)-Bound RVA VP3 Crystal
(PDB 4YE2, 3.098 A, J. Virol. 89:6633-6645, PMID 25878106) against apo/holo crystals
(4RPT, 5AF2, 2VFK, 5JJ2) and AlphaFold 3 co-folded viral PDE complexes.

Outputs (results/ws3c_af3_validation/phase3_controls/):
  - 4ye2_crystal_active_site_benchmark.csv
  - 4ye2_af3_all_models_overlay.csv
  - 4ye2_crystal_overlay_summary.json

Deterministic, zero random calls, exact coordinate extraction.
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
REF_DIR = REPO_ROOT / "results" / "ws3_structures" / "pdb_refs"
WS3C_DIR = REPO_ROOT / "results" / "ws3c_af3_validation"
AF3_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "af3_predictions"
OUT_DIR = WS3C_DIR / "phase3_controls"
OUT_DIR.mkdir(parents=True, exist_ok=True)

ADE_ATOMS = ("N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4")
RIB_ATOMS = ("O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'")
AMP_FIXED = ("P",) + RIB_ATOMS + ADE_ATOMS
AMP_PHOS_O = ("O1P", "O2P", "O3P")
A2P_PHOS5_O = ("OP1", "OP2", "OP3")
A2P_PHOS2_O = ("O4P", "O5P", "O6P")

POLAR_SC_ATOMS = {
    "T": ("OG1",),
    "S": ("OG",),
    "N": ("OD1", "ND2"),
    "Q": ("OE1", "NE2"),
    "R": ("NH1", "NH2", "NE"),
    "H": ("ND1", "NE2"),
    "D": ("OD1", "OD2"),
    "E": ("OE1", "OE2"),
    "K": ("NZ",),
    "Y": ("OH",),
}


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


def run_usalign_matrix(mob_pdb: Path, ref_pdb: Path, mat_path: Path) -> dict:
    out = subprocess.check_output(
        ["USalign", "-mol", "prot", str(mob_pdb), str(ref_pdb), "-m", str(mat_path)],
        text=True,
    )
    l1 = int(re.search(r"Length of Structure_1:\s*(\d+)", out).group(1))
    l2 = int(re.search(r"Length of Structure_2:\s*(\d+)", out).group(1))
    l_ali = int(re.search(r"Aligned length=\s*(\d+)", out).group(1))
    rmsd = float(re.search(r"RMSD=\s*([0-9.]+)", out).group(1))
    seq_id = float(re.search(r"Seq_ID=n_identical/n_aligned=\s*([0-9.]+)", out).group(1))
    tms = [float(x) for x in re.findall(r"TM-score=\s*([0-9.]+)", out)]
    t = np.zeros(3, dtype=np.float64)
    U = np.zeros((3, 3), dtype=np.float64)
    for line in mat_path.read_text().splitlines():
        ps = line.strip().split()
        if len(ps) == 5 and ps[0] in ("0", "1", "2"):
            ri = int(ps[0])
            t[ri] = float(ps[1])
            U[ri] = [float(ps[2]), float(ps[3]), float(ps[4])]
    return {
        "U": U,
        "t": t,
        "len_query": l1,
        "len_target": l2,
        "L_ali": l_ali,
        "RMSD": round(rmsd, 3),
        "seq_id_struct": round(seq_id, 4),
        "TM_norm_query": round(tms[0], 4),
        "TM_norm_target": round(tms[1], 4),
    }


def symmetry_amp_vs_a2p_rmsd(amp_atoms: dict[str, np.ndarray], a2p_atoms: dict[str, np.ndarray]) -> dict:
    """Symmetry-optimal heavy-atom RMSD of AMP (23 heavy atoms) vs 4YE2 A2P's AMP core
    (P, OP1/OP2/OP3, ribose O5'-C1', adenine N9-C4), minimizing over all 6 O1P/O2P/O3P permutations."""
    fixed_sq = sum(float(np.sum((amp_atoms[a] - a2p_atoms[a]) ** 2)) for a in AMP_FIXED)
    best_phos_sq = min(
        sum(float(np.sum((amp_atoms[a] - a2p_atoms[b]) ** 2)) for a, b in zip(AMP_PHOS_O, perm))
        for perm in itertools.permutations(A2P_PHOS5_O)
    )
    full_rmsd = float(np.sqrt((fixed_sq + best_phos_sq) / 23.0))
    d_p5 = float(np.linalg.norm(amp_atoms["P"] - a2p_atoms["P"]))
    d_p2 = float(np.linalg.norm(amp_atoms["P"] - a2p_atoms["P1"]))
    rib_mob = np.mean([amp_atoms[a] for a in RIB_ATOMS], axis=0)
    rib_ref = np.mean([a2p_atoms[a] for a in RIB_ATOMS], axis=0)
    ade_mob = np.mean([amp_atoms[a] for a in ADE_ATOMS], axis=0)
    ade_ref = np.mean([a2p_atoms[a] for a in ADE_ATOMS], axis=0)
    return {
        "AMP_vs_4YE2_A2Pcore_symRMSD_A": round(full_rmsd, 3),
        "AMP_P_to_4YE2_5P_A": round(d_p5, 3),
        "AMP_P_to_4YE2_2P_A": round(d_p2, 3),
        "AMP_rib_to_4YE2_rib_A": round(float(np.linalg.norm(rib_mob - rib_ref)), 3),
        "AMP_ade_to_4YE2_ade_A": round(float(np.linalg.norm(ade_mob - ade_ref)), 3),
    }


def min_polar_dist(res1, res2) -> float:
    aa1, aa2 = seq1(res1.get_resname()), seq1(res2.get_resname())
    c1 = [res1[a].get_coord().astype(np.float64) for a in POLAR_SC_ATOMS.get(aa1, ()) if a in res1]
    c2 = [res2[a].get_coord().astype(np.float64) for a in POLAR_SC_ATOMS.get(aa2, ()) if a in res2]
    if not c1 or not c2:
        return float("nan")
    a1, a2 = np.array(c1), np.array(c2)
    return float(np.min(np.linalg.norm(a1[:, None, :] - a2[None, :, :], axis=-1)))


def min_res_polar_to_atoms(res, atom_coords: list[np.ndarray]) -> float:
    aa = seq1(res.get_resname())
    c1 = [res[a].get_coord().astype(np.float64) for a in POLAR_SC_ATOMS.get(aa, ()) if a in res]
    if not c1 or not atom_coords:
        return float("nan")
    a1, a2 = np.array(c1), np.array(atom_coords)
    return float(np.min(np.linalg.norm(a1[:, None, :] - a2[None, :, :], axis=-1)))


def extract_15atom_bb(chain, resnums5: list[int]) -> np.ndarray:
    pts = []
    for rn in resnums5:
        r = chain[rn]
        for an in ("N", "CA", "C"):
            pts.append(r[an].get_coord().astype(np.float64))
    return np.array(pts, dtype=np.float64)


def ensure_clean_4ye2_chains() -> tuple[Path, Path]:
    p = PDBParser(QUIET=True)
    s = p.get_structure("4YE2", REF_DIR / "4YE2_RVA_VP3_25A.pdb")
    out_paths = []
    for cid in ("A", "B"):
        out_p = REF_DIR / f"4YE2_RVA_VP3_chain{cid}.pdb"

        class OneChain(Select):
            def accept_chain(self, chain):
                return chain.id == cid

            def accept_residue(self, res):
                return res.id[0] == " "

        io = PDBIO()
        io.set_structure(s)
        io.save(str(out_p), OneChain())
        out_paths.append(out_p)
    return out_paths[0], out_paths[1]


def main() -> None:
    p = PDBParser(QUIET=True)
    mp = MMCIFParser(QUIET=True)
    p4_a, p4_b = ensure_clean_4ye2_chains()

    s4 = p.get_structure("4YE2", REF_DIR / "4YE2_RVA_VP3_25A.pdb")[0]
    ch4a = s4["A"]
    a2p_res = ch4a[("H_A2P", 901, " ")]
    a2p_atoms = {a.name: a.get_coord().astype(np.float64) for a in a2p_res if a.element != "H"}
    bb15_4ye2 = extract_15atom_bb(ch4a, [718, 719, 720, 797, 798])

    # ------------------------------------------------------------------
    # 1. Experimental Crystal Active-Site Benchmark (6 crystal chains)
    # ------------------------------------------------------------------
    crystal_specs = [
        ("4RPT_RVA_VP3_apo_closed", REF_DIR / "4RPT_raw.pdb", REF_DIR / "4RPT_RVA_VP3.pdb", "A", 1.35, "apo (closed)", [718, 719, 720, 797, 798, 799], None),
        ("4YE2_RVA_VP3_A2P_chainA", REF_DIR / "4YE2_RVA_VP3_25A.pdb", p4_a, "A", 3.10, "A2P (2',5'-ADP)", [718, 719, 720, 797, 798, 799], ("H_A2P", 901, " ")),
        ("4YE2_RVA_VP3_apo_chainB", REF_DIR / "4YE2_RVA_VP3_25A.pdb", p4_b, "B", 3.10, "apo (internal chain B; SO4 surface)", [718, 719, 720, 797, 798, 799], None),
        ("5AF2_RVA_VP3_apo_open", REF_DIR / "5AF2_raw.pdb", REF_DIR / "5AF2_RVA_VP3.pdb", "A", 1.39, "apo (open)", [718, 719, 720, 797, 798, 799], None),
        ("5JJ2_TrueHuman_AKAP7_MLI", REF_DIR / "5JJ2_raw.pdb", REF_DIR / "5JJ2_TrueHuman_AKAP7_MLI.pdb", "A", 1.25, "MLI (malonate)", [127, 128, 129, 219, 220, 221], ("H_MLI", 301, " ")),
        ("2VFK_Rat_AKAP7_AMP", REF_DIR / "2VFK_raw.pdb", REF_DIR / "2VFK_HsAKAP7_AMP.pdb", "A", 1.50, "AMP (5'-AMP)", [132, 133, 134, 224, 225, 226], ("H_AMP", 1293, " ")),
    ]

    crystal_rows = []
    with tempfile.TemporaryDirectory() as td:
        mat_p = Path(td) / "mat.txt"
        for cname, raw_pdb, clean_pdb, cid, res_a, lig_desc, m6, lig_id in crystal_specs:
            st = p.get_structure(cname, raw_pdb)[0]
            ch = st[cid]
            h1, x1, t1, h2, x2, t2 = [ch[rn] for rn in m6]
            m1_str = "".join(seq1(r.resname) for r in (h1, x1, t1))
            m2_str = "".join(seq1(r.resname) for r in (h2, x2, t2))
            h1_h2_ca = float(np.linalg.norm(h1["CA"].coord - h2["CA"].coord))
            h1_h2_ne2 = float(np.linalg.norm(h1["NE2"].coord - h2["NE2"].coord))
            pincer = min_polar_dist(t1, t2)
            cb_cb = float(np.linalg.norm(t1["CB"].coord - t2["CB"].coord))
            ca_ca = float(np.linalg.norm(t1["CA"].coord - t2["CA"].coord))

            # Ligand contacts
            d_h1_o = d_t1_o = d_h2_o = d_t2_o = float("nan")
            d_t1_p = d_t2_p = float("nan")
            amp_overlay_global = {}
            amp_overlay_loc15 = {}

            if lig_id is not None:
                lres = ch[lig_id]
                if lig_id[0] == "H_A2P":
                    phos_o = [lres[a].get_coord().astype(np.float64) for a in A2P_PHOS5_O]
                    p_coord = lres["P"].get_coord().astype(np.float64)
                elif lig_id[0] == "H_AMP":
                    phos_o = [lres[a].get_coord().astype(np.float64) for a in AMP_PHOS_O]
                    p_coord = lres["P"].get_coord().astype(np.float64)
                else:  # MLI malonate oxygens
                    phos_o = [a.get_coord().astype(np.float64) for a in lres if a.element == "O"]
                    p_coord = np.mean([a.get_coord().astype(np.float64) for a in lres if a.element != "H"], axis=0)
                d_h1_o = min(float(np.linalg.norm(h1["NE2"].coord - o)) for o in phos_o)
                d_t1_o = min_res_polar_to_atoms(t1, phos_o)
                d_h2_o = min(float(np.linalg.norm(h2["NE2"].coord - o)) for o in phos_o)
                d_t2_o = min_res_polar_to_atoms(t2, phos_o)
                d_t1_p = min_res_polar_to_atoms(t1, [p_coord])
                d_t2_p = min_res_polar_to_atoms(t2, [p_coord])

            us = run_usalign_matrix(clean_pdb, p4_a, mat_p)
            bb15_mob = extract_15atom_bb(ch, m6[:5])
            R_loc, t_loc, rmsd_loc15 = kabsch_transform(bb15_mob, bb15_4ye2)

            if lig_id is not None and lig_id[0] == "H_AMP":
                lres = ch[lig_id]
                l_glob = {a.name: (us["U"] @ a.get_coord().astype(np.float64) + us["t"]) for a in lres if a.element != "H"}
                l_loc = {a.name: (R_loc @ a.get_coord().astype(np.float64) + t_loc) for a in lres if a.element != "H"}
                amp_overlay_global = symmetry_amp_vs_a2p_rmsd(l_glob, a2p_atoms)
                amp_overlay_loc15 = {f"loc15_{k}": v for k, v in symmetry_amp_vs_a2p_rmsd(l_loc, a2p_atoms).items()}
            elif lig_id is not None and lig_id[0] == "H_MLI":
                lres = ch[lig_id]
                c_raw = np.mean([a.get_coord().astype(np.float64) for a in lres if a.element != "H"], axis=0)
                c_glob = us["U"] @ c_raw + us["t"]
                c_loc = R_loc @ c_raw + t_loc
                amp_overlay_global = {"AMP_P_to_4YE2_5P_A": round(float(np.linalg.norm(c_glob - a2p_atoms["P"])), 3)}
                amp_overlay_loc15 = {"loc15_AMP_P_to_4YE2_5P_A": round(float(np.linalg.norm(c_loc - a2p_atoms["P"])), 3)}
            elif lig_id is not None and lig_id[0] == "H_A2P":
                amp_overlay_global = {
                    "AMP_vs_4YE2_A2Pcore_symRMSD_A": 0.0,
                    "AMP_P_to_4YE2_5P_A": 0.0,
                    "AMP_P_to_4YE2_2P_A": round(float(np.linalg.norm(a2p_atoms["P"] - a2p_atoms["P1"])), 3),
                    "AMP_rib_to_4YE2_rib_A": 0.0,
                    "AMP_ade_to_4YE2_ade_A": 0.0,
                }
                amp_overlay_loc15 = {f"loc15_{k}": v for k, v in amp_overlay_global.items()}

            row = {
                "structure": cname,
                "category": "Crystal",
                "resolution_A": res_a,
                "ligand": lig_desc,
                "motif1": m1_str,
                "motif2": m2_str,
                "H1_H2_CA_A": round(h1_h2_ca, 3),
                "H1_H2_NE2_A": round(h1_h2_ne2, 3),
                "pincer_T1_pos2_A": round(pincer, 3),
                "pincer_sd_A": 0.0,
                "CB1_CB2_A": round(cb_cb, 3),
                "CA1_CA2_A": round(ca_ca, 3),
                "H1_NE2_to_ligO_A": round(d_h1_o, 3) if not np.isnan(d_h1_o) else None,
                "T1_OG1_to_ligO_A": round(d_t1_o, 3) if not np.isnan(d_t1_o) else None,
                "H2_NE2_to_ligO_A": round(d_h2_o, 3) if not np.isnan(d_h2_o) else None,
                "pos2_polar_to_ligO_A": round(d_t2_o, 3) if not np.isnan(d_t2_o) else None,
                "T1_OG1_to_ligP_A": round(d_t1_p, 3) if not np.isnan(d_t1_p) else None,
                "pos2_polar_to_ligP_A": round(d_t2_p, 3) if not np.isnan(d_t2_p) else None,
                "USalign_RMSD_vs_4YE2_A": us["RMSD"],
                "USalign_L_ali_vs_4YE2": us["L_ali"],
                "USalign_TMq_vs_4YE2": us["TM_norm_query"],
                "USalign_TMt_vs_4YE2": us["TM_norm_target"],
                "loc15_bb_RMSD_vs_4YE2_A": round(rmsd_loc15, 3),
                **amp_overlay_global,
                **amp_overlay_loc15,
            }
            crystal_rows.append(row)

    # ------------------------------------------------------------------
    # 2. All-Models AF3 Overlay onto 4YE2 Chain A (Group 1 + key G2/G3/G4)
    # ------------------------------------------------------------------
    ens_df = pd.read_csv(WS3C_DIR / "af3_ensemble_summary.csv")
    g1_all = pd.read_csv(WS3C_DIR / "group1_rvbg_all_models.csv")

    # Select all 16 RVB/RVG jobs (Group 1 + AncRVBG_viralOnly) + key Group 2/3/4 jobs
    target_af3_jobs = [
        ("RVBactive_GU391303_apo", "AF3_G1_Active", [16, 17, 18, 88, 89, 90]),
        ("RVBactive_GU391303_AMP", "AF3_G1_Active", [16, 17, 18, 88, 89, 90]),
        ("AncRVBG_N1_AMP", "AF3_G1_AncIntact", [16, 17, 18, 88, 89, 90]),
        ("AncRVBG_viralOnly_AMP", "AF3_G3_ViralOnly", [16, 17, 18, 88, 89, 90]),
        ("AncRVG_N2_AMP", "AF3_G1_AncIntact", [16, 17, 18, 88, 89, 90]),
        ("RVG_Duck_MT894415_AMP", "AF3_G1_Waterbird", [16, 17, 18, 88, 89, 90]),
        ("RVG_Gull_PP239051_AMP", "AF3_G1_SteppingStone", [16, 17, 18, 88, 89, 90]),
        ("RVG_Avocet_MH453852_AMP", "AF3_G1_Phase1", [16, 17, 18, 88, 89, 90]),
        ("AncRVG_Phase2_N5_HMRHMN_AMP", "AF3_G1_Phase2", [16, 17, 18, 88, 89, 90]),
        ("RVG_Pigeon_KC876012_AMP", "AF3_G1_Phase3a", [16, 17, 18, 88, 89, 90]),
        ("RVGinactive_NC021589_apo", "AF3_G1_Phase3b", [16, 17, 18, 88, 89, 90]),
        ("RVGinactive_NC021589_AMP", "AF3_G1_Phase3b", [16, 17, 18, 88, 89, 90]),
        ("RVGinact_mut1_N90T_AMP", "AF3_G1_Rescue", [16, 17, 18, 88, 89, 90]),
        ("RVGinact_mut2_N90T_K98P_AMP", "AF3_G1_Rescue", [16, 17, 18, 88, 89, 90]),
        ("RVGinact_mut3_N90T_LoopDDGDIP_AMP", "AF3_G1_Rescue", [16, 17, 18, 88, 89, 90]),
        ("RVGinact_mut4_N90T_Loop_Clamps_AMP", "AF3_G1_Rescue", [16, 17, 18, 88, 89, 90]),
        ("AncMerbeco_Core_AMP", "AF3_G2_Merbeco", [51, 52, 53, 134, 135, 136]),
        ("AncEmbeco_viralOnly_AMP", "AF3_G3_ViralOnly", [48, 49, 50, 128, 129, 130]),
        ("AncMerbeco_viralOnly_AMP", "AF3_G3_ViralOnly", [101, 102, 103, 184, 185, 186]),
        ("AncAlphaCoV_Core_AMP", "AF3_G4_RodentAlphaCoV", [39, 40, 41, 119, 120, 121]),
    ]

    ens_idx = ens_df.set_index("job_name")
    af3_model_rows = []
    af3_summary_rows = []

    with tempfile.TemporaryDirectory() as td:
        mat_p = Path(td) / "mat.txt"
        for jn, cat, m6 in target_af3_jobs:
            erow = ens_idx.loc[jn]
            folder = erow["folder"]
            has_amp = bool(erow["has_amp"])
            per_mod = []

            for mi in range(5):
                mob_pdb = WS3C_DIR / "pdb_chainA" / f"{jn}_m{mi}.pdb"
                cif_path = sorted((AF3_DIR / folder).glob(f"*_model_{mi}.cif"))[0]
                sc = mp.get_structure(jn, cif_path)[0]
                ch = sc["A"]
                h1, x1, t1, h2, x2, t2 = [ch[rn] for rn in m6]
                m1_str = "".join(seq1(r.resname) for r in (h1, x1, t1))
                m2_str = "".join(seq1(r.resname) for r in (h2, x2, t2))
                # Verify motifs actually start with His!
                assert m1_str[0] == "H" and m2_str[0] == "H", f"Motif mismatch on {jn}: {m1_str}/{m2_str}"

                h1_h2_ca = float(np.linalg.norm(h1["CA"].coord - h2["CA"].coord))
                h1_h2_ne2 = float(np.linalg.norm(h1["NE2"].coord - h2["NE2"].coord))
                pincer = min_polar_dist(t1, t2)
                cb_cb = float(np.linalg.norm(t1["CB"].coord - t2["CB"].coord))
                ca_ca = float(np.linalg.norm(t1["CA"].coord - t2["CA"].coord))

                us = run_usalign_matrix(mob_pdb, p4_a, mat_p)
                bb15_mob = extract_15atom_bb(ch, m6[:5])
                R_loc, t_loc, rmsd_loc15 = kabsch_transform(bb15_mob, bb15_4ye2)

                d_h1_o = d_t1_o = d_h2_o = d_t2_o = d_t1_p = d_t2_p = None
                ov_glob = {}
                ov_loc = {}
                if has_amp:
                    amp_r = [r for r in sc["B"]][0]
                    phos_o = [amp_r[a].get_coord().astype(np.float64) for a in AMP_PHOS_O]
                    p_coord = amp_r["P"].get_coord().astype(np.float64)
                    d_h1_o = round(min(float(np.linalg.norm(h1["NE2"].coord - o)) for o in phos_o), 3)
                    d_t1_o = round(min_res_polar_to_atoms(t1, phos_o), 3)
                    d_h2_o = round(min(float(np.linalg.norm(h2["NE2"].coord - o)) for o in phos_o), 3)
                    d_t2_o = round(min_res_polar_to_atoms(t2, phos_o), 3)
                    d_t1_p = round(min_res_polar_to_atoms(t1, [p_coord]), 3)
                    d_t2_p = round(min_res_polar_to_atoms(t2, [p_coord]), 3)

                    l_glob = {a.name: (us["U"] @ a.get_coord().astype(np.float64) + us["t"]) for a in amp_r if a.element != "H"}
                    l_loc = {a.name: (R_loc @ a.get_coord().astype(np.float64) + t_loc) for a in amp_r if a.element != "H"}
                    ov_glob = symmetry_amp_vs_a2p_rmsd(l_glob, a2p_atoms)
                    ov_loc = {f"loc15_{k}": v for k, v in symmetry_amp_vs_a2p_rmsd(l_loc, a2p_atoms).items()}

                mrow = {
                    "job_name": jn,
                    "category": cat,
                    "model_idx": mi,
                    "has_amp": has_amp,
                    "motif1": m1_str,
                    "motif2": m2_str,
                    "H1_H2_CA_A": round(h1_h2_ca, 3),
                    "H1_H2_NE2_A": round(h1_h2_ne2, 3),
                    "pincer_T1_pos2_A": round(pincer, 3),
                    "CB1_CB2_A": round(cb_cb, 3),
                    "CA1_CA2_A": round(ca_ca, 3),
                    "H1_NE2_to_ligO_A": d_h1_o,
                    "T1_OG1_to_ligO_A": d_t1_o,
                    "H2_NE2_to_ligO_A": d_h2_o,
                    "pos2_polar_to_ligO_A": d_t2_o,
                    "T1_OG1_to_ligP_A": d_t1_p,
                    "pos2_polar_to_ligP_A": d_t2_p,
                    "USalign_RMSD_vs_4YE2_A": us["RMSD"],
                    "USalign_L_ali_vs_4YE2": us["L_ali"],
                    "USalign_TMq_vs_4YE2": us["TM_norm_query"],
                    "USalign_TMt_vs_4YE2": us["TM_norm_target"],
                    "loc15_bb_RMSD_vs_4YE2_A": round(rmsd_loc15, 3),
                    **ov_glob,
                    **ov_loc,
                }
                per_mod.append(mrow)
                af3_model_rows.append(mrow)

            pdf = pd.DataFrame(per_mod)

            def mmean(col):
                return round(float(pdf[col].mean()), 3) if col in pdf and pdf[col].notna().any() else None

            def msd(col):
                return round(float(pdf[col].std(ddof=1)), 3) if col in pdf and pdf[col].notna().sum() > 1 else None

            af3_summary_rows.append(
                {
                    "structure": jn,
                    "category": cat,
                    "resolution_A": None,
                    "ligand": "CCD_AMP (AF3 5-model mean)" if has_amp else "apo (AF3 5-model mean)",
                    "motif1": per_mod[0]["motif1"],
                    "motif2": per_mod[0]["motif2"],
                    "H1_H2_CA_A": mmean("H1_H2_CA_A"),
                    "H1_H2_NE2_A": mmean("H1_H2_NE2_A"),
                    "pincer_T1_pos2_A": mmean("pincer_T1_pos2_A"),
                    "pincer_sd_A": msd("pincer_T1_pos2_A"),
                    "CB1_CB2_A": mmean("CB1_CB2_A"),
                    "CA1_CA2_A": mmean("CA1_CA2_A"),
                    "H1_NE2_to_ligO_A": mmean("H1_NE2_to_ligO_A"),
                    "T1_OG1_to_ligO_A": mmean("T1_OG1_to_ligO_A"),
                    "H2_NE2_to_ligO_A": mmean("H2_NE2_to_ligO_A"),
                    "pos2_polar_to_ligO_A": mmean("pos2_polar_to_ligO_A"),
                    "T1_OG1_to_ligP_A": mmean("T1_OG1_to_ligP_A"),
                    "pos2_polar_to_ligP_A": mmean("pos2_polar_to_ligP_A"),
                    "USalign_RMSD_vs_4YE2_A": mmean("USalign_RMSD_vs_4YE2_A"),
                    "USalign_L_ali_vs_4YE2": round(float(pdf["USalign_L_ali_vs_4YE2"].mean()), 1),
                    "USalign_TMq_vs_4YE2": mmean("USalign_TMq_vs_4YE2"),
                    "USalign_TMt_vs_4YE2": mmean("USalign_TMt_vs_4YE2"),
                    "loc15_bb_RMSD_vs_4YE2_A": mmean("loc15_bb_RMSD_vs_4YE2_A"),
                    "AMP_vs_4YE2_A2Pcore_symRMSD_A": mmean("AMP_vs_4YE2_A2Pcore_symRMSD_A"),
                    "AMP_P_to_4YE2_5P_A": mmean("AMP_P_to_4YE2_5P_A"),
                    "AMP_P_to_4YE2_2P_A": mmean("AMP_P_to_4YE2_2P_A"),
                    "AMP_rib_to_4YE2_rib_A": mmean("AMP_rib_to_4YE2_rib_A"),
                    "AMP_ade_to_4YE2_ade_A": mmean("AMP_ade_to_4YE2_ade_A"),
                    "loc15_AMP_vs_4YE2_A2Pcore_symRMSD_A": mmean("loc15_AMP_vs_4YE2_A2Pcore_symRMSD_A"),
                    "loc15_AMP_P_to_4YE2_5P_A": mmean("loc15_AMP_P_to_4YE2_5P_A"),
                    "loc15_AMP_P_to_4YE2_2P_A": mmean("loc15_AMP_P_to_4YE2_2P_A"),
                    "loc15_AMP_rib_to_4YE2_rib_A": mmean("loc15_AMP_rib_to_4YE2_rib_A"),
                    "loc15_AMP_ade_to_4YE2_ade_A": mmean("loc15_AMP_ade_to_4YE2_ade_A"),
                }
            )

    bench_df = pd.DataFrame(crystal_rows + af3_summary_rows)
    all_mod_df = pd.DataFrame(af3_model_rows)

    bench_csv = OUT_DIR / "4ye2_crystal_active_site_benchmark.csv"
    all_csv = OUT_DIR / "4ye2_af3_all_models_overlay.csv"
    bench_df.to_csv(bench_csv, index=False)
    all_mod_df.to_csv(all_csv, index=False)

    # Save rich JSON summary
    c4a = bench_df[bench_df["structure"] == "4YE2_RVA_VP3_A2P_chainA"].iloc[0].to_dict()
    c4b = bench_df[bench_df["structure"] == "4YE2_RVA_VP3_apo_chainB"].iloc[0].to_dict()
    c2v = bench_df[bench_df["structure"] == "2VFK_Rat_AKAP7_AMP"].iloc[0].to_dict()
    c5j = bench_df[bench_df["structure"] == "5JJ2_TrueHuman_AKAP7_MLI"].iloc[0].to_dict()
    emb_vo = bench_df[bench_df["structure"] == "AncEmbeco_viralOnly_AMP"].iloc[0].to_dict()
    mut4_m2 = all_mod_df[(all_mod_df["job_name"] == "RVGinact_mut4_N90T_Loop_Clamps_AMP") & (all_mod_df["model_idx"] == 2)].iloc[0].to_dict()
    mut4_m4 = all_mod_df[(all_mod_df["job_name"] == "RVGinact_mut4_N90T_Loop_Clamps_AMP") & (all_mod_df["model_idx"] == 4)].iloc[0].to_dict()

    summary = {
        "pdb_4ye2_provenance": {
            "pdb_id": "4YE2",
            "citation": "Ogden KM, Hu L, Jha BK, Sankaran B, Weiss SR, Silverman RH, Patton JT, Prasad BV (2015), J. Virol. 89:6633-6645",
            "pmid": 25878106,
            "doi": "10.1128/JVI.00701-15",
            "resolution_A": 3.098,
            "uniprot": "B3F2X4 (RVA VP3 CTD residues 694-835, wild-type H718-L719-T720 / H797-I798-T799)",
            "chainA_ligand": "A2P:A901 (adenosine-2',5'-diphosphate, C10H15N5O10P2, 27 heavy atoms; 2-5A cleavage product/analog)",
            "chainB_ligand": "SO4:B901 (surface sulfate 16.2-18.8 A from active site -> internal apo control in same crystal)",
        },
        "apo_to_holo_pincer_closure_in_4ye2": {
            "chainB_apo_pincer_A": c4b["pincer_T1_pos2_A"],
            "chainA_A2P_pincer_A": c4a["pincer_T1_pos2_A"],
            "delta_pincer_A": round(c4a["pincer_T1_pos2_A"] - c4b["pincer_T1_pos2_A"], 3),
            "chainA_tetrad_to_5P_O_A": {
                "H718_NE2": c4a["H1_NE2_to_ligO_A"],
                "T720_OG1": c4a["T1_OG1_to_ligO_A"],
                "H797_NE2": c4a["H2_NE2_to_ligO_A"],
                "T799_OG1": c4a["pos2_polar_to_ligO_A"],
            },
        },
        "cross_crystal_ligand_congruence_vs_4ye2": {
            "2VFK_AMP_vs_4YE2_A2P_global": {
                "symRMSD_A": c2v["AMP_vs_4YE2_A2Pcore_symRMSD_A"],
                "P_to_5P_A": c2v["AMP_P_to_4YE2_5P_A"],
                "rib_A": c2v["AMP_rib_to_4YE2_rib_A"],
                "ade_A": c2v["AMP_ade_to_4YE2_ade_A"],
            },
            "2VFK_AMP_vs_4YE2_A2P_loc15": {
                "symRMSD_A": c2v["loc15_AMP_vs_4YE2_A2Pcore_symRMSD_A"],
                "P_to_5P_A": c2v["loc15_AMP_P_to_4YE2_5P_A"],
                "rib_A": c2v["loc15_AMP_rib_to_4YE2_rib_A"],
                "ade_A": c2v["loc15_AMP_ade_to_4YE2_ade_A"],
            },
            "5JJ2_MLI301_to_4YE2_5P_global_A": c5j["AMP_P_to_4YE2_5P_A"],
            "5JJ2_MLI301_to_4YE2_5P_loc15_A": c5j["loc15_AMP_P_to_4YE2_5P_A"],
            "AncEmbeco_viralOnly_AMP_vs_4YE2_A2P_global": {
                "symRMSD_A": emb_vo["AMP_vs_4YE2_A2Pcore_symRMSD_A"],
                "P_to_5P_A": emb_vo["AMP_P_to_4YE2_5P_A"],
                "rib_A": emb_vo["AMP_rib_to_4YE2_rib_A"],
                "ade_A": emb_vo["AMP_ade_to_4YE2_ade_A"],
            },
        },
        "mut4_catalytic_models_vs_4ye2": {
            "model_2": {
                "pincer_A": mut4_m2["pincer_T1_pos2_A"],
                "T90_to_AMP_OP_A": mut4_m2["pos2_polar_to_ligO_A"],
                "P_to_4YE2_5P_global_A": mut4_m2["AMP_P_to_4YE2_5P_A"],
                "P_to_4YE2_5P_loc15_A": mut4_m2["loc15_AMP_P_to_4YE2_5P_A"],
            },
            "model_4": {
                "pincer_A": mut4_m4["pincer_T1_pos2_A"],
                "T90_to_AMP_OP_A": mut4_m4["pos2_polar_to_ligO_A"],
                "P_to_4YE2_5P_global_A": mut4_m4["AMP_P_to_4YE2_5P_A"],
                "P_to_4YE2_5P_loc15_A": mut4_m4["loc15_AMP_P_to_4YE2_5P_A"],
            },
        },
    }
    json_path = OUT_DIR / "4ye2_crystal_overlay_summary.json"
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"Wrote {bench_csv} ({len(bench_df)} rows)")
    print(f"Wrote {all_csv} ({len(all_mod_df)} rows)")
    print(f"Wrote {json_path}")
    print("\n=== Crystal & Key AF3 Summary ===")
    cols = ["structure", "pincer_T1_pos2_A", "CB1_CB2_A", "H1_H2_NE2_A", "T1_OG1_to_ligO_A", "pos2_polar_to_ligO_A", "AMP_P_to_4YE2_5P_A", "loc15_AMP_P_to_4YE2_5P_A", "AMP_ade_to_4YE2_ade_A"]
    print(bench_df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
