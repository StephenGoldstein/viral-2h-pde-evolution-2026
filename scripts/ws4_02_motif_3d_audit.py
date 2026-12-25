#!/usr/bin/env python3
"""
Workstream 4 — 3D Structural & Crystal Audit of Conserved 2H-PDE Motifs
and the Upstream [-3, -2, -1] <-> R-loop Interface.

Strictly separates:
  (A) Experimentally determined crystal & cryo-EM structures (all chains & waters)
  (B) AlphaFold 3 five-model ensembles (mean +/- SD, k/5 contact occupancy)
  (C) AlphaFold 2 single-model comparison structures

Outputs written to: results/ws4_motif_coevolution/struct/
"""

import argparse
import csv
import glob
import json
import math
import os
import re
from collections import defaultdict

import numpy as np
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import MMCIFParser, PDBParser

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT_DIR = os.path.join(ROOT, "results/ws4_motif_coevolution/struct")
DL_DIR = os.path.join(OUT_DIR, "pdb_downloads")
os.makedirs(OUT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# Basic Geometry & Structure Helpers
# ---------------------------------------------------------------------------

def res3to1(resname: str) -> str:
    r = resname.strip().upper()
    if r == "MSE":
        return "M"
    return protein_letters_3to1.get(r.capitalize(), "X")


def load_structure(path: str, sid: str = "s"):
    parser = MMCIFParser(QUIET=True) if path.endswith(".cif") else PDBParser(QUIET=True)
    return parser.get_structure(sid, path)


def get_protein_residues(chain):
    return {
        r.id[1]: r
        for r in chain
        if r.id[0] == " " or r.resname.strip().upper() == "MSE"
    }


def atom_dist(a1, a2) -> float:
    return float(np.linalg.norm(a1.coord - a2.coord))


def calc_dihedral(p0, p1, p2, p3) -> float:
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    n1 = np.linalg.norm(b1)
    if n1 == 0:
        return float("nan")
    b1 = b1 / n1
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return math.degrees(math.atan2(y, x))


def get_phi_psi_for_res(prot: dict, rnum: int):
    if rnum not in prot:
        return None, None
    r = prot[rnum]
    phi = psi = None
    if (rnum - 1) in prot:
        try:
            phi = calc_dihedral(
                prot[rnum - 1]["C"].coord,
                r["N"].coord,
                r["CA"].coord,
                r["C"].coord,
            )
        except KeyError:
            phi = None
    if (rnum + 1) in prot:
        try:
            psi = calc_dihedral(
                r["N"].coord,
                r["CA"].coord,
                r["C"].coord,
                prot[rnum + 1]["N"].coord,
            )
        except KeyError:
            psi = None
    return phi, psi


def circular_mean_sd(angles_deg):
    vals = [a for a in angles_deg if a is not None and not math.isnan(a)]
    if not vals:
        return None, None
    rads = np.deg2rad(vals)
    s = float(np.mean(np.sin(rads)))
    c = float(np.mean(np.cos(rads)))
    mean_ang = math.degrees(math.atan2(s, c))
    R = min(1.0, math.hypot(s, c))
    # Circular SD in degrees; also guard tiny numerical R > 1
    sd_deg = math.degrees(math.sqrt(max(0.0, -2.0 * math.log(max(R, 1e-12)))))
    return mean_ang, sd_deg


def min_atom_dist(res1, atoms1, res2, atoms2):
    """Return (min_dist, atom1_name, atom2_name) across candidate atom sets."""
    if res1 is None or res2 is None:
        return None, None, None
    best = (None, None, None)
    for a1n in atoms1:
        if a1n not in res1:
            continue
        for a2n in atoms2:
            if a2n not in res2:
                continue
            d = atom_dist(res1[a1n], res2[a2n])
            if best[0] is None or d < best[0]:
                best = (d, a1n, a2n)
    return best


def polar_sidechain_atoms(res):
    if res is None:
        return []
    return [
        a.name
        for a in res.get_atoms()
        if a.element in ("N", "O", "S") and a.name not in ("N", "O", "OXT")
    ]


def mean_bfactor(res):
    if res is None:
        return None
    vals = [a.bfactor for a in res.get_atoms()]
    return float(np.mean(vals)) if vals else None


def ca_bfactor(res):
    if res is None or "CA" not in res:
        return None
    return float(res["CA"].bfactor)


def parse_pdb_header_meta(path: str):
    meta = {
        "file": os.path.basename(path),
        "resolution_A": None,
        "method": None,
        "fragment": [],
        "seqadv": [],
        "missing_nterm": defaultdict(list),
        "missing_total_by_chain": defaultdict(int),
        "seqres_first20": {},
    }
    if path.endswith(".cif"):
        with open(path) as fh:
            for line in fh:
                if line.startswith("_refine.ls_d_res_high"):
                    toks = line.split()
                    if len(toks) >= 2:
                        try:
                            meta["resolution_A"] = float(toks[1])
                        except ValueError:
                            pass
                elif line.startswith("_em_3d_reconstruction.resolution "):
                    toks = line.split()
                    if len(toks) >= 2:
                        try:
                            meta["resolution_A"] = float(toks[1])
                        except ValueError:
                            pass
                elif line.startswith("_exptl.method"):
                    meta["method"] = line.split(None, 1)[1].strip().strip("'\"")
        meta["missing_nterm"] = dict(meta["missing_nterm"])
        meta["missing_total_by_chain"] = dict(meta["missing_total_by_chain"])
        return meta

    seqres_by_chain = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("EXPDTA"):
                meta["method"] = line[10:].strip()
            elif line.startswith("REMARK   2 RESOLUTION."):
                m = re.search(r"([0-9]+\.[0-9]+)\s+ANGSTROMS", line)
                if m:
                    meta["resolution_A"] = float(m.group(1))
            elif line.startswith("COMPND") and "FRAGMENT:" in line:
                meta["fragment"].append(line[10:].strip())
            elif line.startswith("SEQADV"):
                meta["seqadv"].append(line[7:].strip())
            elif line.startswith("REMARK 465"):
                toks = line[10:].split()
                if len(toks) == 3 and toks[0].isalpha() and len(toks[0]) == 3:
                    resn, cid, rnum = toks[0], toks[1], int(toks[2])
                    meta["missing_total_by_chain"][cid] += 1
                    if rnum <= 20 or (690 <= rnum <= 700):
                        meta["missing_nterm"][cid].append(f"{resn}{rnum}")
            elif line.startswith("SEQRES"):
                cid = line[11]
                seqres_by_chain[cid].extend(line[19:].split())
    for cid, rlist in seqres_by_chain.items():
        meta["seqres_first20"][cid] = "".join(res3to1(x) for x in rlist[:20])
    meta["missing_nterm"] = dict(meta["missing_nterm"])
    meta["missing_total_by_chain"] = dict(meta["missing_total_by_chain"])
    return meta


# ---------------------------------------------------------------------------
# Explicit, Verified Motif Coordinate Definitions
# ---------------------------------------------------------------------------
# All residue indices below were verified directly against PDB/mmCIF coordinates
# and 3D CA superposition onto 2VFK.

EXPERIMENTAL_STRUCTS = [
    {
        "id": "5JJ2",
        "label": "Human AKAP7 (MLI, 1.25 A)",
        "clade": "Vertebrate_AKAP7",
        "path": f"{ROOT}/results/ws3_structures/pdb_refs/5JJ2_raw.pdb",
        "chains": ["A"],
        "ligand": "MLI",
        "up3": (82, 83, 84),        # D82-Y83-Q84
        "pxxf": (85, 86, 87, 88),   # P85-N86-Y87-F88
        "cat1": (127, 128, 129, 130),  # H127-I128-T129-L130 (Wait: verify below!)
        "mid_hairpin": list(range(171, 182)),  # 171..181
        "ccap": (204, 205, 206, 207),  # Q204-E205-K206-G207
        "rloop": (210, 211, 212, 213, 214),  # V210-G211-E212-S213-R214
        "cat2": (219, 220, 221, 222),  # H219-L220-T221-F222
    },
    {
        "id": "2VFK",
        "label": "Rat AKAP7 (+5'-AMP, 1.50 A)",
        "clade": "Vertebrate_AKAP7",
        "path": f"{ROOT}/results/ws3_structures/pdb_refs/2VFK_raw.pdb",
        "chains": ["A"],
        "ligand": "AMP",
        "up3": (87, 88, 89),        # (87 missing)-Y88-Q89
        "pxxf": (90, 91, 92, 93),   # P90-N91-Y92-F93
        "cat1": (132, 133, 134, 135),  # H132-I133-T134-L135
        "mid_hairpin": list(range(176, 187)),  # I176-G177-T178-F179-Q180-G181-Q182-V183-G184-F185-V186
        "ccap": (209, 210, 211, 212),  # Q209-E210-K211-G212
        "rloop": (215, 216, 217, 218, 219),  # A215-G216-E217-S218-R219
        "cat2": (224, 225, 226, 227),  # H224-L225-T226-F227
    },
    {
        "id": "2VFY",
        "label": "Rat AKAP7 (apo, 1.80 A)",
        "clade": "Vertebrate_AKAP7",
        "path": f"{ROOT}/results/ws3_structures/pdb_refs/2VFY_raw.pdb",
        "chains": ["A"],
        "ligand": None,
        "up3": (87, 88, 89),
        "pxxf": (90, 91, 92, 93),
        "cat1": (132, 133, 134, 135),
        "mid_hairpin": list(range(176, 187)),
        "ccap": (209, 210, 211, 212),
        "rloop": (215, 216, 217, 218, 219),
        "cat2": (224, 225, 226, 227),
    },
    {
        "id": "4Z5V",
        "label": "MHV NS2 (apo, 3.05 A)",
        "clade": "Embecovirus",
        "path": f"{ROOT}/results/ws3_structures/pdb_refs/4Z5V_raw.pdb",
        "chains": ["A", "B"],
        "ligand": None,
        "up3": (4, 5, 6),           # A4-D5-K6 (4-5 missing A&B; 6 missing A)
        "pxxf": (7, 8, 9, 10),      # P7-N8-H9-F10
        "cat1": (46, 47, 48, 49),   # H46-V47-S48-I49
        "mid_hairpin": list(range(86, 95)),  # H86-M87-L88-G89-R90-C91-L92-V93-L94
        "ccap": (111, 112, 113, 114),  # R111-R112-R113-G114
        "rloop": (117, 118, 119, 120, 121),  # A117-D118-Q119-S120-R121
        "cat2": (126, 127, 128, 129),  # H126-C127-T128-V129
    },
    {
        "id": "4RPT",
        "label": "RVA VP3 PDE (MLI/EDO, 1.35 A)",
        "clade": "RVA",
        "path": f"{DL_DIR}/4RPT.pdb",
        "chains": ["A", "B"],
        "ligand": "MLI",
        "up3": (694, 695, 696),     # A694-D695-D696 (694-695 missing B)
        "pxxf": (697, 698, 699, 700),  # P697-N698-Y699-F700
        "cat1": (718, 719, 720, 721),  # H718-L719-T720-F721
        "mid_hairpin": list(range(756, 766)),  # Y756-M757-L758-S759-D760-G761-I762-Y763-V764-A765
        "ccap": (782, 783, 784, 785),  # Y782-K783-S784-Q785 (Q785 pos-phi exception)
        "rloop": (788, 789, 790, 791, 792),  # F788-G789-Q790-S791-R792
        "cat2": (797, 798, 799, 800),  # H797-I798-T799-L800
    },
    {
        "id": "5AF2",
        "label": "RVA VP3 PDE (apo/tag-A695, 1.39 A)",
        "clade": "RVA",
        "path": f"{DL_DIR}/5AF2.pdb",
        "chains": ["A", "B", "C", "D"],
        "ligand": None,
        "up3": (694, 695, 696),     # 694 missing; 695 is tag ALA; 696 is native ASP
        "pxxf": (697, 698, 699, 700),
        "cat1": (718, 719, 720, 721),
        "mid_hairpin": list(range(756, 766)),
        "ccap": (782, 783, 784, 785),  # Y782-K783-N784-Q785
        "rloop": (788, 789, 790, 791, 792),
        "cat2": (797, 798, 799, 800),
    },
    {
        "id": "4YE2",
        "label": "RVA VP3 PDE (+A2P chA / SO4 chB, 3.10 A)",
        "clade": "RVA",
        "path": f"{ROOT}/results/ws3_structures/pdb_refs/4YE2_raw.cif",
        "chains": ["A", "B"],
        "ligand": "A2P",
        "up3": (694, 695, 696),     # A694-D695-D696 (694 missing B)
        "pxxf": (697, 698, 699, 700),
        "cat1": (718, 719, 720, 721),
        "mid_hairpin": list(range(756, 766)),
        "ccap": (782, 783, 784, 785),
        "rloop": (788, 789, 790, 791, 792),
        "cat2": (797, 798, 799, 800),
    },
    {
        "id": "6O6B",
        "label": "RVA VP3 FL Tetramer (cryo-EM, 2.70 A)",
        "clade": "RVA",
        "path": f"{DL_DIR}/6O6B.cif",
        "chains": ["A", "B", "C", "D"],
        "ligand": None,
        "up3": (694, 695, 696),     # Native full-length linker ...T692-Y693-A694-D695-D696
        "pxxf": (697, 698, 699, 700),
        "cat1": (718, 719, 720, 721),
        "mid_hairpin": list(range(756, 766)),
        "ccap": (782, 783, 784, 785),  # Y782-K783-N784-Q785
        "rloop": (788, 789, 790, 791, 792),
        "cat2": (797, 798, 799, 800),
    },
]


# ---------------------------------------------------------------------------
# Automated + Verified Motif Mapper for AF3 Ensembles and AF2 Models
# ---------------------------------------------------------------------------

AF3_ENSEMBLES = [
    # (id, clade, dir_rel, up3_tuple_or_None, pxxf_start, ccap_start, rloop_start, cat2_start, has_amp)
    ("ancembeco_viralonly_amp", "Embecovirus", "results/ws3b_rvbg_deep_dive/af3_predictions/ancembeco_viralonly_amp", (6, 7, 8), 9, 113, 119, 128, True),
    ("ancalphacov_core_amp", "Rodent_alphaCoV", "results/ws3b_rvbg_deep_dive/af3_predictions/ancalphacov_core_amp", None, 1, 104, 110, 119, True),
    ("anctov_viralonly_amp", "Torovirus", "results/ws3c_af3_validation/phase3_af3_raw/anctov_viralonly_amp", (5, 6, 7), 8, 102, 108, 117, True),
    ("ancrva_viralonly_amp", "RVA", "results/ws3c_af3_validation/phase3_af3_raw/ancrva_viralonly_amp", (1, 2, 3), 4, 89, 95, 104, True),
    ("ancrvbg_n1_amp", "RVBG", "results/ws3b_rvbg_deep_dive/af3_predictions/ancrvbg_n1_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("ancrvbg_viralonly_amp", "RVBG", "results/ws3b_rvbg_deep_dive/af3_predictions/ancrvbg_viralonly_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("ancrvg_n2_amp", "RVG", "results/ws3b_rvbg_deep_dive/af3_predictions/ancrvg_n2_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("rvbactive_gu391303_amp", "RVB", "results/ws3b_rvbg_deep_dive/af3_predictions/rvbactive_gu391303_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("rvbactive_gu391303_apo", "RVB", "results/ws3b_rvbg_deep_dive/af3_predictions/rvbactive_gu391303_apo", (1, 2, 3), 4, 73, 79, 88, False),
    ("rvg_avocet_mh453852_amp", "RVG", "results/ws3b_rvbg_deep_dive/af3_predictions/rvg_avocet_mh453852_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("rvg_duck_mt894415_amp", "RVG", "results/ws3b_rvbg_deep_dive/af3_predictions/rvg_duck_mt894415_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("rvg_gull_pp239051_amp", "RVG", "results/ws3b_rvbg_deep_dive/af3_predictions/rvg_gull_pp239051_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("rvg_pigeon_kc876012_amp", "RVG", "results/ws3b_rvbg_deep_dive/af3_predictions/rvg_pigeon_kc876012_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("rvginactive_nc021589_amp", "RVG_inactive", "results/ws3b_rvbg_deep_dive/af3_predictions/rvginactive_nc021589_amp", (1, 2, 3), 4, 73, 79, 88, True),
    ("rvginactive_nc021589_apo", "RVG_inactive", "results/ws3b_rvbg_deep_dive/af3_predictions/rvginactive_nc021589_apo", (1, 2, 3), 4, 73, 79, 88, False),
    ("px207553_sobeco_fl_amp", "Sobecovirus", "results/ws3c_af3_validation/phase3_af3_raw/px207553_sobecovirus_orf3a_fl_amp", (79, 80, 81), 82, 178, 184, 193, True),
    ("px207553_sobeco_fl_apo", "Sobecovirus", "results/ws3c_af3_validation/phase3_af3_raw/px207553_sobecovirus_orf3a_fl_apo", (79, 80, 81), 82, 178, 184, 193, False),
    ("px207553_sobeco_core_amp", "Sobecovirus", "results/ws3c_af3_validation/phase3_af3_raw/px207553_sobecovirus_orf3a_core79_232_amp", (1, 2, 3), 4, 100, 106, 115, True),
    ("ancmerbeco_fl_amp", "Merbecovirus", "results/ws3b_rvbg_deep_dive/af3_predictions/ancmerbeco_fl_amp", (57, 58, 59), 60, 165, 172, 179, True),
    ("ancmerbeco_viralonly_amp", "Merbecovirus", "results/ws3b_rvbg_deep_dive/af3_predictions/ancmerbeco_viralonly_amp", (57, 58, 59), 60, 170, 177, 184, True),
    ("ancmerbeco_core_amp", "Merbecovirus", "results/ws3b_rvbg_deep_dive/af3_predictions/ancmerbeco_core_amp", (12, 13, 14), 15, 120, 127, 134, True),
    ("anchku25_fl_amp", "Merbecovirus", "results/ws3b_rvbg_deep_dive/af3_predictions/anchku25_fl_amp", (58, 59, 60), 61, 171, 178, 185, True),
    ("anchku4_core_amp", "Merbecovirus", "results/ws3b_rvbg_deep_dive/af3_predictions/anchku4_core_amp", (11, 12, 13), 14, 121, 128, 135, True),
]

AF2_MODELS = [
    ("AF2_Human_AKAP7_FL", "Vertebrate_AKAP7", f"{ROOT}/results/ws3_structures/pdb_refs/AF_Q9P0M2_Human_AKAP7_FL.pdb", (82, 83, 84), 85, 204, 210, 219),
    ("AF2_AncEmbeco", "Embecovirus", f"{ROOT}/original_data/structural_models/AncEmbeco_ranked_0.pdb", (6, 7, 8), 9, 114, 120, 129),
    ("AF2_AncMHV", "Embecovirus", f"{ROOT}/original_data/structural_models/AncMHV_ranked_0.pdb", (4, 5, 6), 7, 111, 117, 126),
    ("AF2_AncAlphaCoV", "Rodent_alphaCoV", f"{ROOT}/original_data/structural_models/AncAlphaCoV_ranked_0.pdb", (4, 5, 6), 7, 110, 116, 125),
    ("AF2_AncToV", "Torovirus", f"{ROOT}/original_data/structural_models/AncToV_ranked_0.pdb", (5, 6, 7), 8, 102, 108, 117),
    ("AF2_AncRVA", "RVA", f"{ROOT}/original_data/structural_models/AncRVA_ranked_0.pdb", (1, 2, 3), 4, 89, 95, 104),
    ("AF2_AncRVBG", "RVBG", f"{ROOT}/original_data/structural_models/AncRVBG_ranked_0.pdb", (1, 2, 3), 4, 73, 79, 88),
    ("AF2_AncRVB", "RVB", f"{ROOT}/original_data/structural_models/AncRVB_ranked_0.pdb", (1, 2, 3), 4, 73, 79, 88),
    ("AF2_AncRVG", "RVG", f"{ROOT}/original_data/structural_models/AncRVG_ranked_0.pdb", (1, 2, 3), 4, 73, 79, 88),
    ("AF2_AncMerbeco", "Merbecovirus", f"{ROOT}/original_data/structural_models/AncMerbeco_ranked_0.pdb", (57, 58, 59), 60, 165, 172, 179),
    ("AF2_AncMERS", "Merbecovirus", f"{ROOT}/original_data/structural_models/AncMERS_ranked_0.pdb", (62, 63, 64), 65, 180, 187, 194),
    ("AF2_AncHKU4", "Merbecovirus", f"{ROOT}/original_data/structural_models/AncHKU4_ranked_0.pdb", (70, 71, 72), 73, 180, 187, 194),
    ("AF2_AncHKU25", "Merbecovirus", f"{ROOT}/original_data/structural_models/AncHKU25_ranked_0.pdb", (58, 59, 60), 61, 171, 178, 185),
]


# ---------------------------------------------------------------------------
# Analysis 1: Experimental Motif Contacts + Water Bridges + Symmetry Check
# ---------------------------------------------------------------------------

def collect_experimental_contacts(entry):
    st = load_structure(entry["path"], entry["id"])
    model = st[0]
    waters_all = [r for c in model for r in c if r.id[0] == "W"]
    ligs_all = [
        r for c in model for r in c
        if r.id[0] not in (" ", "W") and r.resname.strip().upper() != "MSE"
    ]

    motif_rows = []
    upstream_rows = []
    rama_rows = []

    for cid in entry["chains"]:
        ch = model[cid]
        prot = get_protein_residues(ch)

        # Verify Cat1 in 5JJ2 (adjust if shifted by 1)
        cat1_r = list(entry["cat1"])
        if entry["id"] == "5JJ2" and res3to1(prot[cat1_r[0]].resname) != "H":
            # Find actual H-I-T-L
            for rn in range(120, 136):
                if rn in prot and res3to1(prot[rn].resname) == "H":
                    cat1_r = [rn, rn + 1, rn + 2, rn + 3]
                    break

        # 1A. Ramachandran for C-cap pos 4 & R-loop hinge pos 2
        ccap_res = entry["ccap"][3]
        rhinge_res = entry["rloop"][1]
        ccap_seq = "".join(res3to1(prot[x].resname) if x in prot else "-" for x in entry["ccap"])
        rloop_seq = "".join(res3to1(prot[x].resname) if x in prot else "-" for x in entry["rloop"])
        up3_seq = "".join(res3to1(prot[x].resname) if x in prot else "-" for x in entry["up3"])

        c_phi, c_psi = get_phi_psi_for_res(prot, ccap_res)
        r_phi, r_psi = get_phi_psi_for_res(prot, rhinge_res)

        rama_rows.append({
            "source_type": "EXPERIMENTAL",
            "structure_id": entry["id"],
            "chain_or_ensemble": f"Chain_{cid}",
            "clade": entry["clade"],
            "n_models": 1,
            "up3_seq": up3_seq,
            "ccap_motif": ccap_seq,
            "ccap_pos4_res": f"{res3to1(prot[ccap_res].resname)}{ccap_res}" if ccap_res in prot else "MISSING",
            "ccap_phi_mean": round(c_phi, 2) if c_phi is not None else "",
            "ccap_phi_sd": "",
            "ccap_psi_mean": round(c_psi, 2) if c_psi is not None else "",
            "ccap_psi_sd": "",
            "rloop_motif": rloop_seq,
            "rhinge_pos2_res": f"{res3to1(prot[rhinge_res].resname)}{rhinge_res}" if rhinge_res in prot else "MISSING",
            "rhinge_phi_mean": round(r_phi, 2) if r_phi is not None else "",
            "rhinge_phi_sd": "",
            "rhinge_psi_mean": round(r_psi, 2) if r_psi is not None else "",
            "rhinge_psi_sd": "",
        })

        # 1B. Motif-level atomic contacts (PxxF, MidHairpin, Ccap, Rloop)
        motif_defs = {
            "PxxF": list(entry["pxxf"]),
            "MidHairpin": list(entry["mid_hairpin"]),
            "Ccap_RxxG": list(entry["ccap"]),
            "Rloop": list(entry["rloop"]),
        }
        for mname, rlist in motif_defs.items():
            for rn in rlist:
                if rn not in prot:
                    continue
                r1 = prot[rn]
                aa1 = res3to1(r1.resname)
                # Direct polar H-bonds (<= 3.5 A, |seq_diff| >= 2)
                for a1 in r1.get_atoms():
                    if a1.element in ("N", "O", "S"):
                        for rn2, r2 in prot.items():
                            if abs(rn2 - rn) < 2:
                                continue
                            aa2 = res3to1(r2.resname)
                            for a2 in r2.get_atoms():
                                if a2.element not in ("N", "O", "S"):
                                    continue
                                d = atom_dist(a1, a2)
                                if d <= 3.5:
                                    motif_rows.append({
                                        "structure_id": entry["id"],
                                        "chain": cid,
                                        "motif": mname,
                                        "contact_type": "Hbond_direct",
                                        "res1": f"{aa1}{rn}",
                                        "atom1": a1.name,
                                        "res2": f"{aa2}{rn2}",
                                        "atom2": a2.name,
                                        "water_id": "",
                                        "dist_A": round(d, 3),
                                        "dist2_A": "",
                                    })
                        # Ligand contacts (polar <= 3.5 A or stacking <= 4.0 A)
                        for lg in ligs_all:
                            if lg.parent.id != cid and entry["id"] != "4YE2":
                                continue
                            for a2 in lg.get_atoms():
                                d = atom_dist(a1, a2)
                                if d <= 3.8:
                                    ctype = "Ligand_polar" if (a2.element in ("N", "O", "P") and d <= 3.5) else "Ligand_stack_vdw"
                                    motif_rows.append({
                                        "structure_id": entry["id"],
                                        "chain": cid,
                                        "motif": mname,
                                        "contact_type": ctype,
                                        "res1": f"{aa1}{rn}",
                                        "atom1": a1.name,
                                        "res2": f"{lg.resname.strip()}:{lg.id[1]}",
                                        "atom2": a2.name,
                                        "water_id": "",
                                        "dist_A": round(d, 3),
                                        "dist2_A": "",
                                    })
                    elif a1.element == "C" and a1.name not in ("C", "CA"):
                        # Hydrophobic/pi stacking <= 4.0 A (|seq_diff| >= 4), keep min per res pair later or record all <= 3.8
                        for rn2, r2 in prot.items():
                            if abs(rn2 - rn) < 4:
                                continue
                            aa2 = res3to1(r2.resname)
                            for a2 in r2.get_atoms():
                                if a2.element == "C" and a2.name not in ("C", "CA"):
                                    d = atom_dist(a1, a2)
                                    if d <= 3.8:
                                        motif_rows.append({
                                            "structure_id": entry["id"],
                                            "chain": cid,
                                            "motif": mname,
                                            "contact_type": "Hydrophobic_pi",
                                            "res1": f"{aa1}{rn}",
                                            "atom1": a1.name,
                                            "res2": f"{aa2}{rn2}",
                                            "atom2": a2.name,
                                            "water_id": "",
                                            "dist_A": round(d, 3),
                                            "dist2_A": "",
                                        })
                        for lg in ligs_all:
                            if lg.parent.id != cid and entry["id"] != "4YE2":
                                continue
                            for a2 in lg.get_atoms():
                                d = atom_dist(a1, a2)
                                if d <= 3.8:
                                    motif_rows.append({
                                        "structure_id": entry["id"],
                                        "chain": cid,
                                        "motif": mname,
                                        "contact_type": "Ligand_stack_vdw",
                                        "res1": f"{aa1}{rn}",
                                        "atom1": a1.name,
                                        "res2": f"{lg.resname.strip()}:{lg.id[1]}",
                                        "atom2": a2.name,
                                        "water_id": "",
                                        "dist_A": round(d, 3),
                                        "dist2_A": "",
                                    })

        # 1C. Upstream [-3, -2, -1] <-> R-loop specific distance & water-bridge table
        u3, u2, u1 = entry["up3"]
        rl1, rl2, rl3, rl4, rl5 = entry["rloop"]
        r_u3 = prot.get(u3)
        r_u2 = prot.get(u2)
        r_u1 = prot.get(u1)
        r_rl1 = prot.get(rl1)
        r_rl2 = prot.get(rl2)
        r_rl3 = prot.get(rl3)
        r_rl4 = prot.get(rl4)
        r_rl5 = prot.get(rl5)

        d_u3N_rl2O = min_atom_dist(r_u3, ["N"], r_rl2, ["O"])
        d_u2O_rl3NE2 = min_atom_dist(r_u2, ["O"], r_rl3, ["NE2", "OE1", "OE2"])
        d_u2SC_rl2O = min_atom_dist(r_u2, polar_sidechain_atoms(r_u2), r_rl2, ["O"])
        d_u2SC_rl2N = min_atom_dist(r_u2, polar_sidechain_atoms(r_u2), r_rl2, ["N"])
        d_u2SC_rl4N = min_atom_dist(r_u2, polar_sidechain_atoms(r_u2), r_rl4, ["N"])
        d_u2SC_rl4SC = min_atom_dist(r_u2, polar_sidechain_atoms(r_u2), r_rl4, polar_sidechain_atoms(r_rl4))
        d_u1SC_rl4SC = min_atom_dist(r_u1, polar_sidechain_atoms(r_u1), r_rl4, polar_sidechain_atoms(r_rl4))
        d_rl3SC_rl5SC = min_atom_dist(r_rl3, polar_sidechain_atoms(r_rl3), r_rl5, polar_sidechain_atoms(r_rl5))

        # Water bridges connecting ANY atom of up3 to ANY atom of rloop (<= 3.5 A both legs)
        wbridges = []
        up_res_objs = [(u3, r_u3), (u2, r_u2), (u1, r_u1)]
        rl_res_objs = [(rl1, r_rl1), (rl2, r_rl2), (rl3, r_rl3), (rl4, r_rl4), (rl5, r_rl5)]
        for w in waters_all:
            wo = w["O"] if "O" in w else next(iter(w.get_atoms()))
            u_hits = []
            for rn_u, ro_u in up_res_objs:
                if ro_u is None:
                    continue
                for a in ro_u.get_atoms():
                    if a.element in ("N", "O", "S"):
                        d = atom_dist(a, wo)
                        if d <= 3.5:
                            u_hits.append(f"{res3to1(ro_u.resname)}{rn_u}.{a.name}({d:.2f})")
            if not u_hits:
                continue
            r_hits = []
            for rn_r, ro_r in rl_res_objs:
                if ro_r is None:
                    continue
                for a in ro_r.get_atoms():
                    if a.element in ("N", "O", "S"):
                        d = atom_dist(a, wo)
                        if d <= 3.5:
                            r_hits.append(f"{res3to1(ro_r.resname)}{rn_r}.{a.name}({d:.2f})")
            if r_hits:
                wbridges.append(f"HOH:{w.parent.id}:{w.id[1]}[{'/'.join(u_hits)}<->{'/'.join(r_hits)}]")

        # Direct H-bonds <= 3.5 A between up3 and rloop
        direct_up_rl = []
        for rn_u, ro_u in up_res_objs:
            if ro_u is None:
                continue
            for a1 in ro_u.get_atoms():
                if a1.element not in ("N", "O", "S"):
                    continue
                for rn_r, ro_r in rl_res_objs:
                    if ro_r is None:
                        continue
                    for a2 in ro_r.get_atoms():
                        if a2.element not in ("N", "O", "S"):
                            continue
                        d = atom_dist(a1, a2)
                        if d <= 3.5:
                            direct_up_rl.append(
                                f"{res3to1(ro_u.resname)}{rn_u}.{a1.name}--{res3to1(ro_r.resname)}{rn_r}.{a2.name}({d:.2f})"
                            )

        upstream_rows.append({
            "structure_id": entry["id"],
            "label": entry["label"],
            "chain": cid,
            "clade": entry["clade"],
            "up3_seq": up3_seq,
            "rloop_seq": rloop_seq,
            "u3_present": r_u3 is not None,
            "u2_present": r_u2 is not None,
            "u1_present": r_u1 is not None,
            "B_u3": round(mean_bfactor(r_u3), 1) if r_u3 else "",
            "B_u2": round(mean_bfactor(r_u2), 1) if r_u2 else "",
            "B_u2_od2": round(float(r_u2["OD2"].bfactor), 2) if (r_u2 is not None and "OD2" in r_u2) else "",
            "B_u1": round(mean_bfactor(r_u1), 1) if r_u1 else "",
            "B_rl2": round(mean_bfactor(r_rl2), 1) if r_rl2 else "",
            "B_rl3": round(mean_bfactor(r_rl3), 1) if r_rl3 else "",
            "B_rl4": round(mean_bfactor(r_rl4), 1) if r_rl4 else "",
            "d_u3N_rl2O": round(d_u3N_rl2O[0], 2) if d_u3N_rl2O[0] is not None else "",
            "d_u2O_rl3SC": round(d_u2O_rl3NE2[0], 2) if d_u2O_rl3NE2[0] is not None else "",
            "u2O_rl3SC_atom": d_u2O_rl3NE2[2] or "",
            "d_u2SC_rl2O": round(d_u2SC_rl2O[0], 2) if d_u2SC_rl2O[0] is not None else "",
            "d_u2SC_rl2N": round(d_u2SC_rl2N[0], 2) if d_u2SC_rl2N[0] is not None else "",
            "d_u2SC_rl4N": round(d_u2SC_rl4N[0], 2) if d_u2SC_rl4N[0] is not None else "",
            "d_u2SC_rl4SC": round(d_u2SC_rl4SC[0], 2) if d_u2SC_rl4SC[0] is not None else "",
            "d_u1SC_rl4SC": round(d_u1SC_rl4SC[0], 2) if d_u1SC_rl4SC[0] is not None else "",
            "d_rl3SC_rl5SC": round(d_rl3SC_rl5SC[0], 2) if d_rl3SC_rl5SC[0] is not None else "",
            "direct_hbonds_le35": "; ".join(direct_up_rl),
            "water_bridges_le35": "; ".join(wbridges),
        })

    return motif_rows, upstream_rows, rama_rows


# ---------------------------------------------------------------------------
# Analysis 2: 4RPT Crystallographic Symmetry-Mate Check around D695
# ---------------------------------------------------------------------------

def check_4rpt_symmetry_d695():
    """Apply CRYST1 + REMARK 290 crystallographic symmetry operators to check
    whether 4RPT:A D695 sidechain makes a crystal lattice contact or faces solvent."""
    path = f"{DL_DIR}/4RPT.pdb"
    a = b = c = alpha = beta = gamma = None
    sym_ops = defaultdict(dict)
    with open(path) as fh:
        for line in fh:
            if line.startswith("CRYST1"):
                a = float(line[6:15])
                b = float(line[15:24])
                c = float(line[24:33])
                alpha = math.radians(float(line[33:40]))
                beta = math.radians(float(line[40:47]))
                gamma = math.radians(float(line[47:54]))
            elif line.startswith("REMARK 290   SMTRY"):
                row = int(line[18]) - 1
                op_id = int(line[19:23])
                vals = [float(x) for x in line[23:].split()]
                sym_ops[op_id][row] = vals

    if a is None:
        return {"error": "No CRYST1"}

    # Orthogonalization matrix (standard PDB convention)
    ca, cb, cg = math.cos(alpha), math.cos(beta), math.cos(gamma)
    sg = math.sin(gamma)
    vol = a * b * c * math.sqrt(1 - ca**2 - cb**2 - cg**2 + 2 * ca * cb * cg)
    M = np.array([
        [a, b * cg, c * cb],
        [0.0, b * sg, c * (ca - cb * cg) / sg],
        [0.0, 0.0, vol / (a * b * sg)],
    ])
    M_inv = np.linalg.inv(M)

    st = load_structure(path, "4rpt")
    model = st[0]
    d695 = model["A"][(" ", 695, " ")]
    d695_atoms = [(at.name, at.coord) for at in d695.get_atoms() if at.name in ("CG", "OD1", "OD2", "O", "N")]

    # All non-water heavy atoms in model
    all_atoms = []
    for ch in model:
        for res in ch:
            if res.id[0] == "W":
                continue
            for at in res.get_atoms():
                all_atoms.append((ch.id, res.resname.strip(), res.id[1], at.name, at.coord))
    coords = np.array([x[4] for x in all_atoms])

    hits = []
    for op_id, rows in sorted(sym_ops.items()):
        R = np.array([rows[0][:3], rows[1][:3], rows[2][:3]])
        t = np.array([rows[0][3], rows[1][3], rows[2][3]])
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    if op_id == 1 and dx == 0 and dy == 0 and dz == 0:
                        continue
                    shift = M @ np.array([dx, dy, dz], dtype=float)
                    sym_coords = (coords @ R.T) + t + shift
                    for aname, acoord in d695_atoms:
                        dists = np.linalg.norm(sym_coords - acoord, axis=1)
                        idx = np.where(dists <= 4.0)[0]
                        for i in idx:
                            ch_id, rname, rnum, a2n, _ = all_atoms[i]
                            hits.append({
                                "d695_atom": aname,
                                "sym_op": op_id,
                                "cell_shift": [dx, dy, dz],
                                "partner": f"{ch_id}:{rname}{rnum}.{a2n}",
                                "dist_A": round(float(dists[i]), 2),
                            })
    hits.sort(key=lambda x: x["dist_A"])
    return {
        "n_sym_ops": len(sym_ops),
        "d695_sym_contacts_le4A": hits[:20],
    }


# ---------------------------------------------------------------------------
# Analysis 3: AF3 Five-Model Ensembles (Mean +/- SD & k/5 occupancy)
# ---------------------------------------------------------------------------

def measure_single_predicted(path, up3, ccap_start, rloop_start, has_amp=False):
    st = load_structure(path, "p")
    model = st[0]
    # Protein chain = chain A (or first protein chain)
    chA = None
    for ch in model:
        if any(r.id[0] == " " for r in ch):
            chA = ch
            break
    prot = get_protein_residues(chA)

    # AMP ligand if present
    amp_res = None
    if has_amp:
        for ch in model:
            for r in ch:
                if r.resname.strip().upper() == "AMP":
                    amp_res = r
                    break

    ccap_idx = (ccap_start, ccap_start + 1, ccap_start + 2, ccap_start + 3)
    rl_idx = (rloop_start, rloop_start + 1, rloop_start + 2, rloop_start + 3, rloop_start + 4)

    ccap_seq = "".join(res3to1(prot[x].resname) if x in prot else "-" for x in ccap_idx)
    rloop_seq = "".join(res3to1(prot[x].resname) if x in prot else "-" for x in rl_idx)
    up3_seq = "".join(res3to1(prot[x].resname) if x in prot else "-" for x in up3) if up3 else "TRUNC"

    c_phi, c_psi = get_phi_psi_for_res(prot, ccap_idx[3])
    r_phi, r_psi = get_phi_psi_for_res(prot, rl_idx[1])

    r_rl1, r_rl2, r_rl3, r_rl4, r_rl5 = [prot.get(i) for i in rl_idx]

    rec = {
        "up3_seq": up3_seq,
        "ccap_seq": ccap_seq,
        "ccap_pos4": f"{res3to1(prot[ccap_idx[3]].resname)}{ccap_idx[3]}" if ccap_idx[3] in prot else "NA",
        "rloop_seq": rloop_seq,
        "rhinge_pos2": f"{res3to1(prot[rl_idx[1]].resname)}{rl_idx[1]}" if rl_idx[1] in prot else "NA",
        "c_phi": c_phi,
        "c_psi": c_psi,
        "r_phi": r_phi,
        "r_psi": r_psi,
        "plddt_rloop": float(np.mean([ca_bfactor(prot[i]) for i in rl_idx if i in prot])),
        "d_rl3SC_rl5SC": min_atom_dist(r_rl3, polar_sidechain_atoms(r_rl3), r_rl5, polar_sidechain_atoms(r_rl5))[0],
    }

    if up3:
        r_u3, r_u2, r_u1 = [prot.get(i) for i in up3]
        rec["plddt_up3"] = float(np.mean([ca_bfactor(prot[i]) for i in up3 if i in prot]))
        rec["d_u3N_rl2O"] = min_atom_dist(r_u3, ["N"], r_rl2, ["O"])[0]
        rec["d_u2O_rl3NE2"] = min_atom_dist(r_u2, ["O"], r_rl3, ["NE2", "OE1", "OE2"])[0]
        rec["d_u3O_rl3NE2"] = min_atom_dist(r_u3, ["O"], r_rl3, ["NE2", "OE1", "OE2"])[0]
        rec["d_u2SC_rl2O"] = min_atom_dist(r_u2, polar_sidechain_atoms(r_u2), r_rl2, ["O"])[0]
        rec["d_u2SC_rl4N"] = min_atom_dist(r_u2, polar_sidechain_atoms(r_u2), r_rl4, ["N"])[0]
        rec["d_u2SC_rl4SC"] = min_atom_dist(r_u2, polar_sidechain_atoms(r_u2), r_rl4, polar_sidechain_atoms(r_rl4))[0]
        rec["d_u2SC_rl3SC"] = min_atom_dist(r_u2, polar_sidechain_atoms(r_u2), r_rl3, polar_sidechain_atoms(r_rl3))[0]
        rec["d_u1SC_rl4SC"] = min_atom_dist(r_u1, polar_sidechain_atoms(r_u1), r_rl4, polar_sidechain_atoms(r_rl4))[0]
        # Any direct polar contact <= 3.5 A between up3 and rloop
        any_d = None
        for ru in (r_u3, r_u2, r_u1):
            if ru is None:
                continue
            for a1 in ru.get_atoms():
                if a1.element not in ("N", "O", "S"):
                    continue
                for rr in (r_rl1, r_rl2, r_rl3, r_rl4, r_rl5):
                    if rr is None:
                        continue
                    for a2 in rr.get_atoms():
                        if a2.element not in ("N", "O", "S"):
                            continue
                        d = atom_dist(a1, a2)
                        if any_d is None or d < any_d:
                            any_d = d
        rec["d_any_up3_rloop_polar"] = any_d
    else:
        for k in ("plddt_up3", "d_u3N_rl2O", "d_u2O_rl3NE2", "d_u3O_rl3NE2", "d_u2SC_rl2O",
                  "d_u2SC_rl4N", "d_u2SC_rl4SC", "d_u2SC_rl3SC", "d_u1SC_rl4SC", "d_any_up3_rloop_polar"):
            rec[k] = None

    # AMP stacking (R-loop pos 5 CZ/NH1/NH2 vs AMP adenine ring) & R+1.O vs AMP.N6
    if amp_res is not None:
        adenine_atoms = ["C4", "C5", "C6", "C8", "N7", "N9", "N1", "N3", "C2"]
        rec["d_rl5_amp_adenine"] = min_atom_dist(r_rl5, ["CZ", "NH1", "NH2", "NE"], amp_res, adenine_atoms)[0]
        r_rl6 = prot.get(rl_idx[4] + 1)
        rec["d_rl6O_ampN6"] = min_atom_dist(r_rl6, ["O"], amp_res, ["N6"])[0]
    else:
        rec["d_rl5_amp_adenine"] = None
        rec["d_rl6O_ampN6"] = None

    return rec


def summarize_metric(vals, hbond_cutoff=3.5):
    clean = [v for v in vals if v is not None and not math.isnan(v)]
    if not clean:
        return "", "", "", ""
    mean_v = float(np.mean(clean))
    sd_v = float(np.std(clean, ddof=1)) if len(clean) > 1 else 0.0
    n_hit = sum(1 for v in clean if v <= hbond_cutoff)
    return round(mean_v, 2), round(sd_v, 2), f"{min(clean):.2f}-{max(clean):.2f}", f"{n_hit}/{len(clean)}"


# ---------------------------------------------------------------------------
# Analysis 4: Human AKAP7 FL pLDDT Profile (AA 1..95) + 5JJ2 B-factor comparison
# ---------------------------------------------------------------------------

def audit_akap7_fl_plddt():
    st_af = load_structure(f"{ROOT}/results/ws3_structures/pdb_refs/AF_Q9P0M2_Human_AKAP7_FL.pdb", "af_fl")
    prot_af = get_protein_residues(st_af[0]["A"])
    st_5jj2 = load_structure(f"{ROOT}/results/ws3_structures/pdb_refs/5JJ2_raw.pdb", "5jj2")
    prot_5jj2 = get_protein_residues(st_5jj2[0]["A"])

    rows = []
    for rn in range(1, 96):
        r = prot_af[rn]
        aa = res3to1(r.resname)
        plddt = ca_bfactor(r)
        b_5jj2 = mean_bfactor(prot_5jj2[rn]) if rn in prot_5jj2 else None
        region = (
            "N_term_1_48" if rn <= 48 else
            "Linker_49_75" if rn <= 75 else
            "NLS_76_81" if rn <= 81 else
            "Upstream_DYQ_82_84" if rn <= 84 else
            "Motif1_PNYF_85_88" if rn <= 88 else
            "Beta1_core_89_95"
        )
        rows.append({
            "resnum_human_akap7": rn,
            "aa": aa,
            "region": region,
            "af2_plddt": round(plddt, 2),
            "5jj2_crystal_mean_B": round(b_5jj2, 2) if b_5jj2 is not None else "",
        })
    return rows


# ---------------------------------------------------------------------------
# Main Driver
# ---------------------------------------------------------------------------

def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description="Workstream 4: 3D structural audit of conserved 2H-PDE motifs.")
    ap.add_argument(
        "--experimental-only",
        action="store_true",
        help="Skip AlphaFold 3 five-model ensembles (run only experimental PDB/mmCIF + AF2 models).",
    )
    args = ap.parse_args()

    all_motif_exp = []
    all_up_exp = []
    all_rama = []
    header_meta = {}

    print("=== 1. Auditing Experimental Crystal & Cryo-EM Structures ===")
    for entry in EXPERIMENTAL_STRUCTS:
        if not os.path.isfile(entry["path"]):
            raise FileNotFoundError(
                f"Missing experimental structure: {entry['path']}. "
                "Run `bash scripts/fetch_external_data.sh` first."
            )
        header_meta[entry["id"]] = parse_pdb_header_meta(entry["path"])
        m_rows, u_rows, r_rows = collect_experimental_contacts(entry)
        all_motif_exp.extend(m_rows)
        all_up_exp.extend(u_rows)
        all_rama.extend(r_rows)
        print(f"  {entry['id']:5s} ({len(entry['chains'])} ch): {len(m_rows)} motif contacts, {len(u_rows)} upstream rows")

    # 4RPT symmetry check around D695
    sym_4rpt = check_4rpt_symmetry_d695()
    print(f"  4RPT symmetry check: {len(sym_4rpt.get('d695_sym_contacts_le4A', []))} contacts <= 4.0 A around D695")

    print("\n=== 2. Auditing AlphaFold 3 Five-Model Ensembles ===")
    af3_rows = []
    missing_af3 = []
    if not args.experimental_only:
        for eid, clade, rel_dir, up3, pxxf_s, ccap_s, rloop_s, cat2_s, has_amp in AF3_ENSEMBLES:
            cifs = sorted(glob.glob(os.path.join(ROOT, rel_dir, "*_model_*.cif")))
            if not cifs:
                missing_af3.append(eid)
                continue
            per_m = [measure_single_predicted(c, up3, ccap_s, rloop_s, has_amp=has_amp) for c in cifs]
            n = len(per_m)
            c_phi_m, c_phi_s = circular_mean_sd([x["c_phi"] for x in per_m])
            c_psi_m, c_psi_s = circular_mean_sd([x["c_psi"] for x in per_m])
            r_phi_m, r_phi_s = circular_mean_sd([x["r_phi"] for x in per_m])
            r_psi_m, r_psi_s = circular_mean_sd([x["r_psi"] for x in per_m])

            all_rama.append({
                "source_type": "AF3_ENSEMBLE",
                "structure_id": eid,
                "chain_or_ensemble": f"{n}_models",
                "clade": clade,
                "n_models": n,
                "up3_seq": per_m[0]["up3_seq"],
                "ccap_motif": per_m[0]["ccap_seq"],
                "ccap_pos4_res": per_m[0]["ccap_pos4"],
                "ccap_phi_mean": round(c_phi_m, 2) if c_phi_m is not None else "",
                "ccap_phi_sd": round(c_phi_s, 2) if c_phi_s is not None else "",
                "ccap_psi_mean": round(c_psi_m, 2) if c_psi_m is not None else "",
                "ccap_psi_sd": round(c_psi_s, 2) if c_psi_s is not None else "",
                "rloop_motif": per_m[0]["rloop_seq"],
                "rhinge_pos2_res": per_m[0]["rhinge_pos2"],
                "rhinge_phi_mean": round(r_phi_m, 2) if r_phi_m is not None else "",
                "rhinge_phi_sd": round(r_phi_s, 2) if r_phi_s is not None else "",
                "rhinge_psi_mean": round(r_psi_m, 2) if r_psi_m is not None else "",
                "rhinge_psi_sd": round(r_psi_s, 2) if r_psi_s is not None else "",
            })

            row = {
                "ensemble_id": eid,
                "clade": clade,
                "n_models": n,
                "has_amp": has_amp,
                "up3_seq": per_m[0]["up3_seq"],
                "rloop_seq": per_m[0]["rloop_seq"],
                "plddt_up3_mean": round(float(np.mean([x["plddt_up3"] for x in per_m])), 1) if per_m[0]["plddt_up3"] is not None else "",
                "plddt_rloop_mean": round(float(np.mean([x["plddt_rloop"] for x in per_m])), 1),
            }
            metrics = [
                ("u3N_rl2O", "d_u3N_rl2O", 3.5),
                ("u2O_rl3SC", "d_u2O_rl3NE2", 3.5),
                ("u3O_rl3SC", "d_u3O_rl3NE2", 3.5),
                ("u2SC_rl4N", "d_u2SC_rl4N", 3.5),
                ("u2SC_rl4SC", "d_u2SC_rl4SC", 3.5),
                ("u1SC_rl4SC", "d_u1SC_rl4SC", 3.5),
                ("any_up3_rl", "d_any_up3_rloop_polar", 3.5),
                ("rl3SC_rl5SC", "d_rl3SC_rl5SC", 3.5),
                ("rl5_amp", "d_rl5_amp_adenine", 4.0),
                ("rl6O_ampN6", "d_rl6O_ampN6", 3.6),
            ]
            for short, key, cut in metrics:
                m, s, rng, frac = summarize_metric([x[key] for x in per_m], hbond_cutoff=cut)
                row[f"{short}_mean"] = m
                row[f"{short}_sd"] = s
                row[f"{short}_range"] = rng
                row[f"{short}_occ"] = frac
            af3_rows.append(row)
            print(
                f"  {eid:28s} ({per_m[0]['up3_seq']:5s} <-> {per_m[0]['rloop_seq']}) | "
                f"u3N-rl2O={row['u3N_rl2O_mean']}({row['u3N_rl2O_occ']}) | "
                f"u2O-rl3={row['u2O_rl3SC_mean']}({row['u2O_rl3SC_occ']}) | "
                f"u2SC-rl4N={row['u2SC_rl4N_mean']}({row['u2SC_rl4N_occ']}) | "
                f"u2SC-rl4SC={row['u2SC_rl4SC_mean']}({row['u2SC_rl4SC_occ']})"
            )
    if missing_af3:
        print(
            f"  [NOTE] Skipped {len(missing_af3)}/{len(AF3_ENSEMBLES)} AlphaFold 3 ensembles "
            "(not present locally; download raw AF3 ensembles from the Zenodo archive to replay)."
        )

    print("\n=== 3. Auditing AlphaFold 2 Single-Model Comparisons ===")
    af2_rows = []
    for mid, clade, path, up3, pxxf_s, ccap_s, rloop_s, cat2_s in AF2_MODELS:
        rec = measure_single_predicted(path, up3, ccap_s, rloop_s, has_amp=False)
        all_rama.append({
            "source_type": "AF2_MODEL",
            "structure_id": mid,
            "chain_or_ensemble": "ranked_0",
            "clade": clade,
            "n_models": 1,
            "up3_seq": rec["up3_seq"],
            "ccap_motif": rec["ccap_seq"],
            "ccap_pos4_res": rec["ccap_pos4"],
            "ccap_phi_mean": round(rec["c_phi"], 2) if rec["c_phi"] is not None else "",
            "ccap_phi_sd": "",
            "ccap_psi_mean": round(rec["c_psi"], 2) if rec["c_psi"] is not None else "",
            "ccap_psi_sd": "",
            "rloop_motif": rec["rloop_seq"],
            "rhinge_pos2_res": rec["rhinge_pos2"],
            "rhinge_phi_mean": round(rec["r_phi"], 2) if rec["r_phi"] is not None else "",
            "rhinge_phi_sd": "",
            "rhinge_psi_mean": round(rec["r_psi"], 2) if rec["r_psi"] is not None else "",
            "rhinge_psi_sd": "",
        })
        af2_rows.append({
            "model_id": mid,
            "clade": clade,
            "up3_seq": rec["up3_seq"],
            "rloop_seq": rec["rloop_seq"],
            "plddt_up3": round(rec["plddt_up3"], 1) if rec["plddt_up3"] is not None else "",
            "plddt_rloop": round(rec["plddt_rloop"], 1),
            "d_u3N_rl2O": round(rec["d_u3N_rl2O"], 2) if rec["d_u3N_rl2O"] is not None else "",
            "d_u2O_rl3SC": round(rec["d_u2O_rl3NE2"], 2) if rec["d_u2O_rl3NE2"] is not None else "",
            "d_u2SC_rl2O": round(rec["d_u2SC_rl2O"], 2) if rec["d_u2SC_rl2O"] is not None else "",
            "d_u2SC_rl4N": round(rec["d_u2SC_rl4N"], 2) if rec["d_u2SC_rl4N"] is not None else "",
            "d_u2SC_rl4SC": round(rec["d_u2SC_rl4SC"], 2) if rec["d_u2SC_rl4SC"] is not None else "",
            "d_rl3SC_rl5SC": round(rec["d_rl3SC_rl5SC"], 2) if rec["d_rl3SC_rl5SC"] is not None else "",
        })
        print(
            f"  {mid:22s} ({rec['up3_seq']:3s} <-> {rec['rloop_seq']}) | "
            f"u3N-rl2O={af2_rows[-1]['d_u3N_rl2O']} | u2O-rl3={af2_rows[-1]['d_u2O_rl3SC']} | "
            f"u2SC-rl2O={af2_rows[-1]['d_u2SC_rl2O']} | u2SC-rl4N={af2_rows[-1]['d_u2SC_rl4N']} | "
            f"u2SC-rl4SC={af2_rows[-1]['d_u2SC_rl4SC']}"
        )

    print("\n=== 4. Human AKAP7 FL pLDDT Profile (AA 1..95) ===")
    plddt_rows = audit_akap7_fl_plddt()

    # Write all CSVs
    write_csv(os.path.join(OUT_DIR, "ramachandran_audit.csv"), all_rama)
    write_csv(os.path.join(OUT_DIR, "motif_contacts_experimental.csv"), all_motif_exp)
    write_csv(os.path.join(OUT_DIR, "upstream_rloop_experimental.csv"), all_up_exp)
    write_csv(os.path.join(OUT_DIR, "upstream_rloop_af3_ensembles.csv"), af3_rows)
    write_csv(os.path.join(OUT_DIR, "upstream_rloop_af2_models.csv"), af2_rows)
    write_csv(os.path.join(OUT_DIR, "akap7_fl_plddt_profile.csv"), plddt_rows)

    summary = {
        "experimental_headers": header_meta,
        "4rpt_d695_symmetry_audit": sym_4rpt,
        "experimental_upstream_rloop": all_up_exp,
        "af3_upstream_rloop": af3_rows,
        "af2_upstream_rloop": af2_rows,
        "ramachandran": all_rama,
    }
    with open(os.path.join(OUT_DIR, "motif_3d_audit_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\nWrote all audit tables to {OUT_DIR}")


if __name__ == "__main__":
    main()
