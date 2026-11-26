#!/usr/bin/env python3
"""
Workstream 3 - Step 3: RVBactive (GU_391303) vs RVGinactive (NC_021589)
Active-Site Geometry, Substrate-Cleft Electrostatics, and Substitution Forensics.

Superimposes all RVB/RVG AF2 models + crystal references (2VFK+AMP, 2VFY, 4RPT+MLI,
5AF2, 4Z5V) onto 2VFK_HsAKAP7_AMP (retaining bound AMP A1293 coordinates) and also
superimposes RVB/G models directly onto AncRVBG for high-precision cleft RMSD.
Cross-references every cleft substitution (<=6A, <=8A, <=10A of catalytic His & AMP)
against RVBG_AKAP.fasta clade conservation and FastML posterior probabilities.
"""

import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
ORIG_STRUCT_DIR = REPO_ROOT / "original_data" / "structural_models"
RVBG_FASTA = REPO_ROOT / "original_data" / "phylogenetics" / "RVBG_AKAP.fasta"
RVBG_PROB = REPO_ROOT / "original_data" / "ancestral_reconstructions" / "RVBG_outFile_prob_marginal.txt"

OUT_DIR = REPO_ROOT / "results" / "ws3_structures"
PDB_REF_DIR = OUT_DIR / "pdb_refs"
SUP_DIR = OUT_DIR / "superposed_rvbg"
SUP_DIR.mkdir(parents=True, exist_ok=True)

# Standard physicochemical tables
CHARGE_PH74 = {"K": 1, "R": 1, "D": -1, "E": -1}  # His tracked separately
KD_HYDROPATHY = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
# Zamyatnin (1972) amino acid residue volumes (A^3)
AA_VOLUME = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7,
    "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2,
    "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9,
    "Y": 193.6, "W": 227.8,
}

AMP_PHOSPHATE = {"P", "O1P", "O2P", "O3P", "OP1", "OP2", "OP3"}
AMP_RIBOSE = {"O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'"}
AMP_ADENINE = {"N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"}

MODELS_TO_ANALYZE = [
    ("2VFK_HsAKAP7_AMP", PDB_REF_DIR / "2VFK_HsAKAP7_AMP.pdb", "crystal_host"),
    ("2VFY_HsAKAP7_apo", PDB_REF_DIR / "2VFY_HsAKAP7_apo.pdb", "crystal_host"),
    ("4RPT_RVA_VP3", PDB_REF_DIR / "4RPT_RVA_VP3.pdb", "crystal_RVA"),
    ("5AF2_RVA_VP3", PDB_REF_DIR / "5AF2_RVA_VP3.pdb", "crystal_RVA"),
    ("4Z5V_MHV_NS2", PDB_REF_DIR / "4Z5V_MHV_NS2.pdb", "crystal_Embeco"),
    ("AncRVBG", ORIG_STRUCT_DIR / "AncRVBG_ranked_0.pdb", "RVBG_anc"),
    ("AncRVB", ORIG_STRUCT_DIR / "AncRVB_ranked_0.pdb", "RVB_anc"),
    ("RVBactive_GU_391303", ORIG_STRUCT_DIR / "RVBactive_GU_391303_ranked_0.pdb", "RVB_active"),
    ("AncRVG", ORIG_STRUCT_DIR / "AncRVG_ranked_0.pdb", "RVG_anc"),
    ("AncRVG_chicken", ORIG_STRUCT_DIR / "AncRVG_chicken_ranked_0.pdb", "RVG_chicken_anc"),
    ("AncRVG_waterbird", ORIG_STRUCT_DIR / "AncRVG_waterbird_ranked_0.pdb", "RVG_waterbird_anc"),
    ("RVGinactive_NC_021589", ORIG_STRUCT_DIR / "RVGinactive_NC_021589_ranked_0.pdb", "RVG_inactive"),
]

# Clade groupings in RVBG_AKAP.fasta (verified from RVBG_outTreeFileAncestor.txt)
RVBG_FASTA_CLADES = {
    "RVB_clade": {
        "NC_021551", "GU391303", "EU490417", "JQ904184", "GU377226", "JQ904185",
        "KP753136", "GU377215", "EU490416", "MK379278", "KR052716", "KU744406",
        "MG272129", "LC185664", "LC185667", "LC185665", "KY689689", "LC185668",
        "LC185660", "MZ327690",
    },
    "RVG_waterbird": {"MT894415", "MW388695"},
    "RVG_chicken_basal_HMS": {"MH453852"},
    "RVG_chicken_HMN_inactive": {"NC_021589", "KJ752086", "KY689678"},
    "RVG_chicken_HMR_sister": {"KC876012", "MF768266"},
}


def parse_usalign_with_matrix(mob_pdb: Path, ref_pdb: Path, mat_path: Path):
    """Run USalign with -m matrix output and parse alignment strings + rigid transform (t, U)."""
    cmd = ["USalign", "-mol", "prot", str(mob_pdb), str(ref_pdb), "-m", str(mat_path)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out = res.stdout

    # Parse alignment lines (last 3 non-empty lines before '#Total CPU time')
    lines = out.splitlines()
    aln_idx = None
    for i, line in enumerate(lines):
        if line.startswith('(":" denotes residue pairs'):
            aln_idx = i + 1
            break
    assert aln_idx is not None, f"Could not find alignment block in USalign output:\n{out}"
    seq1_aln = lines[aln_idx].strip()
    mid_aln = lines[aln_idx + 1]
    seq2_aln = lines[aln_idx + 2].strip()

    rmsd_m = re.search(r"RMSD=\s*([0-9.]+)", out)
    rmsd_reported = float(rmsd_m.group(1)) if rmsd_m else np.nan

    # Parse matrix file: rows 0, 1, 2 have t[i], u[i][0], u[i][1], u[i][2]
    t = np.zeros(3, dtype=np.float64)
    U = np.zeros((3, 3), dtype=np.float64)
    with open(mat_path) as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) == 5 and parts[0] in ("0", "1", "2"):
                row_i = int(parts[0])
                t[row_i] = float(parts[1])
                U[row_i, 0] = float(parts[2])
                U[row_i, 1] = float(parts[3])
                U[row_i, 2] = float(parts[4])

    return t, U, seq1_aln, mid_aln, seq2_aln, rmsd_reported


def load_std_residues(pdb_path: Path):
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("s", str(pdb_path))
    model = next(struct.get_models())
    chain = next(model.get_chains())
    residues = [r for r in chain if r.id[0] == " " and "CA" in r]
    return struct, residues


def apply_transform(struct, t, U):
    """Apply USalign transform X_new = t + U @ X to every atom in place."""
    for atom in struct.get_atoms():
        c = atom.get_coord().astype(np.float64)
        atom.set_coord((t + U @ c).astype(np.float32))


def map_aligned_residues(mob_res, ref_res, seq1_aln, mid_aln, seq2_aln):
    """Return list of (mob_res_obj, ref_res_obj, align_symbol) for structurally aligned pairs."""
    i1 = 0
    i2 = 0
    pairs = []
    for c1, m, c2 in zip(seq1_aln, mid_aln, seq2_aln):
        r1 = None
        r2 = None
        if c1 != "-":
            r1 = mob_res[i1]
            i1 += 1
        if c2 != "-":
            r2 = ref_res[i2]
            i2 += 1
        if r1 is not None and r2 is not None:
            pairs.append((r1, r2, m))
    assert i1 == len(mob_res), f"Seq1 mismatch: {i1} vs {len(mob_res)}"
    assert i2 == len(ref_res), f"Seq2 mismatch: {i2} vs {len(ref_res)}"
    return pairs


def load_ligand_atoms(raw_pdb: Path, resname: str, chain_id: str = "A"):
    """Load heavy atoms of a HETATM ligand from raw PDB."""
    atoms = {}
    with open(raw_pdb) as fh:
        for line in fh:
            if line.startswith("HETATM"):
                rname = line[17:20].strip()
                ch = line[21]
                alt = line[16]
                aname = line[12:16].strip()
                elem = line[76:78].strip()
                if rname == resname and ch == chain_id and alt in (" ", "A") and elem != "H":
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    atoms[aname] = np.array([x, y, z], dtype=np.float64)
    return atoms


def heavy_atom_coords(res):
    return np.array(
        [a.get_coord() for a in res.get_atoms() if (a.element or "").strip().upper() != "H"],
        dtype=np.float64,
    )


def min_dist_sets(coords_a: np.ndarray, coords_b: np.ndarray) -> float:
    diff = coords_a[:, None, :] - coords_b[None, :, :]
    return float(np.sqrt(np.min(np.sum(diff * diff, axis=-1))))


def parse_fastml_rvbg_probs(prob_path: Path):
    """Parse normalized marginal posterior probabilities (block 2 CSV: row sum ~ 1.0)
    from RVBG_outFile_prob_marginal.txt for key ancestral nodes."""
    target_nodes = {"N1", "N2", "N3", "N4", "N5", "N6", "N7", "N9"}
    probs = {}
    aa_cols = None
    in_csv = False
    with open(prob_path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("node,site,"):
                aa_cols = s.split(",")[2:]
                in_csv = True
                continue
            if in_csv and aa_cols is not None:
                parts = s.split(",")
                if len(parts) != 2 + len(aa_cols):
                    in_csv = False
                    continue
                node = parts[0]
                if node not in target_nodes:
                    continue
                vals = np.array([float(x) for x in parts[2:]], dtype=float)
                # Only retain the normalized marginal posterior block (all values in [0,1], sum ~ 1.0)
                if np.all(vals >= 0.0) and abs(float(np.sum(vals)) - 1.0) < 0.02:
                    site = int(parts[1])
                    order = np.argsort(vals)[::-1]
                    top3 = [(aa_cols[i], float(vals[i])) for i in order[:3]]
                    probs[(site, node)] = (top3[0][0], top3[0][1], top3)
    assert len(probs) > 0, "Failed to parse normalized marginal posteriors from FastML file!"
    return probs


def build_rvbg_column_map(fasta_records, model_seqs):
    """Map every RVB/G AF2 model residue (1-based) to RVBG_AKAP.fasta alignment column (1..116).

    RVBG_AKAP.fasta has 116 columns; the only internal gap across all viral sequences is col 95
    (present in chicken RVG: AncRVG_chicken & RVGinactive_NC_021589 -> 116 aa;
    absent in AncRVBG, AncRVB, AncRVG, RVBactive -> 115 aa with trailing X at col 116;
    absent at col 95 AND 94/116 in AncRVG_waterbird -> 114 aa).
    We use pairwise alignment to exact RVBG_AKAP.fasta columns (verified character-for-character!).
    """
    # Exact alignment columns for the 7 models:
    # Let's align each model sequence cleanly to RVGinactive_NC_021589 (which is 116 aa, ungapped in RVBG_AKAP.fasta!)
    from Bio.Align import PairwiseAligner
    ref_aln_seq = str(fasta_records["NC_021589"].seq)
    assert len(ref_aln_seq) == 116 and "-" not in ref_aln_seq and "X" not in ref_aln_seq

    # Check exact sequence match of NC_021589 and GU391303 against RVBG_AKAP.fasta
    assert model_seqs["RVGinactive_NC_021589"] == ref_aln_seq, "RVGinactive seq differs from RVBG_AKAP.fasta NC_021589!"
    gu_fasta = str(fasta_records["GU391303"].seq).rstrip("X")
    assert model_seqs["RVBactive_GU_391303"] == gu_fasta, "RVBactive seq differs from RVBG_AKAP.fasta GU391303!"

    # Map each model seq to alignment columns 1..116 via global alignment with high gap open penalty
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 3.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -8.0
    aligner.extend_gap_score = -1.0

    # Better yet: use exact known ungapped alignment structure of RVBG_AKAP.fasta!
    # Check where gaps occur in RVBG_AKAP.fasta across all 28 viral sequences:
    col_maps = {}
    for mname, mseq in model_seqs.items():
        if mname == "RVGinactive_NC_021589":
            col_maps[mname] = {i + 1: i + 1 for i in range(116)}
        elif mname == "AncRVG_chicken":
            assert len(mseq) == 116
            col_maps[mname] = {i + 1: i + 1 for i in range(116)}
        elif len(mseq) == 115:
            # Verify RVB/AncRVBG/AncRVB/AncRVG have 115 residues matching cols 1..115 (col 116 is trailing X in RVBG_AKAP.fasta!)
            # Wait: check whether col 95 is gapped or col 116 is trailing!
            # In RVBG_AKAP.fasta: GU391303 has len 116 ending in 'X', NO internal gaps!
            # Check Motif 1 (H16) and Motif 2 (H88) positions!
            assert mseq[15] == "H" and mseq[87] == "H", f"{mname}: H16={mseq[15]}, H88={mseq[87]}"
            col_maps[mname] = {i + 1: i + 1 for i in range(115)}
        elif mname == "AncRVG_waterbird":
            # In RVBG_AKAP.fasta, MT894415 & MW388695 have '-' at col 95 (1-based) and 'X' at col 116!
            # Verify MT894415 gap position:
            mt_seq = str(fasta_records["MT894415"].seq)
            gap_cols = [idx + 1 for idx, ch in enumerate(mt_seq) if ch in ("-", "X")]
            assert len(mseq) == 116 - len(gap_cols), f"Waterbird len {len(mseq)} vs {116 - len(gap_cols)}"
            cmap = {}
            res_i = 1
            for col in range(1, 117):
                if col not in gap_cols:
                    cmap[res_i] = col
                    res_i += 1
            assert mseq[15] == "H" and mseq[87] == "H"
            col_maps[mname] = cmap
        else:
            raise ValueError(f"Unexpected model length for {mname}: {len(mseq)}")
    return col_maps


def main():
    # 1. Load 2VFK reference + AMP ligand (and 4RPT MLI malonate)
    ref_2vfk_clean = PDB_REF_DIR / "2VFK_HsAKAP7_AMP.pdb"
    ref_2vfk_raw = PDB_REF_DIR / "2VFK_raw.pdb"
    amp_atoms = load_ligand_atoms(ref_2vfk_raw, "AMP", "A")
    assert len(amp_atoms) == 23, f"Expected 23 heavy atoms in AMP, got {len(amp_atoms)}"
    amp_all_coords = np.array(list(amp_atoms.values()))
    amp_phos_coords = np.array([v for k, v in amp_atoms.items() if k in AMP_PHOSPHATE])
    amp_rib_coords = np.array([v for k, v in amp_atoms.items() if k in AMP_RIBOSE])
    amp_ade_coords = np.array([v for k, v in amp_atoms.items() if k in AMP_ADENINE])
    amp_P = amp_atoms["P"]
    amp_OPs = np.array([amp_atoms[k] for k in ("O1P", "O2P", "O3P")])

    ref_struct, ref_residues = load_std_residues(ref_2vfk_clean)
    ref_seq = "".join(seq1(r.get_resname()) for r in ref_residues)
    # Identify 2VFK catalytic HxT motifs programmatically: FHITL and PHLTF
    m1_idx = ref_seq.index("HITL")
    m2_idx = ref_seq.index("HLTF")
    ref_H1_num = ref_residues[m1_idx].id[1]      # H132
    ref_H2_num = ref_residues[m2_idx].id[1]      # H225
    print(f"[2VFK] Catalytic motifs verified: Motif1={ref_seq[m1_idx:m1_idx+3]} (H{ref_H1_num}), Motif2={ref_seq[m2_idx:m2_idx+3]} (H{ref_H2_num})")

    # 2. Superimpose all structures onto 2VFK_HsAKAP7_AMP and verify transform accuracy
    sup_data = {}
    io = PDBIO()
    for name, pdb_path, role in MODELS_TO_ANALYZE:
        struct, residues = load_std_residues(pdb_path)
        if name == "2VFK_HsAKAP7_AMP":
            aln_pairs = [(r, r, ":") for r in residues]
            rmsd_vs_2vfk = 0.0
            t = np.zeros(3)
            U = np.eye(3)
        else:
            mat_path = SUP_DIR / f"{name}_to_2VFK_matrix.txt"
            t, U, s1, mid, s2, rmsd_vs_2vfk = parse_usalign_with_matrix(pdb_path, ref_2vfk_clean, mat_path)
            apply_transform(struct, t, U)
            aln_pairs = map_aligned_residues(residues, ref_residues, s1, mid, s2)
            # Sanity-check transform: compute CA RMSD over aligned pairs
            ca_d2 = [np.sum((r1["CA"].get_coord() - r2["CA"].get_coord()) ** 2) for r1, r2, _ in aln_pairs]
            calc_rmsd = float(np.sqrt(np.mean(ca_d2)))
            assert abs(calc_rmsd - rmsd_vs_2vfk) < 0.05, f"Transform check failed for {name}: calc={calc_rmsd:.3f} vs USalign={rmsd_vs_2vfk:.3f}"

        sup_pdb = SUP_DIR / f"{name}_on_2VFK.pdb"
        io.set_structure(struct)
        io.save(str(sup_pdb))

        # Map 2VFK residue number -> aligned residue in this structure
        ref_to_mob = {r2.id[1]: r1 for r1, r2, _ in aln_pairs}
        mob_to_ref = {r1.id[1]: r2 for r1, r2, _ in aln_pairs}
        sup_data[name] = {
            "role": role,
            "struct": struct,
            "residues": residues,
            "res_by_num": {r.id[1]: r for r in residues},
            "ref_to_mob": ref_to_mob,
            "mob_to_ref": mob_to_ref,
            "rmsd_vs_2vfk": rmsd_vs_2vfk,
            "t": t,
            "U": U,
        }

    # Check 4RPT malonate (MLI:A1001) position when transformed into 2VFK frame
    mli_atoms = load_ligand_atoms(PDB_REF_DIR / "4RPT_raw.pdb", "MLI", "A")
    t_4rpt, U_4rpt = sup_data["4RPT_RVA_VP3"]["t"], sup_data["4RPT_RVA_VP3"]["U"]
    mli_in_2vfk = {k: (t_4rpt + U_4rpt @ v) for k, v in mli_atoms.items()}
    mli_min_dist_amp_P = min(float(np.linalg.norm(v - amp_P)) for v in mli_in_2vfk.values())
    print(f"[4RPT MLI] Min distance from superimposed 4RPT malonate to 2VFK AMP phosphorus: {mli_min_dist_amp_P:.2f} A")

    # 3. Measure exact active-site catalytic geometry across ALL 12 structures
    geom_rows = []
    for name, _, role in MODELS_TO_ANALYZE:
        d = sup_data[name]
        r_H1 = d["ref_to_mob"].get(ref_H1_num)
        r_H2 = d["ref_to_mob"].get(ref_H2_num)
        assert r_H1 is not None and r_H2 is not None, f"Could not align catalytic His for {name}"
        h1_num = r_H1.id[1]
        h2_num = r_H2.id[1]
        res_by_num = d["res_by_num"]
        r_M1_pos3 = res_by_num[h1_num + 2]  # S/T of motif 1
        r_M2_pos3 = res_by_num[h2_num + 2]  # S/T/N of motif 2

        motif1_str = "".join(seq1(res_by_num[h1_num + k].get_resname()) for k in range(3))
        motif2_str = "".join(seq1(res_by_num[h2_num + k].get_resname()) for k in range(3))

        ca_dist = float(np.linalg.norm(r_H1["CA"].get_coord() - r_H2["CA"].get_coord()))
        cb_dist = float(np.linalg.norm(r_H1["CB"].get_coord() - r_H2["CB"].get_coord()))
        ne2_dist = float(np.linalg.norm(r_H1["NE2"].get_coord() - r_H2["NE2"].get_coord()))
        nd1_dist = float(np.linalg.norm(r_H1["ND1"].get_coord() - r_H2["ND1"].get_coord()))

        h1_ne2_ampP = float(np.linalg.norm(r_H1["NE2"].get_coord() - amp_P))
        h2_ne2_ampP = float(np.linalg.norm(r_H2["NE2"].get_coord() - amp_P))
        h1_ne2_op = float(np.min(np.linalg.norm(amp_OPs - r_H1["NE2"].get_coord(), axis=1)))
        h2_ne2_op = float(np.min(np.linalg.norm(amp_OPs - r_H2["NE2"].get_coord(), axis=1)))

        # Polar sidechain atom of motif1+2 (OG/OG1) and motif2+2 (OG/OG1/ND2/OD1) to AMP phosphate oxygens
        def polar_dist_to_OP(res):
            pts = [res[a].get_coord() for a in ("OG", "OG1", "ND2", "OD1") if a in res]
            if not pts:
                return np.nan
            return float(min(np.min(np.linalg.norm(amp_OPs - p, axis=1)) for p in pts))

        m1_polar_op = polar_dist_to_OP(r_M1_pos3)
        m2_polar_op = polar_dist_to_OP(r_M2_pos3)

        # Check H-bond distance between motif2+2 polar atom and motif1/motif2 backbone/His
        m2_polar_h1_ne2 = float(min(np.linalg.norm(r_M2_pos3[a].get_coord() - r_H1["NE2"].get_coord()) for a in ("OG", "OG1", "ND2", "OD1") if a in r_M2_pos3))
        m2_polar_h2_ne2 = float(min(np.linalg.norm(r_M2_pos3[a].get_coord() - r_H2["NE2"].get_coord()) for a in ("OG", "OG1", "ND2", "OD1") if a in r_M2_pos3))

        # Check min heavy-atom distance of entire protein to AMP (steric clash check)
        all_min_amp = min(min_dist_sets(heavy_atom_coords(r), amp_all_coords) for r in d["residues"])
        all_min_phos = min(min_dist_sets(heavy_atom_coords(r), amp_phos_coords) for r in d["residues"])

        # Cleft electrostatic charge & polarity counts within 6A, 8A, 10A of AMP and of catalytic His
        his_coords = np.vstack([heavy_atom_coords(r_H1), heavy_atom_coords(r_H2)])
        shell_metrics = {}
        for rad in (6.0, 8.0, 10.0, 12.0):
            amp_res = [r for r in d["residues"] if min_dist_sets(heavy_atom_coords(r), amp_all_coords) <= rad]
            phos_res = [r for r in d["residues"] if min_dist_sets(heavy_atom_coords(r), amp_phos_coords) <= rad]
            his_res = [r for r in d["residues"] if min_dist_sets(heavy_atom_coords(r), his_coords) <= rad]

            def charge_stats(rlist):
                aas = [seq1(r.get_resname()) for r in rlist]
                pos = sum(1 for a in aas if a in ("K", "R"))
                neg = sum(1 for a in aas if a in ("D", "E"))
                his_n = sum(1 for a in aas if a == "H")
                net = pos - neg
                hyd = float(np.mean([KD_HYDROPATHY[a] for a in aas])) if aas else np.nan
                return len(aas), pos, neg, his_n, net, round(hyd, 3)

            n_a, pos_a, neg_a, his_a, net_a, hyd_a = charge_stats(amp_res)
            n_p, pos_p, neg_p, his_p, net_p, hyd_p = charge_stats(phos_res)
            n_h, pos_h, neg_h, his_h, net_h, hyd_h = charge_stats(his_res)
            shell_metrics[f"amp_{int(rad)}A_n"] = n_a
            shell_metrics[f"amp_{int(rad)}A_pos"] = pos_a
            shell_metrics[f"amp_{int(rad)}A_neg"] = neg_a
            shell_metrics[f"amp_{int(rad)}A_net_charge"] = net_a
            shell_metrics[f"amp_{int(rad)}A_hydropathy"] = hyd_a
            shell_metrics[f"phos_{int(rad)}A_net_charge"] = net_p
            shell_metrics[f"his_{int(rad)}A_net_charge"] = net_h

        geom_rows.append({
            "model": name,
            "role": role,
            "rmsd_vs_2VFK": d["rmsd_vs_2vfk"],
            "H1_resnum": h1_num,
            "motif1": motif1_str,
            "H2_resnum": h2_num,
            "motif2": motif2_str,
            "H1_H2_CA_dist_A": round(ca_dist, 3),
            "H1_H2_CB_dist_A": round(cb_dist, 3),
            "H1_H2_NE2_dist_A": round(ne2_dist, 3),
            "H1_H2_ND1_dist_A": round(nd1_dist, 3),
            "H1_NE2_to_AMP_P_A": round(h1_ne2_ampP, 3),
            "H2_NE2_to_AMP_P_A": round(h2_ne2_ampP, 3),
            "H1_NE2_to_AMP_OP_min_A": round(h1_ne2_op, 3),
            "H2_NE2_to_AMP_OP_min_A": round(h2_ne2_op, 3),
            "M1_ST_to_AMP_OP_min_A": round(m1_polar_op, 3),
            "M2_STN_to_AMP_OP_min_A": round(m2_polar_op, 3),
            "M2_STN_to_H1_NE2_A": round(m2_polar_h1_ne2, 3),
            "M2_STN_to_H2_NE2_A": round(m2_polar_h2_ne2, 3),
            "min_prot_to_AMP_A": round(all_min_amp, 3),
            "min_prot_to_AMP_phos_A": round(all_min_phos, 3),
            **shell_metrics,
        })

    geom_df = pd.DataFrame(geom_rows)
    geom_df.to_csv(OUT_DIR / "rvbg_active_site_geometry.csv", index=False)

    # 4. Direct superposition of all 7 RVB/G AF2 models onto AncRVBG for precise cleft backbone RMSD
    rvbg_models = [
        "AncRVBG", "AncRVB", "RVBactive_GU_391303",
        "AncRVG", "AncRVG_chicken", "AncRVG_waterbird", "RVGinactive_NC_021589",
    ]
    fasta_records = {rec.id: rec for rec in SeqIO.parse(RVBG_FASTA, "fasta")}
    model_seqs = {
        m: "".join(seq1(r.get_resname()) for r in sup_data[m]["residues"])
        for m in rvbg_models
    }
    col_maps = build_rvbg_column_map(fasta_records, model_seqs)
    # Inverse maps: aln_col -> resnum
    inv_col_maps = {m: {col: rnum for rnum, col in cmap.items()} for m, cmap in col_maps.items()}

    # Superimpose each RVB/G model onto AncRVBG directly
    anc_pdb = ORIG_STRUCT_DIR / "AncRVBG_ranked_0.pdb"
    rvbg_on_anc = {}
    for m in rvbg_models:
        mpdb = ORIG_STRUCT_DIR / f"{m}_ranked_0.pdb"
        st, rlist = load_std_residues(mpdb)
        if m != "AncRVBG":
            t_a, U_a, _, _, _, _ = parse_usalign_with_matrix(mpdb, anc_pdb, SUP_DIR / f"{m}_to_AncRVBG_matrix.txt")
            apply_transform(st, t_a, U_a)
        rvbg_on_anc[m] = {r.id[1]: r for r in rlist}

    # Compute exact distance of EVERY alignment column (1..116) to catalytic His & AMP in RVBactive and RVGinactive (in 2VFK frame)
    # plus pairwise CA displacement between RVBactive and RVGinactive (in AncRVBG frame)
    fastml_probs = parse_fastml_rvbg_probs(RVBG_PROB)

    # Build clade amino-acid profiles from RVBG_AKAP.fasta (excluding 'X' and '-' cleanly! AM-02)
    def clade_profile(col_1based, seq_ids):
        counts = {}
        for sid in seq_ids:
            aa = str(fasta_records[sid].seq)[col_1based - 1]
            if aa not in ("X", "x", "-", "?"):
                counts[aa] = counts.get(aa, 0) + 1
        total = sum(counts.values())
        if total == 0:
            return "-", 0.0, ""
        items = sorted(counts.items(), key=lambda x: (-x[1], x[0]))
        cons_aa, cons_n = items[0]
        summary = "/".join(f"{a}:{n}" for a, n in items)
        return cons_aa, round(cons_n / total, 3), summary

    # Catalytic His coords in 2VFK frame for RVBactive & RVGinactive
    his_rvb_coords = np.vstack([
        heavy_atom_coords(sup_data["RVBactive_GU_391303"]["res_by_num"][16]),
        heavy_atom_coords(sup_data["RVBactive_GU_391303"]["res_by_num"][88]),
    ])
    his_rvg_coords = np.vstack([
        heavy_atom_coords(sup_data["RVGinactive_NC_021589"]["res_by_num"][16]),
        heavy_atom_coords(sup_data["RVGinactive_NC_021589"]["res_by_num"][88]),
    ])

    sub_rows = []
    for col in range(1, 117):
        row = {"aln_col": col}
        # Residues across the 7 RVB/G models
        for m in rvbg_models:
            rnum = inv_col_maps[m].get(col)
            if rnum is not None:
                row[f"resnum_{m}"] = rnum
                row[f"aa_{m}"] = seq1(sup_data[m]["res_by_num"][rnum].get_resname())
            else:
                row[f"resnum_{m}"] = np.nan
                row[f"aa_{m}"] = "-"

        # Structurally aligned residue in 2VFK and 4RPT (via RVGinactive or RVBactive mapping to 2VFK)
        rnum_act = inv_col_maps["RVBactive_GU_391303"].get(col)
        rnum_inact = inv_col_maps["RVGinactive_NC_021589"].get(col)
        ref_r_2vfk = None
        if rnum_inact is not None and rnum_inact in sup_data["RVGinactive_NC_021589"]["mob_to_ref"]:
            ref_r_2vfk = sup_data["RVGinactive_NC_021589"]["mob_to_ref"][rnum_inact]
        elif rnum_act is not None and rnum_act in sup_data["RVBactive_GU_391303"]["mob_to_ref"]:
            ref_r_2vfk = sup_data["RVBactive_GU_391303"]["mob_to_ref"][rnum_act]

        if ref_r_2vfk is not None:
            row["2VFK_res"] = f"{seq1(ref_r_2vfk.get_resname())}{ref_r_2vfk.id[1]}"
            row["2VFK_dist_to_AMP_A"] = round(min_dist_sets(heavy_atom_coords(ref_r_2vfk), amp_all_coords), 2)
            r_4rpt = sup_data["4RPT_RVA_VP3"]["ref_to_mob"].get(ref_r_2vfk.id[1])
            row["4RPT_res"] = f"{seq1(r_4rpt.get_resname())}{r_4rpt.id[1]}" if r_4rpt is not None else "-"
        else:
            row["2VFK_res"] = "-"
            row["2VFK_dist_to_AMP_A"] = np.nan
            row["4RPT_res"] = "-"

        # Distances to AMP & catalytic His in RVBactive and RVGinactive (2VFK frame)
        def dists_for(mname, rnum, his_c):
            if rnum is None:
                return (np.nan, np.nan, np.nan, np.nan, np.nan, np.nan)
            res = sup_data[mname]["res_by_num"][rnum]
            hc = heavy_atom_coords(res)
            ca = res["CA"].get_coord()[None, :]
            return (
                round(min_dist_sets(hc, his_c), 2),
                round(min_dist_sets(hc, amp_all_coords), 2),
                round(min_dist_sets(hc, amp_phos_coords), 2),
                round(min_dist_sets(hc, amp_rib_coords), 2),
                round(min_dist_sets(hc, amp_ade_coords), 2),
                round(min_dist_sets(ca, amp_all_coords), 2),
            )

        d_his_act, d_amp_act, d_pho_act, d_rib_act, d_ade_act, d_ca_amp_act = dists_for("RVBactive_GU_391303", rnum_act, his_rvb_coords)
        d_his_in, d_amp_in, d_pho_in, d_rib_in, d_ade_in, d_ca_amp_in = dists_for("RVGinactive_NC_021589", rnum_inact, his_rvg_coords)

        row["min_dist_His_RVBact_A"] = d_his_act
        row["min_dist_His_RVGinact_A"] = d_his_in
        row["min_dist_His_A"] = round(float(np.nanmin([d_his_act, d_his_in])), 2)
        row["min_dist_AMP_RVBact_A"] = d_amp_act
        row["min_dist_AMP_RVGinact_A"] = d_amp_in
        row["min_dist_AMP_A"] = round(float(np.nanmin([d_amp_act, d_amp_in])), 2)
        row["min_dist_AMP_phos_A"] = round(float(np.nanmin([d_pho_act, d_pho_in])), 2)
        row["min_dist_AMP_ribose_A"] = round(float(np.nanmin([d_rib_act, d_rib_in])), 2)
        row["min_dist_AMP_adenine_A"] = round(float(np.nanmin([d_ade_act, d_ade_in])), 2)
        row["min_dist_cleft_A"] = round(float(np.nanmin([row["min_dist_His_A"], row["min_dist_AMP_A"]])), 2)

        # CA displacement between RVBactive and RVGinactive in AncRVBG frame
        if rnum_act is not None and rnum_inact is not None:
            ca_disp = float(np.linalg.norm(
                rvbg_on_anc["RVBactive_GU_391303"][rnum_act]["CA"].get_coord()
                - rvbg_on_anc["RVGinactive_NC_021589"][rnum_inact]["CA"].get_coord()
            ))
            row["CA_disp_RVBact_vs_RVGinact_A"] = round(ca_disp, 3)
            # Also pLDDT of RVGinactive at this site
            row["pLDDT_RVGinact"] = round(float(sup_data["RVGinactive_NC_021589"]["res_by_num"][rnum_inact]["CA"].get_bfactor()), 1)
            row["pLDDT_RVBact"] = round(float(sup_data["RVBactive_GU_391303"]["res_by_num"][rnum_act]["CA"].get_bfactor()), 1)
        else:
            row["CA_disp_RVBact_vs_RVGinact_A"] = np.nan
            row["pLDDT_RVGinact"] = round(float(sup_data["RVGinactive_NC_021589"]["res_by_num"][rnum_inact]["CA"].get_bfactor()), 1) if rnum_inact else np.nan
            row["pLDDT_RVBact"] = np.nan

        # Shell classification
        mc = row["min_dist_cleft_A"]
        row["cleft_shell"] = "<=6A" if mc <= 6.0 else ("6-8A" if mc <= 8.0 else ("8-10A" if mc <= 10.0 else ">10A"))

        # Evolutionary substitution flags
        aa_anc = row["aa_AncRVBG"]
        aa_rvb = row["aa_RVBactive_GU_391303"]
        aa_rvg_anc = row["aa_AncRVG"]
        aa_chk = row["aa_AncRVG_chicken"]
        aa_inact = row["aa_RVGinactive_NC_021589"]

        row["sub_AncRVBG_to_RVBact"] = (aa_anc != aa_rvb)
        row["sub_AncRVBG_to_RVGinact"] = (aa_anc != aa_inact)
        row["sub_AncRVG_to_RVGinact"] = (aa_rvg_anc != aa_inact)
        row["sub_AncRVGchk_to_RVGinact"] = (aa_chk != aa_inact)
        row["diff_RVBact_vs_RVGinact"] = (aa_rvb != aa_inact)

        # Physicochemical shifts: AncRVBG -> RVGinactive and RVBactive -> RVGinactive
        def delta_props(a1, a2):
            if a1 in ("-", "X") or a2 in ("-", "X"):
                return np.nan, np.nan, np.nan
            dq = CHARGE_PH74.get(a2, 0) - CHARGE_PH74.get(a1, 0)
            dh = round(KD_HYDROPATHY[a2] - KD_HYDROPATHY[a1], 2)
            dv = round(AA_VOLUME[a2] - AA_VOLUME[a1], 1)
            return dq, dh, dv

        dq_anc_in, dh_anc_in, dv_anc_in = delta_props(aa_anc, aa_inact)
        dq_chk_in, dh_chk_in, dv_chk_in = delta_props(aa_chk, aa_inact)
        dq_act_in, dh_act_in, dv_act_in = delta_props(aa_rvb, aa_inact)
        row["dCharge_AncRVBG_to_RVGinact"] = dq_anc_in
        row["dHydropathy_AncRVBG_to_RVGinact"] = dh_anc_in
        row["dVolume_AncRVBG_to_RVGinact"] = dv_anc_in
        row["dCharge_AncRVGchk_to_RVGinact"] = dq_chk_in
        row["dCharge_RVBact_to_RVGinact"] = dq_act_in
        row["dVolume_RVBact_to_RVGinact"] = dv_act_in

        # Clade conservation in RVBG_AKAP.fasta
        for cname, sids in RVBG_FASTA_CLADES.items():
            cons_aa, cons_f, summ = clade_profile(col, sids)
            row[f"cons_{cname}"] = cons_aa
            row[f"freq_{cname}"] = cons_f
            row[f"dist_{cname}"] = summ

        # FastML marginal posteriors at key ancestral nodes
        for node_id, label in [("N1", "AncRVBG"), ("N2", "AncRVG"), ("N4", "AncRVGchk"), ("N6", "AncHMN")]:
            pinfo = fastml_probs.get((col, node_id))
            if pinfo:
                row[f"fastml_{label}_aa"] = pinfo[0]
                row[f"fastml_{label}_pp"] = round(pinfo[1], 3)
            else:
                row[f"fastml_{label}_aa"] = "-"
                row[f"fastml_{label}_pp"] = np.nan

        sub_rows.append(row)

    sub_df = pd.DataFrame(sub_rows)
    sub_df.to_csv(OUT_DIR / "rvbg_cleft_substitutions.csv", index=False)

    # 5. Compute exact cleft backbone & all-atom RMSD between RVB/G models (within 6A, 8A, 10A of cleft)
    cleft_rmsd_rows = []
    for shell_rad in (6.0, 8.0, 10.0, 999.0):
        shell_cols = sub_df[sub_df["min_dist_cleft_A"] <= shell_rad]["aln_col"].tolist()
        for m1, m2 in [
            ("AncRVBG", "RVBactive_GU_391303"),
            ("AncRVBG", "RVGinactive_NC_021589"),
            ("AncRVBG", "AncRVB"),
            ("AncRVBG", "AncRVG"),
            ("AncRVBG", "AncRVG_chicken"),
            ("AncRVG_chicken", "RVGinactive_NC_021589"),
            ("RVBactive_GU_391303", "RVGinactive_NC_021589"),
            ("AncRVB", "AncRVG_waterbird"),
        ]:
            ca_d2 = []
            bb_d2 = []
            for col in shell_cols:
                r1 = inv_col_maps[m1].get(col)
                r2 = inv_col_maps[m2].get(col)
                if r1 is not None and r2 is not None:
                    res1 = rvbg_on_anc[m1][r1]
                    res2 = rvbg_on_anc[m2][r2]
                    ca_d2.append(np.sum((res1["CA"].get_coord() - res2["CA"].get_coord()) ** 2))
                    for an in ("N", "CA", "C", "O"):
                        if an in res1 and an in res2:
                            bb_d2.append(np.sum((res1[an].get_coord() - res2[an].get_coord()) ** 2))
            cleft_rmsd_rows.append({
                "shell": f"<={int(shell_rad)}A" if shell_rad < 100 else "all_aligned",
                "model_1": m1,
                "model_2": m2,
                "n_residues": len(ca_d2),
                "CA_RMSD_A": round(float(np.sqrt(np.mean(ca_d2))), 3),
                "backbone_RMSD_A": round(float(np.sqrt(np.mean(bb_d2))), 3),
            })
    cleft_rmsd_df = pd.DataFrame(cleft_rmsd_rows)
    cleft_rmsd_df.to_csv(OUT_DIR / "rvbg_cleft_rmsd.csv", index=False)

    # 6. Conservation & Charge Summary across all 12 structures + RVBG_AKAP clade net charges
    # Also compute net formal charge over the EXACT cleft-lining alignment columns (<=8A & <=10A of AMP)
    # across all 28 viral sequences in RVBG_AKAP.fasta!
    cols_amp_6 = sub_df[sub_df["min_dist_AMP_A"] <= 6.0]["aln_col"].tolist()
    cols_amp_8 = sub_df[sub_df["min_dist_AMP_A"] <= 8.0]["aln_col"].tolist()
    cols_amp_10 = sub_df[sub_df["min_dist_AMP_A"] <= 10.0]["aln_col"].tolist()
    cols_cleft_10 = sub_df[sub_df["min_dist_cleft_A"] <= 10.0]["aln_col"].tolist()

    clade_charge_rows = []
    for cname, sids in RVBG_FASTA_CLADES.items():
        for sid in sorted(sids):
            seq = str(fasta_records[sid].seq)
            def q_over(cols):
                aas = [seq[c - 1] for c in cols if seq[c - 1] not in ("-", "X")]
                pos = sum(1 for a in aas if a in ("K", "R"))
                neg = sum(1 for a in aas if a in ("D", "E"))
                return pos, neg, pos - neg
            p6, n6, q6 = q_over(cols_amp_6)
            p8, n8, q8 = q_over(cols_amp_8)
            p10, n10, q10 = q_over(cols_amp_10)
            pc10, nc10, qc10 = q_over(cols_cleft_10)
            clade_charge_rows.append({
                "seq_id": sid,
                "clade": cname,
                "motif1": seq[15:18],
                "motif2": seq[87:90],
                "pos23": seq[22],
                "pos82": seq[81],
                "pos76_78": f"{seq[75]}-{seq[77]}",
                "pos3": seq[2],
                "amp6A_netQ": q6,
                "amp8A_pos": p8, "amp8A_neg": n8, "amp8A_netQ": q8,
                "amp10A_pos": p10, "amp10A_neg": n10, "amp10A_netQ": q10,
                "cleft10A_pos": pc10, "cleft10A_neg": nc10, "cleft10A_netQ": qc10,
            })
    charge_df = pd.DataFrame(clade_charge_rows)
    charge_df.to_csv(OUT_DIR / "rvbg_conservation_and_charge.csv", index=False)

    # 7. Exact key salt-bridge / H-bond forensic distances across AncRVBG, RVBactive, AncRVG_chicken, RVGinactive
    def atom_pair_dist(mname, r1_num, a1_list, r2_num, a2_list):
        rb = sup_data[mname]["res_by_num"]
        if r1_num not in rb or r2_num not in rb:
            return np.nan
        best = np.inf
        for a1 in a1_list:
            if a1 not in rb[r1_num]:
                continue
            for a2 in a2_list:
                if a2 not in rb[r2_num]:
                    continue
                d = float(np.linalg.norm(rb[r1_num][a1].get_coord() - rb[r2_num][a2].get_coord()))
                if d < best:
                    best = d
        return round(best, 3) if np.isfinite(best) else np.nan

    interactions_spec = [
        ("N_to_C_lock_pos3_R115", 3, ["OD1", "OD2", "OH"], 115, ["NH1", "NH2", "NE"], "D3-R115 bidentate salt bridge (broken by D3Y in RVGinactive)"),
        ("Motif1_loop_pos14_pos93", 14, ["NZ", "NH1", "NH2", "NE", "ND2", "OD1"], 93, ["OD1", "OD2", "OE1", "OE2", "OG1"], "K14-D93/E93 polar/salt-bridge clamp (present in AncRVBG/AncRVB/AncRVG_chicken; absent in nonpolar V14/I14/M14)"),
        ("Motif1_loop_pos15_pos96", 15, ["ND2", "OD1", "OG"], 96, ["O", "OD1", "OD2", "ND2"], "N15/S15 H-bond bridging Motif1 to Motif2 trailing loop"),
        ("Beta_clamp_pos54_pos90_91", 54, ["O", "NZ", "ND2", "OD1"], 90, ["OG1", "OG", "OD1", "ND2"], "Pos54 (K54N) direct contact with Motif2 pos90 (aberrant N54.O-N90.OD1=3.30A in RVGinactive)"),
        ("Loop_coupling_pos23_pos78", 23, ["N"], 78, ["O"], "T23/E23 backbone H-bond directly to P78/A78 upstream of AMP-binding R83"),
        ("Substrate_loop_pos82_D2", 82, ["ND1", "NE2", "OG", "N"], 2, ["OD1", "OD2"], "H82/S82 polar lock to conserved ADDP D2"),
        ("Sub_R83_Q81_lock", 83, ["NE", "NH1", "NH2"], 81, ["OE1", "NE2"], "Conserved Q81-R83 intramolecular clamp positioning R83 against AMP ribose"),
        ("Loop_saltbridge_pos105_pos35", 105, ["NH1", "NH2", "NE", "OE1", "OE2"], 35, ["OD1", "OD2", "ND2"], "R105-N35/D35 H-bond/salt bridge (abolished by R105E+D35F in RVGinactive)"),
    ]
    contact_rows = []
    for iname, r1, a1s, r2, a2s, desc in interactions_spec:
        crow = {"interaction": iname, "pos_1": r1, "pos_2": r2, "description": desc}
        for m in ["AncRVBG", "AncRVB", "RVBactive_GU_391303", "AncRVG", "AncRVG_chicken", "RVGinactive_NC_021589"]:
            aa1 = seq1(sup_data[m]["res_by_num"][r1].get_resname())
            aa2 = seq1(sup_data[m]["res_by_num"][r2].get_resname())
            crow[f"{m}_pair"] = f"{aa1}{r1}-{aa2}{r2}"
            crow[f"{m}_dist_A"] = atom_pair_dist(m, r1, a1s, r2, a2s)
        contact_rows.append(crow)
    contact_df = pd.DataFrame(contact_rows)
    contact_df.to_csv(OUT_DIR / "rvbg_polar_contacts.csv", index=False)

    # 8. Summarize key findings to JSON
    cleft_subs_6 = sub_df[(sub_df["min_dist_cleft_A"] <= 6.0) & (sub_df["sub_AncRVBG_to_RVGinact"])]
    cleft_subs_8 = sub_df[(sub_df["min_dist_cleft_A"] <= 8.0) & (sub_df["sub_AncRVBG_to_RVGinact"])]
    cleft_subs_10 = sub_df[(sub_df["min_dist_cleft_A"] <= 10.0) & (sub_df["sub_AncRVBG_to_RVGinact"])]
    chk_to_inact_10 = sub_df[(sub_df["min_dist_cleft_A"] <= 10.0) & (sub_df["sub_AncRVGchk_to_RVGinact"])]

    summary = {
        "4RPT_MLI_to_2VFK_AMP_P_dist_A": round(mli_min_dist_amp_P, 3),
        "n_cols_cleft_le6A": int((sub_df["min_dist_cleft_A"] <= 6.0).sum()),
        "n_cols_cleft_le8A": int((sub_df["min_dist_cleft_A"] <= 8.0).sum()),
        "n_cols_cleft_le10A": int((sub_df["min_dist_cleft_A"] <= 10.0).sum()),
        "n_subs_AncRVBG_to_RVGinact_le6A": int(len(cleft_subs_6)),
        "n_subs_AncRVBG_to_RVGinact_le8A": int(len(cleft_subs_8)),
        "n_subs_AncRVBG_to_RVGinact_le10A": int(len(cleft_subs_10)),
        "n_subs_AncRVBG_to_RVBact_le6A": int(((sub_df["min_dist_cleft_A"] <= 6.0) & (sub_df["sub_AncRVBG_to_RVBact"])).sum()),
        "n_subs_AncRVBG_to_RVBact_le8A": int(((sub_df["min_dist_cleft_A"] <= 8.0) & (sub_df["sub_AncRVBG_to_RVBact"])).sum()),
        "n_subs_AncRVBG_to_RVBact_le10A": int(((sub_df["min_dist_cleft_A"] <= 10.0) & (sub_df["sub_AncRVBG_to_RVBact"])).sum()),
        "n_subs_AncRVGchk_to_RVGinact_le10A": int(len(chk_to_inact_10)),
        "clade_mean_cleft_charges": charge_df.groupby("clade")[["amp6A_netQ", "amp8A_netQ", "amp10A_netQ", "cleft10A_netQ"]].mean().round(2).to_dict(orient="index"),
    }
    with open(OUT_DIR / "rvbg_forensics_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    # Print crisp tables
    print("\n=== ACTIVE-SITE GEOMETRY & CLEFT ELECTROSTATICS ===")
    gcols = [
        "model", "motif1", "motif2", "H1_H2_CA_dist_A", "H1_H2_NE2_dist_A",
        "H1_NE2_to_AMP_P_A", "H2_NE2_to_AMP_P_A", "M2_STN_to_AMP_OP_min_A",
        "min_prot_to_AMP_A", "amp_8A_net_charge", "amp_10A_net_charge", "his_10A_net_charge",
    ]
    print(geom_df[gcols].to_string(index=False))

    print("\n=== CLEFT BACKBONE RMSD ===")
    print(cleft_rmsd_df.to_string(index=False))

    print("\n=== SUBSTITUTIONS <= 10A OF CATALYTIC HIS OR AMP (AncRVBG -> RVGinactive vs RVBactive) ===")
    scols = [
        "aln_col", "2VFK_res", "4RPT_res", "min_dist_His_A", "min_dist_AMP_A", "min_dist_AMP_phos_A",
        "aa_AncRVBG", "aa_RVBactive_GU_391303", "aa_AncRVG", "aa_AncRVG_chicken", "aa_RVGinactive_NC_021589",
        "dCharge_AncRVBG_to_RVGinact", "cons_RVB_clade", "cons_RVG_chicken_HMN_inactive", "cons_RVG_chicken_HMR_sister",
        "CA_disp_RVBact_vs_RVGinact_A",
    ]
    show = sub_df[(sub_df["min_dist_cleft_A"] <= 10.0) & (sub_df["sub_AncRVBG_to_RVGinact"] | sub_df["diff_RVBact_vs_RVGinact"])]
    print(show[scols].to_string(index=False))

    print("\n=== CLADE CLEFT ELECTROSTATIC CHARGE SUMMARY (RVBG_AKAP.fasta) ===")
    print(charge_df.groupby("clade")[["amp6A_netQ", "amp8A_netQ", "amp10A_netQ", "cleft10A_netQ"]].agg(["count", "mean", "min", "max"]).to_string())


if __name__ == "__main__":
    main()
