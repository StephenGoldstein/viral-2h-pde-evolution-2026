#!/usr/bin/env python3
"""
Phase 3 [WS2-F2]:
  1. Direct 3D Structural Accuracy Audit (US-align < 5.0 A) of Track II MAFFT-L-INS-i
     clade-vs-2VFK sequence alignments across all 5 viral PDE clades.
  2. 5-Clade Site-by-Site Diff Audit comparing Deposited FastML N1 vs. blind zero-AKAP7
     viral-only IQ-TREE 3 N1 (tagging manual grafts, outgroup pull, low PP < 0.50,
     and substitution-model/rooting differences).
  3. Track III (3D-Structure-Anchored Zero-AKAP7 Viral-Only Scoring):
     - Runs true 100% blind zero-AKAP7 viral-only MAFFT-L-INS-i + IQ-TREE 3.1.4 (-m MFP -asr
       --seed 2024 -T 2) with zero-information midpoint root probe across all 5 clades
       (pure_mafft_viral), paired head-to-head with clean deposited viral-only ASR
       (deposited_viral: Track I B1_free_probed) across all 5 clades (explicitly auditing
       both alignments for Merbeco and all other clades).
     - Projects viral-only N1 (MAP + full 20-AA posterior table) and all extant tips strictly
       onto 3D US-align (< 5.0 A C-alpha) homologous sites anchored on True Human 5JJ2
       (cross-checked against Rat 2VFK) across all 6 vertebrate AKAP7 orthologs:
       Human (5JJ2/Q9P0M2), Mouse (NM_018747), Rat (2VFK/Q6JP77), Vesper Bat
       (Pipistrellus kuhlii), Avian Chicken (Gallus gallus), Avian Duck (Anas platyrhynchos).
     - Computes with 10,000-rep deterministic site-bootstrap 95% CIs (seed=20240126):
         (a) Binary MAP %ID
         (b) AWP (Averaging Weighted by Posteriors expected %ID = (1/L) sum P_N1(aa = AKAP7_i))
         (c) Continuous BLOSUM62 similarity (MAP & Posterior-Weighted E[BLOSUM62])
       against BOTH unweighted extant means AND phylogenetically sister-clade-balanced
       extant means (0.5 * mean(Left_sister) + 0.5 * mean(Right_sister)).

Strictly excludes {'-', 'X', 'x', '?', '.', '*'} from all sequence statistics.
"""

import csv
import json
import re
import subprocess
from pathlib import Path

import dendropy
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import substitution_matrices
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

ROOT = Path(__file__).resolve().parent.parent
ORIG_PHY = ROOT / "original_data" / "phylogenetics"
ORIG_ASR = ROOT / "original_data" / "ancestral_reconstructions"
ORIG_STR = ROOT / "original_data" / "structural_models"
WS2_DIR = ROOT / "results" / "ws2_asr_divergence"
WS3_REFS = ROOT / "results" / "ws3_structures" / "pdb_refs"
WS3C_PDB = ROOT / "results" / "ws3c_af3_validation" / "pdb_chainA"
OUT_DIR = WS2_DIR / "phase3_track3"
ASR_DIR = OUT_DIR / "iqtree3_pure_viral_only"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ASR_DIR.mkdir(parents=True, exist_ok=True)

NON_AA = {"-", "X", "x", "?", ".", "*"}
STD_AA = list("ARNDCQEGHILKMFPSTWYV")
BLOSUM62 = substitution_matrices.load("BLOSUM62")
N_BOOT = 10000
BOOT_SEED = 20240126

CLADE_SPECS = {
    "Embeco": {
        "dep_fasta": ORIG_PHY / "Embeco_AKAP.fasta",
        "fastml_seq": ORIG_ASR / "Embeco_outFile_seq_marginal.txt",
        "fastml_prob": None,
        "struct_pdb": ORIG_STR / "AncEmbeco_Core_ranked_0.pdb",
        "struct_label": "AncEmbeco_Core_AF2",
        "manual_graft_cols_1idx": set(),
    },
    "Merbeco": {
        "dep_fasta": ORIG_PHY / "Merbeco_AKAP.fasta",
        "fastml_seq": ORIG_ASR / "Merbeco_outFile_seq_marginal.txt",
        "fastml_prob": ORIG_ASR / "Merbeco_outFile_prob_marginal.txt",
        "struct_pdb": WS3C_PDB / "AncMerbeco_Core_AMP_m0.pdb",
        "struct_label": "AncMerbeco_Core_AF3_m0",
        "manual_graft_cols_1idx": set(),
    },
    "RVA": {
        "dep_fasta": ORIG_PHY / "RVA_AKAP.fasta",
        "fastml_seq": ORIG_ASR / "RVA_outFile_seq_marginal.txt",
        "fastml_prob": None,
        "struct_pdb": WS3_REFS / "4RPT_RVA_VP3.pdb",
        "struct_label": "4RPT_RVA_VP3_crystal",
        "manual_graft_cols_1idx": {1, 2, 3},  # manual ADD
    },
    "RVBG": {
        "dep_fasta": ORIG_PHY / "RVBG_AKAP.fasta",
        "fastml_seq": ORIG_ASR / "RVBG_outFile_seq_marginal.txt",
        "fastml_prob": ORIG_ASR / "RVBG_outFile_prob_marginal.txt",
        "struct_pdb": ORIG_STR / "AncRVBG_ranked_0.pdb",
        "struct_label": "AncRVBG_AF2",
        "manual_graft_cols_1idx": {1, 2, 3, 4, 5, 6, 7},  # manual ADDPKYF
    },
    "ToV": {
        "dep_fasta": ORIG_PHY / "ToV_AKAP.fasta",
        "fastml_seq": ORIG_ASR / "ToV_outFile_seq_marginal.txt",
        "fastml_prob": None,
        "struct_pdb": ORIG_STR / "AncToV_ranked_0.pdb",
        "struct_label": "AncToV_AF2",
        "manual_graft_cols_1idx": {5, 6, 7},  # manual ADQ after XXXX
    },
}


def load_pdb_ca_and_seq(pdb_path: Path) -> tuple[str, np.ndarray, list[int]]:
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("s", str(pdb_path))
    ch = next(next(struct.get_models()).get_chains())
    seq_chars, coords, resnums = [], [], []
    for r in ch.get_residues():
        if r.id[0] == " " and "CA" in r:
            seq_chars.append(seq1(r.get_resname()))
            coords.append(r["CA"].get_coord().astype(np.float64))
            resnums.append(int(r.id[1]))
    return "".join(seq_chars), np.array(coords, dtype=np.float64), resnums


def run_usalign_3d_map(mob_pdb: Path, ref_pdb: Path, tag: str) -> dict:
    """
    Run USalign -mol prot -outfmt 0 -m <mat> and extract exact 3D C-alpha distances
    and aligned pairs (<5.0 A strictly verified from transformed CA coordinates!).
    """
    mat_path = OUT_DIR / f"_tmp_mat_{tag}.txt"
    out = subprocess.check_output(
        ["USalign", "-mol", "prot", "-outfmt", "0", "-m", str(mat_path), str(mob_pdb), str(ref_pdb)],
        text=True,
    )
    # Parse rotation/translation matrix
    t = np.zeros(3, dtype=np.float64)
    U = np.zeros((3, 3), dtype=np.float64)
    for ln in mat_path.read_text().splitlines():
        ps = ln.strip().split()
        if len(ps) == 5 and ps[0] in ("0", "1", "2"):
            row_i = int(ps[0])
            t[row_i] = float(ps[1])
            U[row_i, :] = [float(ps[2]), float(ps[3]), float(ps[4])]
    mat_path.unlink(missing_ok=True)

    # Parse aligned lines
    lines = out.splitlines()
    aln_idx = None
    for i, ln in enumerate(lines):
        if ln.startswith('(":" denotes residue pairs of d < 5.0 Angstrom'):
            aln_idx = i + 1
            break
    assert aln_idx is not None, f"Failed to parse USalign output for {tag}"
    seq1_aln = lines[aln_idx].strip()
    mid_aln = lines[aln_idx + 1]
    seq2_aln = lines[aln_idx + 2].strip()

    mob_seq, mob_ca, mob_rnum = load_pdb_ca_and_seq(mob_pdb)
    ref_seq, ref_ca, ref_rnum = load_pdb_ca_and_seq(ref_pdb)
    mob_ca_rot = (mob_ca @ U.T) + t

    # Walk aligned strings -> 0-based indices into mob_ca and ref_ca
    i1, i2 = -1, -1
    pairs_all = []
    pairs_lt5 = []
    for c1, cm, c2 in zip(seq1_aln, mid_aln.ljust(len(seq1_aln)), seq2_aln):
        if c1 != "-":
            i1 += 1
        if c2 != "-":
            i2 += 1
        if c1 != "-" and c2 != "-":
            dist = float(np.linalg.norm(mob_ca_rot[i1] - ref_ca[i2]))
            rec = {
                "mob_idx0": i1,
                "ref_idx0": i2,
                "mob_resnum": mob_rnum[i1],
                "ref_resnum": ref_rnum[i2],
                "mob_aa": mob_seq[i1],
                "ref_aa": ref_seq[i2],
                "ca_dist_A": round(dist, 3),
                "is_lt5A": dist < 5.0,
            }
            pairs_all.append(rec)
            if dist < 5.0:
                pairs_lt5.append(rec)

    rmsd = float(re.search(r"RMSD=\s*([0-9.]+)", out).group(1))
    l_ali = int(re.search(r"Aligned length=\s*(\d+)", out).group(1))
    tms = [float(x) for x in re.findall(r"TM-score=\s*([0-9.]+)", out)]
    return {
        "mob_seq": mob_seq,
        "ref_seq": ref_seq,
        "mob_ca_rot": mob_ca_rot,
        "ref_ca": ref_ca,
        "mob_rnum": mob_rnum,
        "ref_rnum": ref_rnum,
        "L_ali": l_ali,
        "RMSD": rmsd,
        "TM_norm_mob": tms[0],
        "TM_norm_ref": tms[1],
        "pairs_all": pairs_all,
        "pairs_lt5": pairs_lt5,
    }


def map_struct_seq_to_msa_cols(struct_seq: str, msa_consensus_or_anc: str, tag: str) -> dict[int, int]:
    """
    Align high-identity (>85-100%) clade structural anchor sequence to the clade's
    viral MSA (via ungapped reference/consensus sequence) to produce an exact
    {struct_idx0 -> msa_col0} dictionary.
    """
    # Strip gaps from msa_ref while remembering msa_col0 for each residue
    ref_chars = []
    ref_col0s = []
    for col0, ch in enumerate(msa_consensus_or_anc):
        if ch not in NON_AA:
            ref_chars.append(ch)
            ref_col0s.append(col0)
    ref_ungapped = "".join(ref_chars)

    # Exact substring fast-path
    if struct_seq in ref_ungapped:
        off = ref_ungapped.index(struct_seq)
        return {i: ref_col0s[off + i] for i in range(len(struct_seq))}
    if ref_ungapped in struct_seq:
        off = struct_seq.index(ref_ungapped)
        return {off + i: ref_col0s[i] for i in range(len(ref_ungapped))}

    # Pairwise MAFFT-L-INS-i for high-identity (>80%) same-clade structure -> clade anchor
    tmp_f = OUT_DIR / f"_tmp_map_{tag}.fa"
    tmp_f.write_text(f">STRUCT\n{struct_seq}\n>MSA_REF\n{ref_ungapped}\n")
    out = subprocess.check_output(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(tmp_f)], text=True)
    tmp_f.unlink(missing_ok=True)
    seqs = {}
    cur, buf = None, []
    for ln in out.splitlines():
        if ln.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf)
            cur = ln[1:].strip().split()[0]
            buf = []
        else:
            buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)

    s_a, r_a = seqs["STRUCT"], seqs["MSA_REF"]
    si, ri = -1, -1
    mapping = {}
    matches = 0
    for cs, cr in zip(s_a, r_a):
        if cs != "-":
            si += 1
        if cr != "-":
            ri += 1
        if cs != "-" and cr != "-":
            mapping[si] = ref_col0s[ri]
            if cs == cr:
                matches += 1
    pct = 100.0 * matches / len(mapping) if mapping else 0.0
    assert pct >= 70.0, f"Unexpectedly low same-clade struct->MSA identity ({pct:.1f}%) for {tag}"
    return mapping


def get_clade_msa_consensus(viral_seqs: list[str]) -> str:
    """Return majority non-gap consensus sequence across viral_seqs (for >=50% occupied cols)."""
    n = len(viral_seqs)
    L = len(viral_seqs[0])
    out = []
    for j in range(L):
        aas = [s[j] for s in viral_seqs if s[j] not in NON_AA]
        if len(aas) >= 0.5 * n:
            vals, cnts = np.unique(aas, return_counts=True)
            out.append(str(vals[int(np.argmax(cnts))]))
        else:
            out.append("-")
    return "".join(out)


def audit_track2_mafft_vs_3d() -> list[dict]:
    """
    Part 1: Direct 3D structural accuracy audit (US-align < 5.0 A) of Track II
    MAFFT-L-INS-i clade-vs-2VFK sequence alignments across all 5 viral clades.
    """
    print("\n=== Part 1: Direct 3D Structural Accuracy Audit of Track II MAFFT-L-INS-i vs 2VFK ===")
    vfk_pdb = WS3_REFS / "2VFK_HsAKAP7_AMP.pdb"
    rows = []
    details = {}
    for clade, spec in CLADE_SPECS.items():
        a2_fa = WS2_DIR / "iqtree3_asr" / "track2_denovo_2vfk" / clade / "A2_with_2VFK.fa"
        recs = list(SeqIO.parse(a2_fa, "fasta"))
        vfk_rec = [r for r in recs if "2VFK" in r.id][0]
        v_recs = [str(r.seq).upper() for r in recs if r.id != vfk_rec.id]
        vfk_aln = str(vfk_rec.seq).upper()
        n_v = len(v_recs)
        L = len(vfk_aln)

        # 3D USalign ground truth between clade structural anchor & 2VFK
        us = run_usalign_3d_map(spec["struct_pdb"], vfk_pdb, f"t2_{clade}_2vfk")
        # Map 2VFK residue idx0 -> A2 MSA col0
        vfk_idx0_to_col0 = {}
        vi = -1
        for col0, ch in enumerate(vfk_aln):
            if ch not in NON_AA:
                vi += 1
                vfk_idx0_to_col0[vi] = col0
        assert len(vfk_idx0_to_col0) == 205
        col0_to_vfk_idx0 = {c: v for v, c in vfk_idx0_to_col0.items()}

        # Map structural anchor residue idx0 -> A2 MSA col0 via clade consensus (or exact viral tip if crystal)
        cons = get_clade_msa_consensus(v_recs)
        # If RVA crystal 4RPT or AF2 ancestor, map cleanly onto clade consensus
        struct_idx0_to_col0 = map_struct_seq_to_msa_cols(us["mob_seq"], cons, f"t2_{clade}")
        col0_to_struct_idx0 = {c: s for s, c in struct_idx0_to_col0.items()}

        # Build 3D ground-truth set of (struct_idx0, vfk_idx0) pairs with CA dist < 5.0 A
        gt_lt5_set = {(p["mob_idx0"], p["ref_idx0"]) for p in us["pairs_lt5"]}
        gt_lt5_by_mob = {p["mob_idx0"]: p["ref_idx0"] for p in us["pairs_lt5"]}

        # Evaluate every Track II MAFFT column where BOTH struct anchor AND 2VFK have a residue
        mafft_pairs = []
        n_exact_3d = 0
        n_within_5A_direct = 0
        n_gt_10A = 0
        dists = []
        for col0 in range(L):
            if col0 in col0_to_struct_idx0 and col0 in col0_to_vfk_idx0:
                # Require >=50% viral occupancy (same scoring mask used in Track II!)
                if sum(1 for s in v_recs if s[col0] not in NON_AA) < 0.5 * n_v:
                    continue
                si = col0_to_struct_idx0[col0]
                vi = col0_to_vfk_idx0[col0]
                d_ca = float(np.linalg.norm(us["mob_ca_rot"][si] - us["ref_ca"][vi]))
                dists.append(d_ca)
                in_gt = (si, vi) in gt_lt5_set
                if in_gt:
                    n_exact_3d += 1
                if d_ca < 5.0:
                    n_within_5A_direct += 1
                if d_ca > 10.0:
                    n_gt_10A += 1
                mafft_pairs.append({
                    "msa_col_1idx": col0 + 1,
                    "struct_resnum": us["mob_rnum"][si],
                    "vfk_resnum": us["ref_rnum"][vi],
                    "ca_dist_A": round(d_ca, 2),
                    "matches_usalign_lt5A": in_gt,
                    "true_3d_vfk_resnum": us["ref_rnum"][gt_lt5_by_mob[si]] if si in gt_lt5_by_mob else None,
                })

        n_mafft = len(mafft_pairs)
        n_gt = len(gt_lt5_set)
        prec = 100.0 * n_exact_3d / n_mafft if n_mafft else 0.0
        rec = 100.0 * n_exact_3d / n_gt if n_gt else 0.0
        f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
        row = {
            "clade": clade,
            "struct_anchor": spec["struct_label"],
            "usalign_L_ali": us["L_ali"],
            "usalign_RMSD_A": round(us["RMSD"], 3),
            "usalign_TM_norm_viral": round(us["TM_norm_mob"], 4),
            "usalign_TM_norm_2VFK": round(us["TM_norm_ref"], 4),
            "n_3d_lt5A_pairs": n_gt,
            "n_mafft_scored_pairs": n_mafft,
            "n_mafft_exact_3d_matches": n_exact_3d,
            "n_mafft_ca_lt5A": n_within_5A_direct,
            "n_mafft_ca_gt10A": n_gt_10A,
            "precision_pct": round(prec, 2),
            "recall_pct": round(rec, 2),
            "f1_pct": round(f1, 2),
            "mafft_median_ca_dist_A": round(float(np.median(dists)), 2) if dists else None,
            "mafft_mean_ca_dist_A": round(float(np.mean(dists)), 2) if dists else None,
            "pct_mafft_pairs_gt10A": round(100.0 * n_gt_10A / n_mafft, 2) if n_mafft else 0.0,
        }
        rows.append(row)
        details[clade] = mafft_pairs
        print(
            f"  [{clade:<7}] MAFFT pairs={n_mafft:>3} vs 3D(<5A)={n_gt:>3} | "
            f"exact={n_exact_3d:>2} | Prec={prec:5.1f}% Rec={rec:5.1f}% F1={f1:5.1f}% | "
            f"median CA={row['mafft_median_ca_dist_A']:5.2f}A (>10A: {row['pct_mafft_pairs_gt10A']:.1f}%)"
        )

    pd.DataFrame(rows).to_csv(OUT_DIR / "track2_mafft_vs_3d_accuracy.csv", index=False)
    (OUT_DIR / "track2_mafft_vs_3d_accuracy.json").write_text(json.dumps({"summary": rows, "per_column_pairs": details}, indent=2))
    return rows


def parse_fastml_prob_marginal(prob_path: Path, target_node: str = "N1") -> dict[int, float]:
    """Parse per-column MAP posterior probability for target_node from FastML prob_marginal file."""
    if prob_path is None or not prob_path.exists():
        return {}
    pp_by_col1 = {}
    in_node = False
    for line in open(prob_path, errors="replace"):
        ls = line.strip()
        if ls.startswith("marginal probabilities at"):
            in_node = (ls.split()[-1] == target_node)
            continue
        if in_node and ls.startswith("pos:"):
            # Format: pos: 1  L: 0.0919  A: 0.0767 ...
            m = re.match(r"pos:\s*(\d+)\s+(.*)", ls)
            if m:
                col1 = int(m.group(1))
                # First AA:prob entry is the max posterior probability
                pm = re.search(r"[A-Z]:\s*([0-9.eE+-]+)", m.group(2))
                if pm:
                    pp_by_col1[col1] = float(pm.group(1))
    return pp_by_col1


def extract_probed_node_state(run_dir: Path, prefix: str) -> tuple[str, pd.DataFrame, list[str], list[str]]:
    """
    Identify exact basal node label adjacent to __ROOT_PROBE__ in <prefix>.treefile,
    load its full 20-AA posterior table from <prefix>.state, and return the two basal
    sister-clade tip sets (left_tips, right_tips) descending from the probed root!
    """
    tree = dendropy.Tree.get(
        path=str(run_dir / f"{prefix}.treefile"),
        schema="newick",
        preserve_underscores=True,
        rooting="force-unrooted",
    )
    og = tree.find_node_with_taxon_label("__ROOT_PROBE__")
    assert og is not None, f"Missing __ROOT_PROBE__ in {run_dir / prefix}"
    og_parent = og.parent_node
    if og_parent is not None and len(og_parent.child_nodes()) >= 3:
        basal_label = og_parent.label
    elif og_parent is not None:
        sibs = [c for c in og_parent.child_nodes() if c is not og]
        basal_label = sibs[0].label if len(sibs) == 1 else og_parent.label
    else:
        basal_label = None

    tree.reroot_at_edge(og.edge, update_bipartitions=False)
    vmrca = [c for c in tree.seed_node.child_nodes() if c is not og][0]
    if vmrca.label is None and basal_label is not None:
        vmrca.label = basal_label
    assert vmrca.label is not None

    # Extract sister clades descending from vmrca
    ch_nodes = vmrca.child_nodes()
    sister_sets = [[lf.taxon.label for lf in ch.leaf_iter()] for ch in ch_nodes]
    sister_sets.sort(key=len, reverse=True)
    left_tips = sister_sets[0] if sister_sets else []
    right_tips = [t for grp in sister_sets[1:] for t in grp] if len(sister_sets) > 1 else []

    st = pd.read_csv(run_dir / f"{prefix}.state", sep="\t", comment="#")
    sub = st[st["Node"] == vmrca.label].sort_values("Site").reset_index(drop=True)
    return vmrca.label, sub, left_tips, right_tips


def run_pure_viral_only_asr() -> dict:
    """
    Run 100% blind zero-AKAP7 viral-only MAFFT-L-INS-i + IQ-TREE 3.1.4 (-m MFP -asr
    --seed 2024 -T 2) with midpoint zero-information root probe for all 5 clades.
    """
    print("\n=== Part 3a: Running Pure Zero-AKAP7 Viral-Only MAFFT-L-INS-i + IQ-TREE 3 ASR (5 Clades) ===")
    results = {}
    for clade, spec in CLADE_SPECS.items():
        cdir = ASR_DIR / clade
        cdir.mkdir(parents=True, exist_ok=True)
        unaligned_fa = cdir / "viral_only_unaligned.fa"
        aligned_fa = cdir / "viral_only_mafft_linsi.fa"

        # Extract strictly viral sequences from deposited *_AKAP.fasta, stripping ALL '-' and 'X'
        dep_recs = list(SeqIO.parse(spec["dep_fasta"], "fasta"))
        v_unaligned = []
        for r in dep_recs:
            if "AKAP" in r.id.upper() or "NM_018747" in r.id:
                continue
            clean = "".join(c for c in str(r.seq).upper() if c not in NON_AA)
            v_unaligned.append((r.id, clean))

        with open(unaligned_fa, "w") as fh:
            for sid, seq in v_unaligned:
                fh.write(f">{sid}\n{seq}\n")

        if not aligned_fa.exists():
            aln_txt = subprocess.check_output(
                ["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(unaligned_fa)],
                text=True,
            )
            aligned_fa.write_text(aln_txt)

        # Compute within-clade pairwise AA identity range (especially important for Merbeco!)
        aln_recs = list(SeqIO.parse(aligned_fa, "fasta"))
        aln_seqs = {r.id: str(r.seq).upper() for r in aln_recs}
        aln_len = len(next(iter(aln_seqs.values())))
        pw_ids = []
        slist = list(aln_seqs.values())
        for i in range(len(slist)):
            for j in range(i + 1, len(slist)):
                ov = [(a, b) for a, b in zip(slist[i], slist[j]) if a not in NON_AA and b not in NON_AA]
                if ov:
                    pw_ids.append(100.0 * sum(a == b for a, b in ov) / len(ov))

        # Step 1: Unconstrained viral-only ML tree + ModelFinder (-m MFP -asr --seed 2024 -T 2)
        base_pre = cdir / "pure_viral_base"
        if not (cdir / "pure_viral_base.treefile").exists():
            subprocess.run(
                [
                    "iqtree3", "-s", str(aligned_fa), "-st", "AA", "-m", "MFP",
                    "-asr", "-T", "2", "--seed", "2024", "-pre", str(base_pre), "-redo", "-quiet",
                ],
                check=True,
            )

        # Parse exact best-fit model from base .iqtree
        iq_txt = (cdir / "pure_viral_base.iqtree").read_text()
        best_model = re.search(r"Best-fit model according to BIC:\s*(\S+)", iq_txt).group(1)

        # Step 2: Midpoint-root the viral-only ML tree and attach zero-info __ROOT_PROBE__ (bl=1e-6)
        probed_fa = cdir / "pure_viral_probed.fa"
        probed_nwk = cdir / "pure_viral_probed.nwk"
        probed_pre = cdir / "pure_viral_probed"

        t = dendropy.Tree.get(path=str(cdir / "pure_viral_base.treefile"), schema="newick", preserve_underscores=True)
        for nd in t.internal_nodes():
            nd.label = None
        t.reroot_at_midpoint(update_bipartitions=False)
        for nd in t.internal_nodes():
            nd.label = None
        # Attach __ROOT_PROBE__ at exact midpoint root with fixed branch length 0.01 (-blfix locks midpoint branch lengths!)
        probe_taxon = dendropy.Taxon(label="__ROOT_PROBE__")
        t.taxon_namespace.add_taxon(probe_taxon)
        probe_node = dendropy.Node(taxon=probe_taxon, edge_length=0.01)
        t.seed_node.add_child(probe_node)
        t.write(path=str(probed_nwk), schema="newick", suppress_rooting=True, unquoted_underscores=True)

        # Append trailing 1-col dummy probe site ('-' for all viruses, 'A' for __ROOT_PROBE__) so IQ-TREE accepts all-gap probe cleanly
        with open(probed_fa, "w") as fh:
            for r in aln_recs:
                fh.write(f">{r.id}\n{str(r.seq).upper()}-\n")
            fh.write(f">__ROOT_PROBE__\n{'-' * aln_len}A\n")

        if not (cdir / "pure_viral_probed.state").exists():
            subprocess.run(
                [
                    "iqtree3", "-s", str(probed_fa), "-st", "AA", "-m", best_model,
                    "-te", str(probed_nwk), "-blfix", "-asr", "-T", "2", "--seed", "2024",
                    "-pre", str(probed_pre), "-redo", "-quiet",
                ],
                check=True,
            )

        node_lbl, st_df, left_tips, right_tips = extract_probed_node_state(cdir, "pure_viral_probed")
        st_df = st_df[st_df["Site"] <= aln_len].reset_index(drop=True)
        print(
            f"  [{clade:<7}] n={len(aln_recs):>2}, aln_len={aln_len:>3}, model={best_model:<14}, "
            f"min_pwID={min(pw_ids):4.1f}%, root={node_lbl} (sisters={len(left_tips)}|{len(right_tips)})"
        )
        results[clade] = {
            "dir": cdir,
            "model": best_model,
            "n_viral": len(aln_recs),
            "aln_len": aln_len,
            "min_pw_id": round(min(pw_ids), 2),
            "mean_pw_id": round(float(np.mean(pw_ids)), 2),
            "aln_seqs": aln_seqs,
            "node_label": node_lbl,
            "state_df": st_df,
            "left_tips": left_tips,
            "right_tips": right_tips,
        }
    return results


def build_fastml_vs_viralonly_diff_audit() -> tuple[list[dict], list[dict]]:
    """
    Part 2: 5-clade site-by-site diff audit comparing Deposited FastML N1 vs. blind
    zero-AKAP7 viral-only IQ-TREE 3 N1 (Track I B1_fixed & B1_free on identical deposited
    alignment columns, so every column comparison is exact 1-to-1 with zero alignment ambiguity!).
    """
    print("\n=== Part 2: 5-Clade Site-by-Site Diff Audit (Deposited FastML N1 vs Blind Viral-Only IQ-TREE 3 N1) ===")
    all_diffs = []
    summaries = []

    for clade, spec in CLADE_SPECS.items():
        # Load deposited *_AKAP.fasta
        dep_recs = list(SeqIO.parse(spec["dep_fasta"], "fasta"))
        akap_rec = [r for r in dep_recs if "AKAP" in r.id.upper() or "NM_018747" in r.id][0]
        akap_seq = str(akap_rec.seq).upper()
        v_seqs = [str(r.seq).upper() for r in dep_recs if r.id != akap_rec.id]
        n_v = len(v_seqs)
        aln_len = len(akap_seq)

        # Load Deposited FastML N1
        fm_recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(spec["fastml_seq"], "fasta")}
        fm_n1 = fm_recs["N1"]
        fm_pp_map = parse_fastml_prob_marginal(spec["fastml_prob"], "N1")

        # Load Track I A1_with_NM018747, B1_fixed_probed, B1_free_probed
        t1_dir = WS2_DIR / "iqtree3_asr" / "track1_dep_aln" / clade
        # A1 basal node adjacent to NM_018747
        t_a1 = dendropy.Tree.get(path=str(t1_dir / "A1_with_NM018747.treefile"), schema="newick", preserve_underscores=True, rooting="force-unrooted")
        og_a1 = [lf for lf in t_a1.leaf_node_iter() if "AKAP" in lf.taxon.label.upper() or "NM_018747" in lf.taxon.label][0]
        og_p = og_a1.parent_node
        a1_blbl = og_p.label if (og_p and len(og_p.child_nodes()) >= 3) else ([c for c in og_p.child_nodes() if c is not og_a1][0].label)
        t_a1.reroot_at_edge(og_a1.edge, update_bipartitions=False)
        vm_a1 = [c for c in t_a1.seed_node.child_nodes() if c is not og_a1][0]
        if vm_a1.label is None:
            vm_a1.label = a1_blbl
        st_a1 = pd.read_csv(t1_dir / "A1_with_NM018747.state", sep="\t", comment="#")
        st_a1 = st_a1[st_a1["Node"] == vm_a1.label].sort_values("Site").set_index("Site")

        _, st_b1_fix, _, _ = extract_probed_node_state(t1_dir, "B1_fixed_probed")
        st_b1_fix = st_b1_fix[st_b1_fix["Site"] <= aln_len].set_index("Site")
        _, st_b1_free, _, _ = extract_probed_node_state(t1_dir, "B1_free_probed")
        st_b1_free = st_b1_free[st_b1_free["Site"] <= aln_len].set_index("Site")

        # Map FastML col1 -> deposited alignment col1 (1-to-1 when lengths match; exact MAFFT transfer on ungapped N1 when Merbeco 337 vs 314)
        if len(fm_n1) == aln_len:
            fm_col1_to_dep_col1 = {c: c for c in range(1, aln_len + 1)}
        else:
            fm_ug_chars, fm_ug_col1s = [], []
            for fc1, ch in enumerate(fm_n1, 1):
                if ch not in NON_AA:
                    fm_ug_chars.append(ch)
                    fm_ug_col1s.append(fc1)
            dep_cons = get_clade_msa_consensus(v_seqs)
            idx0_map = map_struct_seq_to_msa_cols("".join(fm_ug_chars), dep_cons, f"fm2dep_{clade}")
            fm_col1_to_dep_col1 = {fm_ug_col1s[i0]: col0 + 1 for i0, col0 in idx0_map.items()}

        def max_pp(row):
            return float(max(row[f"p_{aa}"] for aa in STD_AA))

        n_ungapped = 0
        counts = {
            "identical": 0,
            "manual_graft_pull": 0,
            "outgroup_pulled": 0,
            "low_pp_ambiguous": 0,
            "model_or_rooting_diff": 0,
        }
        n_diff_fixed = 0
        n_diff_free = 0
        ug_pos = 0
        for fm_col1 in range(1, len(fm_n1) + 1):
            fa = fm_n1[fm_col1 - 1]
            if fa in NON_AA:
                continue
            ug_pos += 1
            if fm_col1 not in fm_col1_to_dep_col1:
                continue
            col1 = fm_col1_to_dep_col1[fm_col1]
            n_ungapped += 1
            ak = akap_seq[col1 - 1]
            a1_aa = str(st_a1.loc[col1, "State"])
            b1_fix_aa = str(st_b1_fix.loc[col1, "State"])
            b1_fix_pp = round(max_pp(st_b1_fix.loc[col1]), 4)
            b1_free_aa = str(st_b1_free.loc[col1, "State"])
            b1_free_pp = round(max_pp(st_b1_free.loc[col1]), 4)
            f_pp = round(fm_pp_map[fm_col1], 4) if fm_col1 in fm_pp_map else None
            is_graft = col1 in spec["manual_graft_cols_1idx"]
            v_occ = sum(1 for s in v_seqs if s[col1 - 1] not in NON_AA) / n_v

            if fa != b1_fix_aa:
                n_diff_fixed += 1
            if fa != b1_free_aa:
                n_diff_free += 1

            # Primary categorization against blind viral-only B1_free_probed
            if fa == b1_free_aa:
                cat = "identical"
            elif is_graft and fa == ak:
                cat = "manual_graft_pull"
            elif ak not in NON_AA and fa == ak and b1_free_aa != ak:
                cat = "outgroup_pulled"
            elif (f_pp is not None and f_pp < 0.50) or b1_free_pp < 0.50:
                cat = "low_pp_ambiguous"
            else:
                cat = "model_or_rooting_diff"
            counts[cat] += 1

            all_diffs.append({
                "clade": clade,
                "aln_col_1idx": col1,
                "fastml_ungapped_pos": ug_pos,
                "viral_occupancy": round(v_occ, 3),
                "nm018747_aa": ak,
                "is_manual_graft": is_graft,
                "fastml_N1_aa": fa,
                "fastml_N1_pp": f_pp,
                "iqtree3_withAKAP_A1_aa": a1_aa,
                "iqtree3_viralOnly_fixed_aa": b1_fix_aa,
                "iqtree3_viralOnly_fixed_pp": b1_fix_pp,
                "iqtree3_viralOnly_free_aa": b1_free_aa,
                "iqtree3_viralOnly_free_pp": b1_free_pp,
                "diff_vs_viralOnly_free": fa != b1_free_aa,
                "diff_vs_viralOnly_fixed": fa != b1_fix_aa,
                "diff_category": cat,
            })

        srow = {
            "clade": clade,
            "fastml_N1_ungapped_len": n_ungapped,
            "n_identical_to_viralOnly_free": counts["identical"],
            "pct_identical_to_viralOnly_free": round(100.0 * counts["identical"] / n_ungapped, 2),
            "n_total_diffs_vs_viralOnly_free": n_diff_free,
            "n_total_diffs_vs_viralOnly_fixed": n_diff_fixed,
            "n_manual_graft_pull": counts["manual_graft_pull"],
            "n_outgroup_pulled": counts["outgroup_pulled"],
            "n_low_pp_ambiguous": counts["low_pp_ambiguous"],
            "n_model_or_rooting_diff": counts["model_or_rooting_diff"],
        }
        summaries.append(srow)
        print(
            f"  [{clade:<7}] len={n_ungapped:>3} | ident={counts['identical']:>3} ({srow['pct_identical_to_viralOnly_free']:5.1f}%) | "
            f"diffs_free={n_diff_free:>2} (fixed={n_diff_fixed:>2}) -> graft={counts['manual_graft_pull']}, "
            f"og_pull={counts['outgroup_pulled']}, lowPP={counts['low_pp_ambiguous']}, model/root={counts['model_or_rooting_diff']}"
        )

    pd.DataFrame(all_diffs).to_csv(OUT_DIR / "fastml_vs_viralonly_5clade_diffs.csv", index=False)
    pd.DataFrame(summaries).to_csv(OUT_DIR / "fastml_vs_viralonly_5clade_summary.csv", index=False)
    return all_diffs, summaries


def blosum_score(a: str, b: str) -> float:
    return float(BLOSUM62[a, b])


def score_track3_3d_anchored(pure_viral_runs: dict) -> list[dict]:
    """
    Part 3b: Project blind zero-AKAP7 viral-only N1 (both pure_mafft_viral AND deposited_viral)
    + extant tips strictly onto 3D US-align (<5.0 A) homologous sites against all 6 primary
    vertebrate AKAP7 orthologs (anchored on True Human 5JJ2 + cross-checked on Rat 2VFK).
    """
    print("\n=== Part 3b: Track III 3D-Structure-Anchored Blind Viral-Only Scoring (6 Vertebrate AKAP7s) ===")
    prov = json.loads((OUT_DIR / "vertebrate_akap7_provenance.json").read_text())
    primary_keys = prov["primary_track3_keys"]
    akap_pde205 = {r["key"]: r["pde_205_aligned"] for r in prov["orthologs"] if r["key"] in primary_keys}
    print("  Primary vertebrate AKAP7 panel:", primary_keys)

    # Precompute BLOSUM62 20x20 lookup array ordered by STD_AA
    aa_to_idx = {aa: i for i, aa in enumerate(STD_AA)}
    b62_mat = np.array([[blosum_score(a, b) for b in STD_AA] for a in STD_AA], dtype=np.float64)

    # Map PDB residue numbers of 5JJ2 (res 83..286 -> 205-aa idx0 0..203) and 2VFK (res 88..292 -> 0..204)
    ref_anchors = [
        ("5JJ2_TrueHuman", WS3_REFS / "5JJ2_TrueHuman_AKAP7_MLI.pdb", 83),
        ("2VFK_Rat", WS3_REFS / "2VFK_HsAKAP7_AMP.pdb", 88),
    ]

    # Load deposited_viral (Track I B1_free_probed) cleanly for all 5 clades
    dep_viral_runs = {}
    for clade, spec in CLADE_SPECS.items():
        t1_dir = WS2_DIR / "iqtree3_asr" / "track1_dep_aln" / clade
        recs = list(SeqIO.parse(t1_dir / "B1_free_probed.fa", "fasta"))
        aln_seqs = {r.id: str(r.seq)[:-1].upper() for r in recs if r.id != "__ROOT_PROBE__"}
        aln_len = len(next(iter(aln_seqs.values())))
        node_lbl, st_df, left_tips, right_tips = extract_probed_node_state(t1_dir, "B1_free_probed")
        st_df = st_df[st_df["Site"] <= aln_len].reset_index(drop=True)
        iq_txt = (t1_dir / "B1_free_base.iqtree").read_text()
        model = re.search(r"Best-fit model according to BIC:\s*(\S+)", iq_txt).group(1)
        dep_viral_runs[clade] = {
            "model": model,
            "n_viral": len(aln_seqs),
            "aln_len": aln_len,
            "aln_seqs": aln_seqs,
            "node_label": node_lbl,
            "state_df": st_df,
            "left_tips": left_tips,
            "right_tips": right_tips,
        }

    rng = np.random.default_rng(BOOT_SEED)
    all_rows = []

    for anchor_name, anchor_pdb, res_offset in ref_anchors:
        for clade, spec in CLADE_SPECS.items():
            # 3D US-align between clade structural anchor & vertebrate AKAP7 crystal anchor
            us = run_usalign_3d_map(spec["struct_pdb"], anchor_pdb, f"t3_{anchor_name}_{clade}")
            # Keep only 3D <5.0 A pairs falling inside the canonical 205-aa PDE coordinate system (0..204)
            valid_3d_pairs = []
            for p in us["pairs_lt5"]:
                ak_idx0 = p["ref_resnum"] - res_offset
                if 0 <= ak_idx0 < 205:
                    valid_3d_pairs.append((p["mob_idx0"], ak_idx0, p["ca_dist_A"]))

            for msa_mode, run_dict in [
                ("pure_mafft_viral", pure_viral_runs[clade]),
                ("deposited_viral", dep_viral_runs[clade]),
            ]:
                # Only cross-check 2VFK anchor on pure_mafft_viral to keep CSV clean & focused,
                # while running FULL 5 clades x 2 MSAs x 6 AKAP7 orthologs on primary 5JJ2_TrueHuman anchor!
                if anchor_name == "2VFK_Rat" and msa_mode != "pure_mafft_viral":
                    continue

                aln_seqs = run_dict["aln_seqs"]
                tip_ids = sorted(aln_seqs.keys())
                n_v = len(tip_ids)
                v_list = [aln_seqs[t] for t in tip_ids]
                cons = get_clade_msa_consensus(v_list)
                struct_idx0_to_col0 = map_struct_seq_to_msa_cols(us["mob_seq"], cons, f"t3_{anchor_name}_{clade}_{msa_mode}")

                # Build N1 probability matrix indexed by col0 (0-based)
                st_df = run_dict["state_df"]
                p_cols = [f"p_{aa}" for aa in STD_AA]
                prob_mat = st_df[p_cols].to_numpy(dtype=np.float64)  # shape (aln_len, 20)
                map_states = st_df["State"].tolist()
                assert len(map_states) == run_dict["aln_len"]

                # Sister-clade tip weights (each basal sister clade gets total weight 0.5)
                left_set = set(run_dict["left_tips"])
                right_set = set(run_dict["right_tips"])
                if left_set and right_set:
                    tip_weights_bal = np.array(
                        [0.5 / len(left_set) if t in left_set else 0.5 / len(right_set) for t in tip_ids],
                        dtype=np.float64,
                    )
                else:
                    tip_weights_bal = np.full(n_v, 1.0 / n_v, dtype=np.float64)
                tip_weights_unw = np.full(n_v, 1.0 / n_v, dtype=np.float64)

                for ak_key, ak_seq205 in akap_pde205.items():
                    # Filter 3D pairs to columns with >=50% viral occupancy & non-gap in target AKAP7 ortholog
                    scored_cols = []
                    for mob_i0, ak_i0, ca_d in valid_3d_pairs:
                        if mob_i0 not in struct_idx0_to_col0:
                            continue
                        col0 = struct_idx0_to_col0[mob_i0]
                        ak_aa = ak_seq205[ak_i0]
                        if ak_aa in NON_AA or ak_aa not in aa_to_idx:
                            continue
                        if sum(1 for s in v_list if s[col0] not in NON_AA) < 0.5 * n_v:
                            continue
                        scored_cols.append((col0, ak_aa, ca_d))

                    L = len(scored_cols)
                    assert L >= 50, f"Too few 3D-anchored columns ({L}) for {clade} {msa_mode} {ak_key}"

                    # Per-site arrays (length L) for N1 and extant tips
                    n1_map_id = np.zeros(L, dtype=np.float64)
                    n1_awp_id = np.zeros(L, dtype=np.float64)
                    n1_map_b62 = np.zeros(L, dtype=np.float64)
                    n1_awp_b62 = np.zeros(L, dtype=np.float64)
                    ext_unw_id = np.zeros(L, dtype=np.float64)
                    ext_bal_id = np.zeros(L, dtype=np.float64)
                    ext_unw_b62 = np.zeros(L, dtype=np.float64)
                    ext_bal_b62 = np.zeros(L, dtype=np.float64)
                    n1_max_pp = np.zeros(L, dtype=np.float64)

                    for s_idx, (col0, ak_aa, _) in enumerate(scored_cols):
                        ak_i = aa_to_idx[ak_aa]
                        m_aa = map_states[col0]
                        probs = prob_mat[col0]
                        n1_max_pp[s_idx] = float(np.max(probs))
                        n1_map_id[s_idx] = 100.0 if m_aa == ak_aa else 0.0
                        n1_awp_id[s_idx] = 100.0 * float(probs[ak_i])
                        n1_map_b62[s_idx] = b62_mat[aa_to_idx[m_aa], ak_i]
                        n1_awp_b62[s_idx] = float(np.dot(probs, b62_mat[:, ak_i]))

                        # Extant tips (skip missing/gap tips per column, renormalizing weights cleanly)
                        valid_mask = np.array([aln_seqs[t][col0] not in NON_AA and aln_seqs[t][col0] in aa_to_idx for t in tip_ids], dtype=bool)
                        tip_matches = np.array([100.0 if aln_seqs[t][col0] == ak_aa else 0.0 for t in tip_ids], dtype=np.float64)
                        tip_b62s = np.array([b62_mat[aa_to_idx[aln_seqs[t][col0]], ak_i] if valid_mask[k] else 0.0 for k, t in enumerate(tip_ids)], dtype=np.float64)

                        wu = tip_weights_unw[valid_mask]
                        wu = wu / wu.sum()
                        wb = tip_weights_bal[valid_mask]
                        wb = wb / wb.sum()

                        ext_unw_id[s_idx] = float(np.dot(wu, tip_matches[valid_mask]))
                        ext_bal_id[s_idx] = float(np.dot(wb, tip_matches[valid_mask]))
                        ext_unw_b62[s_idx] = float(np.dot(wu, tip_b62s[valid_mask]))
                        ext_bal_b62[s_idx] = float(np.dot(wb, tip_b62s[valid_mask]))

                    # Paired 10,000-replicate site bootstrap CIs (exact deterministic seed)
                    boot_idx = rng.integers(0, L, size=(N_BOOT, L))

                    def boot_ci_and_p(diff_vec):
                        obs = float(np.mean(diff_vec))
                        bmeans = diff_vec[boot_idx].mean(axis=1)
                        lo, hi = np.percentile(bmeans, [2.5, 97.5])
                        # Two-sided bootstrap p-value testing H0: delta == 0
                        p_two = 2.0 * min(float(np.mean(bmeans <= 0.0)), float(np.mean(bmeans >= 0.0)))
                        p_two = min(1.0, max(p_two, 1.0 / N_BOOT))
                        return round(obs, 3), round(float(lo), 3), round(float(hi), 3), round(p_two, 5)

                    d_map_id_u, d_map_id_u_lo, d_map_id_u_hi, p_map_id_u = boot_ci_and_p(n1_map_id - ext_unw_id)
                    d_map_id_b, d_map_id_b_lo, d_map_id_b_hi, p_map_id_b = boot_ci_and_p(n1_map_id - ext_bal_id)
                    d_awp_id_u, d_awp_id_u_lo, d_awp_id_u_hi, p_awp_id_u = boot_ci_and_p(n1_awp_id - ext_unw_id)
                    d_awp_id_b, d_awp_id_b_lo, d_awp_id_b_hi, p_awp_id_b = boot_ci_and_p(n1_awp_id - ext_bal_id)

                    d_map_b62_u, d_map_b62_u_lo, d_map_b62_u_hi, p_map_b62_u = boot_ci_and_p(n1_map_b62 - ext_unw_b62)
                    d_map_b62_b, d_map_b62_b_lo, d_map_b62_b_hi, p_map_b62_b = boot_ci_and_p(n1_map_b62 - ext_bal_b62)
                    d_awp_b62_u, d_awp_b62_u_lo, d_awp_b62_u_hi, p_awp_b62_u = boot_ci_and_p(n1_awp_b62 - ext_unw_b62)
                    d_awp_b62_b, d_awp_b62_b_lo, d_awp_b62_b_hi, p_awp_b62_b = boot_ci_and_p(n1_awp_b62 - ext_bal_b62)

                    all_rows.append({
                        "anchor_3d": anchor_name,
                        "clade": clade,
                        "msa_mode": msa_mode,
                        "iqtree_model": run_dict["model"],
                        "n_viral": n_v,
                        "sister_split": f"{len(left_set)}|{len(right_set)}",
                        "akap7_ortholog": ak_key,
                        "n_3d_sites_lt5A": L,
                        "mean_3d_ca_dist_A": round(float(np.mean([x[2] for x in scored_cols])), 2),
                        "n1_mean_max_pp": round(float(np.mean(n1_max_pp)), 4),
                        # (a) Binary MAP %ID
                        "N1_MAP_id_pct": round(float(np.mean(n1_map_id)), 2),
                        "Extant_unw_id_pct": round(float(np.mean(ext_unw_id)), 2),
                        "Extant_bal_id_pct": round(float(np.mean(ext_bal_id)), 2),
                        "delta_MAP_id_vs_unw": d_map_id_u,
                        "delta_MAP_id_vs_unw_ci95_lo": d_map_id_u_lo,
                        "delta_MAP_id_vs_unw_ci95_hi": d_map_id_u_hi,
                        "p_MAP_id_vs_unw": p_map_id_u,
                        "delta_MAP_id_vs_bal": d_map_id_b,
                        "delta_MAP_id_vs_bal_ci95_lo": d_map_id_b_lo,
                        "delta_MAP_id_vs_bal_ci95_hi": d_map_id_b_hi,
                        "p_MAP_id_vs_bal": p_map_id_b,
                        # (b) Posterior-Weighted AWP %ID
                        "N1_AWP_id_pct": round(float(np.mean(n1_awp_id)), 2),
                        "delta_AWP_id_vs_unw": d_awp_id_u,
                        "delta_AWP_id_vs_unw_ci95_lo": d_awp_id_u_lo,
                        "delta_AWP_id_vs_unw_ci95_hi": d_awp_id_u_hi,
                        "p_AWP_id_vs_unw": p_awp_id_u,
                        "delta_AWP_id_vs_bal": d_awp_id_b,
                        "delta_AWP_id_vs_bal_ci95_lo": d_awp_id_b_lo,
                        "delta_AWP_id_vs_bal_ci95_hi": d_awp_id_b_hi,
                        "p_AWP_id_vs_bal": p_awp_id_b,
                        # (c) Continuous BLOSUM62 (MAP & Posterior-Weighted)
                        "N1_MAP_B62": round(float(np.mean(n1_map_b62)), 3),
                        "N1_AWP_B62": round(float(np.mean(n1_awp_b62)), 3),
                        "Extant_unw_B62": round(float(np.mean(ext_unw_b62)), 3),
                        "Extant_bal_B62": round(float(np.mean(ext_bal_b62)), 3),
                        "delta_MAP_B62_vs_unw": d_map_b62_u,
                        "delta_MAP_B62_vs_unw_ci95_lo": d_map_b62_u_lo,
                        "delta_MAP_B62_vs_unw_ci95_hi": d_map_b62_u_hi,
                        "p_MAP_B62_vs_unw": p_map_b62_u,
                        "delta_MAP_B62_vs_bal": d_map_b62_b,
                        "delta_MAP_B62_vs_bal_ci95_lo": d_map_b62_b_lo,
                        "delta_MAP_B62_vs_bal_ci95_hi": d_map_b62_b_hi,
                        "p_MAP_B62_vs_bal": p_map_b62_b,
                        "delta_AWP_B62_vs_unw": d_awp_b62_u,
                        "delta_AWP_B62_vs_unw_ci95_lo": d_awp_b62_u_lo,
                        "delta_AWP_B62_vs_unw_ci95_hi": d_awp_b62_u_hi,
                        "p_AWP_B62_vs_unw": p_awp_b62_u,
                        "delta_AWP_B62_vs_bal": d_awp_b62_b,
                        "delta_AWP_B62_vs_bal_ci95_lo": d_awp_b62_b_lo,
                        "delta_AWP_B62_vs_bal_ci95_hi": d_awp_b62_b_hi,
                        "p_AWP_B62_vs_bal": p_awp_b62_b,
                    })

                # Print concise Human 5JJ2 summary line per (anchor, clade, msa_mode)
                r_h = [r for r in all_rows if r["anchor_3d"] == anchor_name and r["clade"] == clade and r["msa_mode"] == msa_mode and r["akap7_ortholog"] == "Human_5JJ2_Q9P0M2"][0]
                print(
                    f"  [{anchor_name:<14} | {clade:<7} | {msa_mode:<16}] L={r_h['n_3d_sites_lt5A']:>3} | "
                    f"MAP_ID={r_h['N1_MAP_id_pct']:5.2f}% (Δu={r_h['delta_MAP_id_vs_unw']:+5.2f}, Δb={r_h['delta_MAP_id_vs_bal']:+5.2f}) | "
                    f"AWP_ID={r_h['N1_AWP_id_pct']:5.2f}% (Δu={r_h['delta_AWP_id_vs_unw']:+5.2f}, Δb={r_h['delta_AWP_id_vs_bal']:+5.2f}) | "
                    f"AWP_B62 Δu={r_h['delta_AWP_B62_vs_unw']:+.3f} (p={r_h['p_AWP_B62_vs_unw']:.4f}), Δb={r_h['delta_AWP_B62_vs_bal']:+.3f} (p={r_h['p_AWP_B62_vs_bal']:.4f})"
                )

    pd.DataFrame(all_rows).to_csv(OUT_DIR / "track3_3d_anchored_scores.csv", index=False)
    (OUT_DIR / "track3_3d_anchored_summary.json").write_text(
        json.dumps({"boot_reps": N_BOOT, "boot_seed": BOOT_SEED, "n_rows": len(all_rows), "rows": all_rows}, indent=2)
    )
    return all_rows


def main():
    t2_acc = audit_track2_mafft_vs_3d()
    _, diff_sum = build_fastml_vs_viralonly_diff_audit()
    pure_runs = run_pure_viral_only_asr()
    t3_rows = score_track3_3d_anchored(pure_runs)
    print(f"\n[DONE] [WS2-F2] complete! Track II audit ({len(t2_acc)} clades), FastML diffs ({len(diff_sum)} clades), Track III scores ({len(t3_rows)} rows).")


if __name__ == "__main__":
    main()
