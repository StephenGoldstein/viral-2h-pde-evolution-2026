#!/usr/bin/env python3
"""
Workstream 2 — Script 2: FastML Marginal Posterior Probability Audit.

Parses:
- original_data/ancestral_reconstructions/Merbeco_outFile_prob_marginal.txt
- original_data/ancestral_reconstructions/RVBG_outFile_prob_marginal.txt
- All 5 *_outFile_seq_marginal.txt & *_outTreeFileAncestor.txt files
- All deposited original_data/structural_models/Anc*.fasta & *_ranked_0.pdb files

Produces:
- ws2_2_fastml_node_mapping.csv (all internal nodes across all 5 clades, descendant counts, named ancestor mapping, Anc*.fasta verification)
- ws2_2_fastml_pp_summary.csv (per-node PP stats for all internal nodes in Merbeco & RVBG, both ungapped and all-columns)
- ws2_2_fastml_site_profiles.csv (per-site PP, MAP aa, 2nd-best aa, pLDDT, tip X/gap fractions, motif tags for key Merbeco & RVBG ancestors)
- ws2_2_fastml_motif_pp.csv (exact site-by-site PP at catalytic HxS/T motifs, conserved AKAP7 motifs, and ADD N-terminus)
- ws2_2_fastml_audit_summary.json (cross-verification vs log-likelihood softmax, Merbeco 314 vs 337 column audit, X-padding JTT-prior behavior, PP vs pLDDT correlations)
"""

import csv
import json
import math
import os
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio import PDB, SeqIO
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
ORIG_PHYLO = ROOT / "original_data" / "phylogenetics"
ORIG_ASR = ROOT / "original_data" / "ancestral_reconstructions"
ORIG_STRUCT = ROOT / "original_data" / "structural_models"
OUT_DIR = ROOT / "results" / "ws2_asr_divergence"
OUT_DIR.mkdir(parents=True, exist_ok=True)

AA_ORDER = list("ARNDCQEGHILKMFPSTWYV")
BAD_CHARS = set("-Xx?.*")


def parse_ancestor_tree(path: Path):
    """Parse FastML *_outTreeFileAncestor.txt into parent/children dicts and depth/leaf maps."""
    parent = {}
    children = defaultdict(list)
    with open(path) as fh:
        header = fh.readline()
        for line in fh:
            parts = line.strip().split()
            if not parts:
                continue
            name = parts[0]
            par = parts[1]
            parent[name] = par
            if len(parts) > 2:
                children[name] = parts[2:]
            else:
                children[name] = []

    roots = [n for n, p in parent.items() if p == "root!"]
    assert len(roots) == 1, f"Expected 1 root in {path}, got {roots}"
    root = roots[0]

    # Compute depth and descendant leaves
    depth = {root: 0}
    stack = [root]
    while stack:
        u = stack.pop()
        for c in children[u]:
            depth[c] = depth[u] + 1
            stack.append(c)

    leaves = {}

    def get_leaves(u):
        if not children[u]:
            leaves[u] = [u]
            return leaves[u]
        res = []
        for c in children[u]:
            res.extend(get_leaves(c))
        leaves[u] = res
        return res

    get_leaves(root)
    return root, parent, children, depth, leaves


def parse_fastml_prob_marginal(path: Path):
    """
    Parse all three CSV blocks ('marginal probs', 'marginal posterior probs',
    'marginal log likelihood') from a FastML *_outFile_prob_marginal.txt file.
    Verifies:
      1. Every row of 'marginal posterior probs' sums to 1.0 (within 1e-3).
      2. Every row of 'marginal log likelihood' equals log('marginal probs') (within 1e-3).
    Note: Under JTT+Gamma, FastML's 'marginal posterior probs' are normalized across the
    Gamma rate categories, whereas 'marginal probs' / 'marginal log likelihood' are the
    unnormalized joint likelihoods P(D, state).
    """
    post = defaultdict(dict)
    mprob = defaultdict(dict)
    logl = defaultdict(dict)
    section = None

    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("+++"):
                if "marginal posterior probs" in s:
                    section = "post"
                elif "marginal log likelihood" in s:
                    section = "logl"
                elif "marginal probs" in s:
                    section = "mprob"
                else:
                    section = "other"
                continue
            if section in ("post", "mprob", "logl"):
                if s.startswith("node,site,"):
                    col_aas = s.split(",")[2:]
                    assert col_aas == AA_ORDER, f"Unexpected AA order: {col_aas}"
                    continue
                parts = s.split(",")
                if len(parts) == 22:
                    node = parts[0]
                    site = int(parts[1])
                    vals = np.array([float(x) for x in parts[2:]], dtype=np.float64)
                    if section == "post":
                        post[node][site] = vals
                    elif section == "mprob":
                        mprob[node][site] = vals
                    else:
                        logl[node][site] = vals

    max_sum_err = 0.0
    max_log_err = 0.0
    n_checked = 0
    for node in post:
        for site, pvec in post[node].items():
            serr = abs(float(np.sum(pvec)) - 1.0)
            if serr > max_sum_err:
                max_sum_err = serr
            if node in mprob and site in mprob[node] and node in logl and site in logl[node]:
                mp = mprob[node][site]
                ll = logl[node][site]
                mask = mp > 1e-12
                if np.any(mask):
                    lerr = float(np.max(np.abs(np.log(mp[mask]) - ll[mask])))
                    if lerr > max_log_err:
                        max_log_err = lerr
            n_checked += 1
    assert n_checked > 0, f"No rows verified in {path}"
    assert max_sum_err < 1e-3, f"Posterior prob rows do not sum to 1.0 in {path}: max_err={max_sum_err}"
    return post, max_sum_err, max_log_err, n_checked


def extract_pdb_plddt(pdb_path: Path):
    """Extract residue sequence and per-residue C-alpha pLDDT from an AlphaFold2 PDB."""
    from Bio.Data.PDBData import protein_letters_3to1
    parser = PDB.PDBParser(QUIET=True)
    struct = parser.get_structure(pdb_path.stem, str(pdb_path))
    chain = struct[0]["A"]
    seq = []
    plddts = []
    for r in chain:
        if r.id[0] != " ":
            continue
        seq.append(protein_letters_3to1.get(r.get_resname(), "X"))
        plddts.append(float(r["CA"].get_bfactor()))
    return "".join(seq), plddts


def main():
    print("=== WS2-2: FastML Marginal Posterior Probability & Node Mapping Audit ===")

    # 1. Load deposited Anc*.fasta files
    anc_fastas = {}
    for fn in sorted(ORIG_STRUCT.glob("Anc*.fasta")):
        rec = list(SeqIO.parse(str(fn), "fasta"))[0]
        anc_fastas[rec.id] = {
            "filename": fn.name,
            "stem": fn.stem,
            "seq": "".join(c for c in str(rec.seq).upper() if c not in BAD_CHARS),
        }

    # Named ancestors from PNAS 2024 Figs. 3, 4, 6, 7, 8 (mapped by clade & FastML node ID)
    # Verified directly from Anc*.fasta headers + descendant leaf inspection
    known_named_nodes = {
        "Embeco": {
            "N1": "AncEmbeco (Fig.3A root, trifurcating with NM_018747)",
            "N2": "AncEqCoV (Equine CoV clade, Fig.3A)",
            "N8": "AncOC43+Rodent",
            "N9": "AncOC43 (HCoV-OC43 clade, Fig.3A)",
            "N22": "AncRodent (rodent embecoviruses, Fig.3A)",
            "N24": "AncGrimso (bank vole Grimso clade, Fig.3A/6A)",
            "N25": "AncHKU24 (rat CoV HKU24 clade, Fig.3A/5C)",
            "N34": "AncMHV (MHV clade, Fig.3A/6A)",
        },
        "Merbeco": {
            "N1": "AncMerbeco (Fig.3B root, trifurcating with NM_018747)",
            "N2": "AncHKU4+HKU5",
            "N3": "AncHKU5 (HKU5 clade, Fig.3B)",
            "N5": "AncHKU4 (HKU4+Pangolin clade, Fig.3B/6D)",
            "N6": "AncHKU4_bat (HKU4 bat clade without Pangolin)",
            "N9": "AncMERS+Euro+HKU25+MOW",
            "N13": "AncMERS (MERS/NeoCoV clade, Fig.3B/6D)",
            "N16": "AncHKU25 (HKU25/SC2013/VsCoV clade, Fig.3B/6D)",
            "N25": "AncEuro (European bat MERSr-CoV clade, Fig.3B/6D)",
        },
        "RVA": {
            "N1": "AncRVA (Fig.7A root, trifurcating with NM_018747)",
            "N2": "AncRVA_noNC040408",
            "N4": "RVA_clade_N4",
            "N19": "RVA_clade_N19",
        },
        "RVBG": {
            "N1": "AncRVBG (Fig.7C root, trifurcating with NM_018747)",
            "N2": "AncRVG (RVG clade, Fig.7C)",
            "N3": "AncRVG_Waterbird (Waterbird clade, Fig.7C)",
            "N4": "AncRVG_Chicken (Chicken clade, Fig.7C)",
            "N9": "AncRVB (RVB clade, Fig.7C)",
            "N10": "AncRVB_Porcine_candidate_N10",
            "N16": "AncRVB_BovineHuman_candidate_N16",
            "N17": "AncRVB_Bovine_candidate_N17",
            "N20": "AncRVB_Human_candidate_N20",
        },
        "ToV": {
            "N1": "AncToV (Fig.4D root, trifurcating with NM_018747)",
            "N2": "AncToV_noAntelope",
        },
    }

    # 2. Parse all 5 FastML seq_marginal & outTreeFileAncestor files
    node_map_rows = []
    fastml_data = {}
    merbeco_col_audit = {}

    for clade in ["Embeco", "Merbeco", "RVA", "RVBG", "ToV"]:
        seq_fn = ORIG_ASR / f"{clade}_outFile_seq_marginal.txt"
        tree_fn = ORIG_ASR / f"{clade}_outTreeFileAncestor.txt"
        aln_fn = ORIG_PHYLO / f"{clade}_AKAP.fasta"

        root, parent, children, depth, leaves = parse_ancestor_tree(tree_fn)
        seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(seq_fn), "fasta")}
        aln_seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(aln_fn), "fasta")}
        fastml_data[clade] = {
            "root": root,
            "parent": parent,
            "children": children,
            "depth": depth,
            "leaves": leaves,
            "seqs": seqs,
            "aln_seqs": aln_seqs,
        }

        # Verify trifurcation at N1 with NM_018747!
        root_children = children[root]
        akap_direct_child = any("NM_018747" in c for c in root_children)
        print(f"  [{clade:7s}] root={root}, children={root_children}, AKAP_direct_child={akap_direct_child}, fml_cols={len(next(iter(seqs.values())))}, aln_cols={len(next(iter(aln_seqs.values())))}")

        # Special audit of Merbeco 314 vs 337 columns
        if clade == "Merbeco":
            tips_fml = {k: v for k, v in seqs.items() if not (k.startswith("N") and k[1:].isdigit())}
            all_x_or_gap_cols = []
            mostly_x_cols = []
            for ci in range(337):
                col = [v[ci] for v in tips_fml.values()]
                n_real = sum(1 for c in col if c not in BAD_CHARS)
                n_x = sum(1 for c in col if c == "X")
                n_gap = sum(1 for c in col if c == "-")
                if n_real == 0:
                    all_x_or_gap_cols.append(ci + 1)
                if n_x >= len(col) * 0.5:
                    mostly_x_cols.append(ci + 1)
            # Check tip real lengths identical between 314 and 337
            all_real_same = all(
                "".join(c for c in aln_seqs[k] if c not in BAD_CHARS)
                == "".join(c for c in tips_fml[k] if c not in BAD_CHARS)
                for k in aln_seqs
            )
            merbeco_col_audit = {
                "Merbeco_AKAP_fasta_cols": 314,
                "Merbeco_FastML_cols": 337,
                "col_difference": 23,
                "all_28_tip_real_aa_identical": all_real_same,
                "n_all_X_or_gap_cols_in_FastML": len(all_x_or_gap_cols),
                "all_X_or_gap_cols_1idx": all_x_or_gap_cols,
                "n_cols_with_ge50pct_X_in_FastML": len(mostly_x_cols),
                "N1_seq_at_all_X_or_gap_cols": "".join(seqs["N1"][c - 1] for c in all_x_or_gap_cols),
            }
            print(f"    [Merbeco 337 vs 314]: all_real_same={all_real_same}, all_X_or_gap_cols={len(all_x_or_gap_cols)} -> {all_x_or_gap_cols[:10]}... (N1 chars: {merbeco_col_audit['N1_seq_at_all_X_or_gap_cols']!r})")

        # Record every internal node
        akap_fml = seqs["NM_018747_-_Akap7_FL"]
        internal_nodes = sorted(
            [n for n in seqs if n.startswith("N") and n[1:].isdigit()],
            key=lambda x: int(x[1:]),
        )
        for node in internal_nodes:
            nseq = seqs[node]
            ungapped = nseq.replace("-", "")
            # Check if matches any Anc*.fasta
            key_id = f"{clade}_{node}"
            matched_fasta = ""
            exact_match = ""
            if key_id in anc_fastas:
                matched_fasta = anc_fastas[key_id]["filename"]
                exact_match = str(ungapped == anc_fastas[key_id]["seq"])

            # Identity vs NM_018747 in FastML alignment (non-X/gap paired)
            paired = [(a, b) for a, b in zip(nseq, akap_fml) if a not in BAD_CHARS and b not in BAD_CHARS]
            id_fml_akap = round(100.0 * sum(a == b for a, b in paired) / len(paired), 2) if paired else 0.0

            viral_leaves = [l for l in leaves[node] if "NM_018747" not in l]
            node_map_rows.append({
                "clade": clade,
                "node_id": node,
                "parent": parent[node],
                "children": ";".join(children[node]),
                "depth_from_N1": depth[node],
                "is_trifurcating_AKAP_root": int(node == root and akap_direct_child),
                "n_viral_descendants": len(viral_leaves),
                "sample_viral_descendants": ";".join(viral_leaves[:5]),
                "ungapped_len_aa": len(ungapped),
                "fastml_id_to_NM018747_pct": id_fml_akap,
                "fastml_paired_cols_with_NM018747": len(paired),
                "paper_named_ancestor": known_named_nodes[clade].get(node, ""),
                "deposited_anc_fasta": matched_fasta,
                "exact_match_to_anc_fasta": exact_match,
            })

    with open(OUT_DIR / "ws2_2_fastml_node_mapping.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(node_map_rows[0].keys()))
        w.writeheader()
        w.writerows(node_map_rows)

    # 3. Parse marginal posterior probabilities for Merbeco & RVBG
    print("\n=== Parsing FastML Marginal Posterior Probability Tables (Merbeco & RVBG) ===")
    pp_summary_rows = []
    site_profile_rows = []
    motif_pp_rows = []
    audit_json = {
        "merbeco_337_vs_314_audit": merbeco_col_audit,
        "prob_table_verification": {},
        "x_padding_jtt_prior_audit": {},
        "plddt_vs_pp_correlations": {},
    }

    # Map PDBs available for Merbeco & RVBG nodes
    node_to_pdb = {
        ("Merbeco", "N1"): ORIG_STRUCT / "AncMerbeco_ranked_0.pdb",
        ("Merbeco", "N5"): ORIG_STRUCT / "AncHKU4_ranked_0.pdb",
        ("Merbeco", "N13"): ORIG_STRUCT / "AncMERS_ranked_0.pdb",
        ("Merbeco", "N16"): ORIG_STRUCT / "AncHKU25_ranked_0.pdb",
        ("RVBG", "N1"): ORIG_STRUCT / "AncRVBG_ranked_0.pdb",
        ("RVBG", "N2"): ORIG_STRUCT / "AncRVG_ranked_0.pdb",
        ("RVBG", "N3"): ORIG_STRUCT / "AncRVG_waterbird_ranked_0.pdb",
        ("RVBG", "N4"): ORIG_STRUCT / "AncRVG_chicken_ranked_0.pdb",
        ("RVBG", "N9"): ORIG_STRUCT / "AncRVB_ranked_0.pdb",
    }

    # Key nodes to write detailed site profiles for
    key_profile_nodes = {
        "Merbeco": ["N1", "N3", "N5", "N13", "N16", "N25"],
        "RVBG": ["N1", "N2", "N3", "N4", "N9", "N10", "N17", "N20"],
    }

    for clade in ["Merbeco", "RVBG"]:
        prob_fn = ORIG_ASR / f"{clade}_outFile_prob_marginal.txt"
        post, max_sum_err, max_log_err, n_checked = parse_fastml_prob_marginal(prob_fn)
        print(f"  [{clade}] Parsed {len(post)} internal nodes x {len(next(iter(post.values())))} sites; verified {n_checked} rows (max|sum(PP)-1|={max_sum_err:.2e}, max|log(mp)-ll|={max_log_err:.2e})")
        audit_json["prob_table_verification"][clade] = {
            "n_nodes": len(post),
            "n_sites": len(next(iter(post.values()))),
            "n_rows_verified": n_checked,
            "max_abs_sum_err_from_1": round(max_sum_err, 8),
            "max_abs_log_mp_vs_ll_err": round(max_log_err, 8),
        }

        seqs = fastml_data[clade]["seqs"]
        depth = fastml_data[clade]["depth"]
        leaves = fastml_data[clade]["leaves"]
        n_cols = len(next(iter(seqs.values())))
        tips = {k: v for k, v in seqs.items() if not (k.startswith("N") and k[1:].isdigit())}
        viral_tips = {k: v for k, v in tips.items() if "NM_018747" not in k}
        akap_seq = seqs["NM_018747_-_Akap7_FL"]

        # Precompute per-column tip missingness (X / gap / real)
        col_x_frac_viral = []
        col_gap_frac_viral = []
        col_real_count_viral = []
        col_akap_char = []
        for ci in range(n_cols):
            chars = [v[ci] for v in viral_tips.values()]
            col_x_frac_viral.append(sum(c == "X" for c in chars) / len(chars))
            col_gap_frac_viral.append(sum(c == "-" for c in chars) / len(chars))
            col_real_count_viral.append(sum(c not in BAD_CHARS for c in chars))
            col_akap_char.append(akap_seq[ci])

        # Identify JTT stationary equilibrium prior columns (where max PP == ~0.091904 and argmax == L!)
        n1_jtt_prior_cols_all = []
        n1_jtt_prior_cols_ungapped = []
        for site in range(1, n_cols + 1):
            pvec = post["N1"][site]
            m_pp = float(np.max(pvec))
            m_aa = AA_ORDER[int(np.argmax(pvec))]
            if abs(m_pp - 0.091904) < 1e-3 and m_aa == "L":
                n1_jtt_prior_cols_all.append(site)
                if seqs["N1"][site - 1] != "-":
                    n1_jtt_prior_cols_ungapped.append(site)

        audit_json["x_padding_jtt_prior_audit"][clade] = {
            "n_total_cols": n_cols,
            "n_N1_cols_at_JTT_stationary_prior_L_0.0919": len(n1_jtt_prior_cols_all),
            "N1_JTT_prior_cols_1idx": n1_jtt_prior_cols_all,
            "n_N1_ungapped_residues_at_JTT_prior": len(n1_jtt_prior_cols_ungapped),
            "note": (
                "Columns where all tips have 'X' (ambiguous/missing) yield the exact JTT stationary "
                "distribution (max PP = p(L) = 0.091904). FastML's indel reconstruction strips pure-gap "
                "or all-missing sites if gapped, leaving only ungapped sites in the exported Anc*.fasta."
            ),
        }
        print(
            f"    [{clade}] JTT stationary-prior columns (p(L)=0.0919): "
            f"{len(n1_jtt_prior_cols_all)} total, {len(n1_jtt_prior_cols_ungapped)} retained ungapped in N1!"
        )

        # Locate motifs on N1 ungapped sequence & map to alignment column (1-indexed)
        n1_aln = seqs["N1"]
        n1_ungapped_cols = [i + 1 for i, c in enumerate(n1_aln) if c != "-"]
        n1_ungapped_seq = n1_aln.replace("-", "")

        # Identify key functional motif columns (1-indexed alignment columns!)
        motif_col_map = {}  # col_1idx -> motif_name
        if clade == "Merbeco":
            # Find catalytic motif 1 (HVSL / HISL / HxST) and motif 2 (HLTL / HITI / HxST) in N1
            # Let's anchor using known conserved motifs in Merbeco N1
            m1 = re.search(r"H[A-Z][ST][LIVMF]", n1_ungapped_seq)
            m2 = re.search(r"H[A-Z][ST][LIVMF]", n1_ungapped_seq[m1.end() + 40 :]) if m1 else None
            # Also find AKAP7-like motifs: PNYFL-region, REK/RxxG motif before HxST2, bipartite NLS near N-term
            if m1:
                for k in range(4):
                    motif_col_map[n1_ungapped_cols[m1.start() + k]] = f"Catalytic_HxST_1_pos{k+1}"
            if m2:
                s2 = m1.end() + 40 + m2.start()
                for k in range(4):
                    motif_col_map[n1_ungapped_cols[s2 + k]] = f"Catalytic_HxST_2_pos{k+1}"
            # Also locate where AKAP7's PNYFL, HITL, HLTF align in Merbeco FastML!
            for tag, pat in [("AKAP7_PNYFL", "PNYFL"), ("AKAP7_HITL", "HITL"), ("AKAP7_HLTF", "HLTF"), ("AKAP7_GILAG", "GILAG")]:
                # search on ungapped akap_seq
                ak_cols = [i + 1 for i, c in enumerate(akap_seq) if c not in BAD_CHARS]
                ak_clean = "".join(c for c in akap_seq if c not in BAD_CHARS)
                if pat in ak_clean:
                    idx = ak_clean.index(pat)
                    for k in range(len(pat)):
                        col = ak_cols[idx + k]
                        if col not in motif_col_map:
                            motif_col_map[col] = f"{tag}_pos{k+1}"
        elif clade == "RVBG":
            # In RVBG (116 cols):
            # Col 1-3: ADD (manually prepended on NM_018747!)
            # Col 4-7: PKYY / PKYF (N-term PNYFL homolog)
            # Col 16-19: HITL (Catalytic HxS/T #1)
            # Col 88-91: HLTF / HITI / HLTN (Catalytic HxS/T #2 — note T90N in RVGinactive!)
            for k in range(3):
                motif_col_map[1 + k] = f"Nterm_ADD_manual_pos{k+1}"
            for k in range(4):
                motif_col_map[4 + k] = f"AKAP7_PNYFL_homolog_pos{k+1}"
            ak_cols = [i + 1 for i, c in enumerate(akap_seq) if c not in BAD_CHARS]
            ak_clean = "".join(c for c in akap_seq if c not in BAD_CHARS)
            for tag, pat in [("Catalytic_HxST_1", "HITL"), ("AKAP7_GILAG", "GILAG"), ("Catalytic_HxST_2", "HLTF")]:
                idx = ak_clean.index(pat)
                for k in range(len(pat)):
                    motif_col_map[ak_cols[idx + k]] = f"{tag}_pos{k+1}"

        print(f"    [{clade}] Mapped {len(motif_col_map)} functional motif columns: {sorted(motif_col_map.items())[:10]} ...")

        # Process every internal node
        internal_nodes = sorted(post.keys(), key=lambda x: int(x[1:]))
        for node in internal_nodes:
            nseq = seqs[node]
            # Verify MAP aa from post matches non-gap chars in seq_marginal!
            ungapped_pps = []
            all_pps = []
            map_mismatches = 0
            for site in range(1, n_cols + 1):
                pvec = post[node][site]
                idx_max = int(np.argmax(pvec))
                max_pp = float(pvec[idx_max])
                map_aa = AA_ORDER[idx_max]
                all_pps.append(max_pp)
                ch = nseq[site - 1]
                if ch != "-":
                    ungapped_pps.append(max_pp)
                    if ch != map_aa:
                        map_mismatches += 1

            assert map_mismatches == 0, f"MAP mismatch in {clade} {node}: {map_mismatches}"
            u = np.array(ungapped_pps)
            a = np.array(all_pps)

            # Check PP specifically on catalytic motif columns (where ungapped)
            cat1_pps = [float(np.max(post[node][c])) for c, tag in motif_col_map.items() if tag.startswith("Catalytic_HxST_1") and nseq[c - 1] != "-"]
            cat2_pps = [float(np.max(post[node][c])) for c, tag in motif_col_map.items() if tag.startswith("Catalytic_HxST_2") and nseq[c - 1] != "-"]

            # Check pLDDT correlation if PDB exists for this node
            pdb_plddt_mean = ""
            plddt_spearman_r = ""
            plddt_spearman_p = ""
            pp_low_plddt_mean = ""
            pp_high_plddt_mean = ""
            n_low_plddt = ""
            n_high_plddt = ""
            pdb_plddt_by_col = {}

            if (clade, node) in node_to_pdb:
                pdb_path = node_to_pdb[(clade, node)]
                pseq, plddts = extract_pdb_plddt(pdb_path)
                ungapped_str = nseq.replace("-", "")
                assert pseq == ungapped_str, f"PDB seq mismatch for {clade} {node} ({pdb_path.name})"
                ungapped_col_indices = [i + 1 for i, c in enumerate(nseq) if c != "-"]
                for col_1idx, pl in zip(ungapped_col_indices, plddts):
                    pdb_plddt_by_col[col_1idx] = pl
                pl_arr = np.array(plddts)
                rho, pval = stats.spearmanr(u, pl_arr)
                low_mask = pl_arr < 70.0
                high_mask = pl_arr >= 70.0
                pdb_plddt_mean = round(float(np.mean(pl_arr)), 2)
                plddt_spearman_r = round(float(rho), 4)
                plddt_spearman_p = f"{pval:.3e}"
                n_low_plddt = int(np.sum(low_mask))
                n_high_plddt = int(np.sum(high_mask))
                pp_low_plddt_mean = round(float(np.mean(u[low_mask])), 4) if n_low_plddt > 0 else ""
                pp_high_plddt_mean = round(float(np.mean(u[high_mask])), 4) if n_high_plddt > 0 else ""
                mw_p = (
                    float(stats.mannwhitneyu(u[high_mask], u[low_mask], alternative="greater").pvalue)
                    if n_low_plddt >= 3 and n_high_plddt >= 3
                    else None
                )
                audit_json["plddt_vs_pp_correlations"][f"{clade}_{node}_{pdb_path.stem.replace('_ranked_0','')}"] = {
                    "clade": clade,
                    "node": node,
                    "model": pdb_path.stem.replace("_ranked_0", ""),
                    "len_aa": len(u),
                    "mean_pp": round(float(np.mean(u)), 4),
                    "mean_plddt": pdb_plddt_mean,
                    "spearman_rho": plddt_spearman_r,
                    "spearman_p": float(pval),
                    "n_plddt_lt70": n_low_plddt,
                    "mean_pp_plddt_lt70": pp_low_plddt_mean,
                    "n_plddt_ge70": n_high_plddt,
                    "mean_pp_plddt_ge70": pp_high_plddt_mean,
                    "mannwhitney_ge70_gt_lt70_p": mw_p,
                }
                # Check N-terminal disordered region specifically for Merbeco (first 60 aa vs core 61..end)
                if clade == "Merbeco":
                    nterm_pp = float(np.mean(u[:60]))
                    core_pp = float(np.mean(u[60:]))
                    nterm_pl = float(np.mean(pl_arr[:60]))
                    core_pl = float(np.mean(pl_arr[60:]))
                    audit_json["plddt_vs_pp_correlations"][f"{clade}_{node}_{pdb_path.stem.replace('_ranked_0','')}"].update({
                        "nterm_1_60_mean_pp": round(nterm_pp, 4),
                        "nterm_1_60_mean_plddt": round(nterm_pl, 2),
                        "core_61_end_mean_pp": round(core_pp, 4),
                        "core_61_end_mean_plddt": round(core_pl, 2),
                    })

            viral_leaves = [l for l in leaves[node] if "NM_018747" not in l]
            pp_summary_rows.append({
                "clade": clade,
                "node_id": node,
                "paper_name": known_named_nodes[clade].get(node, ""),
                "depth_from_N1": depth[node],
                "n_viral_descendants": len(viral_leaves),
                "ungapped_len_aa": len(u),
                "ungapped_mean_pp": round(float(np.mean(u)), 4),
                "ungapped_median_pp": round(float(np.median(u)), 4),
                "ungapped_sd_pp": round(float(np.std(u, ddof=1)), 4),
                "ungapped_frac_ge_09": round(float(np.mean(u >= 0.9)), 4),
                "ungapped_frac_ge_07": round(float(np.mean(u >= 0.7)), 4),
                "ungapped_frac_05_to_07": round(float(np.mean((u >= 0.5) & (u < 0.7))), 4),
                "ungapped_frac_lt_05": round(float(np.mean(u < 0.5)), 4),
                "ungapped_n_lt_05": int(np.sum(u < 0.5)),
                "allcols_mean_pp": round(float(np.mean(a)), 4),
                "allcols_frac_ge_09": round(float(np.mean(a >= 0.9)), 4),
                "allcols_frac_lt_05": round(float(np.mean(a < 0.5)), 4),
                "cat_motif1_mean_pp": round(float(np.mean(cat1_pps)), 4) if cat1_pps else "",
                "cat_motif2_mean_pp": round(float(np.mean(cat2_pps)), 4) if cat2_pps else "",
                "af2_mean_plddt": pdb_plddt_mean,
                "pp_vs_plddt_spearman_r": plddt_spearman_r,
                "pp_vs_plddt_spearman_p": plddt_spearman_p,
                "n_sites_plddt_lt70": n_low_plddt,
                "mean_pp_plddt_lt70": pp_low_plddt_mean,
                "n_sites_plddt_ge70": n_high_plddt,
                "mean_pp_plddt_ge70": pp_high_plddt_mean,
            })

            # Write detailed site profiles & motif PP rows for key named nodes
            if node in key_profile_nodes[clade]:
                res_pos = 0
                for site in range(1, n_cols + 1):
                    pvec = post[node][site]
                    order = np.argsort(pvec)[::-1]
                    top_aa, top_pp = AA_ORDER[order[0]], float(pvec[order[0]])
                    sec_aa, sec_pp = AA_ORDER[order[1]], float(pvec[order[1]])
                    ch = nseq[site - 1]
                    is_gap = int(ch == "-")
                    if not is_gap:
                        res_pos += 1
                    pl_val = pdb_plddt_by_col.get(site, "")
                    mtag = motif_col_map.get(site, "")
                    is_jtt_prior = int(abs(top_pp - 0.091904) < 1e-3 and top_aa == "L")

                    site_profile_rows.append({
                        "clade": clade,
                        "node_id": node,
                        "paper_name": known_named_nodes[clade].get(node, ""),
                        "aln_col_1idx": site,
                        "ungapped_pos_1idx": res_pos if not is_gap else "",
                        "reconstructed_char": ch,
                        "is_gap": is_gap,
                        "map_aa": top_aa,
                        "map_pp": round(top_pp, 6),
                        "second_aa": sec_aa,
                        "second_pp": round(sec_pp, 6),
                        "akap7_char": col_akap_char[site - 1],
                        "matches_akap7": int(not is_gap and col_akap_char[site - 1] not in BAD_CHARS and ch == col_akap_char[site - 1]),
                        "viral_tip_x_frac": round(col_x_frac_viral[site - 1], 4),
                        "viral_tip_gap_frac": round(col_gap_frac_viral[site - 1], 4),
                        "viral_tip_real_count": col_real_count_viral[site - 1],
                        "is_jtt_stationary_prior": is_jtt_prior,
                        "af2_plddt": round(pl_val, 2) if pl_val != "" else "",
                        "motif_tag": mtag,
                    })

                    if mtag:
                        motif_pp_rows.append({
                            "clade": clade,
                            "node_id": node,
                            "paper_name": known_named_nodes[clade].get(node, ""),
                            "motif_tag": mtag,
                            "aln_col_1idx": site,
                            "ungapped_pos_1idx": res_pos if not is_gap else "",
                            "reconstructed_char": ch,
                            "akap7_char": col_akap_char[site - 1],
                            "map_aa": top_aa,
                            "map_pp": round(top_pp, 6),
                            "second_aa": sec_aa,
                            "second_pp": round(sec_pp, 6),
                            "af2_plddt": round(pl_val, 2) if pl_val != "" else "",
                        })

    # Write outputs
    with open(OUT_DIR / "ws2_2_fastml_pp_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pp_summary_rows[0].keys()))
        w.writeheader()
        w.writerows(pp_summary_rows)

    with open(OUT_DIR / "ws2_2_fastml_site_profiles.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(site_profile_rows[0].keys()))
        w.writeheader()
        w.writerows(site_profile_rows)

    with open(OUT_DIR / "ws2_2_fastml_motif_pp.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(motif_pp_rows[0].keys()))
        w.writeheader()
        w.writerows(motif_pp_rows)

    with open(OUT_DIR / "ws2_2_fastml_audit_summary.json", "w") as fh:
        json.dump(audit_json, fh, indent=2)

    print("\n--- KEY NODE FASTML POSTERIOR PROBABILITY SUMMARY (UNGAPPED RESIDUES) ---")
    print(f"{'Clade':8s} {'Node':4s} {'Len':>3s} | {'MeanPP':>6s} {'MedPP':>6s} | {'>=0.9':>6s} {'>=0.7':>6s} {'<0.5':>6s} | {'Cat1':>6s} {'Cat2':>6s} | {'pLDDT<70 PP':>11s} {'pLDDT>=70 PP':>12s} {'rho':>6s}")
    for r in pp_summary_rows:
        if r["node_id"] in key_profile_nodes[r["clade"]]:
            lt = f"{r['mean_pp_plddt_lt70']:.3f}" if r["mean_pp_plddt_lt70"] != "" else "  N/A"
            ge = f"{r['mean_pp_plddt_ge70']:.3f}" if r["mean_pp_plddt_ge70"] != "" else "  N/A"
            rh = f"{r['pp_vs_plddt_spearman_r']:.3f}" if r["pp_vs_plddt_spearman_r"] != "" else "  N/A"
            c1 = f"{r['cat_motif1_mean_pp']:.3f}" if r["cat_motif1_mean_pp"] != "" else "  N/A"
            c2 = f"{r['cat_motif2_mean_pp']:.3f}" if r["cat_motif2_mean_pp"] != "" else "  N/A"
            print(
                f"{r['clade']:8s} {r['node_id']:4s} {r['ungapped_len_aa']:3d} | "
                f"{r['ungapped_mean_pp']:6.3f} {r['ungapped_median_pp']:6.3f} | "
                f"{100*r['ungapped_frac_ge_09']:5.1f}% {100*r['ungapped_frac_ge_07']:5.1f}% {100*r['ungapped_frac_lt_05']:5.1f}% | "
                f"{c1:>6s} {c2:>6s} | {lt:>11s} {ge:>12s} {rh:>6s}"
            )
    print(f"\n[DONE] Saved all WS2-2 outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
