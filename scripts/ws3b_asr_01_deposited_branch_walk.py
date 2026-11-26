#!/usr/bin/env python3
"""
Workstream 3B (Evolution Half) — Script 1:
Exact Branch-by-Branch Mutational Walk Across ALL Deposited RVB & RVG Lineages.

Compares BOTH:
  (A) Verified viral-only midpoint-rooted IQ-TREE 3 LG+G4 tree + marginal ASR
      (results/ws2_asr_divergence/iqtree3_asr/track1_dep_aln/RVBG/B1_free_probed.{treefile,state})
      — cleanly resolves RVB (20) | RVG (8) without AKAP7 outgroup LBA!
  (B) Deposited FastML JTT+G marginal reconstruction & tree
      (original_data/ancestral_reconstructions/RVBG_outFile_{seq,prob}_marginal.txt)

Maps EVERY amino acid substitution (with exact IQ-TREE 3 & FastML marginal PP) onto every branch
along the RVG and RVB evolutionary ladders, and classifies all WS3 active-site/cleft/clamp/loop
mutations by exact phase of origin relative to catalytic T90 loss.

Outputs (results/ws3b_rvbg_deep_dive/evolution/):
  - deposited_branch_walk_all_subs.csv
  - deposited_key_sites_timeline.csv
  - deposited_branch_walk_summary.json
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

import dendropy
import numpy as np
from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
ORIG_PHYLO = ROOT / "original_data" / "phylogenetics"
ORIG_ASR = ROOT / "original_data" / "ancestral_reconstructions"
WS2_RVBG_DIR = ROOT / "results" / "ws2_asr_divergence" / "iqtree3_asr" / "track1_dep_aln" / "RVBG"
WS3_SUBS_CSV = ROOT / "results" / "ws3_structures" / "rvbg_cleft_substitutions.csv"
OUT_DIR = ROOT / "results" / "ws3b_rvbg_deep_dive" / "evolution"
OUT_DIR.mkdir(parents=True, exist_ok=True)

AA_ORDER = list("ARNDCQEGHILKMFPSTWYV")
BAD_CHARS = set("-Xx?.*")


def parse_iqtree_state(state_path: Path, max_site: int = 116):
    states = defaultdict(dict)
    with open(state_path) as fh:
        header = None
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if header is None:
                header = parts
                continue
            node = parts[0]
            site = int(parts[1])
            if site > max_site:
                continue
            aa = parts[2]
            pvec = np.array([float(x) for x in parts[3:]], dtype=np.float64)
            pp = float(pvec[AA_ORDER.index(aa)]) if aa in AA_ORDER else float(np.max(pvec))
            states[node][site] = (aa, pp, pvec)
    return states


def parse_fastml_post(prob_path: Path):
    post = defaultdict(dict)
    in_post = False
    with open(prob_path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("+++"):
                in_post = "marginal posterior probs" in s
                continue
            if in_post and s and not s.startswith("node,site,"):
                parts = s.split(",")
                if len(parts) == 22:
                    node = parts[0]
                    site = int(parts[1])
                    pvec = np.array([float(x) for x in parts[2:]], dtype=np.float64)
                    idx = int(np.argmax(pvec))
                    post[node][site] = (AA_ORDER[idx], float(pvec[idx]), pvec)
    return post


def parse_fastml_tree(path: Path):
    parent, children = {}, defaultdict(list)
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.strip().split()
            if p:
                parent[p[0]] = p[1]
                children[p[0]] = p[2:] if len(p) > 2 else []

    def get_leaves(u):
        if not children[u]:
            return [u]
        out = []
        for c in children[u]:
            out.extend(get_leaves(c))
        return out

    node_leaves = {
        n: frozenset(l for l in get_leaves(n) if "NM_018747" not in l)
        for n in parent
    }
    return parent, children, node_leaves


def main():
    print("=== WS3B-ASR-01: Exact Branch-by-Branch Mutational Walk (Deposited RVB/RVG) ===")

    # 1. Load deposited alignment (116 cols) & FastML sequences/posteriors/tree
    aln_seqs = {
        r.id: str(r.seq).upper()
        for r in SeqIO.parse(str(ORIG_PHYLO / "RVBG_AKAP.fasta"), "fasta")
        if "NM_018747" not in r.id
    }
    assert len(aln_seqs) == 28
    fml_seqs = {
        r.id: str(r.seq).upper()
        for r in SeqIO.parse(str(ORIG_ASR / "RVBG_outFile_seq_marginal.txt"), "fasta")
    }
    fml_post = parse_fastml_post(ORIG_ASR / "RVBG_outFile_prob_marginal.txt")
    fml_parent, fml_children, fml_leaves = parse_fastml_tree(ORIG_ASR / "RVBG_outTreeFileAncestor.txt")

    # 2. Load viral-only midpoint-rooted IQ-TREE 3 LG+G4 tree & marginal states
    iq_tree = dendropy.Tree.get(
        path=str(WS2_RVBG_DIR / "B1_free_probed.treefile"),
        schema="newick",
        preserve_underscores=True,
        rooting="force-unrooted",
    )
    probe = iq_tree.find_node_with_taxon_label("__ROOT_PROBE__")
    assert probe is not None
    # Capture node label of probe neighbor before rerooting
    probe_par = probe.parent_node
    root_lbl_hint = probe_par.label if (probe_par and len(probe_par.child_nodes()) >= 3) else None
    iq_tree.reroot_at_edge(probe.edge, update_bipartitions=False)
    mrca = [c for c in iq_tree.seed_node.child_nodes() if c is not probe][0]
    if mrca.label is None and root_lbl_hint is not None:
        mrca.label = root_lbl_hint
    iq_states = parse_iqtree_state(WS2_RVBG_DIR / "B1_free_probed.state", max_site=116)

    # Map every IQ-TREE node (internal + leaf) to its exact descendant leaf set & branch length
    iq_desc_to_node = {}
    iq_node_bl = {}
    iq_node_parent = {}
    for nd in iq_tree.preorder_node_iter():
        if nd is iq_tree.seed_node or nd is probe:
            continue
        if nd.is_leaf():
            lbl = nd.taxon.label
            desc = frozenset([lbl])
        else:
            lbl = nd.label
            desc = frozenset(l.taxon.label for l in nd.leaf_iter() if l.taxon.label != "__ROOT_PROBE__")
        if lbl and desc:
            iq_desc_to_node[desc] = lbl
            iq_node_bl[lbl] = float(nd.edge_length or 0.0)
            par = nd.parent_node
            if par is iq_tree.seed_node:
                iq_node_parent[lbl] = None
            else:
                iq_node_parent[lbl] = par.label

    # Verify exact clade correspondence between FastML and IQ-TREE 3 viral-only midpoint tree!
    key_clades = [
        ("AncRVBG", "N1", "Root of RVB+RVG (28 taxa)"),
        ("AncRVG", "N2", "Root of RVG (8 taxa: 2 Waterbird + 6 Chicken)"),
        ("AncRVG_waterbird", "N3", "Waterbird RVG clade (MT894415, MW388695; intact HMT)"),
        ("AncRVG_chicken", "N4", "Chicken RVG stem (6 taxa: basal HMS MH453852 + 5 HMR/HMN)"),
        ("AncRVG_HMR_HMN", "N5", "Inactivated Chicken RVG stem (5 taxa: 2 HMR + 3 HMN)"),
        ("AncRVG_HMN", "N6", "Chicken HMN clade (3 taxa: KY689678, NC_021589, KJ752086)"),
        ("AncRVG_HMN_core", "N7", "Chicken HMN pair (NC_021589 RVGinactive + KJ752086)"),
        ("AncRVG_HMR", "N8", "Chicken HMR sister clade (2 taxa: KC876012, MF768266)"),
        ("AncRVB", "N9", "Root of RVB (20 taxa)"),
        ("AncRVB_Porcine", "N10", "RVB Porcine/Asian clade (7 taxa)"),
        ("AncRVB_BovHum", "N16", "RVB Bovine+Human clade (13 taxa)"),
        ("AncRVB_Bovine", "N17", "RVB Bovine clade (4 taxa)"),
        ("AncRVB_Human", "N20", "RVB Human/Murine clade (9 taxa)"),
        ("AncRVB_GU391303_clade", "N23", "RVBactive pair (GU391303 + NC_021551)"),
    ]

    node_map = {}
    print("\n--- Node Mapping: FastML vs IQ-TREE 3 Viral-Only Midpoint (LG+G4) ---")
    for name, fml_n, desc_str in key_clades:
        lset = fml_leaves[fml_n]
        iq_n = iq_desc_to_node.get(lset)
        node_map[name] = {
            "fastml_node": fml_n,
            "iqtree_node": iq_n,
            "n_leaves": len(lset),
            "leaves": sorted(lset),
            "iqtree_branch_len": round(iq_node_bl.get(iq_n, 0.0), 5) if iq_n else None,
            "description": desc_str,
        }
        print(f"  {name:22s} | FastML={fml_n:3s} | IQ-TREE3={str(iq_n):7s} (n={len(lset):2d}, bl={node_map[name]['iqtree_branch_len']}) | {desc_str}")

    # Helper to get (aa, pp) at 1-indexed col (1..116) for any named node or leaf!
    # Important: note gap positions! In RVBG_AKAP.fasta (116 cols), col 95 is '-' in all 20 RVB + 2 Waterbird RVG,
    # and 'G' in ALL 6 Chicken RVG (MH453852, NC_021589, KJ752086, KY689678, KC876012, MF768266)!
    # Because IQ-TREE -asr treats '-' as missing data and outputs a residue at col 95, we explicitly track
    # FastML's indel reconstruction (presence/absence) AND viral tip occupancy!
    col_has_gap_in_desc = {}
    for name, meta in node_map.items():
        lset = meta["leaves"]
        col_has_gap_in_desc[name] = {
            c: (sum(1 for l in lset if aln_seqs[l][c - 1] == "-") / len(lset))
            for c in range(1, 117)
        }

    def get_state(label: str, col: int):
        """Return (fml_aa, fml_pp, iq_aa, iq_pp, tip_gap_frac)."""
        if label in aln_seqs:
            ch = aln_seqs[label][col - 1]
            return ch, 1.0, ch, 1.0, (1.0 if ch == "-" else 0.0)
        meta = node_map[label]
        fn = meta["fastml_node"]
        iqn = meta["iqtree_node"]
        f_ch = fml_seqs[fn][col - 1]
        if f_ch == "-":
            f_aa, f_pp = "-", 1.0
        else:
            f_aa, f_pp, _ = fml_post[fn][col]
            assert f_aa == f_ch
        gap_frac = col_has_gap_in_desc[label][col]
        if iqn is not None:
            iq_aa, iq_pp, _ = iq_states[iqn][col]
            # If FastML reconstructed a gap AND >90% of descendant tips have a gap, mark IQ-TREE gap as '-' too!
            if f_ch == "-" and gap_frac >= 0.90:
                iq_aa_eff = "-"
            else:
                iq_aa_eff = iq_aa
        else:
            iq_aa_eff, iq_pp = "", 0.0
        return f_aa, round(f_pp, 4), iq_aa_eff, round(iq_pp, 4), round(gap_frac, 4)

    # 3. Load WS3 structural annotations for cols 1..116
    ws3_info = {}
    if WS3_SUBS_CSV.exists():
        with open(WS3_SUBS_CSV) as fh:
            for r in csv.DictReader(fh):
                ws3_info[int(r["aln_col"])] = {
                    "cleft_shell": r.get("cleft_shell", ""),
                    "min_dist_His_A": r.get("min_dist_His_A", ""),
                    "min_dist_AMP_A": r.get("min_dist_AMP_A", ""),
                    "CA_disp_RVBact_vs_RVGinact_A": r.get("CA_disp_RVBact_vs_RVGinact_A", ""),
                    "2VFK_res": r.get("2VFK_res", ""),
                    "4RPT_res": r.get("4RPT_res", ""),
                }

    # Define ALL key evolutionary branches to walk
    branches = [
        # RVG main backbone -> functional loss
        ("RVG_arm", "Phase0_RVG_stem", "AncRVBG", "AncRVG"),
        ("RVG_arm", "Phase1a_Waterbird_branch", "AncRVG", "AncRVG_waterbird"),
        ("RVG_arm", "Phase1a_Waterbird_MT894415", "AncRVG_waterbird", "MT894415"),
        ("RVG_arm", "Phase1a_Waterbird_MW388695", "AncRVG_waterbird", "MW388695"),
        ("RVG_arm", "Phase1b_Chicken_stem_HMS_intact", "AncRVG", "AncRVG_chicken"),
        ("RVG_arm", "Phase1c_Basal_Chicken_MH453852_HMS", "AncRVG_chicken", "MH453852"),
        ("RVG_arm", "Phase2_Inactivation_branch_HMR_HMN", "AncRVG_chicken", "AncRVG_HMR_HMN"),
        ("RVG_arm", "Phase3a_HMR_clade_stem", "AncRVG_HMR_HMN", "AncRVG_HMR"),
        ("RVG_arm", "Phase3a_HMR_KC876012", "AncRVG_HMR", "KC876012"),
        ("RVG_arm", "Phase3a_HMR_MF768266", "AncRVG_HMR", "MF768266"),
        ("RVG_arm", "Phase3b_HMN_clade_stem", "AncRVG_HMR_HMN", "AncRVG_HMN"),
        ("RVG_arm", "Phase3b_HMN_KY689678", "AncRVG_HMN", "KY689678"),
        ("RVG_arm", "Phase3c_HMN_core_pair", "AncRVG_HMN", "AncRVG_HMN_core"),
        ("RVG_arm", "Phase4_RVGinactive_NC021589_tip", "AncRVG_HMN_core", "NC_021589"),
        ("RVG_arm", "Phase4_HMN_KJ752086_tip", "AncRVG_HMN_core", "KJ752086"),
        # RVB active control arm
        ("RVB_arm", "RVB_stem", "AncRVBG", "AncRVB"),
        ("RVB_arm", "RVB_BovHum_stem", "AncRVB", "AncRVB_BovHum"),
        ("RVB_arm", "RVB_Human_stem", "AncRVB_BovHum", "AncRVB_Human"),
        ("RVB_arm", "RVB_GU391303_clade", "AncRVB_Human", "AncRVB_GU391303_clade"),
        ("RVB_arm", "RVBactive_GU391303_tip", "AncRVB_GU391303_clade", "GU391303"),
    ]

    all_sub_rows = []
    branch_counts = defaultdict(lambda: {"iqtree_n_subs": 0, "fastml_n_subs": 0, "both_agree_n_subs": 0, "cleft_le10A_subs": []})

    for arm, phase, par_lbl, ch_lbl in branches:
        for col in range(1, 117):
            pf_aa, pf_pp, piq_aa, piq_pp, _ = get_state(par_lbl, col)
            cf_aa, cf_pp, ciq_aa, ciq_pp, _ = get_state(ch_lbl, col)
            # Ignore terminal 'X' padding on tips (col 116)
            if cf_aa in ("X", "*") or pf_aa in ("X", "*"):
                continue
            iq_changed = bool(piq_aa and ciq_aa and piq_aa != ciq_aa)
            fml_changed = bool(pf_aa != cf_aa)
            if iq_changed or fml_changed:
                w3 = ws3_info.get(col, {})
                mut_iq = f"{piq_aa}{col}{ciq_aa}" if iq_changed else ""
                mut_fml = f"{pf_aa}{col}{cf_aa}" if fml_changed else ""
                row = {
                    "arm": arm,
                    "phase": phase,
                    "parent_node": par_lbl,
                    "child_node": ch_lbl,
                    "aln_col": col,
                    "iqtree_parent_aa": piq_aa,
                    "iqtree_parent_pp": piq_pp,
                    "iqtree_child_aa": ciq_aa,
                    "iqtree_child_pp": ciq_pp,
                    "iqtree_mut": mut_iq,
                    "fastml_parent_aa": pf_aa,
                    "fastml_parent_pp": pf_pp,
                    "fastml_child_aa": cf_aa,
                    "fastml_child_pp": cf_pp,
                    "fastml_mut": mut_fml,
                    "methods_agree": int(iq_changed and fml_changed and piq_aa == pf_aa and ciq_aa == cf_aa),
                    "cleft_shell": w3.get("cleft_shell", ""),
                    "min_dist_His_A": w3.get("min_dist_His_A", ""),
                    "min_dist_AMP_A": w3.get("min_dist_AMP_A", ""),
                    "CA_disp_RVBact_vs_RVGinact_A": w3.get("CA_disp_RVBact_vs_RVGinact_A", ""),
                    "2VFK_res": w3.get("2VFK_res", ""),
                }
                all_sub_rows.append(row)
                bc = branch_counts[f"{par_lbl} -> {ch_lbl}"]
                if iq_changed:
                    bc["iqtree_n_subs"] += 1
                if fml_changed:
                    bc["fastml_n_subs"] += 1
                if row["methods_agree"]:
                    bc["both_agree_n_subs"] += 1
                if w3.get("cleft_shell") in ("<=6A", "6-8A", "8-10A") and (iq_changed or fml_changed):
                    bc["cleft_le10A_subs"].append(mut_iq or mut_fml)

    with open(OUT_DIR / "deposited_branch_walk_all_subs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(all_sub_rows[0].keys()))
        w.writeheader()
        w.writerows(all_sub_rows)

    # 4. Focused timeline table of ALL 22 key WS3-flagged active-site/cleft/clamp/loop positions!
    key_cols_meta = [
        (3, "D3Y salt-bridge clamp (D3-R115)"),
        (14, "K14M / V14 motif-1 loop clamp (K14-D/E93)"),
        (15, "N15S adjacent to Catalytic His16 (20/20 RVB N)"),
        (16, "Catalytic Motif #1 His16"),
        (18, "Catalytic Motif #1 Thr18"),
        (23, "T23E cleft rim (18/20 RVB T)"),
        (35, "D35F / N35 partner of R105 salt bridge"),
        (51, "G51K cleft floor (20/20 RVB G)"),
        (53, "I53L hydrophobic packing behind N54"),
        (54, "K54N backbone O traps N90.OD1 (3.30A)"),
        (56, "A56V hydrophobic cleft wall"),
        (78, "P78A loop hinge (19/20 RVB P)"),
        (82, "H82S conserved HxPY motif"),
        (88, "Catalytic Motif #2 His88"),
        (90, "Catalytic Motif #2 T90S/R/N (LOF site)"),
        (93, "93-98 trailing loop pos 93 (D93E)"),
        (94, "93-98 trailing loop pos 94 (E94D peak 2.57A shift)"),
        (95, "93-98 trailing loop pos 95 (1-aa G95 insertion!)"),
        (96, "93-98 trailing loop pos 96 (S/D96)"),
        (97, "93-98 trailing loop pos 97 (I/D97)"),
        (98, "93-98 trailing loop pos 98 (P98K; 20/20 RVB P)"),
        (99, "93-98 trailing loop flank pos 99 (E99D)"),
        (105, "R105E salt-bridge clamp (R105-N/D35)"),
        (109, "K109Y C-terminal helix"),
        (115, "R115 partner of D3-R115 salt bridge"),
    ]
    timeline_nodes = [
        "AncRVBG", "AncRVB", "GU391303",
        "AncRVG", "AncRVG_waterbird", "AncRVG_chicken",
        "MH453852", "AncRVG_HMR_HMN", "AncRVG_HMR",
        "AncRVG_HMN", "AncRVG_HMN_core", "NC_021589", "KJ752086", "KY689678",
    ]

    key_timeline_rows = []
    print("\n--- KEY WS3 SITES TIMELINE ACROSS RVB & RVG NODES (IQ-TREE3 Viral-Only [PP] / FastML [PP]) ---")
    header_str = f"{'Col':>3s} {'Role':36s} | {'RVBG':>6s} {'RVB':>5s} {'RVBact':>6s} | {'RVG':>6s} {'Wbird':>6s} {'ChkN4':>6s} {'MH453':>5s} {'N5':>6s} {'HMR':>5s} {'HMN':>5s} {'NC021':>5s} | Origin Branch"
    print(header_str)

    # Trace exact branch of origin along the RVG path:
    # AncRVBG -> AncRVG -> AncRVG_chicken -> AncRVG_HMR_HMN -> AncRVG_HMN -> AncRVG_HMN_core -> NC_021589
    rvg_path = ["AncRVBG", "AncRVG", "AncRVG_chicken", "AncRVG_HMR_HMN", "AncRVG_HMN", "AncRVG_HMN_core", "NC_021589"]
    path_names = [
        "Phase0: AncRVBG->AncRVG",
        "Phase1: AncRVG->AncRVG_chicken (HMT/HMS intact!)",
        "Phase2: AncRVG_chicken->Anc(HMR+HMN) (T90 loss branch!)",
        "Phase3: Anc(HMR+HMN)->Anc(HMN)",
        "Phase3b: Anc(HMN)->Anc(NC021589+KJ752086)",
        "Phase4: Terminal NC_021589 tip only",
    ]

    for col, role in key_cols_meta:
        w3 = ws3_info.get(col, {})
        row = {
            "aln_col": col,
            "functional_role": role,
            "cleft_shell": w3.get("cleft_shell", ""),
            "min_dist_His_A": w3.get("min_dist_His_A", ""),
            "min_dist_AMP_A": w3.get("min_dist_AMP_A", ""),
        }
        iq_states_path = []
        fml_states_path = []
        for nd in timeline_nodes:
            fa, fp, ia, ip, _ = get_state(nd, col)
            row[f"{nd}_iq"] = f"{ia}({ip:.2f})" if nd not in aln_seqs else ia
            row[f"{nd}_fml"] = f"{fa}({fp:.2f})" if nd not in aln_seqs else fa
        for nd in rvg_path:
            fa, fp, ia, ip, _ = get_state(nd, col)
            iq_states_path.append(ia)
            fml_states_path.append(fa)

        # Collect ALL transitions along the RVG path to NC_021589 (IQ-TREE 3 and FastML)
        iq_events = [
            f"{path_names[i]} [{iq_states_path[i]}->{iq_states_path[i+1]}]"
            for i in range(len(rvg_path) - 1)
            if iq_states_path[i] != iq_states_path[i + 1]
        ]
        fml_events = [
            f"{path_names[i]} [{fml_states_path[i]}->{fml_states_path[i+1]}]"
            for i in range(len(rvg_path) - 1)
            if fml_states_path[i] != fml_states_path[i + 1]
        ]
        # Also note MH453852 tip state & HMR state
        row["rvg_path_events_iqtree3"] = " ; ".join(iq_events) if iq_events else "CONSERVED"
        row["rvg_path_events_fastml"] = " ; ".join(fml_events) if fml_events else "CONSERVED"
        key_timeline_rows.append(row)

        def fmt(nd):
            fa, fp, ia, ip, _ = get_state(nd, col)
            return f"{ia}" if nd in aln_seqs else f"{ia}({int(round(ip*100)):02d})"

        print(
            f"{col:3d} {role[:36]:36s} | {fmt('AncRVBG'):>6s} {fmt('AncRVB'):>5s} {fmt('GU391303'):>6s} | "
            f"{fmt('AncRVG'):>6s} {fmt('AncRVG_waterbird'):>6s} {fmt('AncRVG_chicken'):>6s} {fmt('MH453852'):>5s} "
            f"{fmt('AncRVG_HMR_HMN'):>6s} {fmt('AncRVG_HMR'):>5s} {fmt('AncRVG_HMN'):>5s} {fmt('NC_021589'):>5s} | "
            f"{row['rvg_path_events_iqtree3']}"
        )

    with open(OUT_DIR / "deposited_key_sites_timeline.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(key_timeline_rows[0].keys()))
        w.writeheader()
        w.writerows(key_timeline_rows)

    summary = {
        "node_mapping": node_map,
        "branch_substitution_counts": dict(branch_counts),
        "total_branch_events_logged": len(all_sub_rows),
    }
    with open(OUT_DIR / "deposited_branch_walk_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\n[DONE] Saved deposited branch walk outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
