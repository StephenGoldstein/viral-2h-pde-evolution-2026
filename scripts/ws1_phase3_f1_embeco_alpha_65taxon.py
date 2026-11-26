#!/usr/bin/env python3
"""
[WS1-F1] Dedicated 65-Taxon Embeco (55) + Rodent AlphaCoV (10) NS2 Rooting & Nesting Test
-----------------------------------------------------------------------------------------
Tests whether Rodent AlphaCoV NS2 (n=10) is sister to monophyletic Embeco (n=55)
or nested inside Embeco as sister to bank-vole embecoviruses (OM373090 Grimso +
NC_046954 RtMruf) using clean full-length (~275 aa) NS2 alignments (zero 'X' pads,
no 115-aa rotaviruses):
  (a) 65-taxon Full NS2 (MAFFT-L-INS-i): MFP + LG+C20+F+G PMSF
  (b) 65-taxon Domain-Partitioned (Core PDE ~aa 1-189 vs C-term extension ~aa 190-275):
      edge-proportional -spp MFP + separate Core-only & C-term-only trees
  (c) 70-taxon Outgroup-Rooted Core PDE (65 Embeco+AlphaCoV Core PDE + True Human
      5JJ2/NP_057461.2 [205 aa] + 4 diverse 141-aa ToVs):
      - Sequence MAFFT-L-INS-i (MFP + LG+C20+F+G PMSF)
      - 3D US-align-anchored (MFP + LG+C20+F+G PMSF)
      - 70-taxon Partitioned Full NS2 + 3D-anchored Outgroup Core (-spp MFP)
  (d) Formal AU/SH/KH topology tests (-zb 10000 -zw -au) comparing:
      - Unconstrained ML
      - H1: Monophyletic Embeco (55) sister to Rodent AlphaCoV (10)
      - H2: Rodent AlphaCoV (10) nested inside Embeco, sister to bank-vole Embecos
            (OM373090 Grimso + NC_046954 RtMruf)
      - H3: Negative control — Rodent AlphaCoV (10) forced with MHV/BCoV clade
            (AY700211 + AY391777)

Outputs -> results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha_65taxon/
"""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import dendropy
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from ws1_phylo_utils import (  # noqa: E402
    get_tree_splits_with_support,
    load_clade_meta,
    parse_iqtree_au_table,
    parse_iqtree_report,
    score_bipartition,
)

WS1_DIR = REPO_ROOT / "results" / "ws1_phylogenetics"
OUT_DIR = WS1_DIR / "05_phase3_followups" / "ws1_f1_embeco_alpha_65taxon"
OUT_DIR.mkdir(parents=True, exist_ok=True)

VOLE_SISTERS = ["OM373090_-_Orf2", "NC_046954_-_Orf2"]
MSET_FAST = "LG,WAG,JTT,JTTDCMut,VT,Q.pfam,Q.yeast,Q.insect,Q.mammal,PMB,Dayhoff,Blosum62,rtREV"
TOV_OUTGROUPS = ["Antelope_ToV", "Berne_ToV", "BToV_Kagoshima", "PToV_SH1"]
HUMAN_OUTGROUP_ID = "Human_AKAP7_5JJ2_NP057461"
MHV_BCOV_CONTROL = ["AY700211_-_nonstructural_protein_2a_CDS", "AY391777_-_NS2a_CDS"]


def extract_pdb_ca_seq(pdb_path: Path) -> str:
    parser = PDBParser(QUIET=True)
    st = parser.get_structure("s", str(pdb_path))
    ch = next(st.get_chains())
    res = [r for r in ch.get_residues() if r.id[0] == " " and "CA" in r]
    return "".join(seq1(r.resname) for r in res)


def run_iqtree(cmd: list, label: str, prefix: Path):
    if prefix.with_suffix(".treefile").exists() and prefix.with_suffix(".iqtree").exists():
        print(f"  [SKIP] {label} already exists", flush=True)
        return
    print(f"  [RUN ] {label}: {' '.join(cmd)}", flush=True)
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    if proc.returncode != 0:
        print(f"  [FAIL] {label} rc={proc.returncode} after {dt:.1f}s\nSTDERR:\n{proc.stderr[-2000:]}", flush=True)
        raise RuntimeError(f"IQ-TREE 3 failed on {label}")
    print(f"  [DONE] {label} in {dt:.1f}s", flush=True)


def make_multifurcating_constraint(clades: list, all_taxa: list) -> str:
    """
    Build a multifurcating Newick constraint tree enforcing nested or disjoint clades.
    Each item in `clades` is a set/list of taxa. Supports nested hierarchy (e.g.
    [AlphaCoV+Voles, Embeco+AlphaCoV]) by inserting smaller clades inside larger ones.
    """
    all_set = set(all_taxa)
    # Sort clades smallest -> largest
    sets = [set(c) for c in clades]
    for s in sets:
        assert s.issubset(all_set) and 1 < len(s) < len(all_set)

    # Check pairwise compatibility (nested or disjoint)
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            inter = sets[i] & sets[j]
            if inter and inter != sets[i] and inter != sets[j]:
                raise ValueError("Incompatible overlapping constraint clades!")

    # Build tree of clade containment
    # Represent root = all_set; attach each clade to smallest strictly containing clade
    nodes = [all_set] + sorted(sets, key=len, reverse=True)
    children = {i: [] for i in range(len(nodes))}
    for i in range(1, len(nodes)):
        # Find smallest parent j < i containing nodes[i]
        parent = min((j for j in range(i) if nodes[i].issubset(nodes[j])), key=lambda j: len(nodes[j]))
        children[parent].append(i)

    def render(idx: int) -> str:
        covered = set()
        parts = []
        for ch_idx in children[idx]:
            covered |= nodes[ch_idx]
            parts.append(render(ch_idx))
        direct_leaves = sorted(nodes[idx] - covered)
        parts.extend(direct_leaves)
        return "(" + ",".join(parts) + ")"

    return render(0) + ";"


def inspect_alpha_attachment(tree_path: Path, embeco_set: set, alpha_set: set, outgroup_set: set = None) -> dict:
    """
    Strictly read unmodified splits BEFORE rerooting!
    Reports:
      - AlphaCoV monophyly & support
      - Embeco+AlphaCoV monophyly & support (when outgroup present)
      - Embeco monophyly & support (when outgroup present; in unrooted 65-taxon tree
        Embeco|AlphaCoV is identical to AlphaCoV|Embeco)
      - Exact immediate neighbor/sister of AlphaCoV inside Embeco (unrooted or rooted!)
      - Exact support for (AlphaCoV + Grimso + RtMruf) split!
    """
    t = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    splits, all_leaves = get_tree_splits_with_support(t)
    present_embeco = embeco_set & all_leaves
    present_alpha = alpha_set & all_leaves
    present_ea = present_embeco | present_alpha
    vole_set = set(VOLE_SISTERS) & all_leaves

    alpha_sc = score_bipartition(t, present_alpha, splits, all_leaves)
    vole_pair_sc = score_bipartition(t, vole_set, splits, all_leaves) if len(vole_set) == 2 else {"present": False, "label": None}
    alpha_plus_vole_sc = score_bipartition(t, present_alpha | vole_set, splits, all_leaves)

    res = {
        "n_taxa": len(all_leaves),
        "has_outgroup": bool(outgroup_set),
        "AlphaCoV_present": alpha_sc["present"],
        "AlphaCoV_label": alpha_sc["label"],
        "VolePair_Grimso_RtMruf_present": vole_pair_sc["present"],
        "VolePair_Grimso_RtMruf_label": vole_pair_sc["label"],
        "AlphaCoV_plus_2Voles_present": alpha_plus_vole_sc["present"],
        "AlphaCoV_plus_2Voles_label": alpha_plus_vole_sc["label"],
    }

    if outgroup_set:
        present_out = outgroup_set & all_leaves
        ea_sc = score_bipartition(t, present_ea, splits, all_leaves)
        emb_sc = score_bipartition(t, present_embeco, splits, all_leaves)
        res["Embeco+AlphaCoV_present"] = ea_sc["present"]
        res["Embeco+AlphaCoV_label"] = ea_sc["label"]
        res["Embeco_mono_present"] = emb_sc["present"]
        res["Embeco_mono_label"] = emb_sc["label"]

        # Determine rooted relationship using outgroup
        if ea_sc["present"] and emb_sc["present"] and alpha_sc["present"]:
            res["rooted_relationship"] = f"sister (Embeco mono={emb_sc['label']}, AlphaCoV={alpha_sc['label']})"
        elif ea_sc["present"] and alpha_sc["present"] and not emb_sc["present"]:
            # Find smallest split strictly containing AlphaCoV inside Embeco+AlphaCoV
            cands = []
            for k, v in splits.items():
                side = k if present_alpha.issubset(k) else ((all_leaves - k) if present_alpha.issubset(all_leaves - k) else None)
                if side is not None and side.issubset(present_ea) and len(side) > len(present_alpha):
                    cands.append((len(side), side, v[0]))
            cands.sort(key=lambda x: x[0])
            if cands:
                _, sm_side, sm_sup = cands[0]
                sibs = sorted(sm_side - present_alpha)
                sib_tag = "Grimso+RtMruf_voles" if set(sibs) == vole_set else f"{len(sibs)}_Embecos({','.join(sibs[:3])})"
                res["rooted_relationship"] = f"nested_in_Embeco (sister={sib_tag}, sup={sm_sup})"
            else:
                res["rooted_relationship"] = "nested_in_Embeco"
        else:
            res["rooted_relationship"] = "non_monophyletic_Embeco+AlphaCoV"
    else:
        # Unrooted 65-taxon tree: report the two adjacent bipartitions around the AlphaCoV stem!
        res["Embeco+AlphaCoV_present"] = True
        res["Embeco+AlphaCoV_label"] = "N/A (no outgroup)"
        res["Embeco_mono_present"] = alpha_sc["present"]
        res["Embeco_mono_label"] = "identical_to_AlphaCoV_unrooted"
        if alpha_sc["present"]:
            # Root a clone temporarily on AlphaCoV[0] ONLY to inspect the 2 Embeco subtrees meeting AlphaCoV stem
            t_c = t.clone(depth=2)
            # Find the edge separating AlphaCoV from Embeco
            alpha_edge = None
            for nd in t_c.postorder_node_iter():
                ls = {lf.taxon.label for lf in nd.leaf_iter()}
                if ls == present_alpha or (all_leaves - ls) == present_alpha:
                    alpha_edge = nd.edge
                    break
            t_c.reroot_at_edge(alpha_edge)
            # The non-AlphaCoV child of seed_node is the Embeco tree rooted at AlphaCoV's attachment point!
            emb_root = next(ch for ch in t_c.seed_node.child_node_iter() if {lf.taxon.label for lf in ch.leaf_iter()} == present_embeco)
            sub_descs = []
            for gch in emb_root.child_node_iter():
                gl = {lf.taxon.label for lf in gch.leaf_iter()}
                g_sup = score_bipartition(t, gl, splits, all_leaves)["label"]
                g_with_alpha_sup = score_bipartition(t, gl | present_alpha, splits, all_leaves)["label"]
                tag = "Grimso+RtMruf" if gl == vole_set else f"n={len(gl)}({sorted(gl)[0][:10]}..)"
                sub_descs.append(f"{tag}[sub={g_sup},+Alpha={g_with_alpha_sup}]")
            res["rooted_relationship"] = "unrooted_Alpha_attaches_between: " + " | ".join(sub_descs)
        else:
            res["rooted_relationship"] = "AlphaCoV_not_monophyletic"
    return res


def main():
    meta = load_clade_meta(str(WS1_DIR / "metadata" / "clade_definitions.json"))
    embeco_ids = sorted(meta["clades"]["Embeco"])
    alpha_ids = sorted(meta["clades"]["AlphaCoV"])
    ea_ids = embeco_ids + alpha_ids
    assert len(embeco_ids) == 55 and len(alpha_ids) == 10

    raw_seqs = {
        r.id: str(r.seq).upper()
        for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")
    }

    aln_dir = OUT_DIR / "alignments"
    aln_dir.mkdir(exist_ok=True)
    iq_dir = OUT_DIR / "iqtree3"
    iq_dir.mkdir(exist_ok=True)

    # =========================================================================
    # STEP 1: Build clean 65-taxon Full NS2 MAFFT-L-INS-i + Domain Partitions
    # =========================================================================
    print("=== [WS1-F1 Step 1] Clean 65-Taxon Embeco+AlphaCoV MAFFT-L-INS-i & Domain Partitioning ===", flush=True)
    raw65_fa = aln_dir / "Embeco_AlphaCoV_65_raw.fasta"
    with open(raw65_fa, "w") as fh:
        for tid in ea_ids:
            sq = raw_seqs[tid]
            assert "-" not in sq and not sq.startswith("X") and not sq.endswith("X")
            if tid != "OM480511_-_Orf2":
                assert "X" not in sq, f"Unexpected X in {tid}"
            fh.write(f">{tid}\n{sq}\n")

    msa65_fa = aln_dir / "Embeco_AlphaCoV_65_mafft_linsi.fasta"
    if not msa65_fa.exists():
        with open(msa65_fa, "w") as out_fh:
            subprocess.run(
                ["mafft", "--localpair", "--maxiterate", "1000", "--thread", "3", "--quiet", str(raw65_fa)],
                stdout=out_fh,
                check=True,
            )

    recs65 = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(msa65_fa), "fasta")}
    aln65_len = len(next(iter(recs65.values())))
    # Only OM480511_-_Orf2 carries 3 genuine internal biological ambiguous X codons (zero Geneious X padding)
    assert sum(s.count("X") for k, s in recs65.items() if k != "OM480511_-_Orf2") == 0
    assert recs65["OM480511_-_Orf2"].count("X") == 3

    # Locate exact Core PDE boundary from AY700211 res 184 (W of ...GFYCSELSVW,
    # corresponding to AncEmbeco_core189 / AncAlphaCoV_core189 aa 189)
    mhv_id = "AY700211_-_nonstructural_protein_2a_CDS"
    mhv_raw = raw_seqs[mhv_id]
    core_end_motif_idx = mhv_raw.index("ELSVW") + 4  # 0-based index of 'W' = 183 (1-based 184)
    assert mhv_raw[core_end_motif_idx] == "W"
    # Map to 1-based MSA column
    res_pos = -1
    split_col_1idx = None
    for col_1idx, ch in enumerate(recs65[mhv_id], 1):
        if ch != "-":
            res_pos += 1
            if res_pos == core_end_motif_idx:
                split_col_1idx = col_1idx
                break
    assert split_col_1idx is not None
    # Verify AlphaCoV KY370045 at the same column!
    alp_prefix = recs65["KY370045_-_Orf2"][:split_col_1idx].replace("-", "")
    print(
        f"  65-taxon MSA: {aln65_len} cols (0 X) | Core PDE boundary col 1..{split_col_1idx} "
        f"(AY700211 len={core_end_motif_idx+1} ends '...{mhv_raw[core_end_motif_idx-5:core_end_motif_idx+1]}'; "
        f"KY370045 len={len(alp_prefix)} ends '...{alp_prefix[-6:]}') | "
        f"C-term ext cols {split_col_1idx+1}..{aln65_len} ({aln65_len - split_col_1idx} cols)",
        flush=True,
    )

    # Save NEXUS partition file for 65-taxon domain-partitioned IQ-TREE 3
    part65_nex = aln_dir / "Embeco_AlphaCoV_65_partitions.nex"
    part65_nex.write_text(
        "#nexus\nbegin sets;\n"
        f"    charset Core_PDE = 1-{split_col_1idx};\n"
        f"    charset Cterm_extension = {split_col_1idx+1}-{aln65_len};\n"
        "end;\n",
        encoding="utf-8",
    )

    # Save separate Core_PDE (65 taxa) and Cterm_extension (taxa with >=10 non-gap aa in C-term)
    core65_fa = aln_dir / "Embeco_AlphaCoV_65_core_pde.fasta"
    cterm_fa = aln_dir / "Embeco_AlphaCoV_cterm_ext.fasta"
    truncated_cterm_taxa = []
    cterm_kept_taxa = []
    with open(core65_fa, "w") as f_core, open(cterm_fa, "w") as f_cterm:
        for tid in ea_ids:
            seq = recs65[tid]
            c_part = seq[:split_col_1idx]
            t_part = seq[split_col_1idx:]
            f_core.write(f">{tid}\n{c_part}\n")
            non_gap_t = sum(1 for ch in t_part if ch != "-")
            if non_gap_t >= 10:
                f_cterm.write(f">{tid}\n{t_part}\n")
                cterm_kept_taxa.append(tid)
            else:
                truncated_cterm_taxa.append((tid, non_gap_t))
    print(
        f"  C-term partition: {len(cterm_kept_taxa)} taxa kept (>=10 aa); "
        f"{len(truncated_cterm_taxa)} short Embecos excluded from Cterm-only tree: {truncated_cterm_taxa}",
        flush=True,
    )

    # =========================================================================
    # STEP 2: Build 70-Taxon Outgroup-Rooted Core PDE MSAs (MAFFT + 3D-Anchored)
    # =========================================================================
    print("\n=== [WS1-F1 Step 2] 70-Taxon Outgroup-Rooted Core PDE (True Human 5JJ2 + 4 ToVs) ===", flush=True)
    # True Human 5JJ2 / NP_057461.2 (205-aa canonical PDE domain from AF_Q9P0M2_Human_AKAP7_PDE205.pdb,
    # verified identical to 5JJ2 crystal over 204/204 overlap)
    human_5jj2_seq = extract_pdb_ca_seq(REPO_ROOT / "results" / "ws3_structures" / "pdb_refs" / "5JJ2_TrueHuman_AKAP7_MLI.pdb")
    outgroup_ids = [HUMAN_OUTGROUP_ID] + TOV_OUTGROUPS
    all70_ids = ea_ids + outgroup_ids

    # Track A: MAFFT-L-INS-i on 65 Core PDE (degapped) + True Human 5JJ2 + 4 ToVs
    raw70_core_fa = aln_dir / "Embeco_Alpha_Outgroup70_core_raw.fasta"
    with open(raw70_core_fa, "w") as fh:
        for tid in ea_ids:
            core_raw = recs65[tid][:split_col_1idx].replace("-", "")
            fh.write(f">{tid}\n{core_raw}\n")
        fh.write(f">{HUMAN_OUTGROUP_ID}\n{human_5jj2_seq}\n")
        for tid in TOV_OUTGROUPS:
            fh.write(f">{tid}\n{raw_seqs[tid]}\n")

    msa70_mafft_fa = aln_dir / "Embeco_Alpha_Outgroup70_core_mafft_linsi.fasta"
    if not msa70_mafft_fa.exists():
        with open(msa70_mafft_fa, "w") as out_fh:
            subprocess.run(
                ["mafft", "--localpair", "--maxiterate", "1000", "--thread", "3", "--quiet", str(raw70_core_fa)],
                stdout=out_fh,
                check=True,
            )
    recs70_mafft = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(msa70_mafft_fa), "fasta")}
    print(f"  Track A (MAFFT-L-INS-i 70-taxon Core): 70 taxa x {len(next(iter(recs70_mafft.values())))} cols", flush=True)

    # Track B: 3D-Structure-Anchored 70-taxon Core PDE via USalign -mm 4 on:
    #   4Z5V (Embeco), AncAlphaCoV_Core (AlphaCoV), 5JJ2 (True Human AKAP7), AncToV (ToV)
    struct4 = [
        ("Embeco", "results/ws3_structures/pdb_refs/4Z5V_MHV_NS2.pdb"),
        ("AlphaCoV", "original_data/structural_models/AncAlphaCoV_Core_ranked_0.pdb"),
        ("Human5JJ2", "results/ws3_structures/pdb_refs/5JJ2_TrueHuman_AKAP7_MLI.pdb"),
        ("ToV", "original_data/structural_models/AncToV_ranked_0.pdb"),
    ]
    list4 = aln_dir / "four_struct_outgroup_msta.list"
    list4.write_text("\n".join(p for _, p in struct4) + "\n", encoding="utf-8")
    proc_u = subprocess.run(
        ["USalign", "-dir", str(REPO_ROOT) + "/", str(list4), "-mm", "4", "-mol", "prot", "-ter", "1", "-outfmt", "1"],
        capture_output=True,
        text=True,
        check=True,
    )
    (aln_dir / "usalign_4struct_outgroup_msta_raw.txt").write_text(proc_u.stdout, encoding="utf-8")

    msta4 = {}
    cur = None
    for line in proc_u.stdout.splitlines():
        if line.startswith(">"):
            cur = next(k for k, p in struct4 if Path(p).name in line)
            msta4[cur] = []
        elif cur and line.strip() and not line.startswith("#") and not line.startswith("$"):
            msta4[cur].append(line.strip())
    msta4 = {k: "".join(v) for k, v in msta4.items()}
    m4_len = len(msta4["Embeco"])
    cols4_ge2 = [j for j in range(m4_len) if sum(1 for k in msta4 if msta4[k][j] != "-") >= 2]
    print(f"  Track B USalign -mm 4 (4Z5V + AncAlphaCoV_Core + 5JJ2 + AncToV): {m4_len} raw cols -> {len(cols4_ge2)} occ>=2 cols", flush=True)

    # Map PDB residue indices -> MSTA4 columns
    res2m4 = {}
    pdb4_seqs = {}
    for k, p in struct4:
        pseq = extract_pdb_ca_seq(REPO_ROOT / p)
        pdb4_seqs[k] = pseq
        assert msta4[k].replace("-", "") == pseq
        mp = {}
        r_i = 0
        for col_i, ch in enumerate(msta4[k]):
            if ch != "-":
                mp[r_i] = col_i
                r_i += 1
        res2m4[k] = mp

    # Project Embeco(55) via 4Z5V, AlphaCoV(10) via AncAlphaCoV_Core, ToV(4) via AncToV, Human5JJ2 directly
    proj70 = {}
    for cname, members in [("Embeco", embeco_ids), ("AlphaCoV", alpha_ids), ("ToV", TOV_OUTGROUPS)]:
        rep_id = f"__REP_{cname}__"
        rfa = aln_dir / f"tmp_within_{cname}.fasta"
        afa = aln_dir / f"tmp_within_{cname}_aln.fasta"
        with open(rfa, "w") as fh:
            fh.write(f">{rep_id}\n{pdb4_seqs[cname]}\n")
            for tid in members:
                sq = recs65[tid][:split_col_1idx].replace("-", "") if tid in recs65 else raw_seqs[tid]
                fh.write(f">{tid}\n{sq}\n")
        with open(afa, "w") as out_fh:
            subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--thread", "3", "--quiet", str(rfa)], stdout=out_fh, check=True)
        crecs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(afa), "fasta")}
        w2m = {}
        r_i = 0
        for wcol, ch in enumerate(crecs[rep_id]):
            if ch != "-":
                w2m[wcol] = res2m4[cname][r_i]
                r_i += 1
        for tid in members:
            grid = ["-"] * m4_len
            for wcol, mcol in w2m.items():
                grid[mcol] = crecs[tid][wcol]
            proj70[tid] = "".join(grid[j] for j in cols4_ge2)

    proj70[HUMAN_OUTGROUP_ID] = "".join(msta4["Human5JJ2"][j] for j in cols4_ge2)

    msa70_3d_fa = aln_dir / "Embeco_Alpha_Outgroup70_core_3D_anchored.fasta"
    with open(msa70_3d_fa, "w") as fh:
        for tid in all70_ids:
            if tid != "OM480511_-_Orf2":
                assert "X" not in proj70[tid], f"Unexpected X in {tid}"
            fh.write(f">{tid}\n{proj70[tid]}\n")
    core3d_len = len(cols4_ge2)
    print(f"  Track B (3D-anchored 70-taxon Core): 70 taxa x {core3d_len} cols", flush=True)

    # Track C: 70-taxon Partitioned Full NS2 + 3D-anchored Outgroup Core
    # Partition 1 = 3D-anchored Core PDE (cols 1..core3d_len, all 70 taxa)
    # Partition 2 = Cterm_extension (cols core3d_len+1..end, 65 Embeco+AlphaCoV; gaps for 5 outgroups)
    cterm_len = aln65_len - split_col_1idx
    msa70_part_fa = aln_dir / "Embeco_Alpha_Outgroup70_full_partitioned.fasta"
    with open(msa70_part_fa, "w") as fh:
        for tid in all70_ids:
            cpart = proj70[tid]
            tpart = recs65[tid][split_col_1idx:] if tid in recs65 else ("-" * cterm_len)
            fh.write(f">{tid}\n{cpart}{tpart}\n")
    part70_nex = aln_dir / "Embeco_Alpha_Outgroup70_full_partitions.nex"
    part70_nex.write_text(
        "#nexus\nbegin sets;\n"
        f"    charset Core_PDE_3D = 1-{core3d_len};\n"
        f"    charset Cterm_extension = {core3d_len+1}-{core3d_len+cterm_len};\n"
        "end;\n",
        encoding="utf-8",
    )
    print(f"  Track C (70-taxon Partitioned Full NS2): 70 taxa x {core3d_len + cterm_len} cols ({core3d_len} Core + {cterm_len} C-term)", flush=True)

    # =========================================================================
    # STEP 3: IQ-TREE 3 Inferences (-T 3 -B 1000 -alrt 1000 -bnni --seed 2024)
    # =========================================================================
    print("\n=== [WS1-F1 Step 3] Running IQ-TREE 3 Phylogenetic Inferences (-T 3) ===", flush=True)

    # (a) 65-taxon Full NS2: MFP + LG+C20+F+G PMSF
    pre_65_mfp = iq_dir / "ea65_full_mfp"
    run_iqtree(
        ["iqtree3", "-s", str(msa65_fa), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6", "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_65_mfp), "-redo"],
        "65-taxon Full NS2 MFP",
        pre_65_mfp,
    )
    pre_65_c20 = iq_dir / "ea65_full_LGC20FG_pmsf"
    run_iqtree(
        ["iqtree3", "-s", str(msa65_fa), "-st", "AA", "-m", "LG+C20+F+G", "-ft", str(pre_65_mfp.with_suffix(".treefile")), "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_65_c20), "-redo"],
        "65-taxon Full NS2 LG+C20+F+G PMSF",
        pre_65_c20,
    )

    # (b) 65-taxon Domain-Partitioned (-spp MFP) + separate Core-only & Cterm-only
    pre_65_part = iq_dir / "ea65_domain_partitioned_mfp"
    run_iqtree(
        ["iqtree3", "-s", str(msa65_fa), "-spp", str(part65_nex), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6", "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_65_part), "-redo"],
        "65-taxon Domain-Partitioned (-spp MFP)",
        pre_65_part,
    )
    pre_65_core = iq_dir / "ea65_core_only_mfp"
    run_iqtree(
        ["iqtree3", "-s", str(core65_fa), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6", "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_65_core), "-redo"],
        "65-taxon Core PDE only MFP",
        pre_65_core,
    )
    pre_60_cterm = iq_dir / "ea60_cterm_only_mfp"
    run_iqtree(
        ["iqtree3", "-s", str(cterm_fa), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6", "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_60_cterm), "-redo"],
        "60-taxon C-term extension only MFP",
        pre_60_cterm,
    )

    # (c) 70-taxon Outgroup-Rooted Core PDE (MAFFT + 3D-Anchored + Partitioned Full NS2)
    pre_70_mafft_mfp = iq_dir / "ea70_outgroup_core_mafft_mfp"
    run_iqtree(
        ["iqtree3", "-s", str(msa70_mafft_fa), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6", "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_70_mafft_mfp), "-redo"],
        "70-taxon Outgroup Core (MAFFT) MFP",
        pre_70_mafft_mfp,
    )
    pre_70_mafft_c20 = iq_dir / "ea70_outgroup_core_mafft_LGC20FG_pmsf"
    run_iqtree(
        ["iqtree3", "-s", str(msa70_mafft_fa), "-st", "AA", "-m", "LG+C20+F+G", "-ft", str(pre_70_mafft_mfp.with_suffix(".treefile")), "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_70_mafft_c20), "-redo"],
        "70-taxon Outgroup Core (MAFFT) LG+C20+F+G PMSF",
        pre_70_mafft_c20,
    )

    pre_70_3d_mfp = iq_dir / "ea70_outgroup_core_3D_mfp"
    run_iqtree(
        ["iqtree3", "-s", str(msa70_3d_fa), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6", "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_70_3d_mfp), "-redo"],
        "70-taxon Outgroup Core (3D-anchored) MFP",
        pre_70_3d_mfp,
    )
    pre_70_3d_c20 = iq_dir / "ea70_outgroup_core_3D_LGC20FG_pmsf"
    run_iqtree(
        ["iqtree3", "-s", str(msa70_3d_fa), "-st", "AA", "-m", "LG+C20+F+G", "-ft", str(pre_70_3d_mfp.with_suffix(".treefile")), "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_70_3d_c20), "-redo"],
        "70-taxon Outgroup Core (3D-anchored) LG+C20+F+G PMSF",
        pre_70_3d_c20,
    )

    pre_70_part = iq_dir / "ea70_outgroup_full_partitioned_mfp"
    run_iqtree(
        ["iqtree3", "-s", str(msa70_part_fa), "-spp", str(part70_nex), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6", "-B", "1000", "-alrt", "1000", "-bnni", "-T", "3", "--seed", "2024", "-pre", str(pre_70_part), "-redo"],
        "70-taxon Partitioned Full NS2 + 3D Outgroup Core (-spp MFP)",
        pre_70_part,
    )

    # =========================================================================
    # STEP 4: Formal AU Tests (-zb 10000 -zw -au) — Sister vs Vole-Nested
    # =========================================================================
    print("\n=== [WS1-F1 Step 4] Formal AU Topology Tests (-zb 10000 -zw -au) ===", flush=True)
    au_dir = OUT_DIR / "au_tests"
    au_dir.mkdir(exist_ok=True)

    # Constraints on 70-taxon rooted sets:
    # H1: Monophyletic Embeco (55) sister to Rodent AlphaCoV (10), both inside Embeco+AlphaCoV (65)
    c70_h1_nwk = make_multifurcating_constraint([embeco_ids, alpha_ids, ea_ids], all70_ids)
    # H2: Rodent AlphaCoV (10) nested inside Embeco as sister to 2 bank-vole embecoviruses (OM373090 + NC_046954)
    c70_h2_nwk = make_multifurcating_constraint([alpha_ids, alpha_ids + VOLE_SISTERS, ea_ids], all70_ids)
    # H3: Negative control — Rodent AlphaCoV (10) forced sister to non-vole MHV+BCoV clade (AY700211+AY391777)
    c70_h3_nwk = make_multifurcating_constraint([alpha_ids, alpha_ids + MHV_BCOV_CONTROL, ea_ids], all70_ids)

    (au_dir / "c70_H1_Embeco_mono_sister.constraint.nwk").write_text(c70_h1_nwk + "\n")
    (au_dir / "c70_H2_AlphaCoV_nested_with_2Voles.constraint.nwk").write_text(c70_h2_nwk + "\n")
    (au_dir / "c70_H3_control_AlphaCoV_with_MHV_BCoV.constraint.nwk").write_text(c70_h3_nwk + "\n")

    au_results_all = []

    # Run formal AU test on BOTH 70-taxon Outgroup Core MSAs (MAFFT & 3D-anchored) AND 70-taxon Partitioned Full NS2
    au_datasets = [
        ("Outgroup70_Core_MAFFT", msa70_mafft_fa, None, pre_70_mafft_mfp),
        ("Outgroup70_Core_3D_anchored", msa70_3d_fa, None, pre_70_3d_mfp),
        ("Outgroup70_FullNS2_Partitioned", msa70_part_fa, part70_nex, pre_70_part),
    ]

    for ds_name, fasta_p, part_p, unc_pre in au_datasets:
        ds_dir = au_dir / ds_name
        ds_dir.mkdir(exist_ok=True)
        rep = parse_iqtree_report(str(unc_pre.with_suffix(".iqtree")))
        best_model = rep["best_model"] if part_p is None else None
        # For partitioned model, reuse exact best-fit partition file from IQ-TREE 3 (.best_scheme.nex)
        best_scheme = unc_pre.with_suffix(".best_scheme.nex") if part_p is not None else None

        cand_trees = [("H0_unconstrained_ML", "Unconstrained ML tree", unc_pre.with_suffix(".treefile"))]
        for htag, hdesc, cfile in [
            ("H1_Embeco_monophyletic_sister", "Monophyletic Embeco (55) sister to Rodent AlphaCoV (10)", au_dir / "c70_H1_Embeco_mono_sister.constraint.nwk"),
            ("H2_AlphaCoV_nested_2Voles", "Rodent AlphaCoV (10) nested inside Embeco, sister to Grimso (OM373090) + RtMruf (NC_046954)", au_dir / "c70_H2_AlphaCoV_nested_with_2Voles.constraint.nwk"),
            ("H3_control_AlphaCoV_MHV_BCoV", "Negative control: Rodent AlphaCoV (10) forced sister to MHV (AY700211) + BCoV (AY391777)", au_dir / "c70_H3_control_AlphaCoV_with_MHV_BCoV.constraint.nwk"),
        ]:
            c_pre = ds_dir / htag
            if part_p is None:
                cmd = [
                    "iqtree3", "-s", str(fasta_p), "-st", "AA", "-m", best_model,
                    "-g", str(cfile), "-T", "3", "--seed", "2024", "-pre", str(c_pre), "-redo",
                ]
            else:
                cmd = [
                    "iqtree3", "-s", str(fasta_p), "-spp", str(best_scheme), "-st", "AA",
                    "-g", str(cfile), "-T", "3", "--seed", "2024", "-pre", str(c_pre), "-redo",
                ]
            run_iqtree(cmd, f"AU Constrained {ds_name} {htag}", c_pre)
            cand_trees.append((htag, hdesc, c_pre.with_suffix(".treefile")))

        # Combine candidate trees and run IQ-TREE 3 -z -zb 10000 -zw -au
        cand_nwk = ds_dir / f"{ds_name}_candidates.trees"
        with open(cand_nwk, "w") as fh:
            for _, _, tf in cand_trees:
                fh.write(tf.read_text().strip() + "\n")

        au_pre = ds_dir / f"{ds_name}_AU_test"
        if part_p is None:
            cmd_au = [
                "iqtree3", "-s", str(fasta_p), "-st", "AA", "-m", best_model,
                "-z", str(cand_nwk), "-n", "0", "-zb", "10000", "-zw", "-au",
                "-T", "3", "--seed", "2024", "-pre", str(au_pre), "-redo",
            ]
        else:
            cmd_au = [
                "iqtree3", "-s", str(fasta_p), "-spp", str(best_scheme), "-st", "AA",
                "-z", str(cand_nwk), "-n", "0", "-zb", "10000", "-zw", "-au",
                "-T", "3", "--seed", "2024", "-pre", str(au_pre), "-redo",
            ]
        run_iqtree(cmd_au, f"AU Test {ds_name}", au_pre)
        au_rows = parse_iqtree_au_table(str(au_pre.with_suffix(".iqtree")))
        for r, (htag, hdesc, tf) in zip(au_rows, cand_trees):
            r["dataset"] = ds_name
            r["hypothesis"] = htag
            r["description"] = hdesc
            r["model"] = best_model if best_model else "Partitioned_best_scheme"
            r["rejected_AU_0.05"] = bool(r["p_AU"] < 0.05)
            au_results_all.append(r)

    # Also run unrooted 65-taxon Full NS2 AU test (testing attachment of AlphaCoV to 2 Voles vs MHV/BCoV)
    ds65_dir = au_dir / "Unrooted65_FullNS2"
    ds65_dir.mkdir(exist_ok=True)
    m65 = parse_iqtree_report(str(pre_65_mfp.with_suffix(".iqtree")))["best_model"]
    c65_vole = ds65_dir / "c65_Alpha_with_2Voles.constraint.nwk"
    c65_vole.write_text(make_multifurcating_constraint([alpha_ids, alpha_ids + VOLE_SISTERS], ea_ids) + "\n")
    c65_mhv = ds65_dir / "c65_Alpha_with_MHV_BCoV.constraint.nwk"
    c65_mhv.write_text(make_multifurcating_constraint([alpha_ids, alpha_ids + MHV_BCOV_CONTROL], ea_ids) + "\n")

    cand65 = [("H0_unconstrained_ML", "Unconstrained 65-taxon Full NS2 ML", pre_65_mfp.with_suffix(".treefile"))]
    for htag, hdesc, cf in [
        ("H_Alpha_with_2Voles", "AlphaCoV(10) grouped with bank-vole Embecos (OM373090 + NC_046954)", c65_vole),
        ("H_Alpha_with_MHV_BCoV", "Negative control: AlphaCoV(10) grouped with MHV + BCoV", c65_mhv),
    ]:
        cp = ds65_dir / htag
        run_iqtree(
            ["iqtree3", "-s", str(msa65_fa), "-st", "AA", "-m", m65, "-g", str(cf), "-T", "3", "--seed", "2024", "-pre", str(cp), "-redo"],
            f"Unrooted65 {htag}",
            cp,
        )
        cand65.append((htag, hdesc, cp.with_suffix(".treefile")))

    cand65_nwk = ds65_dir / "Unrooted65_candidates.trees"
    with open(cand65_nwk, "w") as fh:
        for _, _, tf in cand65:
            fh.write(tf.read_text().strip() + "\n")
    au65_pre = ds65_dir / "Unrooted65_AU_test"
    run_iqtree(
        ["iqtree3", "-s", str(msa65_fa), "-st", "AA", "-m", m65, "-z", str(cand65_nwk), "-n", "0", "-zb", "10000", "-zw", "-au", "-T", "3", "--seed", "2024", "-pre", str(au65_pre), "-redo"],
        "AU Test Unrooted65 Full NS2",
        au65_pre,
    )
    for r, (htag, hdesc, _) in zip(parse_iqtree_au_table(str(au65_pre.with_suffix(".iqtree"))), cand65):
        r["dataset"] = "Unrooted65_FullNS2"
        r["hypothesis"] = htag
        r["description"] = hdesc
        r["model"] = m65
        r["rejected_AU_0.05"] = bool(r["p_AU"] < 0.05)
        au_results_all.append(r)

    # =========================================================================
    # STEP 5: Summarize ALL Trees & AU Tests
    # =========================================================================
    emb_set = set(embeco_ids)
    alp_set = set(alpha_ids)
    out_set = set(outgroup_ids)

    tree_specs = [
        ("ea65_full_mfp", pre_65_mfp, None),
        ("ea65_full_LGC20FG_pmsf", pre_65_c20, None),
        ("ea65_domain_partitioned_mfp", pre_65_part, None),
        ("ea65_core_only_mfp", pre_65_core, None),
        ("ea60_cterm_only_mfp", pre_60_cterm, None),
        ("ea70_outgroup_core_mafft_mfp", pre_70_mafft_mfp, out_set),
        ("ea70_outgroup_core_mafft_LGC20FG_pmsf", pre_70_mafft_c20, out_set),
        ("ea70_outgroup_core_3D_mfp", pre_70_3d_mfp, out_set),
        ("ea70_outgroup_core_3D_LGC20FG_pmsf", pre_70_3d_c20, out_set),
        ("ea70_outgroup_full_partitioned_mfp", pre_70_part, out_set),
    ]

    tree_rows = []
    for name, pre, oset in tree_specs:
        rep = parse_iqtree_report(str(pre.with_suffix(".iqtree")))
        att = inspect_alpha_attachment(pre.with_suffix(".treefile"), emb_set, alp_set, oset)
        row = {
            "analysis": name,
            "model": rep["best_model"] or "Partitioned_MFP",
            "n_sites": rep["n_sites"],
            "logL": rep["logL"],
            "BIC": rep["BIC"],
            "tree_length": rep["tree_length"],
            "wall_time_sec": rep["wall_time_sec"],
        }
        row.update(att)
        tree_rows.append(row)

    df_trees = pd.DataFrame(tree_rows)
    df_trees.to_csv(OUT_DIR / "ws1_f1_trees_summary.csv", index=False)

    df_au = pd.DataFrame(au_results_all)
    df_au.to_csv(OUT_DIR / "ws1_f1_au_tests_summary.csv", index=False)

    (OUT_DIR / "ws1_f1_complete_summary.json").write_text(
        json.dumps(
            {
                "core_pde_boundary_col_1idx": split_col_1idx,
                "full_msa_len": aln65_len,
                "core_3d_outgroup_cols": core3d_len,
                "cterm_ext_cols": cterm_len,
                "truncated_cterm_taxa_excluded_from_cterm_only": truncated_cterm_taxa,
                "trees": tree_rows,
                "au_tests": au_results_all,
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    print("\n=== [WS1-F1] All 10 Trees Summary ===")
    print(
        df_trees[
            ["analysis", "n_taxa", "AlphaCoV_label", "VolePair_Grimso_RtMruf_label",
             "AlphaCoV_plus_2Voles_label", "Embeco_mono_label", "rooted_relationship"]
        ].to_string(index=False),
        flush=True,
    )
    print("\n=== [WS1-F1] Formal AU Topology Tests Summary ===")
    print(
        df_au[
            ["dataset", "hypothesis", "logL", "deltaL", "p_KH", "p_SH", "c_ELW", "p_AU", "rejected_AU_0.05"]
        ].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    main()
