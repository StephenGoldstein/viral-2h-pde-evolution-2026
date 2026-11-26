#!/usr/bin/env python3
"""
WS1 Step 3: Formal IQ-TREE 3 AU / SH / KH / WKH / WSH / ELW topology tests
(-z ... -n 0 -zb 10000 -zw -au) on:
  A. ViralPDEs.fasta (173 taxa, under Step 1 BIC best-fit model):
     - Unconstrained ML tree
     - H1a: Single Nidovirus / Single Rotavirus split (Nido_110 | Rota_63)
            [Explicitly documents mathematical identity in an unrooted 2-realm tree]
     - H1b: Single Nidovirus vertical descent backbone ((((Embeco, Merbeco), AlphaCoV), ToV), (RVA, RVBG))
     - H2a: Single Betacoronavirus (+AlphaCoV) origin (Embeco+AlphaCoV+Merbeco monophyletic)
     - H2b: Strict Betacoronavirus (Embeco+Merbeco monophyletic, excluding AlphaCoV)
     - H3a: Rotaviruses non-monophyletic (RVA+Merbeco monophyletic)
     - H3b: Rotaviruses non-monophyletic (RVBG+ToV monophyletic)
     - H4a: Embeco monophyletic sister to AlphaCoV inside Embeco+AlphaCoV
     - H4b / H4c: Embeco paraphyletic (AlphaCoV nested with basal Embeco subclade 1 or 2)
  B. ViralPDEs_Shrew.fasta (174 taxa, under Step 1 BIC best-fit model):
     - Unconstrained ML tree
     - Constrained attachment of ShrewOrf4 (KY370053) with each of the 6 lineages:
       AlphaCoV, Embeco+AlphaCoV, Merbeco, ToV, RVBG, RVA.
  C. Bonus Host-Gene Confirmation on AllVP3_2.fasta (137 rotaviruses, under BIC best-fit model):
     - Unconstrained VP3 ML tree vs RVA+RVBG monophyletic (excluding RVC/RVD/RVF/RVH/RVI).

Every constrained ML tree is programmatically verified to satisfy its constraint splits
before entering the -z test set.
"""

import json
import os
import subprocess
import sys
import time
import pandas as pd
from Bio import SeqIO
import dendropy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ws1_phylo_utils import (
    load_clade_meta,
    parse_iqtree_report,
    parse_iqtree_au_table,
    score_bipartition,
    get_tree_splits_with_support,
)

PHY_DIR = "original_data/phylogenetics"
STEP1_DIR = "results/ws1_phylogenetics/01_reinferred_trees"
OUT_DIR = "results/ws1_phylogenetics/03_topology_tests"
os.makedirs(OUT_DIR, exist_ok=True)


def is_done(prefix: str, expect_au: bool = False) -> bool:
    iq = prefix + ".iqtree"
    if not os.path.exists(iq):
        return False
    txt = open(iq).read()
    if "Total wall-clock time used:" not in txt:
        return False
    if expect_au:
        return "p-AU" in txt
    return os.path.exists(prefix + ".treefile")


def run_iqtree(cmd: list, label: str, prefix: str, expect_au: bool = False):
    if is_done(prefix, expect_au=expect_au):
        print(f"[SKIP] {label} already done", flush=True)
        return
    print(f"[RUN ] {label}: {' '.join(cmd)}", flush=True)
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    if proc.returncode != 0:
        print(f"[FAIL] {label} (rc={proc.returncode}) after {dt:.1f}s", flush=True)
        print("STDERR:\n", proc.stderr[-2000:], flush=True)
        raise RuntimeError(f"IQ-TREE 3 failed on {label}")
    print(f"[DONE] {label} in {dt:.1f}s", flush=True)


def make_single_split_constraint(group: list, all_taxa: list) -> str:
    others = [t for t in all_taxa if t not in set(group)]
    assert len(group) >= 2 and len(others) >= 2
    return f"(({','.join(group)}),{','.join(others)});"


def identify_embeco_basal_subclades(tree_path: str, clade_meta: dict):
    """
    Root the unconstrained ViralPDEs ML tree outside Embeco+AlphaCoV (at Merbeco[0]),
    find the Embeco clade (or Embeco+AlphaCoV if Embeco is paraphyletic), and return
    two major non-empty disjoint Embeco subclades (E1, E2) whose union is all 55 Embeco taxa.
    """
    t = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    out = clade_meta["clades"]["Merbeco"][0]
    t.reroot_at_edge(t.find_node_with_taxon_label(out).edge)

    emb_set = set(clade_meta["clades"]["Embeco"])
    alpha_set = set(clade_meta["clades"]["AlphaCoV"])
    mrca_emb = t.mrca(taxon_labels=list(emb_set))

    # Inspect children of mrca_emb (pruning out AlphaCoV if nested)
    children_emb = []
    for ch in mrca_emb.child_nodes():
        ch_leaves = [lf.taxon.label for lf in ch.leaf_iter() if lf.taxon.label in emb_set]
        if ch_leaves:
            children_emb.append(sorted(ch_leaves))

    # Sort descending by size and combine into 2 balanced groups if >2 children
    children_emb.sort(key=len, reverse=True)
    e1 = children_emb[0]
    e2 = [x for grp in children_emb[1:] for x in grp]
    # If E1 is almost everything (e.g. single basal outlier taxon), descend one level into E1 for a meaningful subclade split
    if len(e2) < 3:
        # Find the child node corresponding to E1 and split it
        for ch in mrca_emb.child_nodes():
            ch_leaves = {lf.taxon.label for lf in ch.leaf_iter() if lf.taxon.label in emb_set}
            if ch_leaves == set(e1):
                sub_groups = []
                for gch in ch.child_nodes():
                    gl = sorted([lf.taxon.label for lf in gch.leaf_iter() if lf.taxon.label in emb_set])
                    if gl:
                        sub_groups.append(gl)
                sub_groups.sort(key=len, reverse=True)
                if len(sub_groups) >= 2:
                    e1 = sub_groups[0]
                    e2 = sorted(set(emb_set) - set(e1))
                break

    assert set(e1) | set(e2) == emb_set and not (set(e1) & set(e2))
    print(f"[INFO] Embeco basal split for paraphyly test: E1 (n={len(e1)}), E2 (n={len(e2)})", flush=True)
    print(f"       E1 sample: {e1[:4]} ... | E2 sample: {e2[:4]} ...", flush=True)
    return e1, e2


def verify_constraint(tree_path: str, required_splits: list, label: str):
    """Verify every required clade split is actually present in the constrained ML tree."""
    t = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    splits, all_leaves = get_tree_splits_with_support(t)
    for split_name, taxa_set in required_splits:
        sc = score_bipartition(t, set(taxa_set), splits, all_leaves)
        if not sc["present"]:
            raise AssertionError(f"Constrained tree {label} FAILED to satisfy split {split_name} (n={len(taxa_set)})!")
    print(f"[VERIFIED] {label} satisfies all {len(required_splits)} required constraint split(s).", flush=True)


def run_viralpdes_tests(clade_meta: dict):
    print("\n================ PART A: ViralPDEs (173 taxa) TOPOLOGY TESTS ================", flush=True)
    sub_dir = os.path.join(OUT_DIR, "viralpdes_173")
    os.makedirs(sub_dir, exist_ok=True)

    fasta = os.path.join(PHY_DIR, "ViralPDEs.fasta")
    unc_tree = os.path.join(STEP1_DIR, "ViralPDEs", "ViralPDEs_mfp.treefile")
    unc_iq = os.path.join(STEP1_DIR, "ViralPDEs", "ViralPDEs_mfp.iqtree")
    best_model = parse_iqtree_report(unc_iq)["best_model"]
    print(f"[INFO] ViralPDEs BIC best-fit model: {best_model}", flush=True)

    c = clade_meta["clades"]
    all_taxa = sorted(clade_meta["taxon_to_clade"].keys())
    nido = sorted(c["Embeco"] + c["AlphaCoV"] + c["Merbeco"] + c["ToV"])
    rota = sorted(c["RVA"] + c["RVBG"])
    betacov_plus_alpha = sorted(c["Embeco"] + c["AlphaCoV"] + c["Merbeco"])
    strict_betacov = sorted(c["Embeco"] + c["Merbeco"])
    emb_alpha = sorted(c["Embeco"] + c["AlphaCoV"])
    e1, e2 = identify_embeco_basal_subclades(unc_tree, clade_meta)

    # Save E1/E2 definitions for full transparency
    with open(os.path.join(sub_dir, "embeco_subclades_for_paraphyly_test.json"), "w") as fh:
        json.dump({"E1": e1, "E2": e2}, fh, indent=2)

    hypotheses = [
        (
            "H1a_Single_Nido_or_Single_Rota",
            "Single Nidovirus (n=110) / Single Rotavirus (n=63) split [identical unrooted bipartition]",
            make_single_split_constraint(nido, all_taxa),
            [("Nido_110|Rota_63", nido)],
        ),
        (
            "H1b_Single_Nido_Vertical_RdRp_Backbone",
            "Single Nidovirus vertical RdRp backbone: ((((Embeco,Merbeco),AlphaCoV),ToV),(RVA,RVBG))",
            f"(((({','.join(c['Embeco'])}),({','.join(c['Merbeco'])})),({','.join(c['AlphaCoV'])})),({','.join(c['ToV'])}),(({','.join(c['RVA'])}),({','.join(c['RVBG'])})));",
            [
                ("Embeco+Merbeco", strict_betacov),
                ("Embeco+Merbeco+AlphaCoV", betacov_plus_alpha),
                ("Nido_110|Rota_63", nido),
            ],
        ),
        (
            "H2a_Single_BetaCoV_with_AlphaCoV",
            "Single Betacoronavirus (+AlphaCoV) PDE origin: (Embeco+AlphaCoV+Merbeco) monophyletic",
            make_single_split_constraint(betacov_plus_alpha, all_taxa),
            [("Embeco+AlphaCoV+Merbeco", betacov_plus_alpha)],
        ),
        (
            "H2b_Strict_BetaCoV_Embeco_Merbeco",
            "Strict vertical Betacoronavirus monophyly: (Embeco+Merbeco) monophyletic excluding AlphaCoV",
            make_single_split_constraint(strict_betacov, all_taxa),
            [("Embeco+Merbeco", strict_betacov)],
        ),
        (
            "H3a_Rota_NonMono_RVA_Merbeco",
            "Two independent Rotavirus origins (forcing RVA+Merbeco monophyletic, breaking RVA+RVBG)",
            make_single_split_constraint(sorted(c["RVA"] + c["Merbeco"]), all_taxa),
            [("RVA+Merbeco", c["RVA"] + c["Merbeco"])],
        ),
        (
            "H3b_Rota_NonMono_RVBG_ToV",
            "Two independent Rotavirus origins (forcing RVBG+ToV monophyletic, breaking RVA+RVBG)",
            make_single_split_constraint(sorted(c["RVBG"] + c["ToV"]), all_taxa),
            [("RVBG+ToV", c["RVBG"] + c["ToV"])],
        ),
        (
            "H4a_Embeco_Monophyletic_Sister_AlphaCoV",
            "Embeco (n=55) monophyletic sister to rodent AlphaCoV (n=10) inside Embeco+AlphaCoV",
            f"((({','.join(c['Embeco'])}),({','.join(c['AlphaCoV'])})),{','.join([t for t in all_taxa if t not in set(emb_alpha)])});",
            [("Embeco", c["Embeco"]), ("AlphaCoV", c["AlphaCoV"]), ("Embeco+AlphaCoV", emb_alpha)],
        ),
        (
            "H4b_Embeco_Paraphyletic_Alpha_with_E1",
            f"Embeco paraphyletic: AlphaCoV nested with Embeco subclade E1 (n={len(e1)}) vs E2 (n={len(e2)})",
            f"(((({','.join(c['AlphaCoV'])}),({','.join(e1)})),({','.join(e2)})),{','.join([t for t in all_taxa if t not in set(emb_alpha)])});",
            [("AlphaCoV+E1", c["AlphaCoV"] + e1), ("Embeco+AlphaCoV", emb_alpha)],
        ),
        (
            "H4c_Embeco_Paraphyletic_Alpha_with_E2",
            f"Embeco paraphyletic: AlphaCoV nested with Embeco subclade E2 (n={len(e2)}) vs E1 (n={len(e1)})",
            f"(((({','.join(c['AlphaCoV'])}),({','.join(e2)})),({','.join(e1)})),{','.join([t for t in all_taxa if t not in set(emb_alpha)])});",
            [("AlphaCoV+E2", c["AlphaCoV"] + e2), ("Embeco+AlphaCoV", emb_alpha)],
        ),
    ]

    candidate_trees = [("H0_Unconstrained_ML", "Unconstrained IQ-TREE 3 ML tree", unc_tree)]
    for hname, desc, nwk, req_splits in hypotheses:
        cfile = os.path.join(sub_dir, f"{hname}.constraint.nwk")
        with open(cfile, "w") as fh:
            fh.write(nwk + "\n")
        prefix = os.path.join(sub_dir, hname)
        cmd = [
            "iqtree3",
            "-s", fasta,
            "-st", "AA",
            "-m", best_model,
            "-g", cfile,
            "-T", "4",
            "--seed", "2024",
            "-pre", prefix,
            "-redo",
        ]
        run_iqtree(cmd, f"Constrained ML: {hname}", prefix)
        verify_constraint(prefix + ".treefile", req_splits, hname)
        candidate_trees.append((hname, desc, prefix + ".treefile"))

    # Combine all trees into one .trees file and run -z -n 0 -zb 10000 -zw -au
    z_file = os.path.join(sub_dir, "all_candidate_trees.nwk")
    with open(z_file, "w") as out_fh:
        for _, _, tpath in candidate_trees:
            out_fh.write(open(tpath).read().strip() + "\n")

    au_prefix = os.path.join(sub_dir, "ViralPDEs_AU_test")
    cmd_au = [
        "iqtree3",
        "-s", fasta,
        "-st", "AA",
        "-m", best_model,
        "-z", z_file,
        "-n", "0",
        "-zb", "10000",
        "-zw",
        "-au",
        "-T", "4",
        "--seed", "2024",
        "-pre", au_prefix,
        "-redo",
    ]
    run_iqtree(cmd_au, "ViralPDEs AU/SH/KH test (-zb 10000 -zw -au)", au_prefix, expect_au=True)

    au_rows = parse_iqtree_au_table(au_prefix + ".iqtree")
    assert len(au_rows) == len(candidate_trees), f"Row count mismatch: {len(au_rows)} vs {len(candidate_trees)}"
    merged = []
    for row, (hname, desc, tpath) in zip(au_rows, candidate_trees):
        row["hypothesis"] = hname
        row["description"] = desc
        row["model"] = best_model
        row["rejected_AU_0.05"] = row["p_AU"] < 0.05
        row["treefile"] = tpath
        merged.append(row)

    df = pd.DataFrame(merged)
    df.to_csv(os.path.join(OUT_DIR, "viralpdes_173_au_tests.csv"), index=False)
    print("\n=== ViralPDEs (173 taxa) AU TEST RESULTS ===")
    print(df[["tree_idx", "hypothesis", "logL", "deltaL", "p_KH", "p_SH", "p_WKH", "p_WSH", "c_ELW", "p_AU", "rejected_AU_0.05"]].to_string(index=False))
    return df


def run_shrew_tests(clade_meta: dict):
    print("\n================ PART B: ViralPDEs_Shrew (174 taxa) TOPOLOGY TESTS ================", flush=True)
    sub_dir = os.path.join(OUT_DIR, "viralpdes_shrew_174")
    os.makedirs(sub_dir, exist_ok=True)

    fasta = os.path.join(PHY_DIR, "ViralPDEs_Shrew.fasta")
    unc_tree = os.path.join(STEP1_DIR, "ViralPDEs_Shrew", "ViralPDEs_Shrew_mfp.treefile")
    unc_iq = os.path.join(STEP1_DIR, "ViralPDEs_Shrew", "ViralPDEs_Shrew_mfp.iqtree")
    best_model = parse_iqtree_report(unc_iq)["best_model"]
    print(f"[INFO] ViralPDEs_Shrew BIC best-fit model: {best_model}", flush=True)

    c = clade_meta["clades"]
    shrew = clade_meta["shrew_taxon"]
    all_taxa = sorted(list(clade_meta["taxon_to_clade"].keys()) + [shrew])

    shrew_hyps = [
        ("S1_Shrew_with_AlphaCoV", "ShrewOrf4 sister to/grouped with rodent AlphaCoV (n=10)", [shrew] + c["AlphaCoV"]),
        ("S2_Shrew_with_EmbecoAlphaCoV", "ShrewOrf4 grouped with Embeco+AlphaCoV (n=65)", [shrew] + c["Embeco"] + c["AlphaCoV"]),
        ("S3_Shrew_with_Merbeco", "ShrewOrf4 grouped with Merbeco (n=27)", [shrew] + c["Merbeco"]),
        ("S4_Shrew_with_ToV", "ShrewOrf4 grouped with ToV (n=18)", [shrew] + c["ToV"]),
        ("S5_Shrew_with_RVBG", "ShrewOrf4 grouped with RVBG (n=28)", [shrew] + c["RVBG"]),
        ("S6_Shrew_with_RVA", "ShrewOrf4 grouped with RVA (n=35)", [shrew] + c["RVA"]),
    ]

    candidate_trees = [("S0_Unconstrained_ML", "Unconstrained IQ-TREE 3 ML tree (ViralPDEs_Shrew)", unc_tree)]
    for hname, desc, grp in shrew_hyps:
        cfile = os.path.join(sub_dir, f"{hname}.constraint.nwk")
        with open(cfile, "w") as fh:
            fh.write(make_single_split_constraint(sorted(grp), all_taxa) + "\n")
        prefix = os.path.join(sub_dir, hname)
        cmd = [
            "iqtree3",
            "-s", fasta,
            "-st", "AA",
            "-m", best_model,
            "-g", cfile,
            "-T", "4",
            "--seed", "2024",
            "-pre", prefix,
            "-redo",
        ]
        run_iqtree(cmd, f"Constrained ML: {hname}", prefix)
        verify_constraint(prefix + ".treefile", [(hname, grp)], hname)
        candidate_trees.append((hname, desc, prefix + ".treefile"))

    z_file = os.path.join(sub_dir, "all_shrew_candidate_trees.nwk")
    with open(z_file, "w") as out_fh:
        for _, _, tpath in candidate_trees:
            out_fh.write(open(tpath).read().strip() + "\n")

    au_prefix = os.path.join(sub_dir, "ViralPDEs_Shrew_AU_test")
    cmd_au = [
        "iqtree3",
        "-s", fasta,
        "-st", "AA",
        "-m", best_model,
        "-z", z_file,
        "-n", "0",
        "-zb", "10000",
        "-zw",
        "-au",
        "-T", "4",
        "--seed", "2024",
        "-pre", au_prefix,
        "-redo",
    ]
    run_iqtree(cmd_au, "ViralPDEs_Shrew AU/SH/KH test (-zb 10000 -zw -au)", au_prefix, expect_au=True)

    au_rows = parse_iqtree_au_table(au_prefix + ".iqtree")
    assert len(au_rows) == len(candidate_trees)
    merged = []
    for row, (hname, desc, tpath) in zip(au_rows, candidate_trees):
        row["hypothesis"] = hname
        row["description"] = desc
        row["model"] = best_model
        row["rejected_AU_0.05"] = row["p_AU"] < 0.05
        row["treefile"] = tpath
        merged.append(row)

    df = pd.DataFrame(merged)
    df.to_csv(os.path.join(OUT_DIR, "viralpdes_shrew_174_au_tests.csv"), index=False)
    print("\n=== ViralPDEs_Shrew (174 taxa) AU TEST RESULTS ===")
    print(df[["tree_idx", "hypothesis", "logL", "deltaL", "p_KH", "p_SH", "p_WKH", "p_WSH", "c_ELW", "p_AU", "rejected_AU_0.05"]].to_string(index=False))
    return df


def run_vp3_rotavirus_origin_test(clade_meta: dict):
    print("\n================ PART C: AllVP3_2 (137 rotaviruses) HOST-GENE SINGLE-ORIGIN TEST ================", flush=True)
    sub_dir = os.path.join(OUT_DIR, "allvp3_137")
    os.makedirs(sub_dir, exist_ok=True)

    fasta = os.path.join(PHY_DIR, "AllVP3_2.fasta")
    unc_tree = os.path.join(STEP1_DIR, "AllVP3_2", "AllVP3_2_mfp.treefile")
    unc_iq = os.path.join(STEP1_DIR, "AllVP3_2", "AllVP3_2_mfp.iqtree")
    best_model = parse_iqtree_report(unc_iq)["best_model"]

    # Extract exact full RVA clade and RVBG clade from unconstrained AllVP3_2 tree
    # (rooting on the deep Supergroup I [RVA/C/D/F] vs Supergroup II [RVB/G/H/I] branch)
    t_vp3 = dendropy.Tree.get(path=unc_tree, schema="newick", preserve_underscores=True)
    vp3_tips = sorted([lf.taxon.label for lf in t_vp3.leaf_node_iter()])
    big_edge = max(t_vp3.edges(), key=lambda e: e.length or 0.0)
    t_vp3.reroot_at_edge(big_edge)

    rva_known = [x for x in vp3_tips if x in set(clade_meta["clades"]["RVA"])]
    rvbg_known = [x for x in vp3_tips if x in set(clade_meta["clades"]["RVBG"])]
    mrca_rva = t_vp3.mrca(taxon_labels=rva_known)
    mrca_rvbg = t_vp3.mrca(taxon_labels=rvbg_known)
    vp3_rva = sorted([lf.taxon.label for lf in mrca_rva.leaf_iter()])
    vp3_rvbg = sorted([lf.taxon.label for lf in mrca_rvbg.leaf_iter()])
    assert not (set(vp3_rva) & set(vp3_rvbg)), "RVA and RVBG clades overlap in AllVP3_2!"
    vp3_pde_plus = sorted(set(vp3_rva) | set(vp3_rvbg))
    vp3_others = sorted(set(vp3_tips) - set(vp3_pde_plus))
    print(f"[INFO] AllVP3_2 full clades: RVA={len(vp3_rva)}, RVBG={len(vp3_rvbg)}, total PDE+={len(vp3_pde_plus)}, PDE- rotaviruses (RVC/D/F/H/I)={len(vp3_others)}", flush=True)

    cfile = os.path.join(sub_dir, "VP3_RVA_RVBG_monophyletic.constraint.nwk")
    with open(cfile, "w") as fh:
        fh.write(make_single_split_constraint(vp3_pde_plus, vp3_tips) + "\n")

    prefix = os.path.join(sub_dir, "VP3_RVA_RVBG_monophyletic")
    cmd = [
        "iqtree3",
        "-s", fasta,
        "-st", "AA",
        "-m", best_model,
        "-g", cfile,
        "-T", "4",
        "--seed", "2024",
        "-pre", prefix,
        "-redo",
    ]
    run_iqtree(cmd, "AllVP3_2 Constrained ML (RVA+RVBG monophyletic)", prefix)
    verify_constraint(prefix + ".treefile", [("RVA+RVBG_in_VP3", vp3_pde_plus)], "VP3_RVA_RVBG_monophyletic")

    z_file = os.path.join(sub_dir, "vp3_candidate_trees.nwk")
    with open(z_file, "w") as out_fh:
        out_fh.write(open(unc_tree).read().strip() + "\n")
        out_fh.write(open(prefix + ".treefile").read().strip() + "\n")

    au_prefix = os.path.join(sub_dir, "AllVP3_2_AU_test")
    cmd_au = [
        "iqtree3",
        "-s", fasta,
        "-st", "AA",
        "-m", best_model,
        "-z", z_file,
        "-n", "0",
        "-zb", "10000",
        "-zw",
        "-au",
        "-T", "4",
        "--seed", "2024",
        "-pre", au_prefix,
        "-redo",
    ]
    run_iqtree(cmd_au, "AllVP3_2 AU test (Single Rotavirus origin on VP3)", au_prefix, expect_au=True)

    au_rows = parse_iqtree_au_table(au_prefix + ".iqtree")
    descs = [
        ("VP3_H0_Unconstrained", f"Unconstrained VP3 ML tree (RVA & RVBG separated by {len(vp3_others)} PDE- rotaviruses)"),
        ("VP3_H1_RVA_RVBG_Monophyletic", f"Constrained single Rotavirus PDE origin (RVA+RVBG n={len(vp3_pde_plus)} monophyletic)"),
    ]
    merged = []
    for row, (hname, desc) in zip(au_rows, descs):
        row["hypothesis"] = hname
        row["description"] = desc
        row["model"] = best_model
        row["rejected_AU_0.05"] = row["p_AU"] < 0.05
        merged.append(row)
    df = pd.DataFrame(merged)
    df.to_csv(os.path.join(OUT_DIR, "allvp3_137_au_tests.csv"), index=False)
    print("\n=== AllVP3_2 (137 rotaviruses) AU TEST RESULTS ===")
    print(df[["tree_idx", "hypothesis", "logL", "deltaL", "p_KH", "p_SH", "p_WKH", "p_WSH", "c_ELW", "p_AU", "rejected_AU_0.05"]].to_string(index=False))
    return df


if __name__ == "__main__":
    meta = load_clade_meta()
    run_viralpdes_tests(meta)
    run_shrew_tests(meta)
    run_vp3_rotavirus_origin_test(meta)
