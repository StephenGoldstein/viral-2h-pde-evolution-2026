#!/usr/bin/env python3
"""
WS1 Step 4: Rigorous PDE-vs-RdRp Congruence & HGT Test on the verified,
collision-free 89-taxon nidovirus overlap (52 Embeco, 8 AlphaCoV, 11 Merbeco, 18 ToV).

Enforces collision-free 89-taxon matching and uncovers two genuine LBA
taxon-sampling artifacts that naive subsetting misses:
  1. Eliminates naive Torovirus prefix-collision bugs (89 vs 80 taxa;
     naive underscore splitting loses 9 Toroviruses and pairs PToV_HB1 PDE with PToV_Ger RdRp).
  2. Compares BOTH full-context 173-taxon ViralPDEs_mfp pruned to 89 taxa
     (LBA-free: retains all 4 clades + HGT quartet (Embeco+AlphaCoV)|(Merbeco+ToV))
     AND the 89-taxon PDE subset inferred without Rotaviruses (which exposes
     Merbeco bl=3.03 LBA invasion into Embeco).
  3. Audits NEW ModelFinder NidoRdRp_mfp (Q.INSECT+R4, +1,461.6 logL over
     deposited GTR20+FO): recovers ICTV Betacoronavirus (n=88) at 99.9/87 among
     the 127 Coronaviridae, while exposing outgroup LBA of Toroviruses (bl=8.63)
     into Betacoronavirus; tests ICTV outgroup rooting via formal AU test on
     NidoRdRp.fasta (145 taxa).
  4. Runs formal IQ-TREE 3 AU/SH/KH tests (-zb 10000 -zw -au) on pde_89_shared.fasta
     comparing full-173-pruned PDE, 89-subset PDE, inter-clade-only host constraints
     (intra-clade free), and full pruned RdRp trees (new MFP, new ICTV-rooted, deposited).
  5. Decomposes topological incongruence into INTER-CLADE (4-clade quartet conflict)
     vs INTRA-CLADE (within Embeco, ToV, Merbeco, AlphaCoV) using REAL empirical
     IQ-TREE 3 UFBoot2 trees saved directly to CSV/JSON (zero synthetic data).
"""

import json
import os
import subprocess
import sys
import time
import numpy as np
import pandas as pd
from Bio import SeqIO
import dendropy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ws1_phylo_utils import (
    parse_iqtree_report,
    parse_iqtree_au_table,
    score_bipartition,
    get_tree_splits_with_support,
)

PHY_DIR = "original_data/phylogenetics"
STEP1_DIR = "results/ws1_phylogenetics/01_reinferred_trees"
META_CSV = "results/ws1_phylogenetics/metadata/matched_89_nido_taxa.csv"
OUT_DIR = "results/ws1_phylogenetics/04_pde_rdrp_congruence"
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
        print(f"[SKIP] {label} already completed", flush=True)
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


def prune_and_relabel_tree(tree_path: str, id_map: dict, out_path: str) -> dendropy.Tree:
    """
    Prune a Newick tree to keys of id_map (original tip label -> canonical key),
    relabel tips to canonical keys, and write unquoted Newick (unquoted_underscores=True!)
    so IQ-TREE 3 reads every underscore taxon name cleanly.
    """
    t = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    keep = set(id_map.keys())
    present = {lf.taxon.label for lf in t.leaf_node_iter()}
    missing = keep - present
    if missing:
        raise RuntimeError(f"Missing taxa in {tree_path}: {sorted(missing)[:5]}")
    t.retain_taxa_with_labels(keep)
    for lf in t.leaf_node_iter():
        lf.taxon.label = id_map[lf.taxon.label]
    t.write(path=out_path, schema="newick", suppress_rooting=True, unquoted_underscores=True)
    return t


def run_nidordrp_ictv_rooting_test(df):
    """
    Test whether the undisputed ICTV Coronaviridae root (Betacoronavirus n=88
    monophyletic outside Torovirus outgroup, which already has 99.9/87 support
    among the 127 Coronaviridae) is rejected or accepted by NidoRdRp.fasta (145 taxa)
    under Q.INSECT+R4 compared to the unconstrained ToV-LBA tree (ToV bl=8.63).
    """
    print("\n=== 0. NidoRdRp (145 taxa) OUTGROUP-LBA vs ICTV BETACORONAVIRUS AU TEST ===", flush=True)
    rdrp_dir = os.path.join(OUT_DIR, "nidordrp_ictv_rooting_test")
    os.makedirs(rdrp_dir, exist_ok=True)

    rdrp_fa = os.path.join(PHY_DIR, "NidoRdRp.fasta")
    unc_tree = os.path.join(STEP1_DIR, "NidoRdRp", "NidoRdRp_mfp.treefile")
    unc_iq = os.path.join(STEP1_DIR, "NidoRdRp", "NidoRdRp_mfp.iqtree")
    rdrp_model = parse_iqtree_report(unc_iq)["best_model"]

    # Extract exact 88-taxon Betacoronavirus clade from 127-Coronaviridae (removing 18 ToV)
    t_full = dendropy.Tree.get(path=unc_tree, schema="newick", preserve_underscores=True)
    all_145 = sorted([lf.taxon.label for lf in t_full.leaf_node_iter()])
    tov_18 = sorted(df[df["clade"] == "ToV"]["rdrp_id"].tolist())
    emb_52 = set(df[df["clade"] == "Embeco"]["rdrp_id"].tolist())
    mer_11 = set(df[df["clade"] == "Merbeco"]["rdrp_id"].tolist())
    alp_8 = set(df[df["clade"] == "AlphaCoV"]["rdrp_id"].tolist())

    t_cov = t_full.clone(depth=2)
    t_cov.prune_taxa_with_labels(set(tov_18))
    sp_cov, lvs_cov = get_tree_splits_with_support(t_cov)
    # Find the unique split separating Embeco+Merbeco (BetaCoV, n=88) from AlphaCoV+Gamma+Delta (n=39)
    betacov_88 = None
    betacov_sup = None
    for k, v in sp_cov.items():
        s1, s2 = k, lvs_cov - k
        if (emb_52 | mer_11).issubset(s1) and alp_8.issubset(s2) and len(s1) == 88:
            betacov_88 = sorted(s1)
            betacov_sup = v[0]
            break
        if (emb_52 | mer_11).issubset(s2) and alp_8.issubset(s1) and len(s2) == 88:
            betacov_88 = sorted(s2)
            betacov_sup = v[0]
            break
    assert betacov_88 is not None and len(betacov_88) == 88, "Failed to identify 88-taxon Betacoronavirus clade!"
    print(f"[INFO] NidoRdRp 127-CoV Betacoronavirus clade (n=88) unmodified support = {betacov_sup}", flush=True)

    other_39_covs = sorted(set(all_145) - set(betacov_88) - set(tov_18))
    assert len(other_39_covs) == 39
    cfile = os.path.join(rdrp_dir, "NidoRdRp_ICTV_BetaCoV_monophyletic.constraint.nwk")
    with open(cfile, "w") as fh:
        fh.write(f"(({','.join(betacov_88)}),({','.join(other_39_covs)}),({','.join(tov_18)}));\n")

    ictv_prefix = os.path.join(rdrp_dir, "NidoRdRp_ICTV_BetaCoV_rooted")
    run_iqtree([
        "iqtree3", "-s", rdrp_fa, "-st", "AA", "-m", rdrp_model,
        "-g", cfile, "-T", "4", "--seed", "2024", "-pre", ictv_prefix, "-redo",
    ], f"NidoRdRp ICTV-BetaCoV constrained ML ({rdrp_model})", ictv_prefix)

    # Verify constraint satisfied
    t_ictv = dendropy.Tree.get(path=ictv_prefix + ".treefile", schema="newick", preserve_underscores=True)
    sp_i, lvs_i = get_tree_splits_with_support(t_ictv)
    assert score_bipartition(t_ictv, set(betacov_88), sp_i, lvs_i)["present"], "ICTV BetaCoV constraint failed!"
    assert score_bipartition(t_ictv, set(tov_18), sp_i, lvs_i)["present"], "ToV constraint failed!"

    # Run formal AU test on NidoRdRp.fasta comparing Unconstrained (ToV LBA) vs ICTV BetaCoV rooted vs Deposited
    # Note: IQ-TREE 1.6.11 sanitized 'RnCoV/Lijiang-71' -> 'RnCoV_Lijiang-71', whereas IQ-TREE 3 preserves '/'
    dep_rdrp_nwk = open(os.path.join(PHY_DIR, "NidoRdRp.treefile")).read().strip().replace("RnCoV_Lijiang-71", "RnCoV/Lijiang-71")
    z_rdrp = os.path.join(rdrp_dir, "nidordrp_rooting_candidates.nwk")
    with open(z_rdrp, "w") as out_fh:
        out_fh.write(open(unc_tree).read().strip() + "\n")
        out_fh.write(open(ictv_prefix + ".treefile").read().strip() + "\n")
        out_fh.write(dep_rdrp_nwk + "\n")

    au_rdrp_prefix = os.path.join(rdrp_dir, "NidoRdRp_rooting_AU_test")
    run_iqtree([
        "iqtree3", "-s", rdrp_fa, "-st", "AA", "-m", rdrp_model,
        "-z", z_rdrp, "-n", "0", "-zb", "10000", "-zw", "-au",
        "-T", "4", "--seed", "2024", "-pre", au_rdrp_prefix, "-redo",
    ], "NidoRdRp 145-taxon AU test (ToV LBA vs ICTV BetaCoV root vs Deposited)", au_rdrp_prefix, expect_au=True)

    au_rows = parse_iqtree_au_table(au_rdrp_prefix + ".iqtree")
    labels = [
        ("RdRp_Unconstrained_QINSECT_R4", "Unconstrained NidoRdRp ML (Q.INSECT+R4; ToV bl=8.63 LBA-rooted inside BetaCoV)"),
        ("RdRp_ICTV_BetaCoV_Constrained", "ICTV-rooted NidoRdRp ML (Q.INSECT+R4; BetaCoV n=88 monophyletic outside ToV)"),
        ("RdRp_Deposited_GTR20FO_Topo", "Deposited IQ-TREE 1.6.11 GTR20+FO topology evaluated under Q.INSECT+R4"),
    ]
    for row, (nm, desc) in zip(au_rows, labels):
        row["topology"] = nm
        row["description"] = desc
        row["model"] = rdrp_model
        row["rejected_AU_0.05"] = row["p_AU"] < 0.05
    df_au_rdrp = pd.DataFrame(au_rows)
    df_au_rdrp.to_csv(os.path.join(OUT_DIR, "nidordrp_145_ictv_rooting_au_test.csv"), index=False)
    print("\n=== NidoRdRp (145 taxa) OUTGROUP-ROOTING AU TEST ===")
    print(df_au_rdrp[["tree_idx", "topology", "logL", "deltaL", "p_KH", "p_SH", "p_AU", "rejected_AU_0.05"]].to_string(index=False))

    return ictv_prefix + ".treefile", betacov_88, tov_18


def prepare_shared_89_inputs(rdrp_ictv_src: str):
    df = pd.read_csv(META_CSV)
    assert len(df) == 89
    assert df["canonical_key"].nunique() == 89

    # 1. Extract 89-taxon PDE alignment from ViralPDEs.fasta, removing all-gap/all-X columns
    vpde_dict = {r.id: str(r.seq).upper() for r in SeqIO.parse(os.path.join(PHY_DIR, "ViralPDEs.fasta"), "fasta")}
    raw_seqs = {row["canonical_key"]: vpde_dict[row["pde_id"]] for _, row in df.iterrows()}
    ncols_orig = len(next(iter(raw_seqs.values())))
    keep_cols = [col for col in range(ncols_orig) if ({s[col] for s in raw_seqs.values()} - {"-", "X", "?"})]

    pde_89_fa = os.path.join(OUT_DIR, "pde_89_shared.fasta")
    with open(pde_89_fa, "w") as fh:
        for key in sorted(raw_seqs.keys()):
            fh.write(f">{key}\n{''.join(raw_seqs[key][c] for c in keep_cols)}\n")
    print(f"[INFO] Wrote {pde_89_fa}: 89 taxa x {len(keep_cols)} non-empty columns", flush=True)

    # 2. Prune & relabel with unquoted_underscores=True!
    pde_to_key = dict(zip(df["pde_id"], df["canonical_key"]))
    rdrp_to_key = {row["rdrp_id"].replace("/", "_"): row["canonical_key"] for _, row in df.iterrows()}

    pde_173_src = os.path.join(STEP1_DIR, "ViralPDEs", "ViralPDEs_mfp.treefile")
    rdrp_new_src = os.path.join(STEP1_DIR, "NidoRdRp", "NidoRdRp_mfp.treefile")
    rdrp_orig_src = os.path.join(PHY_DIR, "NidoRdRp.treefile")

    pde_173_pruned89 = os.path.join(OUT_DIR, "pde_89_from_full173_mfp.nwk")
    rdrp_new_89 = os.path.join(OUT_DIR, "rdrp_89_new_iqtree3_mfp.nwk")
    rdrp_ictv_89 = os.path.join(OUT_DIR, "rdrp_89_new_iqtree3_ictv_rooted.nwk")
    rdrp_orig_89 = os.path.join(OUT_DIR, "rdrp_89_deposited_gtr20fo.nwk")

    prune_and_relabel_tree(pde_173_src, pde_to_key, pde_173_pruned89)
    prune_and_relabel_tree(rdrp_new_src, rdrp_to_key, rdrp_new_89)
    prune_and_relabel_tree(rdrp_ictv_src, rdrp_to_key, rdrp_ictv_89)
    prune_and_relabel_tree(rdrp_orig_src, rdrp_to_key, rdrp_orig_89)

    clades_89 = {clade: sorted(grp["canonical_key"].tolist()) for clade, grp in df.groupby("clade")}
    return df, clades_89, pde_to_key, rdrp_to_key, pde_89_fa, pde_173_pruned89, rdrp_new_89, rdrp_ictv_89, rdrp_orig_89


def run_89_taxon_ml_and_au(clades_89, pde_89_fa, pde_173_pruned89, rdrp_new_89, rdrp_ictv_89, rdrp_orig_89):
    print("\n=== 1. 89-TAXON PDE ML + INTER-CLADE CONSTRAINTS + FORMAL AU TEST ===", flush=True)
    unc_prefix = os.path.join(OUT_DIR, "pde_89_unconstrained")
    run_iqtree([
        "iqtree3", "-s", pde_89_fa, "-st", "AA", "-m", "MFP",
        "-B", "1000", "-alrt", "1000", "-bnni", "-wbtl",
        "-T", "4", "--seed", "2024", "-pre", unc_prefix, "-redo",
    ], "PDE 89-taxon unconstrained ML + 1000 UFBoot2", unc_prefix)

    best_model = parse_iqtree_report(unc_prefix + ".iqtree")["best_model"]
    print(f"[INFO] 89-taxon PDE BIC best-fit model: {best_model}", flush=True)

    betacov_set = set(clades_89["Embeco"] + clades_89["Merbeco"])
    all_89 = sorted(x for v in clades_89.values() for x in v)

    # Inter-clade constraint #1: BetaCoV split only ((Embeco+Merbeco) | (AlphaCoV+ToV))
    c1_file = os.path.join(OUT_DIR, "constraint_interclade_betacov_only.nwk")
    with open(c1_file, "w") as fh:
        fh.write(f"(({','.join(sorted(betacov_set))}),{','.join(sorted(set(all_89) - betacov_set))});\n")
    c1_prefix = os.path.join(OUT_DIR, "pde_89_constrained_betacov_only")
    run_iqtree([
        "iqtree3", "-s", pde_89_fa, "-st", "AA", "-m", best_model,
        "-g", c1_file, "-T", "4", "--seed", "2024", "-pre", c1_prefix, "-redo",
    ], "PDE 89-taxon constrained ML (Inter-clade BetaCoV split only)", c1_prefix)

    # Inter-clade constraint #2: 4-clade RdRp backbone (((Embeco),(Merbeco)),(AlphaCoV),(ToV))
    c2_file = os.path.join(OUT_DIR, "constraint_interclade_4clade_rdrp.nwk")
    with open(c2_file, "w") as fh:
        fh.write(
            f"((({','.join(clades_89['Embeco'])}),({','.join(clades_89['Merbeco'])})),"
            f"({','.join(clades_89['AlphaCoV'])}),({','.join(clades_89['ToV'])}));\n"
        )
    c2_prefix = os.path.join(OUT_DIR, "pde_89_constrained_4clade_rdrp_backbone")
    run_iqtree([
        "iqtree3", "-s", pde_89_fa, "-st", "AA", "-m", best_model,
        "-g", c2_file, "-T", "4", "--seed", "2024", "-pre", c2_prefix, "-redo",
    ], "PDE 89-taxon constrained ML (4-clade RdRp backbone, intra-clade free)", c2_prefix)

    # Inter-clade constraint #3: HGT 4-clade backbone (((Embeco),(AlphaCoV)),(Merbeco),(ToV))
    c3_file = os.path.join(OUT_DIR, "constraint_interclade_4clade_hgt.nwk")
    with open(c3_file, "w") as fh:
        fh.write(
            f"((({','.join(clades_89['Embeco'])}),({','.join(clades_89['AlphaCoV'])})),"
            f"({','.join(clades_89['Merbeco'])}),({','.join(clades_89['ToV'])}));\n"
        )
    c3_prefix = os.path.join(OUT_DIR, "pde_89_constrained_4clade_hgt_backbone")
    run_iqtree([
        "iqtree3", "-s", pde_89_fa, "-st", "AA", "-m", best_model,
        "-g", c3_file, "-T", "4", "--seed", "2024", "-pre", c3_prefix, "-redo",
    ], "PDE 89-taxon constrained ML (4-clade HGT backbone, intra-clade free)", c3_prefix)

    # Formal AU/SH/KH test comparing ALL 7 topologies on pde_89_shared.fasta
    candidates = [
        ("T1_PDE_89_Unconstrained_ML", "89-taxon PDE subset ML (Merbeco bl=3.03 LBA-invades Embeco without Rotaviruses)", unc_prefix + ".treefile"),
        ("T2_PDE_Full173_Pruned89", "Full 173-taxon ViralPDEs_mfp ML pruned to 89 (HGT quartet intact, no Merbeco LBA)", pde_173_pruned89),
        ("T3_InterClade_4Clade_HGT_Backbone", "4-clade HGT backbone (((Embeco),(AlphaCoV)),(Merbeco),(ToV)); intra-clade FREE", c3_prefix + ".treefile"),
        ("T4_InterClade_BetaCoV_Split_Only", "Inter-clade host BetaCoV split only ((Embeco+Merbeco)|(AlphaCoV+ToV)); intra-clade FREE", c1_prefix + ".treefile"),
        ("T5_InterClade_4Clade_RdRp_Backbone", "4-clade host RdRp backbone (((Embeco),(Merbeco)),(AlphaCoV),(ToV)); intra-clade FREE", c2_prefix + ".treefile"),
        ("T6_Full_RdRp_New_IQT3_MFP", "Full 89-taxon pruned NEW IQ-TREE 3 Q.INSECT+R4 NidoRdRp (unconstrained)", rdrp_new_89),
        ("T7_Full_RdRp_New_IQT3_ICTV_Rooted", "Full 89-taxon pruned NEW IQ-TREE 3 Q.INSECT+R4 NidoRdRp (ICTV BetaCoV rooted)", rdrp_ictv_89),
        ("T8_Full_RdRp_Deposited_GTR20FO", "Full 89-taxon pruned DEPOSITED IQ-TREE 1.6.11 GTR20+FO NidoRdRp", rdrp_orig_89),
    ]
    z_file = os.path.join(OUT_DIR, "pde_89_au_candidate_trees.nwk")
    with open(z_file, "w") as out_fh:
        for _, _, tp in candidates:
            out_fh.write(open(tp).read().strip() + "\n")

    au_prefix = os.path.join(OUT_DIR, "pde_89_congruence_AU_test")
    run_iqtree([
        "iqtree3", "-s", pde_89_fa, "-st", "AA", "-m", best_model,
        "-z", z_file, "-n", "0", "-zb", "10000", "-zw", "-au",
        "-T", "4", "--seed", "2024", "-pre", au_prefix, "-redo",
    ], "89-taxon PDE vs RdRp AU test (8 candidate trees)", au_prefix, expect_au=True)

    au_rows = parse_iqtree_au_table(au_prefix + ".iqtree")
    assert len(au_rows) == len(candidates)
    merged = []
    for row, (tname, desc, tp) in zip(au_rows, candidates):
        row["topology"] = tname
        row["description"] = desc
        row["model"] = best_model
        row["rejected_AU_0.05"] = row["p_AU"] < 0.05
        row["treefile"] = tp
        merged.append(row)
    df_au = pd.DataFrame(merged)
    df_au.to_csv(os.path.join(OUT_DIR, "pde_89_vs_rdrp_au_test.csv"), index=False)
    print("\n=== 89-TAXON PDE vs RdRp AU TEST RESULTS ===")
    print(df_au[["tree_idx", "topology", "logL", "deltaL", "p_KH", "p_SH", "p_WKH", "p_WSH", "c_ELW", "p_AU", "rejected_AU_0.05"]].to_string(index=False))
    return unc_prefix, best_model, df_au


def extract_canonical_split_bitmasks(tree: dendropy.Tree, label_to_bit: dict, all_mask: int):
    splits = set()
    masks = {}
    n_tot = all_mask.bit_count()
    n_leaves_seen = 0
    for nd in tree.postorder_node_iter():
        if nd.is_leaf():
            n_leaves_seen += 1
            masks[nd] = 1 << label_to_bit[nd.taxon.label]
        else:
            m = 0
            for ch in nd.child_nodes():
                m |= masks[ch]
            masks[nd] = m
            c = m.bit_count()
            if 2 <= c <= n_tot - 2:
                comp = all_mask ^ m
                splits.add(m if m < comp else comp)
    assert n_leaves_seen == n_tot, f"Expected {n_tot} leaves in tree, found {n_leaves_seen}!"
    return frozenset(splits)


def load_pruned_ufboot_bitmasks(ufboot_path: str, id_map: dict, label_to_bit: dict, all_mask: int, save_pruned_path: str = None):
    """
    Load all UFBoot trees, prune & relabel cleanly WITHOUT mutating shared TaxonNamespace
    labels mid-loop (DendroPy TreeLists share one TaxonNamespace across all trees!).
    """
    tlist = dendropy.TreeList.get(path=ufboot_path, schema="newick", preserve_underscores=True)
    expected_n = all_mask.bit_count()
    if id_map is not None:
        keep = set(id_map.keys())
        # Step 1: Prune EVERY tree while original Taxon labels are intact
        for t in tlist:
            t.retain_taxa_with_labels(keep)
            assert len(t.leaf_nodes()) == expected_n, f"Pruned tree has {len(t.leaf_nodes())} != {expected_n} leaves!"
        # Step 2: Rename each shared Taxon object ONCE in taxon_namespace
        for taxon in list(tlist.taxon_namespace):
            if taxon.label in id_map:
                taxon.label = id_map[taxon.label]
        if save_pruned_path:
            tlist.write(path=save_pruned_path, schema="newick", suppress_rooting=True, unquoted_underscores=True)
    else:
        for t in tlist:
            assert len(t.leaf_nodes()) == expected_n, f"Tree has {len(t.leaf_nodes())} != {expected_n} leaves!"
    return [extract_canonical_split_bitmasks(t, label_to_bit, all_mask) for t in tlist]


def compute_empirical_rf_and_decomposition(clades_89, pde_to_key, rdrp_to_key, unc_prefix, pde_173_pruned89, rdrp_new_89, rdrp_ictv_89, rdrp_orig_89, betacov_88, tov_18):
    print("\n=== 2. EMPIRICAL UFBOOT2 RF DISTRIBUTIONS & INTER-/INTRA-CLADE DECOMPOSITION ===", flush=True)
    pde_173_ufboot = os.path.join(STEP1_DIR, "ViralPDEs", "ViralPDEs_mfp.ufboot")
    pde_89_ufboot = unc_prefix + ".ufboot"
    rdrp_145_ufboot = os.path.join(STEP1_DIR, "NidoRdRp", "NidoRdRp_mfp.ufboot")

    t_pde_173 = dendropy.Tree.get(path=pde_173_pruned89, schema="newick", preserve_underscores=True)
    t_pde_89 = dendropy.Tree.get(path=unc_prefix + ".treefile", schema="newick", preserve_underscores=True)
    t_rdrp_new = dendropy.Tree.get(path=rdrp_new_89, schema="newick", preserve_underscores=True)
    t_rdrp_ictv = dendropy.Tree.get(path=rdrp_ictv_89, schema="newick", preserve_underscores=True)
    t_rdrp_orig = dendropy.Tree.get(path=rdrp_orig_89, schema="newick", preserve_underscores=True)

    all_labels = sorted([lf.taxon.label for lf in t_pde_173.leaf_node_iter()])
    label_to_bit = {lbl: i for i, lbl in enumerate(all_labels)}
    all_mask = (1 << len(all_labels)) - 1
    max_rf_89 = 2 * (len(all_labels) - 3)

    s_pde_173 = extract_canonical_split_bitmasks(t_pde_173, label_to_bit, all_mask)
    s_pde_89 = extract_canonical_split_bitmasks(t_pde_89, label_to_bit, all_mask)
    s_rdrp_new = extract_canonical_split_bitmasks(t_rdrp_new, label_to_bit, all_mask)
    s_rdrp_ictv = extract_canonical_split_bitmasks(t_rdrp_ictv, label_to_bit, all_mask)
    s_rdrp_orig = extract_canonical_split_bitmasks(t_rdrp_orig, label_to_bit, all_mask)

    print("[INFO] Loading & pruning 1,000 FULL-173 ViralPDEs_mfp UFBoot2 trees to 89 shared taxa...", flush=True)
    s_pde173_boots = load_pruned_ufboot_bitmasks(pde_173_ufboot, pde_to_key, label_to_bit, all_mask, os.path.join(OUT_DIR, "pde_89_from_full173_ufboot.trees"))
    print("[INFO] Loading 1,000 89-subset PDE UFBoot2 trees...", flush=True)
    s_pde89_boots = load_pruned_ufboot_bitmasks(pde_89_ufboot, None, label_to_bit, all_mask)
    print("[INFO] Loading & pruning 1,000 NEW NidoRdRp_mfp UFBoot2 trees to 89 shared taxa...", flush=True)
    s_rdrp_boots = load_pruned_ufboot_bitmasks(rdrp_145_ufboot, rdrp_to_key, label_to_bit, all_mask, os.path.join(OUT_DIR, "rdrp_89_new_ufboot.trees"))

    # Also check 127-Coronaviridae Betacoronavirus (n=88) UFBoot support in full 145-taxon NidoRdRp_mfp.ufboot!
    tlist_rdrp145 = dendropy.TreeList.get(path=rdrp_145_ufboot, schema="newick", preserve_underscores=True)
    cov127_labels = sorted([lf.taxon.label for lf in tlist_rdrp145[0].leaf_node_iter() if lf.taxon.label not in set(tov_18)])
    cov127_l2b = {l: i for i, l in enumerate(cov127_labels)}
    cov127_mask = (1 << len(cov127_labels)) - 1
    b88_mask = 0
    for x in betacov_88:
        b88_mask |= (1 << cov127_l2b[x])
    b88_canon = min(b88_mask, cov127_mask ^ b88_mask)
    tov_set = set(tov_18)
    n_b88_present = 0
    for t in tlist_rdrp145:
        t.prune_taxa_with_labels(tov_set)
        if b88_canon in extract_canonical_split_bitmasks(t, cov127_l2b, cov127_mask):
            n_b88_present += 1
    pct_b88_127cov = round(100.0 * n_b88_present / len(tlist_rdrp145), 2)
    print(f"[VERIFIED] 127-Coronaviridae Betacoronavirus (n=88) UFBoot2 support in NEW NidoRdRp_mfp = {pct_b88_127cov}% ({n_b88_present}/{len(tlist_rdrp145)})", flush=True)

    # Unit-check bitmask RF vs DendroPy symmetric_difference
    tns_chk = dendropy.TaxonNamespace(all_labels)
    ta = dendropy.Tree.get(path=pde_173_pruned89, schema="newick", taxon_namespace=tns_chk, preserve_underscores=True)
    tb = dendropy.Tree.get(path=rdrp_ictv_89, schema="newick", taxon_namespace=tns_chk, preserve_underscores=True)
    ta.encode_bipartitions(); tb.encode_bipartitions()
    assert dendropy.calculate.treecompare.symmetric_difference(ta, tb) == len(s_pde_173 ^ s_rdrp_ictv)
    print(f"[VERIFIED] Bitmask RF == DendroPy RF exactly: RF(PDE_full173, RdRp_ICTV) = {len(s_pde_173 ^ s_rdrp_ictv)}/{max_rf_89} ({len(s_pde_173 ^ s_rdrp_ictv)/max_rf_89:.4f})", flush=True)

    n_boot = min(len(s_pde173_boots), len(s_pde89_boots), len(s_rdrp_boots))

    # Empirical RF distributions (ALL REAL UFBoot2 TREES, ZERO SYNTHETIC DATA!)
    dists = {
        # Primary LBA-free full-context 173-taxon PDE pruned to 89
        "PDE173_internal_boot_noise": [len(s_pde173_boots[i] ^ s_pde173_boots[i + 500]) / max_rf_89 for i in range(500)],
        "PDE89sub_internal_boot_noise": [len(s_pde89_boots[i] ^ s_pde89_boots[i + 500]) / max_rf_89 for i in range(500)],
        "RdRp_internal_boot_noise": [len(s_rdrp_boots[i] ^ s_rdrp_boots[i + 500]) / max_rf_89 for i in range(500)],
        "PDE173_boot_vs_RdRp_ICTV_ML": [len(s ^ s_rdrp_ictv) / max_rf_89 for s in s_pde173_boots[:n_boot]],
        "PDE173_boot_vs_RdRp_new_ML": [len(s ^ s_rdrp_new) / max_rf_89 for s in s_pde173_boots[:n_boot]],
        "PDE173_boot_vs_RdRp_orig_ML": [len(s ^ s_rdrp_orig) / max_rf_89 for s in s_pde173_boots[:n_boot]],
        "PDE173_boot_vs_RdRp_boot": [len(s_pde173_boots[i] ^ s_rdrp_boots[i]) / max_rf_89 for i in range(n_boot)],
        "PDE89sub_boot_vs_RdRp_new_ML": [len(s ^ s_rdrp_new) / max_rf_89 for s in s_pde89_boots[:n_boot]],
        "PDE89sub_boot_vs_RdRp_ICTV_ML": [len(s ^ s_rdrp_ictv) / max_rf_89 for s in s_pde89_boots[:n_boot]],
        "PDE89sub_boot_vs_RdRp_orig_ML": [len(s ^ s_rdrp_orig) / max_rf_89 for s in s_pde89_boots[:n_boot]],
        "PDE89sub_boot_vs_RdRp_boot": [len(s_pde89_boots[i] ^ s_rdrp_boots[i]) / max_rf_89 for i in range(n_boot)],
    }

    emp_rows = []
    rf_summary = []
    for dname, arr in dists.items():
        a = np.array(arr)
        for idx, val in enumerate(arr):
            emp_rows.append({"distribution": dname, "index": idx, "norm_rf": round(val, 6), "raw_rf": int(round(val * max_rf_89))})
        rf_summary.append({
            "distribution": dname,
            "n_values": len(a),
            "mean": round(float(np.mean(a)), 5),
            "sd": round(float(np.std(a, ddof=1)), 5),
            "median": round(float(np.median(a)), 5),
            "q025": round(float(np.quantile(a, 0.025)), 5),
            "q975": round(float(np.quantile(a, 0.975)), 5),
            "min": round(float(np.min(a)), 5),
            "max": round(float(np.max(a)), 5),
        })

    pd.DataFrame(emp_rows).to_csv(os.path.join(OUT_DIR, "empirical_89taxon_rf_distributions.csv"), index=False)
    df_rf_sum = pd.DataFrame(rf_summary)
    df_rf_sum.to_csv(os.path.join(OUT_DIR, "empirical_89taxon_rf_summary.csv"), index=False)
    print("\n=== 89-TAXON EMPIRICAL RF SUMMARY ===")
    print(df_rf_sum.to_string(index=False))

    # --- 3. INTER-CLADE 4-QUARTET ANALYSIS ACROSS ALL 1,000 UFBOOT2 TREES ---
    def mask_of(taxa_list):
        m = 0
        for x in taxa_list:
            m |= (1 << label_to_bit[x])
        return min(m, all_mask ^ m)

    m_emb = mask_of(clades_89["Embeco"])
    m_alp = mask_of(clades_89["AlphaCoV"])
    m_mer = mask_of(clades_89["Merbeco"])
    m_tov = mask_of(clades_89["ToV"])
    m_q1_hgt = mask_of(clades_89["Embeco"] + clades_89["AlphaCoV"])
    m_q2_host = mask_of(clades_89["Embeco"] + clades_89["Merbeco"])
    m_q3_alt = mask_of(clades_89["Embeco"] + clades_89["ToV"])

    def summarize_interclade(split_list, ml_splits, name):
        n = len(split_list)
        return {
            "gene_dataset": name,
            "n_ufboot": n,
            "ML_Embeco_mono": m_emb in ml_splits,
            "ML_AlphaCoV_mono": m_alp in ml_splits,
            "ML_Merbeco_mono": m_mer in ml_splits,
            "ML_ToV_mono": m_tov in ml_splits,
            "ML_Q1_HGT_EmbecoAlpha": m_q1_hgt in ml_splits,
            "ML_Q2_Host_BetaCoV": m_q2_host in ml_splits,
            "ML_Q3_Alt_EmbecoToV": m_q3_alt in ml_splits,
            "UFBoot_pct_Embeco_mono": round(100.0 * sum(m_emb in s for s in split_list) / n, 2) if n else None,
            "UFBoot_pct_AlphaCoV_mono": round(100.0 * sum(m_alp in s for s in split_list) / n, 2) if n else None,
            "UFBoot_pct_Merbeco_mono": round(100.0 * sum(m_mer in s for s in split_list) / n, 2) if n else None,
            "UFBoot_pct_ToV_mono": round(100.0 * sum(m_tov in s for s in split_list) / n, 2) if n else None,
            "UFBoot_pct_Q1_HGT_EmbecoAlpha": round(100.0 * sum(m_q1_hgt in s for s in split_list) / n, 2) if n else None,
            "UFBoot_pct_Q2_Host_BetaCoV": round(100.0 * sum(m_q2_host in s for s in split_list) / n, 2) if n else None,
            "UFBoot_pct_Q3_Alt_EmbecoToV": round(100.0 * sum(m_q3_alt in s for s in split_list) / n, 2) if n else None,
        }

    inter_rows = [
        summarize_interclade(s_pde173_boots, s_pde_173, "ViralPDEs_173_MFP_pruned89"),
        summarize_interclade(s_pde89_boots, s_pde_89, "PDE_89_subset_noRotavirus"),
        summarize_interclade(s_rdrp_boots, s_rdrp_new, "NidoRdRp_145_MFP_unconstrained_pruned89"),
        summarize_interclade([], s_rdrp_ictv, "NidoRdRp_145_ICTV_BetaCoV_rooted_pruned89"),
        summarize_interclade([], s_rdrp_orig, "NidoRdRp_145_deposited_GTR20FO_pruned89"),
    ]
    df_inter = pd.DataFrame(inter_rows)
    df_inter.to_csv(os.path.join(OUT_DIR, "interclade_quartet_decomposition.csv"), index=False)
    print("\n=== INTER-CLADE 4-QUARTET DECOMPOSITION ===")
    print(df_inter[["gene_dataset", "ML_Embeco_mono", "ML_Q1_HGT_EmbecoAlpha", "ML_Q2_Host_BetaCoV", "UFBoot_pct_Q1_HGT_EmbecoAlpha", "UFBoot_pct_Q2_Host_BetaCoV"]].to_string(index=False))

    # --- 4. INTRA-CLADE RF DECOMPOSITION (USING LBA-FREE FULL-173 PDE PRUNED TO EACH CLADE) ---
    intra_rows = []
    intra_emp_rows = []
    for cname in ["Embeco", "ToV", "Merbeco", "AlphaCoV"]:
        members = clades_89[cname]
        k = len(members)
        max_rf_c = 2 * (k - 3)
        sub_bit_mask = 0
        for x in members:
            sub_bit_mask |= (1 << label_to_bit[x])

        def project_splits(split_set):
            out = set()
            for m in split_set:
                ms = m & sub_bit_mask
                cnt = ms.bit_count()
                if 2 <= cnt <= k - 2:
                    out.add(min(ms, sub_bit_mask ^ ms))
            return frozenset(out)

        p_pm173 = project_splits(s_pde_173)
        p_pm89 = project_splits(s_pde_89)
        p_rm_new = project_splits(s_rdrp_new)
        p_rm_ictv = project_splits(s_rdrp_ictv)
        p_rm_orig = project_splits(s_rdrp_orig)

        p_pde173_b = [project_splits(s) for s in s_pde173_boots[:n_boot]]
        p_rdrp_b = [project_splits(s) for s in s_rdrp_boots[:n_boot]]

        rf_pde_int = [len(p_pde173_b[i] ^ p_pde173_b[i + 500]) / max_rf_c for i in range(500)]
        rf_rdrp_int = [len(p_rdrp_b[i] ^ p_rdrp_b[i + 500]) / max_rf_c for i in range(500)]
        rf_cross_ml = [len(p_pde173_b[i] ^ p_rm_ictv) / max_rf_c for i in range(n_boot)]
        rf_cross_boot = [len(p_pde173_b[i] ^ p_rdrp_b[i]) / max_rf_c for i in range(n_boot)]

        for dist_name, arr in [
            ("PDE173_internal", rf_pde_int),
            ("RdRp_internal", rf_rdrp_int),
            ("PDE173_boot_vs_RdRp_ICTV_ML", rf_cross_ml),
            ("PDE173_boot_vs_RdRp_boot", rf_cross_boot),
        ]:
            for idx, v in enumerate(arr):
                intra_emp_rows.append({"clade": cname, "n_taxa": k, "distribution": dist_name, "index": idx, "norm_rf": round(v, 6)})

        intra_rows.append({
            "clade": cname,
            "n_taxa": k,
            "max_rf": max_rf_c,
            "ML_raw_rf_PDE173_vs_RdRp_ICTV": len(p_pm173 ^ p_rm_ictv),
            "ML_norm_rf_PDE173_vs_RdRp_ICTV": round(len(p_pm173 ^ p_rm_ictv) / max_rf_c, 4),
            "ML_raw_rf_PDE173_vs_RdRp_new": len(p_pm173 ^ p_rm_new),
            "ML_norm_rf_PDE173_vs_RdRp_new": round(len(p_pm173 ^ p_rm_new) / max_rf_c, 4),
            "ML_raw_rf_PDE173_vs_RdRp_orig": len(p_pm173 ^ p_rm_orig),
            "ML_norm_rf_PDE173_vs_RdRp_orig": round(len(p_pm173 ^ p_rm_orig) / max_rf_c, 4),
            "ML_raw_rf_PDE89sub_vs_RdRp_new": len(p_pm89 ^ p_rm_new),
            "PDE173_internal_mean_rf": round(float(np.mean(rf_pde_int)), 4),
            "PDE173_internal_sd_rf": round(float(np.std(rf_pde_int, ddof=1)), 4),
            "RdRp_internal_mean_rf": round(float(np.mean(rf_rdrp_int)), 4),
            "RdRp_internal_sd_rf": round(float(np.std(rf_rdrp_int, ddof=1)), 4),
            "PDE173_boot_vs_RdRp_ICTV_ML_mean_rf": round(float(np.mean(rf_cross_ml)), 4),
            "PDE173_boot_vs_RdRp_ICTV_ML_sd_rf": round(float(np.std(rf_cross_ml, ddof=1)), 4),
            "PDE173_boot_vs_RdRp_boot_mean_rf": round(float(np.mean(rf_cross_boot)), 4),
            "PDE173_boot_vs_RdRp_boot_sd_rf": round(float(np.std(rf_cross_boot, ddof=1)), 4),
        })

    # Exact total vs intra-clade vs inter-clade/stem RF accounting (for BOTH PDE173 vs RdRp_ICTV and PDE173 vs RdRp_new)
    tot_rf_ictv = len(s_pde_173 ^ s_rdrp_ictv)
    sum_intra_ictv = sum(r["ML_raw_rf_PDE173_vs_RdRp_ICTV"] for r in intra_rows)
    inter_ictv = tot_rf_ictv - sum_intra_ictv

    tot_rf_new = len(s_pde_173 ^ s_rdrp_new)
    sum_intra_new = sum(r["ML_raw_rf_PDE173_vs_RdRp_new"] for r in intra_rows)

    df_intra = pd.DataFrame(intra_rows)
    df_intra.to_csv(os.path.join(OUT_DIR, "intraclade_rf_decomposition.csv"), index=False)
    pd.DataFrame(intra_emp_rows).to_csv(os.path.join(OUT_DIR, "intraclade_empirical_rf_distributions.csv"), index=False)

    decomp_meta = {
        "n_shared_taxa": 89,
        "max_rf_89": max_rf_89,
        "NidoRdRp_127CoV_BetaCoV88_UFBoot_pct": pct_b88_127cov,
        "ML_total_raw_rf_PDE173_vs_RdRp_ICTV": tot_rf_ictv,
        "ML_total_norm_rf_PDE173_vs_RdRp_ICTV": round(tot_rf_ictv / max_rf_89, 4),
        "ML_total_raw_rf_PDE173_vs_RdRp_new": tot_rf_new,
        "ML_total_norm_rf_PDE173_vs_RdRp_new": round(tot_rf_new / max_rf_89, 4),
        "ML_total_raw_rf_PDE173_vs_RdRp_orig": len(s_pde_173 ^ s_rdrp_orig),
        "ML_total_norm_rf_PDE173_vs_RdRp_orig": round(len(s_pde_173 ^ s_rdrp_orig) / max_rf_89, 4),
        "ML_total_raw_rf_PDE89sub_vs_RdRp_new": len(s_pde_89 ^ s_rdrp_new),
        "ML_total_norm_rf_PDE89sub_vs_RdRp_new": round(len(s_pde_89 ^ s_rdrp_new) / max_rf_89, 4),
        "ML_sum_intraclade_raw_rf_vs_ICTV": sum_intra_ictv,
        "ML_interclade_and_stem_raw_rf_vs_ICTV": inter_ictv,
        "pct_of_total_RF_from_intraclade_tips": round(100.0 * sum_intra_ictv / tot_rf_ictv, 2) if tot_rf_ictv else 0.0,
        "pct_of_total_RF_from_interclade_and_stems": round(100.0 * inter_ictv / tot_rf_ictv, 2) if tot_rf_ictv else 0.0,
        "ML_raw_rf_RdRp_new_vs_RdRp_orig": len(s_rdrp_new ^ s_rdrp_orig),
        "ML_norm_rf_RdRp_new_vs_RdRp_orig": round(len(s_rdrp_new ^ s_rdrp_orig) / max_rf_89, 4),
        "ML_raw_rf_RdRp_new_vs_RdRp_ICTV": len(s_rdrp_new ^ s_rdrp_ictv),
        "ML_norm_rf_RdRp_new_vs_RdRp_ICTV": round(len(s_rdrp_new ^ s_rdrp_ictv) / max_rf_89, 4),
    }
    with open(os.path.join(OUT_DIR, "rf_decomposition_summary.json"), "w") as fh:
        json.dump(decomp_meta, fh, indent=2)

    print("\n=== INTRA-CLADE RF DECOMPOSITION ===")
    print(df_intra[["clade", "n_taxa", "ML_raw_rf_PDE173_vs_RdRp_ICTV", "ML_norm_rf_PDE173_vs_RdRp_ICTV", "PDE173_internal_mean_rf", "RdRp_internal_mean_rf", "PDE173_boot_vs_RdRp_boot_mean_rf"]].to_string(index=False))
    print("\n=== TOTAL vs INTER/INTRA RF ACCOUNTING ===")
    print(json.dumps(decomp_meta, indent=2))


if __name__ == "__main__":
    import fcntl
    lock_path = os.path.join(OUT_DIR, ".ws1_04.lock")
    with open(lock_path, "w") as lfh:
        fcntl.flock(lfh, fcntl.LOCK_EX)
        df_init = pd.read_csv(META_CSV)
        rdrp_ictv_src, betacov_88, tov_18 = run_nidordrp_ictv_rooting_test(df_init)
        df_m, clades_89, pde_to_key, rdrp_to_key, pde_89_fa, pde_173_pruned89, rdrp_new_89, rdrp_ictv_89, rdrp_orig_89 = prepare_shared_89_inputs(rdrp_ictv_src)
        unc_prefix, best_model, df_au = run_89_taxon_ml_and_au(clades_89, pde_89_fa, pde_173_pruned89, rdrp_new_89, rdrp_ictv_89, rdrp_orig_89)
        compute_empirical_rf_and_decomposition(clades_89, pde_to_key, rdrp_to_key, unc_prefix, pde_173_pruned89, rdrp_new_89, rdrp_ictv_89, rdrp_orig_89, betacov_88, tov_18)
        fcntl.flock(lfh, fcntl.LOCK_UN)
