#!/usr/bin/env python3
"""
Parallel helper for WS1 Step 3 (runs Part C AllVP3_2 + Part B Shrew S6..S4
at -T 2 on idle cores while task-118 completes Part A ViralPDEs + Part B S1..S3 at -T 4).
Uses exact same constraint format, seed (2024), model, and verification as ws1_03_topology_tests.py.
"""

import os
import subprocess
import sys
import time
import dendropy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ws1_phylo_utils import load_clade_meta, parse_iqtree_report
from ws1_03_topology_tests import (
    PHY_DIR, STEP1_DIR, OUT_DIR, is_done, make_single_split_constraint, verify_constraint
)


def run_iqtree_t2(cmd: list, label: str, prefix: str):
    if is_done(prefix):
        print(f"[SKIP] {label} already done", flush=True)
        return
    if os.path.exists(prefix + ".log"):
        print(f"[SKIP] {label} already started by primary runner", flush=True)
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


def run_part_c_vp3(meta):
    print("=== PARALLEL HELPER: Part C AllVP3_2 Constrained ML (-T 2) ===", flush=True)
    sub_dir = os.path.join(OUT_DIR, "allvp3_137")
    os.makedirs(sub_dir, exist_ok=True)
    fasta = os.path.join(PHY_DIR, "AllVP3_2.fasta")
    unc_tree = os.path.join(STEP1_DIR, "AllVP3_2", "AllVP3_2_mfp.treefile")
    unc_iq = os.path.join(STEP1_DIR, "AllVP3_2", "AllVP3_2_mfp.iqtree")
    best_model = parse_iqtree_report(unc_iq)["best_model"]

    t_vp3 = dendropy.Tree.get(path=unc_tree, schema="newick", preserve_underscores=True)
    vp3_tips = sorted([lf.taxon.label for lf in t_vp3.leaf_node_iter()])
    big_edge = max(t_vp3.edges(), key=lambda e: e.length or 0.0)
    t_vp3.reroot_at_edge(big_edge)
    rva_known = [x for x in vp3_tips if x in set(meta["clades"]["RVA"])]
    rvbg_known = [x for x in vp3_tips if x in set(meta["clades"]["RVBG"])]
    vp3_rva = sorted([lf.taxon.label for lf in t_vp3.mrca(taxon_labels=rva_known).leaf_iter()])
    vp3_rvbg = sorted([lf.taxon.label for lf in t_vp3.mrca(taxon_labels=rvbg_known).leaf_iter()])
    vp3_pde_plus = sorted(set(vp3_rva) | set(vp3_rvbg))
    print(f"[INFO] AllVP3_2 clades: RVA={len(vp3_rva)}, RVBG={len(vp3_rvbg)}, PDE+={len(vp3_pde_plus)}", flush=True)

    cfile = os.path.join(sub_dir, "VP3_RVA_RVBG_monophyletic.constraint.nwk")
    with open(cfile, "w") as fh:
        fh.write(make_single_split_constraint(vp3_pde_plus, vp3_tips) + "\n")
    prefix = os.path.join(sub_dir, "VP3_RVA_RVBG_monophyletic")
    run_iqtree_t2([
        "iqtree3", "-s", fasta, "-st", "AA", "-m", best_model,
        "-g", cfile, "-T", "2", "--seed", "2024", "-pre", prefix, "-redo",
    ], "AllVP3_2 Constrained ML (RVA+RVBG monophyletic)", prefix)
    verify_constraint(prefix + ".treefile", [("RVA+RVBG_in_VP3", vp3_pde_plus)], "VP3_RVA_RVBG_monophyletic")


def run_shrew_tail(meta):
    print("\n=== PARALLEL HELPER: Part B Shrew S6, S5, S4 Constrained ML (-T 2) ===", flush=True)
    sub_dir = os.path.join(OUT_DIR, "viralpdes_shrew_174")
    os.makedirs(sub_dir, exist_ok=True)
    fasta = os.path.join(PHY_DIR, "ViralPDEs_Shrew.fasta")
    unc_iq = os.path.join(STEP1_DIR, "ViralPDEs_Shrew", "ViralPDEs_Shrew_mfp.iqtree")
    best_model = parse_iqtree_report(unc_iq)["best_model"]
    c = meta["clades"]
    shrew = meta["shrew_taxon"]
    all_taxa = sorted(list(meta["taxon_to_clade"].keys()) + [shrew])

    # Run S6, S5, S4 (reverse order; primary runner goes S1..S6)
    for hname, grp in [
        ("S6_Shrew_with_RVA", [shrew] + c["RVA"]),
        ("S5_Shrew_with_RVBG", [shrew] + c["RVBG"]),
        ("S4_Shrew_with_ToV", [shrew] + c["ToV"]),
    ]:
        cfile = os.path.join(sub_dir, f"{hname}.constraint.nwk")
        with open(cfile, "w") as fh:
            fh.write(make_single_split_constraint(sorted(grp), all_taxa) + "\n")
        prefix = os.path.join(sub_dir, hname)
        run_iqtree_t2([
            "iqtree3", "-s", fasta, "-st", "AA", "-m", best_model,
            "-g", cfile, "-T", "2", "--seed", "2024", "-pre", prefix, "-redo",
        ], f"Constrained ML: {hname}", prefix)
        if is_done(prefix):
            verify_constraint(prefix + ".treefile", [(hname, grp)], hname)


if __name__ == "__main__":
    meta = load_clade_meta()
    run_part_c_vp3(meta)
    run_shrew_tail(meta)
    print("[DONE] Parallel helper completed Part C + Shrew S6..S4 cleanly!", flush=True)
