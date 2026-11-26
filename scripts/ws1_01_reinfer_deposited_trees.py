#!/usr/bin/env python3
"""
WS1 Step 1: IQ-TREE 3.1.4 re-inference of all 9 deposited phylogenetic datasets
using ModelFinder (-m MFP) + UFBoot2 (-B 1000) + SH-aLRT (-alrt 1000) + -bnni,
PLUS on ViralPDEs.fasta:
  - Site-heterogeneous profile mixture model (LG+C20+F+G, -B 1000 -alrt 1000 -bnni)
  - Standard nonparametric bootstrap (-b 100) under the BIC best-fit model.

CPU budget: strictly -T 4 (sequential execution, max 4 threads).
Saves all raw IQ-TREE 3 outputs and summary CSV/JSON tables under
results/ws1_phylogenetics/01_reinferred_trees/.
"""

import json
import os
import subprocess
import sys
import time
import pandas as pd
import dendropy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ws1_phylo_utils import (
    load_clade_meta,
    score_all_7_bipartitions,
    analyze_shrew_placement,
    parse_iqtree_report,
    normalized_rf,
)

PHY_DIR = "original_data/phylogenetics"
OUT_DIR = "results/ws1_phylogenetics/01_reinferred_trees"
os.makedirs(OUT_DIR, exist_ok=True)

DATASETS = [
    ("ToV_AKAP", "ToV_AKAP.fasta", "ToV_AKAP.treefile"),
    ("Merbeco_AKAP", "Merbeco_AKAP.fasta", "Merbeco_AKAP.treefile"),
    ("RVBG_AKAP", "RVBG_AKAP.fasta", "RVBG_AKAP.treefile"),
    ("RVA_AKAP", "RVA_AKAP.fasta", "RVA_AKAP.treefile"),
    ("Embeco_AKAP", "Embeco_AKAP.fasta", "Embeco_AKAP.treefile"),
    ("AllVP3_2", "AllVP3_2.fasta", "VP3.treefile"),
    ("NidoRdRp", "NidoRdRp.fasta", "NidoRdRp.treefile"),
    ("ViralPDEs", "ViralPDEs.fasta", "ViralPDEs.treefile"),
    ("ViralPDEs_Shrew", "ViralPDEs_Shrew.fasta", "ViralPDEs_Shrew.treefile"),
]


def is_completed(prefix: str) -> bool:
    iq = prefix + ".iqtree"
    tf = prefix + ".treefile"
    if not (os.path.exists(iq) and os.path.exists(tf)):
        return False
    txt = open(iq).read()
    return "Total wall-clock time used:" in txt


def run_iqtree(cmd: list, label: str, prefix: str):
    if is_completed(prefix):
        print(f"[SKIP] {label} already completed at {prefix}.treefile", flush=True)
        return
    print(f"[RUN ] {label}: {' '.join(cmd)}", flush=True)
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    if proc.returncode != 0:
        print(f"[FAIL] {label} (rc={proc.returncode}) after {dt:.1f}s", flush=True)
        print("STDERR:\n", proc.stderr[-2000:], flush=True)
        print("STDOUT:\n", proc.stdout[-2000:], flush=True)
        raise RuntimeError(f"IQ-TREE 3 failed on {label}")
    print(f"[DONE] {label} in {dt:.1f}s -> {prefix}.treefile", flush=True)


def run_all():
    # 1. All 9 deposited alignments with -m MFP -B 1000 -alrt 1000 -bnni -wbtl -T 4
    for ds, fasta, _ in DATASETS:
        sub_dir = os.path.join(OUT_DIR, ds)
        os.makedirs(sub_dir, exist_ok=True)
        prefix = os.path.join(sub_dir, f"{ds}_mfp")
        cmd = [
            "iqtree3",
            "-s", os.path.join(PHY_DIR, fasta),
            "-st", "AA",
            "-m", "MFP",
            "-B", "1000",
            "-alrt", "1000",
            "-bnni",
            "-wbtl",
            "-T", "4",
            "--seed", "2024",
            "-pre", prefix,
            "-redo",
        ]
        run_iqtree(cmd, f"{ds} (MFP)", prefix)

    # Parse ViralPDEs BIC best-fit model for standard -b 100 comparison
    vpde_mfp_iq = os.path.join(OUT_DIR, "ViralPDEs", "ViralPDEs_mfp.iqtree")
    vpde_best_model = parse_iqtree_report(vpde_mfp_iq)["best_model"]
    print(f"\n[INFO] ViralPDEs BIC best-fit model = {vpde_best_model}", flush=True)

    # 2. ViralPDEs site-heterogeneous profile mixture model: LG+C20+F+G (PMSF with MFP guide tree)
    # Using Wang et al. (2018) PMSF approximation (-ft guide tree) is the canonical IQ-TREE 3 workflow
    # for C20 profile mixtures with 1,000 UFBoot2 + SH-aLRT replicates.
    c20_dir = os.path.join(OUT_DIR, "ViralPDEs_LGC20FG")
    os.makedirs(c20_dir, exist_ok=True)
    c20_prefix = os.path.join(c20_dir, "ViralPDEs_LGC20FG_pmsf")
    guide_tree = os.path.join(OUT_DIR, "ViralPDEs", "ViralPDEs_mfp.treefile")
    cmd_c20 = [
        "iqtree3",
        "-s", os.path.join(PHY_DIR, "ViralPDEs.fasta"),
        "-st", "AA",
        "-m", "LG+C20+F+G",
        "-ft", guide_tree,
        "-B", "1000",
        "-alrt", "1000",
        "-bnni",
        "-wbtl",
        "-T", "4",
        "--seed", "2024",
        "-pre", c20_prefix,
        "-redo",
    ]
    run_iqtree(cmd_c20, "ViralPDEs (LG+C20+F+G PMSF)", c20_prefix)

    # 3. Standard nonparametric bootstrap (-b 100) under BIC best-fit model ONLY if feasible (~<=12 min)
    # Estimate from MFP wall time (excluding ModelFinder); run only if fast enough, else flag for optional Step 1b.
    vpde_log = open(os.path.join(OUT_DIR, "ViralPDEs", "ViralPDEs_mfp.log")).read()
    import re
    m_ts = re.search(r"Wall-clock time used for tree search:\s*(\d+\.\d+)\s*sec", vpde_log)
    ts_sec = float(m_ts.group(1)) if m_ts else 999.0
    print(f"[INFO] ViralPDEs single MFP tree search wall-time = {ts_sec:.1f}s (est. -b 100 = {ts_sec*100/60:.1f} min)", flush=True)
    if ts_sec <= 10.0 or os.environ.get("RUN_STD_BOOT100", "0") == "1":
        b100_dir = os.path.join(OUT_DIR, "ViralPDEs_stdBoot100")
        os.makedirs(b100_dir, exist_ok=True)
        b100_prefix = os.path.join(b100_dir, "ViralPDEs_stdBoot100")
        cmd_b100 = [
            "iqtree3",
            "-s", os.path.join(PHY_DIR, "ViralPDEs.fasta"),
            "-st", "AA",
            "-m", vpde_best_model,
            "-b", "100",
            "-T", "4",
            "--seed", "2024",
            "-pre", b100_prefix,
            "-redo",
        ]
        run_iqtree(cmd_b100, f"ViralPDEs ({vpde_best_model} -b 100)", b100_prefix)
    else:
        print(f"[INFO] Skipping automatic -b 100 in Step 1a (estimated {ts_sec*100/60:.1f} min > 16 min budget; set RUN_STD_BOOT100=1 to force).", flush=True)


def summarize_results():
    clade_meta = load_clade_meta()
    dep_df = pd.read_csv("results/ws1_phylogenetics/metadata/deposited_iqtree_logs_summary.csv").set_index("dataset")

    # 1. Summary across all 9 deposited datasets + C20 + stdBoot100
    rows = []
    for ds, fasta, dep_tf in DATASETS:
        prefix = os.path.join(OUT_DIR, ds, f"{ds}_mfp")
        rep = parse_iqtree_report(prefix + ".iqtree")
        dep = dep_df.loc[ds]

        # Compute RF between deposited tree and new IQ-TREE 3 MFP tree
        tns = dendropy.TaxonNamespace()
        t_dep = dendropy.Tree.get(path=os.path.join(PHY_DIR, dep_tf), schema="newick", taxon_namespace=tns, preserve_underscores=True)
        t_new = dendropy.Tree.get(path=prefix + ".treefile", schema="newick", taxon_namespace=tns, preserve_underscores=True)
        t_dep.encode_bipartitions()
        t_new.encode_bipartitions()
        rf, max_rf, norm_rf = normalized_rf(t_dep, t_new)

        delta_lnl = rep["logL"] - float(dep["deposited_logL"])
        rows.append({
            "dataset": ds,
            "n_taxa": rep["n_taxa"],
            "n_sites": rep["n_sites"],
            "n_patterns": rep["n_patterns"],
            "n_pars_inf": rep["n_pars_inf"],
            "deposited_model": dep["model_used"],
            "deposited_has_rate_het": bool(dep["has_rate_het"]),
            "deposited_logL": float(dep["deposited_logL"]),
            "deposited_tree_length": float(dep["deposited_tree_length"]),
            "iqtree3_model": rep["best_model"],
            "iqtree3_logL": rep["logL"],
            "iqtree3_AIC": rep["AIC"],
            "iqtree3_BIC": rep["BIC"],
            "iqtree3_tree_length": rep["tree_length"],
            "delta_logL_vs_deposited": round(delta_lnl, 3),
            "rf_vs_deposited": rf,
            "max_rf": max_rf,
            "norm_rf_vs_deposited": round(norm_rf, 4),
            "wall_time_sec": rep["wall_time_sec"],
        })

    # Add ViralPDEs LG+C20+F+G (PMSF) and optional stdBoot100 rows to extended model table
    ext_rows = list(rows)
    for label, sub, pref_name in [
        ("ViralPDEs_LGC20FG_PMSF", "ViralPDEs_LGC20FG", "ViralPDEs_LGC20FG_pmsf"),
        ("ViralPDEs_stdBoot100", "ViralPDEs_stdBoot100", "ViralPDEs_stdBoot100"),
    ]:
        prefix = os.path.join(OUT_DIR, sub, pref_name)
        if not is_completed(prefix):
            continue
        rep = parse_iqtree_report(prefix + ".iqtree")
        dep = dep_df.loc["ViralPDEs"]
        tns = dendropy.TaxonNamespace()
        t_dep = dendropy.Tree.get(path=os.path.join(PHY_DIR, "ViralPDEs.treefile"), schema="newick", taxon_namespace=tns, preserve_underscores=True)
        t_new = dendropy.Tree.get(path=prefix + ".treefile", schema="newick", taxon_namespace=tns, preserve_underscores=True)
        t_dep.encode_bipartitions()
        t_new.encode_bipartitions()
        rf, max_rf, norm_rf = normalized_rf(t_dep, t_new)
        ext_rows.append({
            "dataset": label,
            "n_taxa": rep["n_taxa"],
            "n_sites": rep["n_sites"],
            "n_patterns": rep["n_patterns"],
            "n_pars_inf": rep["n_pars_inf"],
            "deposited_model": dep["model_used"],
            "deposited_has_rate_het": False,
            "deposited_logL": float(dep["deposited_logL"]),
            "deposited_tree_length": float(dep["deposited_tree_length"]),
            "iqtree3_model": rep["best_model"],
            "iqtree3_logL": rep["logL"],
            "iqtree3_AIC": rep["AIC"],
            "iqtree3_BIC": rep["BIC"],
            "iqtree3_tree_length": rep["tree_length"],
            "delta_logL_vs_deposited": round(rep["logL"] - float(dep["deposited_logL"]), 3),
            "rf_vs_deposited": rf,
            "max_rf": max_rf,
            "norm_rf_vs_deposited": round(norm_rf, 4),
            "wall_time_sec": rep["wall_time_sec"],
        })

    df_models = pd.DataFrame(ext_rows)
    df_models.to_csv(os.path.join(OUT_DIR, "iqtree3_vs_deposited_summary.csv"), index=False)
    print("\n=== MODEL COMPARISON SUMMARY ===")
    print(df_models[["dataset", "deposited_model", "iqtree3_model", "delta_logL_vs_deposited", "iqtree3_BIC", "norm_rf_vs_deposited"]].to_string(index=False))

    # 2. Score ALL 7 bipartitions across ViralPDEs and ViralPDEs_Shrew trees
    tree_specs = [
        ("ViralPDEs_deposited_JTT+FO_b100", os.path.join(PHY_DIR, "ViralPDEs.treefile"), "JTT+FO", "stdBoot100", False),
        ("ViralPDEs_IQT3_MFP", os.path.join(OUT_DIR, "ViralPDEs", "ViralPDEs_mfp.treefile"), df_models.loc[df_models["dataset"]=="ViralPDEs", "iqtree3_model"].values[0], "SH-aLRT/UFBoot2", False),
    ]
    b100_pref = os.path.join(OUT_DIR, "ViralPDEs_stdBoot100", "ViralPDEs_stdBoot100")
    if is_completed(b100_pref):
        tree_specs.append(("ViralPDEs_IQT3_MFP_stdBoot100", b100_pref + ".treefile", df_models.loc[df_models["dataset"]=="ViralPDEs_stdBoot100", "iqtree3_model"].values[0], "stdBoot100", False))
    c20_pref = os.path.join(OUT_DIR, "ViralPDEs_LGC20FG", "ViralPDEs_LGC20FG_pmsf")
    if is_completed(c20_pref):
        tree_specs.append(("ViralPDEs_IQT3_LGC20FG_PMSF", c20_pref + ".treefile", "LG+C20+F+G (PMSF)", "SH-aLRT/UFBoot2", False))
    tree_specs.extend([
        ("ViralPDEs_Shrew_deposited_JTT+FO_b100", os.path.join(PHY_DIR, "ViralPDEs_Shrew.treefile"), "JTT+FO", "stdBoot100", True),
        ("ViralPDEs_Shrew_IQT3_MFP", os.path.join(OUT_DIR, "ViralPDEs_Shrew", "ViralPDEs_Shrew_mfp.treefile"), df_models.loc[df_models["dataset"]=="ViralPDEs_Shrew", "iqtree3_model"].values[0], "SH-aLRT/UFBoot2", True),
    ])

    bip_order = ["Merbeco", "RVA+MH285839", "RVBG", "ToV", "AlphaCoV", "Embeco", "Embeco+AlphaCoV"]
    bip_rows = []
    detailed = {}
    for tname, tpath, model, sup_type, has_shrew in tree_specs:
        # Score directly on full tree (note: in Shrew tree, check bipartitions WITH shrew present AND after pruning shrew if shrew splits a clade)
        sc_full = score_all_7_bipartitions(tpath, clade_meta, exclude_shrew=False)
        entry = {
            "tree_name": tname,
            "model": model,
            "support_type": sup_type,
            "n_taxa": sc_full["n_taxa"],
            "embeco_alpha_relationship": sc_full["embeco_alpha_relationship"],
            "backbone_5clade": "; ".join(f"{p}[{l}]" for p, l, _ in sc_full["backbone_5clade_splits"]),
        }
        for b in bip_order:
            info = sc_full["bipartitions"][b]
            entry[f"{b}_present"] = info["present"]
            entry[f"{b}_sh_alrt"] = info["sh_alrt"]
            entry[f"{b}_boot"] = info["boot"]
            entry[f"{b}_label"] = info["label"]
        if has_shrew:
            sh_info = analyze_shrew_placement(tpath, clade_meta)
            entry["shrew_sister_RVAroot"] = json.dumps(sh_info["sister_clades_when_rooted_at_RVA"])
            entry["shrew_parent_support"] = sh_info["attachment_parent_support"]
            entry["shrew_branch_length"] = sh_info["shrew_branch_length"]
            sc_full["shrew_placement"] = sh_info
        else:
            entry["shrew_sister_RVAroot"] = ""
            entry["shrew_parent_support"] = ""
            entry["shrew_branch_length"] = None
        bip_rows.append(entry)
        detailed[tname] = sc_full

    df_bip = pd.DataFrame(bip_rows)
    df_bip.to_csv(os.path.join(OUT_DIR, "viralpdes_7bipartitions_summary.csv"), index=False)
    with open(os.path.join(OUT_DIR, "viralpdes_7bipartitions_detailed.json"), "w") as fh:
        json.dump(detailed, fh, indent=2)

    print("\n=== 7-BIPARTITION SUPPORT SUMMARY ===")
    cols_show = ["tree_name", "model"] + [f"{b}_label" for b in bip_order] + ["embeco_alpha_relationship"]
    print(df_bip[cols_show].to_string(index=False))


if __name__ == "__main__":
    run_all()
    summarize_results()
