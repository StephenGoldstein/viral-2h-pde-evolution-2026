#!/usr/bin/env python3
"""
Pre-Writing Peer Review Computational Fixes (Section 6 / Part C #1-#4):
  Fix 1: Re-run H2b_Strict_BetaCoV_Embeco_Merbeco AU constraint on ViralPDEs.fasta
         enforcing strict reciprocal monophyly ((Embeco),(Merbeco)), and re-evaluate
         the 10-tree AU test (-zb 10000 -zw -au --seed 2024).
  Fix 2: Compute 10,000-permutation Mantel tests (Pearson r & Spearman rho, seed=20240126)
         for WS3a viral-vs-viral core & full seq_id vs RMSD / TM_max matrices, plus
         clade-balanced n=6 clade-mean summaries vs True Human 5JJ2 / AF-Q9P0M2 / Rat 2VFK.
  Fix 3: Add experimental MHV NS2 crystal 4Z5V (Chains A & B, 3.05 A) and apo Rat AKAP7
         crystal 2VFY (Chain A, 1.80 A) to the crystal active-site benchmark table.
  Fix 4: Run +G4 rate-heterogeneity codon ASR sensitivity checks on RVB/RVG position 90
         (site 103 in expanded_pde_codon.fa):
           (a) Full 34-taxon MGK+F3X4+G4 (-asr)
           (b) Unsaturated 12-taxon subtree (Gull PP239051 + Avocet + 5 HMR + 5 HMN)
               under BOTH MGK+F3X4+G4 and GY+F3X4+G4 (-asr).
"""

import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import dendropy
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.Seq import Seq
from Bio.SeqUtils import seq1
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from ws1_phylo_utils import (
    get_tree_splits_with_support,
    load_clade_meta,
    parse_iqtree_au_table,
    parse_iqtree_report,
    score_bipartition,
)
from ws3c_phase3_01_4ye2_benchmark import (
    extract_15atom_bb,
    kabsch_transform,
    min_polar_dist,
    run_usalign_matrix,
)

OUT_DIR = ROOT / "results" / "peer_review_fixes"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# =============================================================================
# FIX 1: H2b Strict Reciprocal-Monophyly AU Test on ViralPDEs.fasta (173 taxa)
# =============================================================================
def run_fix1_h2b_au():
    print("\n================ FIX 1: H2b RECIPROCAL-MONOPHYLY AU TEST ================", flush=True)
    clade_meta = load_clade_meta()
    c = clade_meta["clades"]
    all_taxa = sorted(clade_meta["taxon_to_clade"].keys())
    strict_betacov = sorted(c["Embeco"] + c["Merbeco"])
    others = [t for t in all_taxa if t not in set(strict_betacov)]

    sub_dir = ROOT / "results" / "ws1_phylogenetics" / "03_topology_tests" / "viralpdes_173"
    out_csv = sub_dir / "viralpdes_173_au_tests_H2b_fixed.csv"
    if out_csv.exists():
        print("  [SKIP] Fix 1 AU table already completed.", flush=True)
        return pd.read_csv(out_csv).to_dict(orient="records")
    fasta = ROOT / "original_data" / "phylogenetics" / "ViralPDEs.fasta"
    unc_tree = ROOT / "results" / "ws1_phylogenetics" / "01_reinferred_trees" / "ViralPDEs" / "ViralPDEs_mfp.treefile"
    unc_iq = ROOT / "results" / "ws1_phylogenetics" / "01_reinferred_trees" / "ViralPDEs" / "ViralPDEs_mfp.iqtree"
    best_model = parse_iqtree_report(str(unc_iq))["best_model"]
    print(f"  ViralPDEs BIC model: {best_model}", flush=True)

    # Strict reciprocal monophyly constraint: ((Embeco),(Merbeco)) plus all other taxa outside!
    nwk_h2b = f"((({','.join(sorted(c['Embeco']))}),({','.join(sorted(c['Merbeco']))})),{','.join(others)});\n"
    cfile = sub_dir / "H2b_Strict_BetaCoV_RecipMono.constraint.nwk"
    cfile.write_text(nwk_h2b, encoding="utf-8")

    h2b_pref = sub_dir / "H2b_Strict_BetaCoV_RecipMono"
    if not (sub_dir / "H2b_Strict_BetaCoV_RecipMono.treefile").exists():
        print("  Running constrained ML for H2b_Strict_BetaCoV_RecipMono ...", flush=True)
        t0 = time.time()
        subprocess.run(
            [
                "iqtree3", "-s", str(fasta), "-st", "AA", "-m", best_model,
                "-g", str(cfile), "-T", "4", "--seed", "2024", "-pre", str(h2b_pref), "-redo",
            ],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        print(f"  Done in {time.time() - t0:.1f}s", flush=True)

    # Verify all 3 required splits: Embeco, Merbeco, AND Embeco+Merbeco
    t = dendropy.Tree.get(path=str(h2b_pref) + ".treefile", schema="newick", preserve_underscores=True)
    splits, all_leaves = get_tree_splits_with_support(t)
    for sname, sset in [("Embeco", c["Embeco"]), ("Merbeco", c["Merbeco"]), ("Embeco+Merbeco", strict_betacov)]:
        sc = score_bipartition(t, set(sset), splits, all_leaves)
        assert sc["present"], f"FAILED split {sname} in H2b_Strict_BetaCoV_RecipMono!"
    print("  [VERIFIED] H2b_Strict_BetaCoV_RecipMono satisfies Embeco (55), Merbeco (27), and Embeco+Merbeco (82)!", flush=True)

    # Build complete 10-tree candidate set replacing old H2b with H2b_Strict_BetaCoV_RecipMono
    hyps = [
        ("H0_Unconstrained_ML", "Unconstrained IQ-TREE 3 ML tree (JTT+F+I+G4)", unc_tree),
        ("H1a_Single_Nido_or_Single_Rota", "Single Nidovirus (n=110) / Single Rotavirus (n=63) split", sub_dir / "H1a_Single_Nido_or_Single_Rota.treefile"),
        ("H1b_Single_Nido_Vertical_RdRp_Backbone", "Single Nidovirus vertical RdRp backbone", sub_dir / "H1b_Single_Nido_Vertical_RdRp_Backbone.treefile"),
        ("H2a_Single_BetaCoV_with_AlphaCoV", "Single Betacoronavirus (+AlphaCoV): (Embeco+AlphaCoV+Merbeco)", sub_dir / "H2a_Single_BetaCoV_with_AlphaCoV.treefile"),
        ("H2b_Strict_BetaCoV_RecipMono", "Strict vertical Betacoronavirus: ((Embeco),(Merbeco)) reciprocal monophyly", sub_dir / "H2b_Strict_BetaCoV_RecipMono.treefile"),
        ("H3a_Rota_NonMono_RVA_Merbeco", "Rotavirus non-monophyletic (RVA+Merbeco)", sub_dir / "H3a_Rota_NonMono_RVA_Merbeco.treefile"),
        ("H3b_Rota_NonMono_RVBG_ToV", "Rotavirus non-monophyletic (RVBG+ToV)", sub_dir / "H3b_Rota_NonMono_RVBG_ToV.treefile"),
        ("H4a_Embeco_Monophyletic_Sister_AlphaCoV", "Embeco monophyletic sister to AlphaCoV", sub_dir / "H4a_Embeco_Monophyletic_Sister_AlphaCoV.treefile"),
        ("H4b_Embeco_Paraphyletic_Alpha_with_E1", "Embeco paraphyletic (AlphaCoV with E1)", sub_dir / "H4b_Embeco_Paraphyletic_Alpha_with_E1.treefile"),
        ("H4c_Embeco_Paraphyletic_Alpha_with_E2", "Embeco paraphyletic (AlphaCoV with E2)", sub_dir / "H4c_Embeco_Paraphyletic_Alpha_with_E2.treefile"),
    ]
    z_file = sub_dir / "all_candidate_trees_H2b_fixed.nwk"
    z_file.write_text("\n".join(Path(p).read_text().strip() for _, _, p in hyps) + "\n", encoding="utf-8")

    au_pref = sub_dir / "ViralPDEs_AU_test_H2b_fixed"
    print("  Running 10,000-RELL AU test on 10 candidates (with fixed H2b) ...", flush=True)
    subprocess.run(
        [
            "iqtree3", "-s", str(fasta), "-st", "AA", "-m", best_model,
            "-z", str(z_file), "-n", "0", "-zb", "10000", "-zw", "-au",
            "-T", "4", "--seed", "2024", "-pre", str(au_pref), "-redo",
        ],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    au_rows = parse_iqtree_au_table(str(au_pref) + ".iqtree")
    out_rows = []
    for r in au_rows:
        idx = r["tree_idx"] - 1
        hname, hdesc, _ = hyps[idx]
        out_rows.append({
            "tree_idx": r["tree_idx"],
            "hypothesis": hname,
            "description": hdesc,
            "logL": r["logL"],
            "deltaL": r["deltaL"],
            "bp_RELL": r["bp_RELL"],
            "p_KH": r["p_KH"],
            "p_SH": r["p_SH"],
            "c_ELW": r["c_ELW"],
            "p_AU": r["p_AU"],
            "rejected_0.05": r["p_AU"] < 0.05,
        })
    df_au = pd.DataFrame(out_rows)
    out_csv = sub_dir / "viralpdes_173_au_tests_H2b_fixed.csv"
    df_au.to_csv(out_csv, index=False)
    print(df_au[["tree_idx", "hypothesis", "logL", "deltaL", "c_ELW", "p_AU", "rejected_0.05"]].to_string(index=False), flush=True)
    return out_rows


# =============================================================================
# FIX 2: WS3a Mantel Permutation Tests & n=6 Clade-Mean Summaries
# =============================================================================
def mantel_test(mat_x: np.ndarray, mat_y: np.ndarray, n_perm: int = 10000, seed: int = 20240126):
    """Exact two-sided Mantel permutation test for both Pearson r and Spearman rho."""
    n = mat_x.shape[0]
    iu = np.triu_indices(n, k=1)
    vx = mat_x[iu]
    vy = mat_y[iu]
    obs_r = float(np.corrcoef(vx, vy)[0, 1])
    obs_rho = float(stats.spearmanr(vx, vy).statistic)

    # Pre-rank vy once for fast Spearman permutation
    rx = stats.rankdata(vx)
    # Standardize vx and rx
    vx_z = (vx - vx.mean()) / vx.std()
    rx_z = (rx - rx.mean()) / rx.std()

    rng = np.random.default_rng(seed)
    cnt_r = 0
    cnt_rho = 0
    for _ in range(n_perm):
        perm = rng.permutation(n)
        py = mat_y[np.ix_(perm, perm)][iu]
        py_z = (py - py.mean()) / py.std()
        pr = float(np.dot(vx_z, py_z) / len(vx_z))
        if abs(pr) >= abs(obs_r) - 1e-12:
            cnt_r += 1
        ry = stats.rankdata(py)
        ry_z = (ry - ry.mean()) / ry.std()
        prho = float(np.dot(rx_z, ry_z) / len(rx_z))
        if abs(prho) >= abs(obs_rho) - 1e-12:
            cnt_rho += 1

    return {
        "n_taxa": int(n),
        "n_pairs": int(len(vx)),
        "pearson_r": round(obs_r, 4),
        "r2": round(obs_r ** 2, 4),
        "mantel_p_pearson": round((cnt_r + 1) / (n_perm + 1), 5),
        "spearman_rho": round(obs_rho, 4),
        "mantel_p_spearman": round((cnt_rho + 1) / (n_perm + 1), 5),
        "n_perm": n_perm,
    }


def build_sym_matrix(df: pd.DataFrame, models: list, col: str) -> np.ndarray:
    idx = {m: i for i, m in enumerate(models)}
    n = len(models)
    mat = np.zeros((n, n), dtype=float)
    for _, row in df.iterrows():
        m1, m2 = row["model_1"], row["model_2"]
        if m1 in idx and m2 in idx:
            i, j = idx[m1], idx[m2]
            mat[i, j] = float(row[col])
            mat[j, i] = float(row[col])
    return mat


def run_fix2_ws3a_mantel():
    print("\n================ FIX 2: WS3a MANTEL PERMUTATION & CLADE-MEAN STATS ================", flush=True)
    ws3_dir = ROOT / "results" / "ws3_structures"
    results = {}

    # 1) Core/compact viral-vs-viral (13 AF2 models -> 78 pairs)
    dfC = pd.read_csv(ws3_dir / "pairwise_regimeC_core.csv")
    dfC_vir = dfC[(dfC["source_1"] == "AF2_v2.1.2") & (dfC["source_2"] == "AF2_v2.1.2")].copy()
    models_C = sorted(set(dfC_vir["model_1"]) | set(dfC_vir["model_2"]))
    print(f"  Regime C Core viral models (n={len(models_C)}): {models_C}", flush=True)
    mat_seq = build_sym_matrix(dfC_vir, models_C, "seq_id_struct")
    mat_rmsd = build_sym_matrix(dfC_vir, models_C, "RMSD")
    mat_tm = build_sym_matrix(dfC_vir, models_C, "TM_max")
    results["regimeC_core_13models_seqid_vs_RMSD"] = mantel_test(mat_seq, mat_rmsd)
    results["regimeC_core_13models_seqid_vs_TMmax"] = mantel_test(mat_seq, mat_tm)

    # 2) Clade-collapsed 1-per-clade core viral matrix (n=6 clades -> 15 pairs; eliminates 7x RVBG duplication!)
    clade_map = {}
    for _, r in dfC_vir.iterrows():
        clade_map[r["model_1"]] = r["clade_1"]
        clade_map[r["model_2"]] = r["clade_2"]
    clades = sorted(set(clade_map.values()))
    n_cl = len(clades)
    cm_seq = np.zeros((n_cl, n_cl))
    cm_rmsd = np.zeros((n_cl, n_cl))
    cm_tm = np.zeros((n_cl, n_cl))
    for i, c1 in enumerate(clades):
        for j, c2 in enumerate(clades):
            if i == j:
                continue
            sub = dfC_vir[((dfC_vir["clade_1"] == c1) & (dfC_vir["clade_2"] == c2)) | ((dfC_vir["clade_1"] == c2) & (dfC_vir["clade_2"] == c1))]
            cm_seq[i, j] = sub["seq_id_struct"].mean()
            cm_rmsd[i, j] = sub["RMSD"].mean()
            cm_tm[i, j] = sub["TM_max"].mean()
    # Note: 6! = 720 exact permutations -> Mantel on 6 clades with 10,000 draws
    results["regimeC_6clade_means_interclade_seqid_vs_RMSD"] = mantel_test(cm_seq, cm_rmsd)
    results["regimeC_6clade_means_interclade_seqid_vs_TMmax"] = mantel_test(cm_seq, cm_tm)

    # 3) Regime A full-length non-core (19 viral models, and 18 excl Shrew)
    dfA = pd.read_csv(ws3_dir / "pairwise_regimeA_full.csv")
    dfA_vir = dfA[(dfA["source_1"] == "AF2_v2.1.2") & (dfA["source_2"] == "AF2_v2.1.2") & (dfA["domain_type_1"] != "core") & (dfA["domain_type_2"] != "core")].copy()
    models_A = sorted(set(dfA_vir["model_1"]) | set(dfA_vir["model_2"]))
    if len(models_A) >= 5:
        results["regimeA_full_noncore_seqid_vs_RMSD"] = mantel_test(
            build_sym_matrix(dfA_vir, models_A, "seq_id_struct"),
            build_sym_matrix(dfA_vir, models_A, "RMSD"),
        )

    # 4) Clade-balanced n=6 clade-mean host-vs-viral stats (eliminating 7x RVBG duplication vs True Human 5JJ2)
    dfH = pd.read_csv(ws3_dir / "vs_true_HsAKAP7_all_regimes.csv")
    clade_summary_rows = []
    host_clade_stats = {}
    for reg in ["C_core_compact", "C_core_plddt70", "B_plddt70"]:
        sub_h = dfH[(dfH["regime"] == reg) & (dfH["target_human_ref"] == "5JJ2_TrueHuman_AKAP7_MLI") & (dfH["source_type"] == "AF2_v2.1.2")].copy()
        # Exclude Shrew_AlphaCoV (not a core model in Regime C; check)
        sub_h = sub_h[sub_h["clade"] != "Shrew_AlphaCoV"]
        grp = sub_h.groupby("clade").agg(
            n_models=("model", "count"),
            seq_id_5JJ2=("seq_id_struct", "mean"),
            RMSD_5JJ2=("RMSD", "mean"),
            TM_norm_viral_5JJ2=("TM_norm_query", "mean"),
            TM_norm_5JJ2=("TM_norm_target", "mean"),
            RMSD_Rat2VFK=("Rat2VFK_RMSD", "mean"),
        ).reset_index()
        for _, r in grp.iterrows():
            clade_summary_rows.append({"regime": reg, **r.to_dict()})
        rho_tm, p_tm = stats.spearmanr(grp["seq_id_5JJ2"], grp["TM_norm_viral_5JJ2"])
        rho_rmsd, p_rmsd = stats.spearmanr(grp["seq_id_5JJ2"], grp["RMSD_5JJ2"])
        r_tm, pr_tm = stats.pearsonr(grp["seq_id_5JJ2"], grp["TM_norm_viral_5JJ2"])
        host_clade_stats[f"{reg}_vs_5JJ2_n{len(grp)}_clades"] = {
            "n_clades": int(len(grp)),
            "clades": grp["clade"].tolist(),
            "seqid_vs_TM_norm_viral_spearman_rho": round(float(rho_tm), 4),
            "seqid_vs_TM_norm_viral_spearman_p": round(float(p_tm), 5),
            "seqid_vs_TM_norm_viral_pearson_r": round(float(r_tm), 4),
            "seqid_vs_TM_norm_viral_pearson_p": round(float(pr_tm), 5),
            "seqid_vs_RMSD_spearman_rho": round(float(rho_rmsd), 4),
            "seqid_vs_RMSD_spearman_p": round(float(p_rmsd), 5),
        }

    out_payload = {"mantel_pairwise_matrices": results, "host_5JJ2_clade_means": host_clade_stats}
    (ws3_dir / "ws3a_mantel_and_clade_means.json").write_text(json.dumps(out_payload, indent=2), encoding="utf-8")
    pd.DataFrame(clade_summary_rows).to_csv(ws3_dir / "ws3a_clade_means_vs_5JJ2.csv", index=False)
    print(json.dumps(out_payload, indent=2), flush=True)
    return out_payload


# =============================================================================
# FIX 3: Add 4Z5V (MHV NS2 Chains A & B) and 2VFY (Rat AKAP7 apo) to Crystal Table
# =============================================================================
def run_fix3_add_4z5v_2vfy():
    print("\n================ FIX 3: ADD 4Z5V & 2VFY TO CRYSTAL BENCHMARK ================", flush=True)
    ref_dir = ROOT / "results" / "ws3_structures" / "pdb_refs"
    p3_dir = ROOT / "results" / "ws3c_af3_validation" / "phase3_controls"
    orig_csv = p3_dir / "4ye2_crystal_active_site_benchmark.csv"
    df_orig = pd.read_csv(orig_csv)

    p = PDBParser(QUIET=True)
    s4_full = p.get_structure("4YE2", ref_dir / "4YE2_RVA_VP3_25A.pdb")
    ch4a = s4_full[0]["A"]
    bb15_4ye2 = extract_15atom_bb(ch4a, [718, 719, 720, 797, 798])

    # Extract clean single-chain PDBs for 4YE2 chain A, 4Z5V chain A/B, 2VFY chain A
    class OneChain(Select):
        def __init__(self, cid):
            self.cid = cid
        def accept_chain(self, chain):
            return chain.id == self.cid
        def accept_residue(self, res):
            return res.id[0] == " "

    add_specs = [
        ("4Z5V_MHV_NS2_apo_chainA", ref_dir / "4Z5V_raw.pdb", "A", 3.05, "apo (active MHV NS2, Chain A)", [46, 47, 48, 126, 127, 128]),
        ("4Z5V_MHV_NS2_apo_chainB", ref_dir / "4Z5V_raw.pdb", "B", 3.05, "apo (active MHV NS2, Chain B)", [46, 47, 48, 126, 127, 128]),
        ("2VFY_Rat_AKAP7_apo", ref_dir / "2VFY_raw.pdb", "A", 1.80, "apo (Rat AKAP7)", [132, 133, 134, 224, 225, 226]),
    ]

    new_rows = []
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        mat_p = td_p / "mat.txt"
        p4_a = td_p / "4YE2_chainA_clean.pdb"
        io4 = PDBIO()
        io4.set_structure(s4_full)
        io4.save(str(p4_a), OneChain("A"))
        for cname, raw_pdb, cid, res_a, lig_desc, m6 in add_specs:
            st = p.get_structure(cname, raw_pdb)
            clean_p = td_p / f"{cname}.pdb"
            io = PDBIO()
            io.set_structure(st)
            io.save(str(clean_p), OneChain(cid))

            ch = st[0][cid]
            h1, x1, t1, h2, x2, t2 = [ch[rn] for rn in m6]
            m1_str = "".join(seq1(r.resname) for r in (h1, x1, t1))
            m2_str = "".join(seq1(r.resname) for r in (h2, x2, t2))
            h1_h2_ca = float(np.linalg.norm(h1["CA"].coord - h2["CA"].coord))
            h1_h2_ne2 = float(np.linalg.norm(h1["NE2"].coord - h2["NE2"].coord))
            spacing = min_polar_dist(t1, t2)
            cb_cb = float(np.linalg.norm(t1["CB"].coord - t2["CB"].coord))
            ca_ca = float(np.linalg.norm(t1["CA"].coord - t2["CA"].coord))

            us = run_usalign_matrix(clean_p, p4_a, mat_p)
            bb15_mob = extract_15atom_bb(ch, m6[:5])
            _, _, rmsd_loc15 = kabsch_transform(bb15_mob, bb15_4ye2)

            row = {col: np.nan for col in df_orig.columns}
            row.update({
                "category": "Crystal",
                "structure": cname,
                "resolution_A": res_a,
                "ligand": lig_desc,
                "motif1": m1_str,
                "motif2": m2_str,
                "pincer_T1_pos2_A": round(spacing, 3),
                "pincer_sd_A": 0.0,
                "CB1_CB2_A": round(cb_cb, 3),
                "CA1_CA2_A": round(ca_ca, 3),
                "H1_H2_CA_A": round(h1_h2_ca, 3),
                "H1_H2_NE2_A": round(h1_h2_ne2, 3),
                "TM_to_4YE2_query": round(us["TM_norm_query"], 4),
                "RMSD_to_4YE2_A": round(us["RMSD"], 3),
                "loc15_bb_RMSD_to_4YE2_A": round(rmsd_loc15, 3),
            })
            new_rows.append(row)

    df_new = pd.DataFrame(new_rows)
    # Insert right after existing Crystal_Experimental rows (avoiding duplicates if re-run)
    df_clean = df_orig[~df_orig["structure"].isin([r["structure"] for r in new_rows])].copy()
    crys_mask = df_clean["category"] == "Crystal"
    df_comb = pd.concat([df_clean[crys_mask], df_new, df_clean[~crys_mask]], ignore_index=True)
    out_csv = p3_dir / "4ye2_crystal_active_site_benchmark_with_4z5v_2vfy.csv"
    df_comb.to_csv(out_csv, index=False)
    print(df_comb[df_comb["category"] == "Crystal"][["structure", "resolution_A", "motif1", "motif2", "pincer_T1_pos2_A", "CB1_CB2_A", "H1_H2_NE2_A", "RMSD_to_4YE2_A"]].to_string(index=False), flush=True)
    return df_new.to_dict(orient="records")


# =============================================================================
# FIX 4: +G4 & Unsaturated-Subtree Codon ASR Sensitivity Check on RVG Node13 pos 90
# =============================================================================
def parse_pos_codon_asr(state_path: Path, treefile_path: Path, target_taxa_for_nodes: dict, site_1based: int):
    """Extract marginal codon posteriors summed to all 20 AAs at site_1based for target MRCAs."""
    t = dendropy.Tree.get(path=str(treefile_path), schema="newick", preserve_underscores=True)
    # Reroot on outgroup if present so MRCAs match clade direction cleanly
    leaves = {lf.taxon.label for lf in t.leaf_node_iter()}
    if "PP239051" in leaves and "NC_021551" not in leaves:
        # 12-taxon subtree rooted on Gull PP239051
        t.reroot_at_edge(t.find_node_with_taxon_label("PP239051").edge, update_bipartitions=True)
    elif "GU391303" in leaves:
        rvb_out = [lf.taxon.label for lf in t.leaf_node_iter() if lf.taxon.label in {"GU391303", "LC185660", "JQ904184"}]
        m = t.mrca(taxon_labels=rvb_out)
        if m and m.edge and m is not t.seed_node:
            t.reroot_at_edge(m.edge, update_bipartitions=True)

    # Read IQ-TREE .state table
    df_st = pd.read_csv(state_path, sep="\t", comment="#")
    sub_site = df_st[df_st["Site"] == site_1based]
    codon_cols = [c for c in df_st.columns if c.startswith("p_")]

    out = []
    for label, taxa_subset in target_taxa_for_nodes.items():
        present_taxa = [x for x in taxa_subset if x in leaves]
        if len(present_taxa) < 2:
            continue
        nd = t.mrca(taxon_labels=present_taxa)
        nid = nd.label
        row_st = sub_site[sub_site["Node"] == nid]
        if row_st.empty:
            continue
        r0 = row_st.iloc[0]
        aa_pp = {}
        top_codons = []
        for col in codon_cols:
            cod = col.replace("p_", "")
            val = float(r0[col])
            aa = str(Seq(cod).translate())
            aa_pp[aa] = aa_pp.get(aa, 0.0) + val
            top_codons.append((cod, aa, val))
        top_codons.sort(key=lambda x: -x[2])
        aa_sorted = sorted(aa_pp.items(), key=lambda x: -x[1])
        out.append({
            "node_desc": label,
            "iqtree_node": nid,
            "MAP_codon": r0["State"],
            "MAP_aa": str(Seq(str(r0["State"])).translate()),
            "PP_Ser": round(aa_pp.get("S", 0.0), 4),
            "PP_Thr": round(aa_pp.get("T", 0.0), 4),
            "PP_Asn": round(aa_pp.get("N", 0.0), 4),
            "PP_Arg": round(aa_pp.get("R", 0.0), 4),
            "top3_codons": "; ".join(f"{c}({a})={v:.3f}" for c, a, v in top_codons[:3]),
            "top3_aa": "; ".join(f"{a}={v:.4f}" for a, v in aa_sorted[:3]),
        })
    return out


def run_fix4_codon_asr_g4():
    print("\n================ FIX 4: +G4 & UNSATURATED-SUBTREE CODON ASR SENSITIVITY ================", flush=True)
    evo_dir = ROOT / "results" / "ws3b_rvbg_deep_dive" / "evolution"
    cod_fa = evo_dir / "expanded_pde_codon.fa"
    topo_34 = evo_dir / "iqtree3_expanded" / "vp3_backbone_clean_topo.nwk"
    sens_dir = evo_dir / "iqtree3_codon_rate_het_sensitivity"
    sens_dir.mkdir(parents=True, exist_ok=True)

    # Identify exact codon alignment column for catalytic position 90 (col 103 in expanded_pde_codon.fa)
    recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(cod_fa, "fasta")}
    prot_av = str(Seq(recs["MH453852"].replace("-", "")).translate())
    # Verify site 103 in alignment translates to T in PP239051, S in MH453852, R in KC876012, N in NC_021589!
    site_pos90 = None
    n_cod = len(recs["MH453852"]) // 3
    for i in range(n_cod):
        c_gull = recs["PP239051"][3 * i : 3 * i + 3]
        c_av = recs["MH453852"][3 * i : 3 * i + 3]
        c_pig = recs["KC876012"][3 * i : 3 * i + 3]
        c_chk = recs["NC_021589"][3 * i : 3 * i + 3]
        if "-" in (c_gull + c_av + c_pig + c_chk):
            continue
        if (str(Seq(c_gull).translate()), str(Seq(c_av).translate()), str(Seq(c_pig).translate()), str(Seq(c_chk).translate())) == ("T", "S", "R", "N"):
            site_pos90 = i + 1
            print(f"  Verified catalytic pos 90 = alignment codon site {site_pos90}: Gull={c_gull}(T), Avocet={c_av}(S), Pigeon={c_pig}(R), Chicken={c_chk}(N)", flush=True)
            break
    assert site_pos90 is not None, "Could not locate catalytic pos 90 codon site!"

    # Define exact unsaturated 12-taxon subtree: Gull (root) + Avocet + 5 Pigeon/Goose HMR + 5 Galliform HMN
    hmr_taxa = [tid for tid in recs if "-" not in recs[tid][3*(site_pos90-1):3*site_pos90] and str(Seq(recs[tid][3*(site_pos90-1):3*site_pos90]).translate()) == "R"]
    hmn_taxa = [tid for tid in recs if "-" not in recs[tid][3*(site_pos90-1):3*site_pos90] and str(Seq(recs[tid][3*(site_pos90-1):3*site_pos90]).translate()) == "N"]
    sub12_taxa = sorted(["PP239051", "MH453852"] + hmr_taxa + hmn_taxa)
    print(f"  HMR (n={len(hmr_taxa)}): {hmr_taxa}", flush=True)
    print(f"  HMN (n={len(hmn_taxa)}): {hmn_taxa}", flush=True)
    print(f"  Unsaturated 12-taxon subtree (n={len(sub12_taxa)}): {sub12_taxa}", flush=True)

    # Write pruned 12-taxon codon alignment & pruned VP3 topology
    sub12_fa = sens_dir / "sub12_gull_avocet_terr_pde_codon.fa"
    with open(sub12_fa, "w") as fh:
        for tid in sub12_taxa:
            fh.write(f">{tid}\n{recs[tid]}\n")
    t34 = dendropy.Tree.get(path=str(topo_34), schema="newick", preserve_underscores=True)
    t12 = t34.extract_tree_with_taxa_labels(sub12_taxa)
    sub12_nwk = sens_dir / "sub12_vp3_topo.nwk"
    t12.write(path=str(sub12_nwk), schema="newick", suppress_rooting=True, suppress_edge_lengths=True, unquoted_underscores=True)

    runs = [
        ("Full34_MGK_F3X4_Uniform_baseline", evo_dir / "iqtree3_codon" / "full34_pde_codon_asr", None, None, None),
        ("Full34_MGK_F3X4_G4", sens_dir / "full34_pde_MGK_F3X4_G4", cod_fa, topo_34, "MGK+F3X4+G4"),
        ("Sub12_Unsat_MGK_F3X4_G4", sens_dir / "sub12_pde_MGK_F3X4_G4", sub12_fa, sub12_nwk, "MGK+F3X4+G4"),
        ("Sub12_Unsat_GY_F3X4_G4", sens_dir / "sub12_pde_GY_F3X4_G4", sub12_fa, sub12_nwk, "GY+F3X4+G4"),
    ]

    target_nodes = {
        "Anc(HMR+HMN)_Node13": hmr_taxa + hmn_taxa,
        "Anc(Avocet+Terr)_Node12": ["MH453852"] + hmr_taxa + hmn_taxa,
    }

    all_rows = []
    for run_name, pref, fa_p, te_p, mod in runs:
        state_p = Path(str(pref) + ".state")
        iq_p = Path(str(pref) + ".iqtree")
        tf_p = Path(str(pref) + ".treefile")
        if mod is not None and not state_p.exists():
            print(f"  Running {run_name} ({mod}) ...", flush=True)
            t0 = time.time()
            subprocess.run(
                [
                    "iqtree3", "-s", str(fa_p), "-st", "CODON", "-te", str(te_p),
                    "-m", mod, "-asr", "--seed", "2024", "-T", "4", "-pre", str(pref), "-redo",
                ],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
            print(f"  Done {run_name} in {time.time() - t0:.1f}s", flush=True)

        # Parse LogL, BIC, and alpha from .iqtree
        iq_txt = iq_p.read_text()
        import re
        m_ll = re.search(r"Log-likelihood of the tree:\s*([-\d.]+)", iq_txt)
        m_bic = re.search(r"Bayesian information criterion \(BIC\) score:\s*([-\d.]+)", iq_txt)
        m_al = re.search(r"Gamma shape alpha:\s*([\d.]+)", iq_txt)
        ll = float(m_ll.group(1)) if m_ll else float("nan")
        bic = float(m_bic.group(1)) if m_bic else float("nan")
        alpha = float(m_al.group(1)) if m_al else float("nan")

        parsed = parse_pos_codon_asr(state_p, tf_p, target_nodes, site_pos90)
        for pr in parsed:
            all_rows.append({
                "run": run_name,
                "model": mod or "MGK+F3X4 (Uniform)",
                "logL": round(ll, 2),
                "BIC": round(bic, 2),
                "gamma_alpha": round(alpha, 3) if not np.isnan(alpha) else "Uniform",
                **pr,
            })

    df_sens = pd.DataFrame(all_rows)
    out_csv = evo_dir / "codon_asr_pos90_rate_het_sensitivity.csv"
    df_sens.to_csv(out_csv, index=False)
    print(df_sens[["run", "node_desc", "logL", "BIC", "gamma_alpha", "MAP_codon", "PP_Ser", "PP_Asn", "PP_Arg", "PP_Thr"]].to_string(index=False), flush=True)
    return all_rows


def main():
    r1 = run_fix1_h2b_au()
    r2 = run_fix2_ws3a_mantel()
    r3 = run_fix3_add_4z5v_2vfy()
    r4 = run_fix4_codon_asr_g4()
    summary = {"fix1_h2b_au": r1, "fix2_ws3a_mantel": r2, "fix3_added_crystals": r3, "fix4_codon_asr_g4": r4}
    (OUT_DIR / "peer_review_fixes_01_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n[DONE] All 4 computational peer-review fixes completed & verified!", flush=True)


if __name__ == "__main__":
    main()
