#!/usr/bin/env python3
"""
Workstream 3 - Step 2: Multi-Regime US-align Structural Matrices,
Experimental Crystal Benchmarking, and Statistical Re-evaluation.

Regimes:
  A: Full-length AF2 models (all 23) + 5 crystal references (28x28)
  B: pLDDT >= 70 masked AF2 models (all 23) + 5 crystal references (28x28)
  C: Core / compact domain models (4 *_Core + 9 compact + 5 crystal = 18x18)
  C_plddt70: pLDDT >= 70 masked Core / compact domain models (18x18)

Cross-validates vs_2VFK against tmtools.tm_align and strictly complies with
AM-05 (Rodent_AlphaCoV vs Shrew_AlphaCoV) and AM-07 (both TM normalizations,
RMSD, L_ali, seq_id_struct).
"""

import concurrent.futures
import itertools
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.SeqUtils import seq1
from scipy import stats
from tmtools import tm_align

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = REPO_ROOT / "results" / "ws3_structures"
INV_CSV = OUT_DIR / "model_inventory.csv"
CLAUDE_VS_AKAP = REPO_ROOT / "claude_reanalysis" / "PNAS_2024_reanalysis" / "rerun" / "struct" / "model_vs_HsAKAP7.csv"

RE_LEN1 = re.compile(r"Length of Structure_1:\s+(\d+)\s+residues")
RE_LEN2 = re.compile(r"Length of Structure_2:\s+(\d+)\s+residues")
RE_STATS = re.compile(
    r"Aligned length=\s*(\d+),\s*RMSD=\s*([0-9.]+),\s*Seq_ID=n_identical/n_aligned=\s*([0-9.]+)"
)
RE_TM = re.compile(
    r"TM-score=\s*([0-9.]+)\s*\(normalized by length of Structure_([12]):\s*L=(\d+)"
)


def run_usalign_pair(args):
    """Run USalign on a pair of PDBs and parse all alignment metrics."""
    m1, p1, m2, p2 = args
    cmd = ["USalign", "-mol", "prot", str(p1), str(p2)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out = res.stdout

    len1_m = RE_LEN1.search(out)
    len2_m = RE_LEN2.search(out)
    st_m = RE_STATS.search(out)
    tm_ms = RE_TM.findall(out)

    if not (len1_m and len2_m and st_m and len(tm_ms) == 2):
        raise RuntimeError(f"Failed to parse USalign output for {m1} vs {m2}:\n{out}")

    len1 = int(len1_m.group(1))
    len2 = int(len2_m.group(1))
    l_ali = int(st_m.group(1))
    rmsd = float(st_m.group(2))
    seq_id = float(st_m.group(3))

    tm_map = {int(idx): float(val) for val, idx, _ in tm_ms}
    tm1 = tm_map[1]
    tm2 = tm_map[2]

    return {
        "model_1": m1,
        "model_2": m2,
        "len_1": len1,
        "len_2": len2,
        "L_ali": l_ali,
        "RMSD": rmsd,
        "seq_id_struct": round(seq_id, 4),
        "TM_norm_1": round(tm1, 5),
        "TM_norm_2": round(tm2, 5),
        "TM_max": round(max(tm1, tm2), 5),
        "TM_min": round(min(tm1, tm2), 5),
        "TM_mean": round(0.5 * (tm1 + tm2), 5),
        "cov_1": round(l_ali / len1, 4) if len1 else np.nan,
        "cov_2": round(l_ali / len2, 4) if len2 else np.nan,
    }


def extract_ca_coords_and_seq(pdb_path: Path):
    """Extract CA coordinates and 1-letter sequence from single-chain PDB for tmtools cross-check."""
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("s", str(pdb_path))
    model = next(struct.get_models())
    chain = next(model.get_chains())
    coords = []
    seq = []
    for res in chain:
        if res.id[0] == " " and "CA" in res:
            coords.append(res["CA"].get_coord())
            seq.append(seq1(res.get_resname()))
    return np.asarray(coords, dtype=np.float64), "".join(seq)


def run_tmtools_crosscheck(inv_df: pd.DataFrame, path_col: str, ref_model: str = "2VFK_HsAKAP7_AMP"):
    """Independent tmtools verification against 2VFK to confirm zero USalign parsing bugs."""
    ref_row = inv_df[inv_df["model"] == ref_model].iloc[0]
    ref_coords, ref_seq = extract_ca_coords_and_seq(REPO_ROOT / ref_row[path_col])
    rows = []
    for _, row in inv_df.iterrows():
        if row["model"] == ref_model:
            continue
        q_coords, q_seq = extract_ca_coords_and_seq(REPO_ROOT / row[path_col])
        r = tm_align(q_coords, ref_coords, q_seq, ref_seq)
        rows.append({
            "model": row["model"],
            "tmtools_TM_norm_query": round(float(r.tm_norm_chain1), 5),
            "tmtools_TM_norm_target": round(float(r.tm_norm_chain2), 5),
            "tmtools_RMSD": round(float(r.rmsd), 3),
        })
    return pd.DataFrame(rows)


def compute_all_vs_all(inv_df: pd.DataFrame, models: list[str], path_col: str, regime_name: str):
    """Compute all unique unordered pairwise US-align alignments for a model list."""
    meta = inv_df.set_index("model").to_dict(orient="index")
    pairs = []
    for m1, m2 in itertools.combinations(models, 2):
        p1 = REPO_ROOT / meta[m1][path_col]
        p2 = REPO_ROOT / meta[m2][path_col]
        pairs.append((m1, p1, m2, p2))

    print(f"[{regime_name}] Running US-align on {len(pairs)} pairs ({len(models)} models)...")
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        results = list(ex.map(run_usalign_pair, pairs))

    df = pd.DataFrame(results)
    df.insert(0, "regime", regime_name)
    df["clade_1"] = df["model_1"].map(lambda m: meta[m]["clade"])
    df["clade_2"] = df["model_2"].map(lambda m: meta[m]["clade"])
    df["domain_type_1"] = df["model_1"].map(lambda m: meta[m]["domain_type"])
    df["domain_type_2"] = df["model_2"].map(lambda m: meta[m]["domain_type"])
    df["source_1"] = df["model_1"].map(lambda m: meta[m]["source_type"])
    df["source_2"] = df["model_2"].map(lambda m: meta[m]["source_type"])
    return df


def extract_vs_target(pair_df: pd.DataFrame, target_model: str, inv_df: pd.DataFrame):
    """Extract directed rows where query = every other model and target = target_model."""
    meta = inv_df.set_index("model").to_dict(orient="index")
    out = []
    for _, r in pair_df.iterrows():
        if r["model_1"] == target_model:
            q = r["model_2"]
            out.append({
                "regime": r["regime"],
                "model": q,
                "clade": meta[q]["clade"],
                "domain_type": meta[q]["domain_type"],
                "source_type": meta[q]["source_type"],
                "mean_plddt": meta[q]["mean_plddt"],
                "pct_ge70": meta[q]["pct_ge70"],
                "len_query": r["len_2"],
                "len_target": r["len_1"],
                "L_ali": r["L_ali"],
                "RMSD": r["RMSD"],
                "seq_id_struct": r["seq_id_struct"],
                "TM_norm_query": r["TM_norm_2"],
                "TM_norm_target": r["TM_norm_1"],
                "TM_max": r["TM_max"],
                "TM_min": r["TM_min"],
                "cov_query": r["cov_2"],
                "cov_target": r["cov_1"],
            })
        elif r["model_2"] == target_model:
            q = r["model_1"]
            out.append({
                "regime": r["regime"],
                "model": q,
                "clade": meta[q]["clade"],
                "domain_type": meta[q]["domain_type"],
                "source_type": meta[q]["source_type"],
                "mean_plddt": meta[q]["mean_plddt"],
                "pct_ge70": meta[q]["pct_ge70"],
                "len_query": r["len_1"],
                "len_target": r["len_2"],
                "L_ali": r["L_ali"],
                "RMSD": r["RMSD"],
                "seq_id_struct": r["seq_id_struct"],
                "TM_norm_query": r["TM_norm_1"],
                "TM_norm_target": r["TM_norm_2"],
                "TM_max": r["TM_max"],
                "TM_min": r["TM_min"],
                "cov_query": r["cov_1"],
                "cov_target": r["cov_2"],
            })
    return pd.DataFrame(out).sort_values(["clade", "domain_type", "model"]).reset_index(drop=True)


def get_pair_row(pair_df: pd.DataFrame, m_a: str, m_b: str):
    """Fetch a single unordered pair (m_a, m_b) oriented as (m_a=1, m_b=2)."""
    sub = pair_df[((pair_df["model_1"] == m_a) & (pair_df["model_2"] == m_b)) |
                  ((pair_df["model_1"] == m_b) & (pair_df["model_2"] == m_a))]
    if sub.empty:
        return None
    r = sub.iloc[0]
    if r["model_1"] == m_a:
        return {
            "model_A": m_a, "model_B": m_b,
            "len_A": int(r["len_1"]), "len_B": int(r["len_2"]),
            "L_ali": int(r["L_ali"]), "RMSD": float(r["RMSD"]),
            "seq_id_struct": float(r["seq_id_struct"]),
            "TM_norm_A": float(r["TM_norm_1"]), "TM_norm_B": float(r["TM_norm_2"]),
            "TM_max": float(r["TM_max"]), "TM_min": float(r["TM_min"]),
        }
    return {
        "model_A": m_a, "model_B": m_b,
        "len_A": int(r["len_2"]), "len_B": int(r["len_1"]),
        "L_ali": int(r["L_ali"]), "RMSD": float(r["RMSD"]),
        "seq_id_struct": float(r["seq_id_struct"]),
        "TM_norm_A": float(r["TM_norm_2"]), "TM_norm_B": float(r["TM_norm_1"]),
        "TM_max": float(r["TM_max"]), "TM_min": float(r["TM_min"]),
    }


def corr_summary(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    n = len(x)
    if n < 3 or np.std(x) == 0 or np.std(y) == 0:
        return {"n": int(n), "spearman_rho": None, "spearman_p": None, "pearson_r": None, "pearson_p": None, "slope": None, "r2": None}
    sr = stats.spearmanr(x, y)
    pr = stats.pearsonr(x, y)
    lr = stats.linregress(x, y)
    return {
        "n": int(n),
        "spearman_rho": round(float(sr.statistic), 4),
        "spearman_p": float(f"{sr.pvalue:.3e}"),
        "pearson_r": round(float(pr.statistic), 4),
        "pearson_p": float(f"{pr.pvalue:.3e}"),
        "slope": round(float(lr.slope), 4),
        "r2": round(float(lr.rvalue ** 2), 4),
    }


def main():
    inv_df = pd.read_csv(INV_CSV)
    all_models = inv_df["model"].tolist()
    core_compact_models = inv_df[inv_df["domain_type"].isin(["core", "compact", "crystal"])]["model"].tolist()

    # 1. Run all regimes
    df_A = compute_all_vs_all(inv_df, all_models, "pdb_path", "A_full")
    df_B = compute_all_vs_all(inv_df, all_models, "masked_pdb_path", "B_plddt70")
    df_C = compute_all_vs_all(inv_df, core_compact_models, "pdb_path", "C_core_compact")
    df_C70 = compute_all_vs_all(inv_df, core_compact_models, "masked_pdb_path", "C_core_plddt70")

    df_A.to_csv(OUT_DIR / "pairwise_regimeA_full.csv", index=False)
    df_B.to_csv(OUT_DIR / "pairwise_regimeB_plddt70.csv", index=False)
    df_C.to_csv(OUT_DIR / "pairwise_regimeC_core.csv", index=False)
    df_C70.to_csv(OUT_DIR / "pairwise_regimeC_core_plddt70.csv", index=False)

    # 2. Extract vs 2VFK (HsAKAP7 + AMP) across all regimes & cross-check with tmtools
    vsA = extract_vs_target(df_A, "2VFK_HsAKAP7_AMP", inv_df)
    vsB = extract_vs_target(df_B, "2VFK_HsAKAP7_AMP", inv_df)
    vsC = extract_vs_target(df_C, "2VFK_HsAKAP7_AMP", inv_df)
    vsC70 = extract_vs_target(df_C70, "2VFK_HsAKAP7_AMP", inv_df)

    # Independent tmtools cross-check on Regime A and B
    tmA = run_tmtools_crosscheck(inv_df, "pdb_path")
    tmB = run_tmtools_crosscheck(inv_df, "masked_pdb_path")
    vsA = vsA.merge(tmA, on="model", how="left")
    vsB = vsB.merge(tmB, on="model", how="left")
    vsC = vsC.merge(tmA, on="model", how="left")
    vsC70 = vsC70.merge(tmB, on="model", how="left")

    # Max discrepancy check between US-align and tmtools
    max_diff_A = float(np.nanmax(np.abs(vsA["TM_norm_target"] - vsA["tmtools_TM_norm_target"])))
    max_diff_B = float(np.nanmax(np.abs(vsB["TM_norm_target"] - vsB["tmtools_TM_norm_target"])))
    print(f"\n[QC] US-align vs tmtools max |dTM_norm_target|: Regime A={max_diff_A:.5f}, Regime B={max_diff_B:.5f}")

    # Merge Claude's prior values for direct audit comparison
    if CLAUDE_VS_AKAP.exists():
        cdf = pd.read_csv(CLAUDE_VS_AKAP).rename(columns={
            "TMscore_to_AKAP7": "claude_TM_norm_AKAP7",
            "RMSD_to_AKAP7": "claude_RMSD",
            "lineage": "claude_lineage",
        })
        vsA = vsA.merge(cdf, on="model", how="left")
        vsB = vsB.merge(cdf, on="model", how="left")
        vsC = vsC.merge(cdf, on="model", how="left")
        vsC70 = vsC70.merge(cdf, on="model", how="left")

    vs_all = pd.concat([vsA, vsB, vsC, vsC70], ignore_index=True)
    vs_all.to_csv(OUT_DIR / "vs_2VFK_all_regimes.csv", index=False)

    # 3. Experimental Crystal Benchmarking table
    bench_pairs = [
        # Embeco AF2 vs MHV NS2 crystal (4Z5V)
        ("AncMHV", "4Z5V_MHV_NS2", "Embeco AF2 vs MHV NS2 crystal"),
        ("AncEmbeco", "4Z5V_MHV_NS2", "Embeco AF2 vs MHV NS2 crystal"),
        ("AncEmbeco_Core", "4Z5V_MHV_NS2", "Embeco Core AF2 vs MHV NS2 crystal"),
        ("AncGrimso", "4Z5V_MHV_NS2", "Embeco AF2 vs MHV NS2 crystal"),
        ("AncHKU24", "4Z5V_MHV_NS2", "Embeco AF2 vs MHV NS2 crystal"),
        ("AncAlphaCoV_Core", "4Z5V_MHV_NS2", "Rodent alpha-CoV Core AF2 vs MHV NS2 crystal"),
        ("AncAlphaCoV", "4Z5V_MHV_NS2", "Rodent alpha-CoV full AF2 vs MHV NS2 crystal"),
        ("ShrewOrf4", "4Z5V_MHV_NS2", "Shrew alpha-CoV ORF4 AF2 vs MHV NS2 crystal"),
        ("AncMERS_Core", "4Z5V_MHV_NS2", "Merbeco Core AF2 vs MHV NS2 crystal"),
        ("2VFK_HsAKAP7_AMP", "4Z5V_MHV_NS2", "Crystal HsAKAP7 vs MHV NS2 crystal"),
        # RVA AF2 vs RVA VP3 crystals (4RPT, 5AF2)
        ("AncRVA", "4RPT_RVA_VP3", "RVA AF2 vs RVA VP3 crystal (4RPT, 1.35A)"),
        ("AncRVA", "5AF2_RVA_VP3", "RVA AF2 vs RVA VP3 crystal (5AF2, 1.39A)"),
        ("4RPT_RVA_VP3", "5AF2_RVA_VP3", "Crystal-vs-crystal RVA VP3 (4RPT vs 5AF2)"),
        ("AncRVBG", "4RPT_RVA_VP3", "RVBG AF2 vs RVA VP3 crystal (4RPT)"),
        ("RVBactive_GU_391303", "4RPT_RVA_VP3", "RVBactive AF2 vs RVA VP3 crystal (4RPT)"),
        ("RVGinactive_NC_021589", "4RPT_RVA_VP3", "RVGinactive AF2 vs RVA VP3 crystal (4RPT)"),
        ("2VFK_HsAKAP7_AMP", "4RPT_RVA_VP3", "Crystal HsAKAP7 vs RVA VP3 crystal (4RPT)"),
        ("2VFK_HsAKAP7_AMP", "5AF2_RVA_VP3", "Crystal HsAKAP7 vs RVA VP3 crystal (5AF2)"),
        # Host AKAP7 crystal control
        ("2VFK_HsAKAP7_AMP", "2VFY_HsAKAP7_apo", "Crystal-vs-crystal HsAKAP7 (AMP vs apo)"),
        # Viral crystals vs each other
        ("4Z5V_MHV_NS2", "4RPT_RVA_VP3", "Crystal MHV NS2 vs Crystal RVA VP3"),
    ]
    bench_rows = []
    for mA, mB, cat in bench_pairs:
        for reg_name, rdf in [("A_full", df_A), ("B_plddt70", df_B)]:
            row = get_pair_row(rdf, mA, mB)
            if row:
                row["regime"] = reg_name
                row["benchmark_category"] = cat
                bench_rows.append(row)
    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(OUT_DIR / "experimental_crystal_benchmark.csv", index=False)

    # 4. Intra-clade & key published-figure pair comparisons across regimes
    key_fig_pairs = [
        # Published Fig. 5 (Embeco <-> Rodent AlphaCoV HGT vs ShrewOrf4 & Merbeco)
        ("AncEmbeco_Core", "AncAlphaCoV_Core", "Fig5_HGT_Core", "PNAS Fig5B: FATCAT 1.59A (43.5% id)"),
        ("AncEmbeco", "AncAlphaCoV", "Fig5_HGT_Full", "Full-length Embeco vs Rodent AlphaCoV"),
        ("AncEmbeco_Core", "AncMERS_Core", "Fig5_Control_Core", "PNAS Fig5F: FATCAT 2.95A (14.3% id)"),
        ("AncEmbeco_Core", "AncHKU4_Core", "Fig5_Control_Core", "Embeco Core vs Merbeco HKU4 Core"),
        ("AncEmbeco", "ShrewOrf4", "Fig5_Shrew_Control", "Embeco vs Shrew alpha-CoV ORF4 (distinct!)"),
        ("AncAlphaCoV", "ShrewOrf4", "Fig5_Shrew_Control", "Rodent alpha-CoV vs Shrew alpha-CoV ORF4"),
        # Published Fig. 6 (Embeco vs Merbeco intra-clade divergence!)
        ("AncEmbeco", "AncGrimso", "Fig6_Intra_Embeco", "PNAS Fig6B: FATCAT 1.52A (69.3% id)"),
        ("AncGrimso", "AncMHV", "Fig6_Intra_Embeco", "PNAS Fig6C: FATCAT 1.83A (61.3% id)"),
        ("AncEmbeco", "AncMHV", "Fig6_Intra_Embeco", "Intra-Embeco AncEmbeco vs AncMHV"),
        ("AncEmbeco", "AncHKU24", "Fig6_Intra_Embeco", "Intra-Embeco AncEmbeco vs AncHKU24"),
        ("AncMerbeco", "AncHKU25", "Fig6_Intra_Merbeco", "PNAS Fig6E: FATCAT 2.71A 2 twists (69.4% id)"),
        ("AncMERS", "AncHKU4", "Fig6_Intra_Merbeco", "PNAS Fig6F: FATCAT 3.02A 2 twists (26.6% id)"),
        ("AncMERS_Core", "AncHKU4_Core", "Fig6_Intra_Merbeco_Core", "Core domain: AncMERS_Core vs AncHKU4_Core"),
        ("AncMerbeco", "AncMERS", "Fig6_Intra_Merbeco", "Intra-Merbeco AncMerbeco vs AncMERS"),
        ("AncMerbeco", "AncHKU4", "Fig6_Intra_Merbeco", "Intra-Merbeco AncMerbeco vs AncHKU4"),
        ("AncHKU25", "AncMERS", "Fig6_Intra_Merbeco", "Intra-Merbeco AncHKU25 vs AncMERS"),
        ("AncHKU25", "AncHKU4", "Fig6_Intra_Merbeco", "Intra-Merbeco AncHKU25 vs AncHKU4"),
        # Published Fig. 7 & 8 (Rotavirus comparisons)
        ("AncRVA", "AncRVBG", "Fig7_Rota_Inter", "PNAS Fig7E: FATCAT 3.12A (20.5% id)"),
        ("AncRVB", "AncRVG_waterbird", "Fig7_Rota_Intra", "PNAS Fig7F: FATCAT 0.81A (47% id)"),
        ("AncRVBG", "RVBactive_GU_391303", "Fig8_RVBG", "PNAS Fig8B: FATCAT 0.65A"),
        ("AncRVBG", "RVGinactive_NC_021589", "Fig8_RVBG", "PNAS Fig8C: FATCAT 0.58A"),
        ("RVBactive_GU_391303", "RVGinactive_NC_021589", "Fig8_RVBG", "PNAS Fig8D: FATCAT 0.72A"),
    ]
    intra_rows = []
    for mA, mB, grp, note in key_fig_pairs:
        for reg_name, rdf in [("A_full", df_A), ("B_plddt70", df_B)]:
            row = get_pair_row(rdf, mA, mB)
            if row:
                row["regime"] = reg_name
                row["group"] = grp
                row["pnas_note"] = note
                intra_rows.append(row)
    intra_df = pd.DataFrame(intra_rows)
    intra_df.to_csv(OUT_DIR / "intra_clade_comparison.csv", index=False)

    # 5. Sequence-Structure Decoupling Analysis across all 3 regimes
    # Important: in Regime A and B, restrict AF2 models to non-core (full-length + compact, n=19)
    # so we don't duplicate AncEmbeco/AncAlphaCoV/AncMERS/AncHKU4 with their *_Core counterparts!
    # In Regime C and C_plddt70, use all 13 core/compact AF2 viral models.
    decoupling = {}
    for reg_name, rdf, allowed_doms in [
        ("A_full_noncore", df_A, {"full-length", "compact"}),
        ("B_plddt70_noncore", df_B, {"full-length", "compact"}),
        ("C_core_compact", df_C, {"core", "compact"}),
        ("C_core_plddt70", df_C70, {"core", "compact"}),
    ]:
        # Viral-vs-Viral AF2 pairs (excluding crystals & excluding duplicate core/full overlap)
        vv = rdf[
            (rdf["source_1"] == "AF2_v2.1.2")
            & (rdf["source_2"] == "AF2_v2.1.2")
            & (rdf["domain_type_1"].isin(allowed_doms))
            & (rdf["domain_type_2"].isin(allowed_doms))
        ].copy()
        vv_within = vv[vv["clade_1"] == vv["clade_2"]]
        vv_inter = vv[vv["clade_1"] != vv["clade_2"]]
        vv_emb = vv[(vv["clade_1"] == "Embeco") & (vv["clade_2"] == "Embeco")]
        vv_mer = vv[(vv["clade_1"] == "Merbeco") & (vv["clade_2"] == "Merbeco")]
        vv_rvbg = vv[(vv["clade_1"] == "RVBG") & (vv["clade_2"] == "RVBG")]
        # Exclude ShrewOrf4 sensitivity check
        vv_noshrew = vv[(vv["clade_1"] != "Shrew_AlphaCoV") & (vv["clade_2"] != "Shrew_AlphaCoV")]

        # Viral-vs-2VFK
        v2vfk = extract_vs_target(rdf, "2VFK_HsAKAP7_AMP", inv_df)
        v2vfk = v2vfk[(v2vfk["source_type"] == "AF2_v2.1.2") & (v2vfk["domain_type"].isin(allowed_doms))]
        v2vfk_noshrew = v2vfk[v2vfk["clade"] != "Shrew_AlphaCoV"]

        decoupling[reg_name] = {
            "all_viral_pairs": {
                "seqid_vs_RMSD": corr_summary(vv["seq_id_struct"], vv["RMSD"]),
                "seqid_vs_TM_max": corr_summary(vv["seq_id_struct"], vv["TM_max"]),
                "seqid_vs_TM_min": corr_summary(vv["seq_id_struct"], vv["TM_min"]),
            },
            "all_viral_pairs_excl_Shrew": {
                "seqid_vs_RMSD": corr_summary(vv_noshrew["seq_id_struct"], vv_noshrew["RMSD"]),
                "seqid_vs_TM_max": corr_summary(vv_noshrew["seq_id_struct"], vv_noshrew["TM_max"]),
            },
            "within_clade_all": {
                "seqid_vs_RMSD": corr_summary(vv_within["seq_id_struct"], vv_within["RMSD"]),
                "seqid_vs_TM_max": corr_summary(vv_within["seq_id_struct"], vv_within["TM_max"]),
            },
            "within_Embeco": {
                "seqid_vs_RMSD": corr_summary(vv_emb["seq_id_struct"], vv_emb["RMSD"]),
                "seqid_vs_TM_max": corr_summary(vv_emb["seq_id_struct"], vv_emb["TM_max"]),
            },
            "within_Merbeco": {
                "seqid_vs_RMSD": corr_summary(vv_mer["seq_id_struct"], vv_mer["RMSD"]),
                "seqid_vs_TM_max": corr_summary(vv_mer["seq_id_struct"], vv_mer["TM_max"]),
            },
            "within_RVBG": {
                "seqid_vs_RMSD": corr_summary(vv_rvbg["seq_id_struct"], vv_rvbg["RMSD"]),
                "seqid_vs_TM_max": corr_summary(vv_rvbg["seq_id_struct"], vv_rvbg["TM_max"]),
            },
            "inter_clade": {
                "seqid_vs_RMSD": corr_summary(vv_inter["seq_id_struct"], vv_inter["RMSD"]),
                "seqid_vs_TM_max": corr_summary(vv_inter["seq_id_struct"], vv_inter["TM_max"]),
            },
            "viral_vs_2VFK": {
                "seqid_vs_RMSD": corr_summary(v2vfk["seq_id_struct"], v2vfk["RMSD"]),
                "seqid_vs_TM_norm_query": corr_summary(v2vfk["seq_id_struct"], v2vfk["TM_norm_query"]),
                "seqid_vs_TM_norm_target": corr_summary(v2vfk["seq_id_struct"], v2vfk["TM_norm_target"]),
                "excl_Shrew_seqid_vs_RMSD": corr_summary(v2vfk_noshrew["seq_id_struct"], v2vfk_noshrew["RMSD"]),
                "excl_Shrew_seqid_vs_TM_norm_query": corr_summary(v2vfk_noshrew["seq_id_struct"], v2vfk_noshrew["TM_norm_query"]),
            },
        }

    with open(OUT_DIR / "seq_struct_decoupling_stats.json", "w") as fh:
        json.dump(decoupling, fh, indent=2)

    # 6. Formal Hypothesis Tests Summary (Merbeco vs others vs 2VFK, Intra-Merbeco vs Intra-Embeco)
    hyp = {"tmtools_max_diff_A": max_diff_A, "tmtools_max_diff_B": max_diff_B}

    # Test A: Merbeco vs other functional viral clades (excl ShrewOrf4) relative to 2VFK
    for reg_name, vdf, allowed_doms in [
        ("A_full_noncore", vsA, {"full-length", "compact"}),
        ("B_plddt70_noncore", vsB, {"full-length", "compact"}),
        ("C_core_compact", vsC, {"core", "compact"}),
        ("C_core_plddt70", vsC70, {"core", "compact"}),
    ]:
        sub = vdf[(vdf["source_type"] == "AF2_v2.1.2") & (vdf["domain_type"].isin(allowed_doms)) & (vdf["clade"] != "Shrew_AlphaCoV")]
        mer = sub[sub["clade"] == "Merbeco"]
        oth = sub[sub["clade"] != "Merbeco"]
        emb = sub[sub["clade"] == "Embeco"]
        clade_means = (
            vdf[(vdf["source_type"] == "AF2_v2.1.2") & (vdf["domain_type"].isin(allowed_doms))]
            .groupby("clade")[["RMSD", "TM_norm_query", "TM_norm_target", "L_ali", "seq_id_struct"]]
            .agg(["count", "mean", "std"])
        )
        clade_dict = {}
        for cl in clade_means.index:
            clade_dict[cl] = {
                "n": int(clade_means.loc[cl, ("RMSD", "count")]),
                "RMSD_mean": round(float(clade_means.loc[cl, ("RMSD", "mean")]), 3),
                "TM_norm_viral_mean": round(float(clade_means.loc[cl, ("TM_norm_query", "mean")]), 4),
                "TM_norm_AKAP7_mean": round(float(clade_means.loc[cl, ("TM_norm_target", "mean")]), 4),
                "L_ali_mean": round(float(clade_means.loc[cl, ("L_ali", "mean")]), 1),
                "seq_id_struct_mean": round(float(clade_means.loc[cl, ("seq_id_struct", "mean")]), 4),
            }
        u_rmsd = stats.mannwhitneyu(mer["RMSD"], oth["RMSD"], alternative="greater")
        u_tmq = stats.mannwhitneyu(mer["TM_norm_query"], oth["TM_norm_query"], alternative="less")
        u_tmt = stats.mannwhitneyu(mer["TM_norm_target"], oth["TM_norm_target"], alternative="less")
        hyp[f"vs_2VFK_{reg_name}"] = {
            "clade_means": clade_dict,
            "Merbeco_vs_other_functional_RMSD_MWU_p": float(f"{u_rmsd.pvalue:.4e}"),
            "Merbeco_vs_other_functional_TM_viral_MWU_p": float(f"{u_tmq.pvalue:.4e}"),
            "Merbeco_vs_other_functional_TM_AKAP7_MWU_p": float(f"{u_tmt.pvalue:.4e}"),
            "Merbeco_mean_RMSD": round(float(mer["RMSD"].mean()), 3),
            "Other_func_mean_RMSD": round(float(oth["RMSD"].mean()), 3),
            "Embeco_mean_RMSD": round(float(emb["RMSD"].mean()), 3),
        }

    # Test B: Intra-Merbeco (6 pairs) vs Intra-Embeco (6 pairs) on full-length & pLDDT>=70
    for reg_name, rdf in [("A_full", df_A), ("B_plddt70", df_B)]:
        emb_pairs = rdf[
            (rdf["clade_1"] == "Embeco") & (rdf["clade_2"] == "Embeco")
            & (rdf["domain_type_1"] == "full-length") & (rdf["domain_type_2"] == "full-length")
        ]
        mer_pairs = rdf[
            (rdf["clade_1"] == "Merbeco") & (rdf["clade_2"] == "Merbeco")
            & (rdf["domain_type_1"] == "full-length") & (rdf["domain_type_2"] == "full-length")
        ]
        rvbg_pairs = rdf[
            (rdf["clade_1"] == "RVBG") & (rdf["clade_2"] == "RVBG")
            & (rdf["domain_type_1"] == "compact") & (rdf["domain_type_2"] == "compact")
        ]
        u_rmsd = stats.mannwhitneyu(mer_pairs["RMSD"], emb_pairs["RMSD"], alternative="greater")
        u_tm = stats.mannwhitneyu(mer_pairs["TM_max"], emb_pairs["TM_max"], alternative="less")
        hyp[f"intra_clade_{reg_name}"] = {
            "n_embeco_pairs": int(len(emb_pairs)),
            "n_merbeco_pairs": int(len(mer_pairs)),
            "n_rvbg_pairs": int(len(rvbg_pairs)),
            "embeco_RMSD_mean": round(float(emb_pairs["RMSD"].mean()), 3),
            "embeco_RMSD_range": [round(float(emb_pairs["RMSD"].min()), 3), round(float(emb_pairs["RMSD"].max()), 3)],
            "embeco_TM_max_mean": round(float(emb_pairs["TM_max"].mean()), 4),
            "embeco_TM_min_mean": round(float(emb_pairs["TM_min"].mean()), 4),
            "merbeco_RMSD_mean": round(float(mer_pairs["RMSD"].mean()), 3),
            "merbeco_RMSD_range": [round(float(mer_pairs["RMSD"].min()), 3), round(float(mer_pairs["RMSD"].max()), 3)],
            "merbeco_TM_max_mean": round(float(mer_pairs["TM_max"].mean()), 4),
            "merbeco_TM_min_mean": round(float(mer_pairs["TM_min"].mean()), 4),
            "rvbg_RMSD_mean": round(float(rvbg_pairs["RMSD"].mean()), 3),
            "rvbg_TM_max_mean": round(float(rvbg_pairs["TM_max"].mean()), 4),
            "MWU_merbeco_gt_embeco_RMSD_p": float(f"{u_rmsd.pvalue:.4e}"),
            "MWU_merbeco_lt_embeco_TM_max_p": float(f"{u_tm.pvalue:.4e}"),
        }

    with open(OUT_DIR / "hypothesis_tests_summary.json", "w") as fh:
        json.dump(hyp, fh, indent=2)

    # 7. Embeco / Rodent-AlphaCoV PDE-Core-Only Control (aa 1-189, removing folded C-term domain)
    # Needed to isolate PDE-core structural divergence from rigid-body C-terminal domain hinge motion
    class ResRangeSelect(Select):
        def __init__(self, lo, hi):
            self.lo, self.hi = lo, hi
        def accept_residue(self, r):
            return r.id[0] == " " and self.lo <= r.id[1] <= self.hi

    core189_dir = OUT_DIR / "embeco_core189"
    core189_dir.mkdir(exist_ok=True)
    parser = PDBParser(QUIET=True)
    io = PDBIO()
    c189_models = ["AncEmbeco", "AncGrimso", "AncHKU24", "AncMHV", "AncAlphaCoV"]
    meta = inv_df.set_index("model").to_dict(orient="index")
    c189_paths = {}
    for m in c189_models:
        s = parser.get_structure(m, str(REPO_ROOT / meta[m]["pdb_path"]))
        outp = core189_dir / f"{m}_core189.pdb"
        io.set_structure(s)
        io.save(str(outp), ResRangeSelect(1, 189))
        c189_paths[m] = outp
    c189_pairs = [(a, c189_paths[a], b, c189_paths[b]) for a, b in itertools.combinations(c189_models, 2)]
    c189_res = [run_usalign_pair(p) for p in c189_pairs]
    c189_df = pd.DataFrame(c189_res)
    c189_df["clade_1"] = c189_df["model_1"].map(lambda m: meta[m]["clade"])
    c189_df["clade_2"] = c189_df["model_2"].map(lambda m: meta[m]["clade"])
    c189_df.to_csv(OUT_DIR / "embeco_core189_control.csv", index=False)

    # Print crisp console summary
    print("\n=== vs 2VFK (HsAKAP7) SUMMARY: Regime A (Full) vs B (pLDDT>=70) vs C (Core) ===")
    cols_show = ["model", "clade", "domain_type", "len_query", "L_ali", "RMSD", "TM_norm_query", "TM_norm_target", "seq_id_struct"]
    print("\n-- Regime A (Full) --")
    print(vsA[cols_show].to_string(index=False))
    print("\n-- Regime B (pLDDT >= 70) --")
    print(vsB[cols_show].to_string(index=False))
    print("\n-- Experimental Crystal Benchmarks (Regime A vs B) --")
    print(bench_df[["regime", "model_A", "model_B", "len_A", "len_B", "L_ali", "RMSD", "TM_norm_A", "TM_norm_B", "seq_id_struct"]].to_string(index=False))
    print("\n-- Key Published Fig 5/6/7/8 Pairs (Regime A vs B) --")
    print(intra_df[["regime", "group", "model_A", "model_B", "L_ali", "RMSD", "TM_max", "TM_min", "seq_id_struct"]].to_string(index=False))


if __name__ == "__main__":
    main()
