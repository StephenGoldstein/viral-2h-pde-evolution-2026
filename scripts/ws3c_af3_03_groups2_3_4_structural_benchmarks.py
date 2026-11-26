#!/usr/bin/env python3
"""
Workstream 3c (AlphaFold 3 Validation) - Step 3:
Structural benchmarking & 5'-AMP docking validation across ALL 5 models (model_0..4) for:
  - Group 2: Missing 2024 Merbeco Core (AncMerbeco_Core_AMP) & Fig. 6E AF3 re-check
  - Group 3: Outgroup-Free Viral-Only Ancestors (breaking ASR structural tautology)
  - Group 4: Shrew alpha-CoV (ShrewOrf4) vs. Rodent alpha-CoV (AncAlphaCoV_Core + rep2),
             strictly separated per AM-05.
Records BOTH full-length and pLDDT>=70 masked regimes, BOTH TM_norm_query & TM_norm_target,
symmetry-optimal 5'-AMP heavy-atom RMSD & P displacement vs. Rat 2VFK, and pairwise cross-checks.
Deterministic; zero random calls.
"""

import itertools
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser

REPO_ROOT = Path(__file__).resolve().parent.parent
AF3_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "af3_predictions"
ORIG_STRUCT = REPO_ROOT / "original_data" / "structural_models"
PDB_REF_DIR = REPO_ROOT / "results" / "ws3_structures" / "pdb_refs"
WS3_SUP_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "structure" / "superposed"
OUT_DIR = REPO_ROOT / "results" / "ws3c_af3_validation"
PDB_A_DIR = OUT_DIR / "pdb_chainA"
PDB_P70_DIR = OUT_DIR / "pdb_chainA_plddt70"

AMP_PHOS_O = ("O1P", "O2P", "O3P")
AMP_RIB_ATOMS = ("O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'")
AMP_ADE_ATOMS = ("N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4")
AMP_FIXED_ATOMS = ("P",) + AMP_RIB_ATOMS + AMP_ADE_ATOMS

GROUPS234_JOBS = [
    ("ancmerbeco_core_amp", "AncMerbeco_Core_AMP", "Group2_Merbeco"),
    ("ancmerbeco_fl_amp", "AncMerbeco_FL_AMP", "Group2_Merbeco"),
    ("anchku25_fl_amp", "AncHKU25_FL_AMP", "Group2_Merbeco"),
    ("anchku4_core_amp", "AncHKU4_Core_AMP", "Group2_Merbeco"),
    ("ancembeco_viralonly_amp", "AncEmbeco_viralOnly_AMP", "Group3_ViralOnly_ASR"),
    ("ancmerbeco_viralonly_amp", "AncMerbeco_viralOnly_AMP", "Group3_ViralOnly_ASR"),
    ("ancrvbg_viralonly_amp", "AncRVBG_viralOnly_AMP", "Group3_ViralOnly_ASR"),
    ("shreworf4_ky370053_amp", "ShrewOrf4_KY370053_AMP", "Group4_Shrew_Orf4"),
    ("ancalphacov_core_amp", "AncAlphaCoV_Core_AMP", "Group4_Rodent_AlphaCoV"),
    ("ancalphacov_core_amp_2", "AncAlphaCoV_Core_AMP_rep2", "Group4_Rodent_AlphaCoV_Replicate"),
]


def load_2vfk_amp(raw_pdb: Path) -> dict[str, np.ndarray]:
    atoms = {}
    with open(raw_pdb) as fh:
        for line in fh:
            if line.startswith("HETATM") and line[17:20].strip() == "AMP" and line[21] == "A" and line[16] in (" ", "A"):
                if line[76:78].strip() != "H":
                    atoms[line[12:16].strip()] = np.array(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                        dtype=np.float64,
                    )
    return atoms


def run_usalign(mob_pdb: Path, ref_pdb: Path, mat_path: Path | None = None) -> dict:
    cmd = ["USalign", "-mol", "prot", str(mob_pdb), str(ref_pdb)]
    if mat_path is not None:
        cmd += ["-m", str(mat_path)]
    out = subprocess.check_output(cmd, text=True)
    l1 = int(re.search(r"Length of Structure_1:\s*(\d+)", out).group(1))
    l2 = int(re.search(r"Length of Structure_2:\s*(\d+)", out).group(1))
    l_ali = int(re.search(r"Aligned length=\s*(\d+)", out).group(1))
    rmsd = float(re.search(r"RMSD=\s*([0-9.]+)", out).group(1))
    seq_id = float(re.search(r"Seq_ID=n_identical/n_aligned=\s*([0-9.]+)", out).group(1))
    tms = [float(x) for x in re.findall(r"TM-score=\s*([0-9.]+)", out)]
    res = {
        "len_query": l1,
        "len_target": l2,
        "L_ali": l_ali,
        "RMSD": round(rmsd, 3),
        "seq_id_struct": round(seq_id, 4),
        "TM_norm_query": round(tms[0], 4),
        "TM_norm_target": round(tms[1], 4),
    }
    if mat_path is not None:
        t = np.zeros(3, dtype=np.float64)
        U = np.zeros((3, 3), dtype=np.float64)
        with open(mat_path) as fh:
            for line in fh:
                ps = line.strip().split()
                if len(ps) == 5 and ps[0] in ("0", "1", "2"):
                    ri = int(ps[0])
                    t[ri] = float(ps[1])
                    U[ri] = [float(ps[2]), float(ps[3]), float(ps[4])]
        res["U"] = U
        res["t"] = t
    return res


def symmetry_optimal_amp_rmsd(amp_mob: dict[str, np.ndarray], amp_ref: dict[str, np.ndarray]) -> tuple[float, float, float, float]:
    fixed_sq = sum(float(np.sum((amp_mob[a] - amp_ref[a]) ** 2)) for a in AMP_FIXED_ATOMS)
    best_o_sq = np.inf
    for perm in itertools.permutations(AMP_PHOS_O):
        sq = sum(float(np.sum((amp_mob[a_m] - amp_ref[a_r]) ** 2)) for a_m, a_r in zip(perm, AMP_PHOS_O))
        if sq < best_o_sq:
            best_o_sq = sq
    rmsd = float(np.sqrt((fixed_sq + best_o_sq) / (len(AMP_FIXED_ATOMS) + len(AMP_PHOS_O))))
    p_disp = float(np.linalg.norm(amp_mob["P"] - amp_ref["P"]))
    rib_d = float(np.linalg.norm(np.mean([amp_mob[a] for a in AMP_RIB_ATOMS], axis=0) - np.mean([amp_ref[a] for a in AMP_RIB_ATOMS], axis=0)))
    ade_d = float(np.linalg.norm(np.mean([amp_mob[a] for a in AMP_ADE_ATOMS], axis=0) - np.mean([amp_ref[a] for a in AMP_ADE_ATOMS], axis=0)))
    return rmsd, p_disp, rib_d, ade_d


def main():
    cif_parser = MMCIFParser(QUIET=True)
    amp_2vfk = load_2vfk_amp(PDB_REF_DIR / "2VFK_raw.pdb")
    ref_2vfk = WS3_SUP_DIR / "2VFK_Rat_AKAP7_AMP_on_2VFK.pdb"
    ref_5jj2 = WS3_SUP_DIR / "5JJ2_TrueHuman_AKAP7_MLI_on_2VFK.pdb"
    # Clean Chain A of 4Z5V (MHV NS2 crystal) from ws3_structures/pdb_refs/
    ref_4z5v = PDB_REF_DIR / "4Z5V_chainA.pdb"
    if not ref_4z5v.exists():
        # Fall back to searching pdb_refs for 4Z5V
        cands = sorted(PDB_REF_DIR.glob("4Z5V*.pdb"))
        ref_4z5v = [c for c in cands if "raw" not in c.name][0] if any("raw" not in c.name for c in cands) else cands[0]

    mat_tmp = OUT_DIR / "_tmp_g234.mat"
    all_m = pd.read_csv(OUT_DIR / "af3_all_models_metrics.csv").set_index(["job_name", "model_idx"]).to_dict(orient="index")

    amp_rows = []
    bench_rows = []

    for folder, job_name, group in GROUPS234_JOBS:
        jdir = AF3_DIR / folder
        jr_file = next(jdir.glob("*_job_request.json"))
        prefix = jr_file.name.replace("_job_request.json", "")

        # Benchmark ALL 5 models for AMP pose vs 2VFK + US-align vs 2VFK, 5JJ2 (and 4Z5V for CoV/Embeco/Shrew/AlphaCoV)
        targets = [("2VFK_Rat_AKAP7", ref_2vfk), ("5JJ2_TrueHuman_AKAP7", ref_5jj2)]
        if any(k in job_name for k in ("Embeco", "Shrew", "AlphaCoV", "Merbeco", "HKU")):
            targets.append(("4Z5V_MHV_NS2", ref_4z5v))

        for m_idx in range(5):
            cif_path = jdir / f"{prefix}_model_{m_idx}.cif"
            pdb_full = PDB_A_DIR / f"{job_name}_m{m_idx}.pdb"
            pdb_p70 = PDB_P70_DIR / f"{job_name}_m{m_idx}_p70.pdb"

            # Global US-align onto 2VFK to get AMP pose RMSD!
            ua_2vfk_full = run_usalign(pdb_full, ref_2vfk, mat_tmp)
            st = cif_parser.get_structure(f"{job_name}_m{m_idx}", str(cif_path))
            mod = next(st.get_models())
            amp_res = next(iter(mod["B"]))
            amp_raw = {a.get_name(): a.get_coord().astype(np.float64) for a in amp_res.get_atoms() if (a.element or "").strip().upper() != "H"}
            amp_in_2vfk = {k: (ua_2vfk_full["U"] @ v + ua_2vfk_full["t"]) for k, v in amp_raw.items()}
            a_rmsd, a_p, a_rib, a_ade = symmetry_optimal_amp_rmsd(amp_in_2vfk, amp_2vfk)

            # Also check pLDDT>=70 masked superposition onto 2VFK for AMP pose (critical for disordered-tail full-length models!)
            a_rmsd_p70 = a_p_p70 = np.nan
            if pdb_p70.exists():
                ua_2vfk_p70 = run_usalign(pdb_p70, ref_2vfk, mat_tmp)
                amp_in_2vfk_p70 = {k: (ua_2vfk_p70["U"] @ v + ua_2vfk_p70["t"]) for k, v in amp_raw.items()}
                a_rmsd_p70, a_p_p70, _, _ = symmetry_optimal_amp_rmsd(amp_in_2vfk_p70, amp_2vfk)

            em = all_m[(job_name, m_idx)]
            amp_rows.append({
                "job_name": job_name,
                "group": group,
                "model_idx": m_idx,
                "ranking_score": em["ranking_score"],
                "ptm": em["ptm"],
                "iptm": em["iptm"],
                "prot_ca_plddt_mean": em["prot_ca_plddt_mean"],
                "prot_ca_frac_ge70": em["prot_ca_frac_ge70"],
                "amp_plddt_mean": em["amp_plddt_mean"],
                "pae_cleft_to_amp_mean": em["pae_cleft_to_amp_mean"],
                "AMP_sym_RMSD_2VFK_full_A": round(a_rmsd, 3),
                "AMP_P_disp_2VFK_full_A": round(a_p, 3),
                "AMP_rib_disp_2VFK_full_A": round(a_rib, 3),
                "AMP_ade_disp_2VFK_full_A": round(a_ade, 3),
                "AMP_sym_RMSD_2VFK_p70_A": round(a_rmsd_p70, 3) if np.isfinite(a_rmsd_p70) else np.nan,
                "AMP_P_disp_2VFK_p70_A": round(a_p_p70, 3) if np.isfinite(a_p_p70) else np.nan,
                "RMSD_2VFK_full_A": ua_2vfk_full["RMSD"],
                "TM_q_2VFK_full": ua_2vfk_full["TM_norm_query"],
                "TM_t_2VFK_full": ua_2vfk_full["TM_norm_target"],
            })

            # Run full & pLDDT>=70 structural benchmarks vs all targets across all 5 models!
            for regime, qpdb in [("full", pdb_full), ("plddt70", pdb_p70)]:
                if not qpdb.exists():
                    continue
                for tname, tpdb in targets:
                    u = run_usalign(qpdb, tpdb)
                    bench_rows.append({
                        "job_name": job_name,
                        "group": group,
                        "model_idx": m_idx,
                        "regime": regime,
                        "target": tname,
                        **u,
                    })

    # Explicit pairwise cross-checks (AF3 vs AF2 counterparts, Fig 6E Merbeco intra-clade, Group 3 viral-only vs outgroup-rooted, Group 4 seed rep!)
    af2_p70_dir = REPO_ROOT / "results" / "ws3_structures" / "masked_plddt70"
    pair_specs = [
        # Group 2: AF3 vs AF2 & Fig 6E intra-clade
        ("Group2_AF3_vs_AF2", "AF3_AncMerbeco_FL_m0", PDB_A_DIR / "AncMerbeco_FL_AMP_m0.pdb", "AF2_AncMerbeco_FL", ORIG_STRUCT / "AncMerbeco_ranked_0.pdb", "full"),
        ("Group2_AF3_vs_AF2", "AF3_AncMerbeco_FL_m0_p70", PDB_P70_DIR / "AncMerbeco_FL_AMP_m0_p70.pdb", "AF2_AncMerbeco_FL_p70", af2_p70_dir / "AncMerbeco_plddt70.pdb", "plddt70"),
        ("Group2_AF3_vs_AF2", "AF3_AncHKU25_FL_m0", PDB_A_DIR / "AncHKU25_FL_AMP_m0.pdb", "AF2_AncHKU25_FL", ORIG_STRUCT / "AncHKU25_ranked_0.pdb", "full"),
        ("Group2_AF3_vs_AF2", "AF3_AncHKU25_FL_m0_p70", PDB_P70_DIR / "AncHKU25_FL_AMP_m0_p70.pdb", "AF2_AncHKU25_FL_p70", af2_p70_dir / "AncHKU25_plddt70.pdb", "plddt70"),
        ("Group2_AF3_vs_AF2", "AF3_AncHKU4_Core_m0", PDB_A_DIR / "AncHKU4_Core_AMP_m0.pdb", "AF2_AncHKU4_Core", ORIG_STRUCT / "AncHKU4_Core_ranked_0.pdb", "full"),
        ("Group2_AF3_vs_AF2", "AF3_AncMerbeco_Core_m0", PDB_A_DIR / "AncMerbeco_Core_AMP_m0.pdb", "AF2_AncMERS_Core", ORIG_STRUCT / "AncMERS_Core_ranked_0.pdb", "full"),
        ("Group2_Fig6E_Intra", "AF3_AncMerbeco_Core_m0", PDB_A_DIR / "AncMerbeco_Core_AMP_m0.pdb", "AF3_AncHKU4_Core_m0", PDB_A_DIR / "AncHKU4_Core_AMP_m0.pdb", "full"),
        ("Group2_Fig6E_Intra", "AF3_AncMerbeco_Core_m0_p70", PDB_P70_DIR / "AncMerbeco_Core_AMP_m0_p70.pdb", "AF3_AncHKU4_Core_m0_p70", PDB_P70_DIR / "AncHKU4_Core_AMP_m0_p70.pdb", "plddt70"),
        ("Group2_Fig6E_Intra", "AF3_AncMerbeco_FL_m0", PDB_A_DIR / "AncMerbeco_FL_AMP_m0.pdb", "AF3_AncHKU25_FL_m0", PDB_A_DIR / "AncHKU25_FL_AMP_m0.pdb", "full"),
        ("Group2_Fig6E_Intra", "AF3_AncMerbeco_FL_m0_p70", PDB_P70_DIR / "AncMerbeco_FL_AMP_m0_p70.pdb", "AF3_AncHKU25_FL_m0_p70", PDB_P70_DIR / "AncHKU25_FL_AMP_m0_p70.pdb", "plddt70"),
        ("Group2_Fig6E_Intra", "AF3_AncMerbeco_Core_m0", PDB_A_DIR / "AncMerbeco_Core_AMP_m0.pdb", "AF3_AncHKU25_FL_m0_p70", PDB_P70_DIR / "AncHKU25_FL_AMP_m0_p70.pdb", "core_vs_p70"),
        ("Group2_Fig6E_Intra", "AF3_AncMerbeco_Core_m0", PDB_A_DIR / "AncMerbeco_Core_AMP_m0.pdb", "AF3_AncMerbeco_FL_m0_p70", PDB_P70_DIR / "AncMerbeco_FL_AMP_m0_p70.pdb", "core_vs_p70"),
        # Group 3: Outgroup-free viral-only vs outgroup-rooted counterparts
        ("Group3_ViralOnly_vs_Rooted", "AF3_AncEmbeco_viralOnly_m0", PDB_A_DIR / "AncEmbeco_viralOnly_AMP_m0.pdb", "AF2_AncEmbeco_FL", ORIG_STRUCT / "AncEmbeco_ranked_0.pdb", "full"),
        ("Group3_ViralOnly_vs_Rooted", "AF3_AncEmbeco_viralOnly_m0_p70", PDB_P70_DIR / "AncEmbeco_viralOnly_AMP_m0_p70.pdb", "AF2_AncEmbeco_Core", ORIG_STRUCT / "AncEmbeco_Core_ranked_0.pdb", "p70_vs_core"),
        ("Group3_ViralOnly_vs_Rooted", "AF3_AncMerbeco_viralOnly_m0", PDB_A_DIR / "AncMerbeco_viralOnly_AMP_m0.pdb", "AF3_AncMerbeco_FL_m0", PDB_A_DIR / "AncMerbeco_FL_AMP_m0.pdb", "full"),
        ("Group3_ViralOnly_vs_Rooted", "AF3_AncMerbeco_viralOnly_m0_p70", PDB_P70_DIR / "AncMerbeco_viralOnly_AMP_m0_p70.pdb", "AF3_AncMerbeco_Core_m0", PDB_A_DIR / "AncMerbeco_Core_AMP_m0.pdb", "p70_vs_core"),
        ("Group3_ViralOnly_vs_Rooted", "AF3_AncRVBG_viralOnly_m0", PDB_A_DIR / "AncRVBG_viralOnly_AMP_m0.pdb", "AF3_AncRVBG_N1_AMP_m0", PDB_A_DIR / "AncRVBG_N1_AMP_m0.pdb", "full"),
        ("Group3_ViralOnly_vs_Rooted", "AF3_AncRVBG_viralOnly_m0", PDB_A_DIR / "AncRVBG_viralOnly_AMP_m0.pdb", "AF2_AncRVBG", ORIG_STRUCT / "AncRVBG_ranked_0.pdb", "full"),
        # Group 4: Shrew vs AF2, Rodent AlphaCoV vs AF2 & Embeco, and Seed Replicate!
        ("Group4_AF3_vs_AF2", "AF3_ShrewOrf4_m0", PDB_A_DIR / "ShrewOrf4_KY370053_AMP_m0.pdb", "AF2_ShrewOrf4", ORIG_STRUCT / "ShrewOrf4_ranked_0.pdb", "full"),
        ("Group4_AF3_vs_AF2", "AF3_ShrewOrf4_m0_p70", PDB_P70_DIR / "ShrewOrf4_KY370053_AMP_m0_p70.pdb", "AF2_ShrewOrf4_p70", af2_p70_dir / "ShrewOrf4_plddt70.pdb", "plddt70"),
        ("Group4_AF3_vs_AF2", "AF3_AncAlphaCoV_Core_m0", PDB_A_DIR / "AncAlphaCoV_Core_AMP_m0.pdb", "AF2_AncAlphaCoV_Core", ORIG_STRUCT / "AncAlphaCoV_Core_ranked_0.pdb", "full"),
        ("Group4_AF3_vs_AF2", "AF3_AncAlphaCoV_Core_m0", PDB_A_DIR / "AncAlphaCoV_Core_AMP_m0.pdb", "AF2_AncEmbeco_Core", ORIG_STRUCT / "AncEmbeco_Core_ranked_0.pdb", "full"),
        ("Group4_Seed_Replicate", "AF3_AncAlphaCoV_Core_m0", PDB_A_DIR / "AncAlphaCoV_Core_AMP_m0.pdb", "AF3_AncAlphaCoV_Core_rep2_m0", PDB_A_DIR / "AncAlphaCoV_Core_AMP_rep2_m0.pdb", "full"),
    ]

    pair_rows = []
    for cat, n1, p1, n2, p2, reg in pair_specs:
        if not p1.exists() or not p2.exists():
            print(f"[SKIP missing] {n1} ({p1.exists()}) vs {n2} ({p2.exists()})")
            continue
        u = run_usalign(p1, p2)
        pair_rows.append({"category": cat, "query": n1, "target": n2, "regime": reg, **u})

    if mat_tmp.exists():
        mat_tmp.unlink()

    amp_df = pd.DataFrame(amp_rows)
    bench_df = pd.DataFrame(bench_rows)
    pair_df = pd.DataFrame(pair_rows)

    amp_df.to_csv(OUT_DIR / "groups234_amp_docking_all_models.csv", index=False)
    bench_df.to_csv(OUT_DIR / "groups234_structural_benchmarks.csv", index=False)
    pair_df.to_csv(OUT_DIR / "groups234_pairwise_cross_checks.csv", index=False)

    # Print clean 5-model summaries
    pd.set_option("display.width", 280)
    pd.set_option("display.max_columns", 22)
    print("\n=== GROUPS 2, 3, 4: 5-MODEL AF3 AMP DOCKING & CONFIDENCE SUMMARY ===")
    a_sum = amp_df.groupby(["group", "job_name"], sort=False).agg(
        m0_iptm=("iptm", "first"),
        mean_iptm=("iptm", "mean"),
        sd_iptm=("iptm", "std"),
        m0_ptm=("ptm", "first"),
        mean_prot_pLDDT=("prot_ca_plddt_mean", "mean"),
        mean_amp_pLDDT=("amp_plddt_mean", "mean"),
        m0_AMP_RMSD_full=("AMP_sym_RMSD_2VFK_full_A", "first"),
        mean_AMP_RMSD_full=("AMP_sym_RMSD_2VFK_full_A", "mean"),
        mean_AMP_P_full=("AMP_P_disp_2VFK_full_A", "mean"),
        mean_AMP_RMSD_p70=("AMP_sym_RMSD_2VFK_p70_A", "mean"),
    ).reset_index()
    print(a_sum.round(3).to_string(index=False))

    print("\n=== GROUPS 2, 3, 4: STRUCTURAL BENCHMARKS VS 5JJ2 / 2VFK / 4Z5V (MODEL_0 + 5-MODEL MEAN) ===")
    b_sum = bench_df.groupby(["group", "job_name", "regime", "target"], sort=False).agg(
        len_q=("len_query", "first"),
        m0_Lali=("L_ali", "first"),
        m0_RMSD=("RMSD", "first"),
        mean_RMSD=("RMSD", "mean"),
        m0_TMq=("TM_norm_query", "first"),
        mean_TMq=("TM_norm_query", "mean"),
        m0_TMt=("TM_norm_target", "first"),
        mean_TMt=("TM_norm_target", "mean"),
    ).reset_index()
    print(b_sum.round(3).to_string(index=False))

    print("\n=== PAIRWISE CROSS-CHECKS (AF3 vs AF2, FIG 6E MERBECO, VIRAL-ONLY vs ROOTED, SEED REP) ===")
    print(pair_df.to_string(index=False))


if __name__ == "__main__":
    main()
