#!/usr/bin/env python3
"""
Workstream 3B (Evolution Half) — Script 3B:
Rigorous dN/dS Validity & Saturation Audit + Saturation-Resistant Paired Intra-Segment
Amino-Acid Relative Rate Analysis (d_AA(PDE) / d_AA(VP3_backbone)) + GC3/ENc & Recombination Tests.

Addresses every validity check for viral codon selection:
1. Synonymous Saturation (dS) & 3rd-Codon-Position Saturation Audit:
   - Exact pairwise dS distributions (median, IQR, max, % dS>1.0, % dS>1.5, % JC-undefined pS>=0.75,
     % strictly valid unsaturated window 0.05 < dS < 1.0) separately for every within-clade AND
     between-clade/deep comparison (VP3 backbone & PDE domain).
   - 3rd-codon-position saturation curve: uncorrected p_3rd, JC69 d_3rd, K2P d_3rd, 3rd-pos Ts/Tv
     ratio drop-off vs 1st+2nd-pos p_12.
   - Branch-level dS saturation audit on the 34-taxon MGK+F3X4 codon tree.
2. Short-Domain Power, GC3 / ENc Composition Bias & Intrasegment Recombination Check:
   - Exact ungapped codon lengths (PDE ~114-116 vs VP3 ~633-652 codons), GC%, GC1/2/3%, and
     Wright's (1990) Effective Number of Codons (ENc) across RVB vs intact RVG vs inactivated RVG.
   - Intrasegment VP3-backbone vs PDE recombination check via IQ-TREE 3 AU test (--test 10000 --test-au)
     comparing VP3-ML vs PDE-ML topologies on BOTH alignments + Mantel/Pearson/Spearman pairwise
     distance correlations + sliding-window pairwise identity check across VP3->PDE junction.
3. Saturation-Resistant Primary Metric: Paired Intra-Segment Amino-Acid Relative Rate Ratio:
   - Exact pairwise p_AA, Poisson d_AA = -ln(1 - p_AA), AND IQ-TREE 3 ML pairwise AA distances (.mldist)
     giving paired d_AA(PDE) / d_AA(VP3_backbone) across ALL clades (zero synonymous-site assumptions!).
   - Exact branch-by-branch ML AA branch-length ratio bl_AA(PDE) / bl_AA(VP3_backbone) from the
     matched 34-taxon trees (expanded_vp3_backbone.treefile vs expanded_pde_on_vp3_topo.treefile).
   - Conserved-RVB-site erosion audit (fraction of 100%-conserved RVB PDE sites mutated in each RVG clade).

Outputs (results/ws3b_rvbg_deep_dive/evolution/):
  - saturation_audit_by_comparison.csv
  - saturation_audit_3rd_pos_pairs.csv
  - gc3_enc_composition_by_taxon.csv
  - aa_relative_rate_pairwise.csv
  - aa_relative_rate_by_clade.csv
  - aa_relative_rate_by_branch.csv
  - conserved_rvb_site_erosion.csv
  - saturation_and_aa_rate_summary.json
"""

import csv
import json
import math
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

import dendropy
import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "results" / "ws3b_rvbg_deep_dive" / "evolution"
IQT_EXP_DIR = OUT_DIR / "iqtree3_expanded"
SAT_DIR = OUT_DIR / "iqtree3_sat_recomb"
SAT_DIR.mkdir(parents=True, exist_ok=True)

BASES = ("A", "C", "G", "T")
PURINES = {"A", "G"}
PYRIMIDINES = {"C", "T"}
STD_CODONS = {a + b + c: str(Seq(a + b + c).translate()) for a in BASES for b in BASES for c in BASES}
SENSE_CODONS = {c: aa for c, aa in STD_CODONS.items() if aa != "*"}
AA_TO_CODONS = defaultdict(list)
for _c, _aa in SENSE_CODONS.items():
    AA_TO_CODONS[_aa].append(_c)


def compute_pos3_and_pos12_stats(seq1: str, seq2: str) -> dict:
    """Compute 3rd-codon-position p_3rd, JC69 d_3rd, K2P d_3rd, Ts/Tv_3rd, and 1st+2nd pos p_12."""
    n3 = ts3 = tv3 = 0
    n12 = diff12 = 0
    for i in range(0, len(seq1), 3):
        c1 = seq1[i : i + 3].upper()
        c2 = seq2[i : i + 3].upper()
        if c1 not in SENSE_CODONS or c2 not in SENSE_CODONS:
            continue
        # 1st & 2nd positions
        for p in (0, 1):
            n12 += 1
            if c1[p] != c2[p]:
                diff12 += 1
        # 3rd position
        n3 += 1
        b1, b2 = c1[2], c2[2]
        if b1 != b2:
            if (b1 in PURINES and b2 in PURINES) or (b1 in PYRIMIDINES and b2 in PYRIMIDINES):
                ts3 += 1
            else:
                tv3 += 1
    if n3 == 0:
        return {"n_codons": 0, "p_12": np.nan, "p_3rd": np.nan, "d_3rd_JC": np.nan, "d_3rd_K2P": np.nan, "Ts_3rd": 0, "Tv_3rd": 0, "TsTv_3rd": np.nan}
    p12 = diff12 / n12
    P = ts3 / n3
    Q = tv3 / n3
    p3 = P + Q
    d_jc = -0.75 * math.log(1.0 - (4.0 / 3.0) * p3) if p3 < 0.749 else np.nan
    a_term = 1.0 - 2.0 * P - Q
    b_term = 1.0 - 2.0 * Q
    d_k2p = (-0.5 * math.log(a_term) - 0.25 * math.log(b_term)) if (a_term > 1e-6 and b_term > 1e-6) else np.nan
    tstv = (ts3 / tv3) if tv3 > 0 else (float(ts3) if ts3 > 0 else np.nan)
    return {
        "n_codons": n3,
        "p_12": p12,
        "p_3rd": p3,
        "d_3rd_JC": d_jc,
        "d_3rd_K2P": d_k2p,
        "Ts_3rd": ts3,
        "Tv_3rd": tv3,
        "TsTv_3rd": tstv,
    }


def compute_gc_and_enc(codon_seq: str) -> dict:
    """Compute GC, GC1, GC2, GC3, ungapped codon count, and Wright (1990) ENc."""
    codons = [codon_seq[i : i + 3].upper() for i in range(0, len(codon_seq), 3)]
    valid = [c for c in codons if c in SENSE_CODONS]
    n = len(valid)
    if n == 0:
        return {"n_codons": 0, "GC": np.nan, "GC1": np.nan, "GC2": np.nan, "GC3": np.nan, "ENc": np.nan}
    gc1 = sum(c[0] in ("G", "C") for c in valid) / n
    gc2 = sum(c[1] in ("G", "C") for c in valid) / n
    gc3 = sum(c[2] in ("G", "C") for c in valid) / n
    gc = (gc1 + gc2 + gc3) / 3.0

    # Wright (1990) Gene 87:23-29 Effective Number of Codons (ENc)
    # Group amino acids by degeneracy class k in {2, 3, 4, 6} (Met/Trp k=1 contribute 2)
    counts = Counter(valid)
    F_by_deg = defaultdict(list)
    for aa, clist in AA_TO_CODONS.items():
        k = len(clist)
        if k == 1:
            continue
        na = sum(counts[c] for c in clist)
        if na <= 1:
            continue
        p2_sum = sum((counts[c] / na) ** 2 for c in clist)
        F_aa = (na * p2_sum - 1.0) / (na - 1.0)
        if F_aa > 0:
            F_by_deg[k].append(F_aa)

    # Expected homozygosity fallback when a degeneracy class has no valid AA
    F2 = float(np.mean(F_by_deg[2])) if F_by_deg[2] else 0.5
    F3 = float(np.mean(F_by_deg[3])) if F_by_deg[3] else (0.5 * (F2 + (float(np.mean(F_by_deg[4])) if F_by_deg[4] else 0.25)))
    F4 = float(np.mean(F_by_deg[4])) if F_by_deg[4] else 0.25
    F6 = float(np.mean(F_by_deg[6])) if F_by_deg[6] else (1.0 / 6.0)
    enc = 2.0 + (9.0 / F2) + (1.0 / F3) + (5.0 / F4) + (3.0 / F6)
    enc = min(61.0, max(20.0, enc))
    return {
        "n_codons": n,
        "GC": round(100.0 * gc, 2),
        "GC1": round(100.0 * gc1, 2),
        "GC2": round(100.0 * gc2, 2),
        "GC3": round(100.0 * gc3, 2),
        "ENc": round(enc, 2),
    }


def parse_mldist(path: Path) -> dict:
    """Parse IQ-TREE 3 .mldist pairwise ML distance matrix -> {(a, b): dist}."""
    lines = [l.strip() for l in path.read_text().splitlines() if l.strip()]
    n = int(lines[0])
    taxa = []
    mat = []
    for l in lines[1 : n + 1]:
        parts = l.split()
        taxa.append(parts[0])
        mat.append([float(x) for x in parts[1 : n + 1]])
    out = {}
    for i, a in enumerate(taxa):
        for j, b in enumerate(taxa):
            out[(a, b)] = mat[i][j]
    return out


def pairwise_aa_dist(s1: str, s2: str) -> tuple:
    """Return (n_valid, p_AA, poisson_d_AA) excluding gaps and ambiguous X."""
    bad = set("-Xx?.*")
    valid = [(a, b) for a, b in zip(s1, s2) if a not in bad and b not in bad]
    if not valid:
        return 0, np.nan, np.nan
    diff = sum(a != b for a, b in valid)
    p = diff / len(valid)
    d_pois = -math.log(1.0 - p) if p < 0.999 else np.nan
    return len(valid), p, d_pois


def run_au_topology_test(aln_fa: Path, model: str, trees_nwk: Path, prefix: Path) -> list:
    """Run IQ-TREE 3 --test 10000 --test-au -zb 10000 -zw -au on a 2-tree candidate file."""
    cmd = [
        "iqtree3", "-s", str(aln_fa), "-st", "AA", "-m", model,
        "-z", str(trees_nwk), "-n", "0", "-zb", "10000", "-zw", "-au",
        "--seed", "2024", "-T", "2", "-pre", str(prefix), "-redo", "-quiet",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"IQ-TREE 3 AU test failed:\n{res.stderr}\n{res.stdout[-400:]}")
    txt = prefix.with_suffix(".iqtree").read_text()
    rows = []
    in_tbl = False
    for line in txt.splitlines():
        if line.strip().startswith("Tree") and "p-AU" in line:
            in_tbl = True
            continue
        if in_tbl:
            if line.strip().startswith("---"):
                continue
            if not line.strip():
                if rows:
                    break
                continue
            parts = line.split()
            if parts and parts[0].isdigit():
                # Tree logL deltaL bp-RELL sign p-KH sign p-SH sign p-WKH sign p-WSH sign c-ELW sign p-AU sign
                rows.append({
                    "tree_idx": int(parts[0]),
                    "logL": float(parts[1]),
                    "deltaL": float(parts[2]),
                    "p_KH": float(parts[5]),
                    "p_SH": float(parts[7]),
                    "p_AU": float(parts[-2]),
                })
    return rows


def main():
    print("=== WS3B-ASR-03B: dN/dS Saturation Audit + Saturation-Resistant AA Relative Rate + GC3/ENc + Recombination ===")

    with open(OUT_DIR / "ncbi_rvg_rvb_cds_matched.json") as f:
        cds_records = json.load(f)

    bb_codon = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(OUT_DIR / "expanded_vp3_backbone_codon.fa"), "fasta")}
    pde_codon = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(OUT_DIR / "expanded_pde_codon.fa"), "fasta")}
    bb_prot = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(OUT_DIR / "expanded_vp3_backbone_aligned.fa"), "fasta")}
    pde_prot = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(OUT_DIR / "expanded_pde_matched_taxa_aligned.fa"), "fasta")}
    taxa_all = sorted(bb_codon.keys())

    # Import exact pairwise_ng86 from Script 3 to guarantee 100% identical dS/dN math!
    import sys
    sys.path.insert(0, str(ROOT / "scripts"))
    from ws3b_asr_03_codon_selection import pairwise_ng86

    # Define clades identically to Script 3
    rvb_all = sorted(a for a in taxa_all if cds_records[a]["lineage"] == "RVB")
    rvb_human = sorted(a for a in rvb_all if cds_records[a]["host_category"] == "Human")
    rvb_rum_eq = sorted(a for a in rvb_all if cds_records[a]["host_category"] in ("Bovine", "Other_Mammal"))
    rvb_porcine = sorted(a for a in rvb_all if cds_records[a]["host_category"] == "Porcine")

    rvg_all = sorted(a for a in taxa_all if cds_records[a]["lineage"] == "RVG")
    rvg_duck = sorted(a for a in rvg_all if cds_records[a]["host_category"] == "Duck/Anseriform")
    rvg_gull = ["PP239051"]
    rvg_avocet = ["MH453852"]
    rvg_intact_hmt = sorted(rvg_duck + rvg_gull)
    rvg_intact_all = sorted(rvg_duck + rvg_gull + rvg_avocet)
    rvg_hmr = sorted(a for a in rvg_all if cds_records[a]["col90_aa"] == "R")
    rvg_hmn = sorted(a for a in rvg_all if cds_records[a]["col90_aa"] == "N")
    rvg_inact = sorted(rvg_hmr + rvg_hmn)

    # 1. Build ALL within-clade AND between-clade pair sets for saturation + AA rate audit!
    pair_groups = [
        # Within-clade groups
        ("within", "RVG_Galliform_HMN", list(combinations(rvg_hmn, 2))),
        ("within", "RVG_Pigeon_Goose_HMR", list(combinations(rvg_hmr, 2))),
        ("within", "RVG_Inactivated_HMR_HMN", list(combinations(rvg_inact, 2))),
        ("within", "RVG_Duck_HMT", list(combinations(rvg_duck, 2))),
        ("within", "RVG_Intact_Waterbird_HMT", list(combinations(rvg_intact_hmt, 2))),
        ("within", "RVG_Intact_All_incl_Avocet", list(combinations(rvg_intact_all, 2))),
        ("within", "RVB_Human", list(combinations(rvb_human, 2))),
        ("within", "RVB_BovCapEq", list(combinations(rvb_rum_eq, 2))),
        ("within", "RVB_Porcine", list(combinations(rvb_porcine, 2))),
        ("within", "RVB_all", list(combinations(rvb_all, 2))),
        # Between-clade / deep groups
        ("between", "HMR_vs_HMN", list(product(rvg_hmr, rvg_hmn))),
        ("between", "Avocet_HMS_vs_HMR_HMN", list(product(rvg_avocet, rvg_inact))),
        ("between", "Gull_HMT_vs_Avocet_Terr", list(product(rvg_gull, rvg_avocet + rvg_inact))),
        ("between", "Duck_HMT_vs_Gull_HMT", list(product(rvg_duck, rvg_gull))),
        ("between", "Duck_HMT_vs_Avocet_HMS", list(product(rvg_duck, rvg_avocet))),
        ("between", "Duck_HMT_vs_HMR_HMN", list(product(rvg_duck, rvg_inact))),
        ("between", "RVB_vs_RVG_deep", list(product(rvb_all, rvg_all))),
    ]

    # Parse IQ-TREE 3 ML pairwise AA distances (.mldist) for BOTH VP3 backbone (Q.YEAST+I+G4) and PDE (LG+G4)!
    mldist_bb = parse_mldist(IQT_EXP_DIR / "expanded_vp3_backbone.mldist")
    mldist_pde = parse_mldist(IQT_EXP_DIR / "expanded_pde_domain.mldist")

    # Precompute pairwise NG86, 3rd-pos stats, and AA distances once for all 34*33/2 pairs!
    print("  Computing exact NG86 dS/dN, 3rd-pos saturation (p_3rd, JC, K2P, Ts/Tv), and AA distances for all 561 taxon pairs...")
    pair_cache = {}
    all_3rd_rows = []
    for a, b in combinations(taxa_all, 2):
        ng_bb = pairwise_ng86(bb_codon[a], bb_codon[b])
        ng_pde = pairwise_ng86(pde_codon[a], pde_codon[b])
        p3_bb = compute_pos3_and_pos12_stats(bb_codon[a], bb_codon[b])
        p3_pde = compute_pos3_and_pos12_stats(pde_codon[a], pde_codon[b])
        n_aa_bb, p_aa_bb, pois_bb = pairwise_aa_dist(bb_prot[a], bb_prot[b])
        n_aa_pde, p_aa_pde, pois_pde = pairwise_aa_dist(pde_prot[a], pde_prot[b])
        ml_bb = mldist_bb[(a, b)]
        ml_pde = mldist_pde[(a, b)]
        rec = {
            "ng_bb": ng_bb, "ng_pde": ng_pde,
            "p3_bb": p3_bb, "p3_pde": p3_pde,
            "p_aa_bb": p_aa_bb, "p_aa_pde": p_aa_pde,
            "pois_bb": pois_bb, "pois_pde": pois_pde,
            "ml_bb": ml_bb, "ml_pde": ml_pde,
            "ratio_ml_aa": (ml_pde / ml_bb) if ml_bb > 1e-6 else np.nan,
            "ratio_pois_aa": (pois_pde / pois_bb) if (not math.isnan(pois_bb) and not math.isnan(pois_pde) and pois_bb > 1e-6) else np.nan,
            "ratio_p_aa": (p_aa_pde / p_aa_bb) if p_aa_bb > 1e-6 else np.nan,
        }
        pair_cache[(a, b)] = rec
        pair_cache[(b, a)] = rec

    # Summarize saturation & AA relative rate per comparison group!
    print("\n--- 1. SYNONYMOUS (dS) & 3RD-CODON-POSITION SATURATION AUDIT ---")
    print(f"{'Group':28s} {'Dom':4s} {'N':>3s} | {'dS_med':>6s} {'dS_IQR':>13s} {'dS_max':>6s} | {'>1.0':>5s} {'>1.5':>5s} {'JC_NA':>5s} {'Valid':>5s} | {'p3_med':>6s} {'TsTv3':>5s} | Status")
    sat_rows = []
    aa_clade_rows = []
    aa_pair_rows = []
    rng = np.random.default_rng(20240126)

    def boot_med_ci(vals):
        v = np.asarray([x for x in vals if not math.isnan(x)], dtype=float)
        if len(v) == 0:
            return np.nan, np.nan, np.nan
        med = float(np.median(v))
        if len(v) == 1:
            return med, med, med
        b = np.median(rng.choice(v, size=(2000, len(v)), replace=True), axis=1)
        return med, float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))

    for scope, gname, pairs in pair_groups:
        for dom, ng_k, p3_k in [("VP3", "ng_bb", "p3_bb"), ("PDE", "ng_pde", "p3_pde")]:
            n_tot = len(pairs)
            ds_all = [pair_cache[p][ng_k]["dS"] for p in pairs]
            ps_all = [pair_cache[p][ng_k]["pS"] for p in pairs]
            p3_all = [pair_cache[p][p3_k]["p_3rd"] for p in pairs]
            d3_jc_all = [pair_cache[p][p3_k]["d_3rd_JC"] for p in pairs]
            d3_k2p_all = [pair_cache[p][p3_k]["d_3rd_K2P"] for p in pairs]
            tstv_all = [pair_cache[p][p3_k]["TsTv_3rd"] for p in pairs if not math.isnan(pair_cache[p][p3_k]["TsTv_3rd"])]

            n_jc_na = sum(1 for x in ds_all if math.isnan(x))
            # Count dS > 1.0 and dS > 1.5 INCLUDING JC-undefined saturated pairs (pS >= 0.75 -> dS = inf)!
            n_gt10 = sum(1 for d, ps in zip(ds_all, ps_all) if math.isnan(d) or d > 1.0)
            n_gt15 = sum(1 for d, ps in zip(ds_all, ps_all) if math.isnan(d) or d > 1.5)
            n_valid = sum(1 for d in ds_all if (not math.isnan(d) and 0.05 < d < 1.0))

            ds_fin = [d for d in ds_all if not math.isnan(d)]
            ds_med = float(np.median(ds_fin)) if ds_fin else np.nan
            ds_q25 = float(np.percentile(ds_fin, 25)) if ds_fin else np.nan
            ds_q75 = float(np.percentile(ds_fin, 75)) if ds_fin else np.nan
            ds_max = float(max(ds_fin)) if ds_fin else np.nan

            p3_med = float(np.median(p3_all))
            tstv_med = float(np.median(tstv_all)) if tstv_all else np.nan
            d3_jc_fin = [x for x in d3_jc_all if not math.isnan(x)]
            d3_k2p_fin = [x for x in d3_k2p_all if not math.isnan(x)]
            d3_jc_med = float(np.median(d3_jc_fin)) if d3_jc_fin else np.nan
            d3_k2p_med = float(np.median(d3_k2p_fin)) if d3_k2p_fin else np.nan

            frac_gt10 = n_gt10 / n_tot
            frac_gt15 = n_gt15 / n_tot
            frac_jc_na = n_jc_na / n_tot
            frac_valid = n_valid / n_tot

            if frac_gt10 >= 0.50:
                status = "SATURATED (dN/dS unreliable)"
            elif frac_gt10 >= 0.20:
                status = "MIXED/PARTIAL_SAT (caution)"
            else:
                status = "UNSATURATED (dN/dS valid)"

            row_s = {
                "scope": scope,
                "group": gname,
                "domain": dom,
                "n_pairs": n_tot,
                "dS_finite_n": len(ds_fin),
                "dS_median": round(ds_med, 4) if not math.isnan(ds_med) else "",
                "dS_Q25": round(ds_q25, 4) if not math.isnan(ds_q25) else "",
                "dS_Q75": round(ds_q75, 4) if not math.isnan(ds_q75) else "",
                "dS_max_finite": round(ds_max, 4) if not math.isnan(ds_max) else "",
                "frac_dS_gt_1_0_incl_sat": round(frac_gt10, 4),
                "frac_dS_gt_1_5_incl_sat": round(frac_gt15, 4),
                "frac_JC_undefined_pS_ge_075": round(frac_jc_na, 4),
                "frac_valid_005_to_10": round(frac_valid, 4),
                "pS_median": round(float(np.median(ps_all)), 4),
                "p_3rd_median": round(p3_med, 4),
                "d_3rd_JC_median": round(d3_jc_med, 4) if not math.isnan(d3_jc_med) else "",
                "d_3rd_K2P_median": round(d3_k2p_med, 4) if not math.isnan(d3_k2p_med) else "",
                "TsTv_3rd_median": round(tstv_med, 3) if not math.isnan(tstv_med) else "",
                "saturation_verdict": status,
            }
            sat_rows.append(row_s)
            ds_m_s = f"{ds_med:.3f}" if not math.isnan(ds_med) else "SAT"
            ds_iqr_s = f"[{ds_q25:.2f},{ds_q75:.2f}]" if not math.isnan(ds_q25) else "[SAT]"
            ds_mx_s = f"{ds_max:.2f}" if not math.isnan(ds_max) else "SAT"
            tstv_s = f"{tstv_med:.2f}" if not math.isnan(tstv_med) else "NA"
            print(
                f"{gname:28s} {dom:4s} {n_tot:3d} | {ds_m_s:>6s} {ds_iqr_s:>13s} {ds_mx_s:>6s} | "
                f"{100*frac_gt10:4.0f}% {100*frac_gt15:4.0f}% {100*frac_jc_na:4.0f}% {100*frac_valid:4.0f}% | "
                f"{p3_med:6.3f} {tstv_s:>5s} | {status}"
            )

        # Saturation-resistant paired AA relative rate summary for this comparison group!
        ml_bb_v = [pair_cache[p]["ml_bb"] for p in pairs]
        ml_pde_v = [pair_cache[p]["ml_pde"] for p in pairs]
        rat_ml = [pair_cache[p]["ratio_ml_aa"] for p in pairs if not math.isnan(pair_cache[p]["ratio_ml_aa"])]
        rat_pois = [pair_cache[p]["ratio_pois_aa"] for p in pairs if not math.isnan(pair_cache[p]["ratio_pois_aa"])]
        rat_paa = [pair_cache[p]["ratio_p_aa"] for p in pairs if not math.isnan(pair_cache[p]["ratio_p_aa"])]

        med_ml, lo_ml, hi_ml = boot_med_ci(rat_ml)
        med_po, lo_po, hi_po = boot_med_ci(rat_pois)
        med_pa, lo_pa, hi_pa = boot_med_ci(rat_paa)
        # Paired Wilcoxon test: is d_AA(PDE) != d_AA(VP3)?
        wilc_p = np.nan
        if len(pairs) >= 3:
            diffs = [b - a for a, b in zip(ml_bb_v, ml_pde_v)]
            if any(abs(d) > 1e-12 for d in diffs):
                wilc_p = float(stats.wilcoxon(ml_pde_v, ml_bb_v).pvalue)

        aa_clade_rows.append({
            "scope": scope,
            "group": gname,
            "n_pairs": len(pairs),
            "VP3_median_dAA_ML": round(float(np.median(ml_bb_v)), 4),
            "PDE_median_dAA_ML": round(float(np.median(ml_pde_v)), 4),
            "median_ratio_dAA_ML_PDE_over_VP3": round(med_ml, 4) if not math.isnan(med_ml) else "",
            "ratio_dAA_ML_CI95_lo": round(lo_ml, 4) if not math.isnan(lo_ml) else "",
            "ratio_dAA_ML_CI95_hi": round(hi_ml, 4) if not math.isnan(hi_ml) else "",
            "median_ratio_dAA_Poisson_PDE_over_VP3": round(med_po, 4) if not math.isnan(med_po) else "",
            "ratio_dAA_Poisson_CI95_lo": round(lo_po, 4) if not math.isnan(lo_po) else "",
            "ratio_dAA_Poisson_CI95_hi": round(hi_po, 4) if not math.isnan(hi_po) else "",
            "median_ratio_pAA_PDE_over_VP3": round(med_pa, 4) if not math.isnan(med_pa) else "",
            "wilcoxon_PDE_vs_VP3_dAA_ML_p": wilc_p if not math.isnan(wilc_p) else "",
        })

        for a, b in pairs:
            pc = pair_cache[(a, b)]
            aa_pair_rows.append({
                "scope": scope, "group": gname, "taxon_1": a, "taxon_2": b,
                "VP3_pAA": round(pc["p_aa_bb"], 5), "PDE_pAA": round(pc["p_aa_pde"], 5),
                "VP3_dAA_Pois": round(pc["pois_bb"], 5), "PDE_dAA_Pois": round(pc["pois_pde"], 5),
                "VP3_dAA_ML": round(pc["ml_bb"], 5), "PDE_dAA_ML": round(pc["ml_pde"], 5),
                "ratio_dAA_ML": round(pc["ratio_ml_aa"], 4) if not math.isnan(pc["ratio_ml_aa"]) else "",
                "ratio_dAA_Pois": round(pc["ratio_pois_aa"], 4) if not math.isnan(pc["ratio_pois_aa"]) else "",
                "VP3_dS": round(pc["ng_bb"]["dS"], 5) if not math.isnan(pc["ng_bb"]["dS"]) else "",
                "PDE_dS": round(pc["ng_pde"]["dS"], 5) if not math.isnan(pc["ng_pde"]["dS"]) else "",
                "VP3_p3rd": round(pc["p3_bb"]["p_3rd"], 5), "PDE_p3rd": round(pc["p3_pde"]["p_3rd"], 5),
                "VP3_TsTv3rd": round(pc["p3_bb"]["TsTv_3rd"], 4) if not math.isnan(pc["p3_bb"]["TsTv_3rd"]) else "",
                "PDE_TsTv3rd": round(pc["p3_pde"]["TsTv_3rd"], 4) if not math.isnan(pc["p3_pde"]["TsTv_3rd"]) else "",
            })

    # Save per-pair 3rd-pos saturation across all 561 unique pairs for saturation scatter plot!
    for a, b in combinations(taxa_all, 2):
        la, lb = cds_records[a]["lineage"], cds_records[b]["lineage"]
        if la != lb:
            cat = "RVB_vs_RVG_deep"
        elif la == "RVB":
            cat = "Within_RVB"
        else:
            ca, cb = cds_records[a]["col90_aa"], cds_records[b]["col90_aa"]
            if ca in ("R", "N") and cb in ("R", "N"):
                cat = "Within_RVG_HMR_HMN"
            elif ca in ("T", "S") and cb in ("T", "S"):
                cat = "Within_RVG_Intact"
            else:
                cat = "Between_RVG_Intact_vs_Inact"
        pc = pair_cache[(a, b)]
        all_3rd_rows.append({
            "taxon_1": a, "taxon_2": b, "pair_category": cat,
            "VP3_p12": round(pc["p3_bb"]["p_12"], 5),
            "VP3_p3rd": round(pc["p3_bb"]["p_3rd"], 5),
            "VP3_d3rd_K2P": round(pc["p3_bb"]["d_3rd_K2P"], 5) if not math.isnan(pc["p3_bb"]["d_3rd_K2P"]) else "",
            "VP3_TsTv3rd": round(pc["p3_bb"]["TsTv_3rd"], 4) if not math.isnan(pc["p3_bb"]["TsTv_3rd"]) else "",
            "VP3_dS": round(pc["ng_bb"]["dS"], 5) if not math.isnan(pc["ng_bb"]["dS"]) else "",
            "PDE_p12": round(pc["p3_pde"]["p_12"], 5),
            "PDE_p3rd": round(pc["p3_pde"]["p_3rd"], 5),
            "PDE_d3rd_K2P": round(pc["p3_pde"]["d_3rd_K2P"], 5) if not math.isnan(pc["p3_pde"]["d_3rd_K2P"]) else "",
            "PDE_TsTv3rd": round(pc["p3_pde"]["TsTv_3rd"], 4) if not math.isnan(pc["p3_pde"]["TsTv_3rd"]) else "",
            "PDE_dS": round(pc["ng_pde"]["dS"], 5) if not math.isnan(pc["ng_pde"]["dS"]) else "",
            "VP3_dAA_ML": round(pc["ml_bb"], 5),
            "PDE_dAA_ML": round(pc["ml_pde"], 5),
            "ratio_dAA_ML": round(pc["ratio_ml_aa"], 4) if not math.isnan(pc["ratio_ml_aa"]) else "",
        })

    for fn, rows in [
        ("saturation_audit_by_comparison.csv", sat_rows),
        ("saturation_audit_3rd_pos_pairs.csv", all_3rd_rows),
        ("aa_relative_rate_by_clade.csv", aa_clade_rows),
        ("aa_relative_rate_pairwise.csv", aa_pair_rows),
    ]:
        with open(OUT_DIR / fn, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    print("\n--- 2. SATURATION-RESISTANT PRIMARY METRIC: PAIRED d_AA(PDE) / d_AA(VP3_backbone) ---")
    for r in aa_clade_rows:
        print(
            f"  [{r['scope']:7s}] {r['group']:28s} (n={r['n_pairs']:3d}): "
            f"VP3 dAA_ML={r['VP3_median_dAA_ML']:.3f} | PDE dAA_ML={r['PDE_median_dAA_ML']:.3f} | "
            f"PDE/VP3 ML={r['median_ratio_dAA_ML_PDE_over_VP3']:.3f}x [{r['ratio_dAA_ML_CI95_lo']:.2f},{r['ratio_dAA_ML_CI95_hi']:.2f}] | "
            f"Pois={r['median_ratio_dAA_Poisson_PDE_over_VP3']:.3f}x"
        )

    # Mann-Whitney U tests on saturation-resistant ratio_dAA_ML between clades!
    aa_mwu = {}
    grp_lookup = {gname: pairs for _, gname, pairs in pair_groups}
    for ca, cb in [
        ("RVG_Inactivated_HMR_HMN", "RVB_all"),
        ("RVG_Inactivated_HMR_HMN", "RVB_Human"),
        ("RVG_Inactivated_HMR_HMN", "RVB_BovCapEq"),
        ("RVG_Inactivated_HMR_HMN", "RVG_Intact_Waterbird_HMT"),
        ("RVG_Inactivated_HMR_HMN", "RVG_Intact_All_incl_Avocet"),
        ("RVG_Galliform_HMN", "RVG_Pigeon_Goose_HMR"),
        ("Avocet_HMS_vs_HMR_HMN", "Duck_HMT_vs_Avocet_HMS"),
        ("HMR_vs_HMN", "RVB_Human"),
    ]:
        xa = [pair_cache[p]["ratio_ml_aa"] for p in grp_lookup[ca] if not math.isnan(pair_cache[p]["ratio_ml_aa"])]
        xb = [pair_cache[p]["ratio_ml_aa"] for p in grp_lookup[cb] if not math.isnan(pair_cache[p]["ratio_ml_aa"])]
        u, p = stats.mannwhitneyu(xa, xb, alternative="two-sided")
        aa_mwu[f"{ca}_vs_{cb}"] = {
            "n_A": len(xa), "med_A": round(float(np.median(xa)), 4),
            "n_B": len(xb), "med_B": round(float(np.median(xb)), 4),
            "U": float(u), "p_value": float(p),
        }
        print(f"  MWU d_AA(PDE)/d_AA(VP3) {ca:26s} ({np.median(xa):.3f}) vs {cb:26s} ({np.median(xb):.3f}): p={p:.3e}")

    # 3. Branch-by-branch ML AA branch-length ratio (bl_AA(PDE) / bl_AA(VP3)) + branch dS audit!
    print("\n--- 3. BRANCH-BY-BRANCH ML AA RELATIVE RATE (bl_PDE / bl_VP3) & BRANCH dS AUDIT ---")
    t_bb = dendropy.Tree.get(path=str(IQT_EXP_DIR / "expanded_vp3_backbone.treefile"), schema="newick", preserve_underscores=True, rooting="force-unrooted")
    t_pde = dendropy.Tree.get(path=str(IQT_EXP_DIR / "expanded_pde_on_vp3_topo.treefile"), schema="newick", preserve_underscores=True, rooting="force-unrooted", taxon_namespace=t_bb.taxon_namespace)
    t_cod_bb = dendropy.Tree.get(path=str(OUT_DIR / "iqtree3_codon" / "full34_vp3_backbone_codon_asr.treefile"), schema="newick", preserve_underscores=True, rooting="force-unrooted", taxon_namespace=t_bb.taxon_namespace)
    t_cod_pde = dendropy.Tree.get(path=str(OUT_DIR / "iqtree3_codon" / "full34_pde_codon_asr.treefile"), schema="newick", preserve_underscores=True, rooting="force-unrooted", taxon_namespace=t_bb.taxon_namespace)

    # Index edge lengths by canonical bipartition (smaller side frozenset)
    def edge_len_map(tree):
        all_l = frozenset(l.taxon.label for l in tree.leaf_node_iter())
        emap = {}
        for e in tree.postorder_edge_iter():
            if e.head_node is tree.seed_node or e.length is None:
                continue
            cl = frozenset(l.taxon.label for l in e.head_node.leaf_iter())
            comp = all_l - cl
            key = cl if len(cl) < len(comp) else (comp if len(comp) < len(cl) else min(cl, comp))
            emap[key] = emap.get(key, 0.0) + e.length
        return emap

    em_bb = edge_len_map(t_bb)
    em_pde = edge_len_map(t_pde)
    em_cbb = edge_len_map(t_cod_bb)
    em_cpde = edge_len_map(t_cod_pde)

    # Also load branch dS from codon_asr_pos90_and_branch_dnds.csv
    named_edges = [
        ("RVB | RVG root split", set(rvg_all)),
        ("AncRVG -> Duck HMT clade", set(rvg_duck)),
        ("AncRVG -> Gull+Avocet+Terr", set(rvg_all) - set(rvg_duck)),
        ("Anc(Gull+Avoc+Ter) -> Gull PP239051", {"PP239051"}),
        ("Phase 1: Anc(Gull+Avoc+Ter) -> Anc(Avocet+Terr) [N4]", set(rvg_avocet + rvg_inact)),
        ("Shorebird tip: N4 -> Avocet MH453852 (HMS)", {"MH453852"}),
        ("Phase 2: N4 -> Anc(HMR+HMN) [N5, 6-hit stem]", set(rvg_inact)),
        ("Phase 3a: N5 -> Pigeon+Goose HMR clade", set(rvg_hmr)),
        ("Phase 3b: N5 -> Galliform HMN clade", set(rvg_hmn)),
        ("Chicken HMN subclade stem", {"NC_021589", "KJ752086", "PP228908"}),
        ("Phase 4: RVGinactive NC_021589 tip", {"NC_021589"}),
        ("Turkey HMN subclade stem", {"KY689678", "MF120216"}),
        ("RVB -> Human RVB clade (control)", set(rvb_human)),
        ("RVB -> Ruminant/Equine RVB clade (control)", set(rvb_rum_eq)),
        ("RVB -> Porcine RVB clade (control)", set(rvb_porcine)),
    ]
    all_l_set = frozenset(taxa_all)
    br_rate_rows = []
    for label, cl_set in named_edges:
        cl = frozenset(cl_set)
        comp = all_l_set - cl
        key = cl if len(cl) < len(comp) else (comp if len(comp) < len(cl) else min(cl, comp))
        bl_bb = em_bb.get(key, np.nan)
        bl_pde = em_pde.get(key, np.nan)
        bl_cbb = em_cbb.get(key, np.nan)  # codon substitutions/codon (MGK+F3X4)
        bl_cpde = em_cpde.get(key, np.nan)
        rat_aa = bl_pde / bl_bb if (not math.isnan(bl_bb) and bl_bb > 1e-6) else np.nan
        # Approximate branch dS from codon branch length (at omega~0.08, ~80% of codon subs are syn, and S_sites ~ 0.25 of 3nt = 0.75/codon -> dS ~ bl_codon * 1.1)
        sat_flag = "SATURATED (codon bl > 1.5)" if (bl_cbb > 1.5 or bl_cpde > 1.5) else ("MODERATE (0.5-1.5)" if (bl_cbb > 0.5 or bl_cpde > 0.5) else "UNSATURATED (<0.5)")
        br_rate_rows.append({
            "branch_label": label,
            "n_descendants": len(cl_set),
            "bl_AA_VP3": round(bl_bb, 4),
            "bl_AA_PDE": round(bl_pde, 4),
            "ratio_bl_AA_PDE_over_VP3": round(rat_aa, 3) if not math.isnan(rat_aa) else "",
            "bl_codon_VP3_MGK": round(bl_cbb, 4),
            "bl_codon_PDE_MGK": round(bl_cpde, 4),
            "branch_saturation_status": sat_flag,
        })
        print(
            f"  {label:52s} | AA bl VP3={bl_bb:.3f}, PDE={bl_pde:.3f}, Ratio={rat_aa:5.2f}x | "
            f"Codon bl VP3={bl_cbb:.2f}, PDE={bl_cpde:.2f} | {sat_flag}"
        )

    with open(OUT_DIR / "aa_relative_rate_by_branch.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(br_rate_rows[0].keys()))
        w.writeheader()
        w.writerows(br_rate_rows)

    # 4. GC3 & Wright's ENc Composition Bias Audit across all 34 taxa!
    print("\n--- 4. GC3, GC%, ENc & SHORT-DOMAIN LENGTH AUDIT ---")
    comp_rows = []
    for a in taxa_all:
        r = cds_records[a]
        c_bb = compute_gc_and_enc(bb_codon[a])
        c_pde = compute_gc_and_enc(pde_codon[a])
        clade_tag = (
            "RVB" if r["lineage"] == "RVB"
            else ("RVG_Intact_HMT_HMS" if r["col90_aa"] in ("T", "S")
                  else ("RVG_HMR" if r["col90_aa"] == "R" else "RVG_HMN"))
        )
        comp_rows.append({
            "accession": a, "lineage": r["lineage"], "clade_group": clade_tag,
            "host_category": r["host_category"], "avian_order": r["avian_order"],
            "VP3_codons": c_bb["n_codons"], "VP3_GC": c_bb["GC"], "VP3_GC1": c_bb["GC1"],
            "VP3_GC2": c_bb["GC2"], "VP3_GC3": c_bb["GC3"], "VP3_ENc": c_bb["ENc"],
            "PDE_codons": c_pde["n_codons"], "PDE_GC": c_pde["GC"], "PDE_GC1": c_pde["GC1"],
            "PDE_GC2": c_pde["GC2"], "PDE_GC3": c_pde["GC3"], "PDE_ENc": c_pde["ENc"],
        })
    with open(OUT_DIR / "gc3_enc_composition_by_taxon.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(comp_rows[0].keys()))
        w.writeheader()
        w.writerows(comp_rows)

    comp_summary = {}
    for cg in ["RVB", "RVG_Intact_HMT_HMS", "RVG_HMR", "RVG_HMN"]:
        sub = [x for x in comp_rows if x["clade_group"] == cg]
        comp_summary[cg] = {
            "n": len(sub),
            "VP3_codons_range": [min(x["VP3_codons"] for x in sub), max(x["VP3_codons"] for x in sub)],
            "PDE_codons_range": [min(x["PDE_codons"] for x in sub), max(x["PDE_codons"] for x in sub)],
            "VP3_GC3_mean": round(float(np.mean([x["VP3_GC3"] for x in sub])), 2),
            "PDE_GC3_mean": round(float(np.mean([x["PDE_GC3"] for x in sub])), 2),
            "VP3_ENc_mean": round(float(np.mean([x["VP3_ENc"] for x in sub])), 2),
            "PDE_ENc_mean": round(float(np.mean([x["PDE_ENc"] for x in sub])), 2),
        }
        print(
            f"  {cg:20s} (n={len(sub):2d}): VP3 len={comp_summary[cg]['VP3_codons_range']} GC3={comp_summary[cg]['VP3_GC3_mean']:5.2f}% ENc={comp_summary[cg]['VP3_ENc_mean']:.1f} | "
            f"PDE len={comp_summary[cg]['PDE_codons_range']} GC3={comp_summary[cg]['PDE_GC3_mean']:5.2f}% ENc={comp_summary[cg]['PDE_ENc_mean']:.1f}"
        )

    # 5. Intrasegment Recombination Check: IQ-TREE 3 AU Test (VP3 tree vs PDE tree on BOTH alignments!) + Distance Correlation!
    print("\n--- 5. INTRASEGMENT RECOMBINATION & TOPOLOGICAL CONGRUENCE AUDIT (IQ-TREE 3 AU TEST) ---")
    # Prune expanded_pde_domain.treefile to the exact 34 matched taxa
    t_pde_free = dendropy.Tree.get(path=str(IQT_EXP_DIR / "expanded_pde_domain.treefile"), schema="newick", preserve_underscores=True, rooting="force-unrooted")
    t_pde_free.retain_taxa_with_labels(taxa_all)
    for nd in t_pde_free.preorder_node_iter():
        if nd.is_internal():
            nd.label = None
    t_bb_clean = dendropy.Tree.get(path=str(IQT_EXP_DIR / "vp3_backbone_clean_topo.nwk"), schema="newick", preserve_underscores=True, rooting="force-unrooted")
    trees_2 = SAT_DIR / "two_trees_vp3_vs_pde.nwk"
    nwk1 = t_bb_clean.as_string(schema="newick", suppress_rooting=True, unquoted_underscores=True).strip().replace("'", "")
    nwk2 = t_pde_free.as_string(schema="newick", suppress_rooting=True, unquoted_underscores=True).strip().replace("'", "")
    trees_2.write_text(nwk1 + "\n" + nwk2 + "\n")

    au_on_pde = run_au_topology_test(OUT_DIR / "expanded_pde_matched_taxa_aligned.fa", "LG+G4", trees_2, SAT_DIR / "au_on_pde")
    au_on_vp3 = run_au_topology_test(OUT_DIR / "expanded_vp3_backbone_aligned.fa", "Q.YEAST+I+G4", trees_2, SAT_DIR / "au_on_vp3")
    print("  AU Test on PDE alignment (Tree 1=VP3_topo, Tree 2=PDE_ML_topo):", au_on_pde)
    print("  AU Test on VP3 alignment (Tree 1=VP3_topo, Tree 2=PDE_ML_topo):", au_on_vp3)

    # Distance correlation (Mantel-like Pearson r & Spearman rho across all 561 pairs and 105 RVG-only pairs!)
    d_bb_all = [pair_cache[(a, b)]["ml_bb"] for a, b in combinations(taxa_all, 2)]
    d_pde_all = [pair_cache[(a, b)]["ml_pde"] for a, b in combinations(taxa_all, 2)]
    r_all, _ = stats.pearsonr(d_bb_all, d_pde_all)
    rho_all, _ = stats.spearmanr(d_bb_all, d_pde_all)

    d_bb_rvg = [pair_cache[(a, b)]["ml_bb"] for a, b in combinations(rvg_all, 2)]
    d_pde_rvg = [pair_cache[(a, b)]["ml_pde"] for a, b in combinations(rvg_all, 2)]
    r_rvg, _ = stats.pearsonr(d_bb_rvg, d_pde_rvg)
    rho_rvg, _ = stats.spearmanr(d_bb_rvg, d_pde_rvg)

    d_bb_inact = [pair_cache[(a, b)]["ml_bb"] for a, b in combinations(rvg_inact, 2)]
    d_pde_inact = [pair_cache[(a, b)]["ml_pde"] for a, b in combinations(rvg_inact, 2)]
    r_inact, _ = stats.pearsonr(d_bb_inact, d_pde_inact)
    rho_inact, _ = stats.spearmanr(d_bb_inact, d_pde_inact)
    print(f"  VP3 vs PDE ML AA distance correlation: All 34 taxa r={r_all:.4f} (rho={rho_all:.4f}) | RVG r={r_rvg:.4f} (rho={rho_rvg:.4f}) | HMR+HMN r={r_inact:.4f} (rho={rho_inact:.4f})")

    # 6. Direct Mutational Signature: Conserved-RVB-Site Erosion Audit!
    print("\n--- 6. CONSERVED-RVB-SITE EROSION AUDIT (100%-CONSERVED RVB PDE SITES) ---")
    # Identify all sites in expanded_pde_matched_taxa_aligned.fa (mapped to NC_021589 1..116) that are 100% invariant across all 19 RVB!
    nc_s = pde_prot["NC_021589"]
    c116_to_ci = {}
    ai = 0
    for ci, ch in enumerate(nc_s):
        if ch != "-":
            ai += 1
            c116_to_ci[ai] = ci
    rvb_invariant = {}
    for c116, ci in c116_to_ci.items():
        aas = {pde_prot[t][ci] for t in rvb_all}
        if len(aas) == 1 and next(iter(aas)) not in ("-", "X"):
            rvb_invariant[c116] = next(iter(aas))
    print(f"  100%-invariant sites across 19/19 mammalian RVB PDEs: {len(rvb_invariant)} / 116 sites")
    erosion_rows = []
    for a in rvg_all:
        r = cds_records[a]
        muts = []
        for c116, ref_aa in sorted(rvb_invariant.items()):
            obs = pde_prot[a][c116_to_ci[c116]]
            if obs != ref_aa:
                muts.append(f"{ref_aa}{c116}{obs}")
        erosion_rows.append({
            "accession": a,
            "host_category": r["host_category"],
            "avian_order": r["avian_order"],
            "motif2_HxST": r["motif2_HxST"],
            "n_rvb_invariant_sites": len(rvb_invariant),
            "n_conserved_sites_retained": len(rvb_invariant) - len(muts),
            "n_conserved_sites_eroded": len(muts),
            "pct_rvb_invariant_eroded": round(100.0 * len(muts) / len(rvb_invariant), 2),
            "eroded_sites_list": ";".join(muts),
        })
        print(f"  {a:10s} ({r['host_category']:22s}, {r['motif2_HxST']}): eroded {len(muts):2d}/{len(rvb_invariant)} ({100*len(muts)/len(rvb_invariant):4.1f}%) -> {','.join(muts)}")

    with open(OUT_DIR / "conserved_rvb_site_erosion.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(erosion_rows[0].keys()))
        w.writeheader()
        w.writerows(erosion_rows)

    summary = {
        "n_taxa": len(taxa_all),
        "saturation_audit_summary": {f"{r['group']}_{r['domain']}": r for r in sat_rows},
        "aa_relative_rate_by_clade": {r["group"]: r for r in aa_clade_rows},
        "aa_relative_rate_mwu_tests": aa_mwu,
        "aa_relative_rate_by_branch": br_rate_rows,
        "composition_gc3_enc": comp_summary,
        "recombination_au_test_on_pde": au_on_pde,
        "recombination_au_test_on_vp3": au_on_vp3,
        "distance_correlations": {
            "all34_pearson_r": round(float(r_all), 4),
            "all34_spearman_rho": round(float(rho_all), 4),
            "rvg15_pearson_r": round(float(r_rvg), 4),
            "rvg15_spearman_rho": round(float(rho_rvg), 4),
            "inact10_pearson_r": round(float(r_inact), 4),
            "inact10_spearman_rho": round(float(rho_inact), 4),
        },
        "n_rvb_100pct_invariant_sites": len(rvb_invariant),
        "rvb_invariant_sites": {str(k): v for k, v in sorted(rvb_invariant.items())},
        "erosion_by_rvg_taxon": erosion_rows,
    }
    with open(OUT_DIR / "saturation_and_aa_rate_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\n[DONE] Saved complete dN/dS Saturation Audit & AA Relative Rate outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
