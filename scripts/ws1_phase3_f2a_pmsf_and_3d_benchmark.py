#!/usr/bin/env python3
"""
[WS1-F2a] Complete 2x2 Alignment x Substitution-Model Grid (MAFFT-L-INS-i x LG+C20+F+G PMSF)
          + Reproducible 15-Pair 3D Structural MSA Benchmark (US-align <5 A Ca pairs)

Outputs -> results/ws1_phylogenetics/05_phase3_followups/ws1_f2a_pmsf_and_3d_benchmark/
"""

import json
import os
import re
import subprocess
import sys
import time
from itertools import combinations
from pathlib import Path

import dendropy
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from ws1_phylo_utils import (  # noqa: E402
    get_tree_splits_with_support,
    load_clade_meta,
    normalized_rf,
    parse_iqtree_report,
    score_all_7_bipartitions,
)

WS1_DIR = REPO_ROOT / "results" / "ws1_phylogenetics"
OUT_DIR = WS1_DIR / "05_phase3_followups" / "ws1_f2a_pmsf_and_3d_benchmark"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CLADE_STRUCT_REPS = {
    "Embeco": {
        "struct_name": "4Z5V",
        "pdb_path": "results/ws3_structures/pdb_refs/4Z5V_MHV_NS2.pdb",
        "tip_id": "AY700211_-_nonstructural_protein_2a_CDS",
    },
    "RVA": {
        "struct_name": "4RPT",
        "pdb_path": "results/ws3_structures/pdb_refs/4RPT_RVA_VP3.pdb",
        "tip_id": "MK292705",
    },
    "Merbeco": {
        "struct_name": "AncMERS_Core",
        "pdb_path": "original_data/structural_models/AncMERS_Core_ranked_0.pdb",
        "tip_id": "NeoCoV_5038",
    },
    "ToV": {
        "struct_name": "AncToV",
        "pdb_path": "original_data/structural_models/AncToV_ranked_0.pdb",
        "tip_id": "Antelope_ToV",
    },
    "RVBG": {
        "struct_name": "AncRVB",
        "pdb_path": "original_data/structural_models/AncRVB_ranked_0.pdb",
        "tip_id": "LC185664",
    },
    "AlphaCoV": {
        "struct_name": "AncAlphaCoV_Core",
        "pdb_path": "original_data/structural_models/AncAlphaCoV_Core_ranked_0.pdb",
        "tip_id": "KY370045_-_Orf2",
    },
}


def extract_pdb_ca_seq(pdb_path: Path) -> str:
    parser = PDBParser(QUIET=True)
    st = parser.get_structure("s", str(pdb_path))
    ch = next(st.get_chains())
    res = [r for r in ch.get_residues() if r.id[0] == " " and "CA" in r]
    return "".join(seq1(r.resname) for r in res)


def map_pdb_to_tip(pdb_seq: str, tip_seq: str) -> tuple:
    """
    Semi-global (free end gaps on tip_seq) BLOSUM62 alignment mapping 0-based
    PDB residue index -> 0-based raw tip residue index.
    Returns (pdb_to_tip_dict, audit_stats).
    """
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    # Allow free terminal overhangs on the longer full-length tip sequence
    aligner.query_end_gap_score = 0.0
    aligner.target_end_gap_score = -10.0

    aln = aligner.align(pdb_seq, tip_seq)[0]
    q_blocks, t_blocks = aln.aligned
    p2t = {}
    matches = 0
    for (qs, qe), (ts, te) in zip(q_blocks, t_blocks):
        for pi, ti in zip(range(qs, qe), range(ts, te)):
            p2t[pi] = ti
            if pdb_seq[pi] == tip_seq[ti]:
                matches += 1
    audit = {
        "pdb_len": len(pdb_seq),
        "tip_len": len(tip_seq),
        "mapped_pdb_residues": len(p2t),
        "pdb_coverage_pct": round(100.0 * len(p2t) / len(pdb_seq), 2),
        "identity_count": matches,
        "identity_pct": round(100.0 * matches / len(pdb_seq), 2),
        "unmapped_pdb_residues": len(pdb_seq) - len(p2t),
    }
    return p2t, audit


def run_usalign_pair(pdb1: Path, pdb2: Path) -> dict:
    """Run `USalign pdb1 pdb2 -mol prot -ter 1 -outfmt 0` and parse <5 A Ca residue pairs."""
    cmd = ["USalign", str(pdb1), str(pdb2), "-mol", "prot", "-ter", "1", "-outfmt", "0"]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out = proc.stdout

    m_aln = re.search(r"Aligned length=\s*(\d+),\s*RMSD=\s*([\d.]+),\s*Seq_ID=[^=]+=\s*([\d.]+)", out)
    tms = [float(x) for x in re.findall(r"TM-score=\s*([\d.]+)", out)]
    lines = out.splitlines()
    marker_idx = next(i for i, l in enumerate(lines) if '":" denotes residue pairs' in l)
    seq1_aln = lines[marker_idx + 1].strip()
    mid_line = lines[marker_idx + 2]
    seq2_aln = lines[marker_idx + 3].strip()
    # Pad mid_line on the right if trailing spaces were stripped
    if len(mid_line) < len(seq1_aln):
        mid_line = mid_line.ljust(len(seq1_aln))

    assert len(seq1_aln) == len(seq2_aln) == len(mid_line), (
        f"USalign alignment line length mismatch for {pdb1.name} vs {pdb2.name}"
    )

    pairs_lt5 = set()
    pairs_all_aligned = set()
    i1 = -1
    i2 = -1
    for c1, cm, c2 in zip(seq1_aln, mid_line, seq2_aln):
        if c1 != "-":
            i1 += 1
        if c2 != "-":
            i2 += 1
        if c1 != "-" and c2 != "-":
            pairs_all_aligned.add((i1, i2))
            if cm == ":":
                pairs_lt5.add((i1, i2))

    return {
        "aligned_length": int(m_aln.group(1)),
        "rmsd": float(m_aln.group(2)),
        "seq_id_usalign": float(m_aln.group(3)),
        "tm_norm_1": tms[0] if len(tms) > 0 else None,
        "tm_norm_2": tms[1] if len(tms) > 1 else None,
        "pairs_lt5_pdb": pairs_lt5,
        "pairs_all_pdb": pairs_all_aligned,
        "n_pairs_lt5": len(pairs_lt5),
    }


def extract_msa_tip_pairs(msa_path: Path, tip1: str, tip2: str, raw_seqs: dict) -> tuple:
    """
    Extract all non-gap, non-X residue index pairs (pos_in_raw_tip1, pos_in_raw_tip2)
    aligned in the same column of `msa_path`.
    Verifies degapped no-X sequence matches `raw_seqs` exactly!
    """
    recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(msa_path), "fasta")}
    s1 = recs[tip1]
    s2 = recs[tip2]
    assert len(s1) == len(s2)
    deg1 = s1.replace("-", "").replace("X", "")
    deg2 = s2.replace("-", "").replace("X", "")
    assert deg1 == raw_seqs[tip1], f"Raw sequence mismatch for {tip1} in {msa_path}"
    assert deg2 == raw_seqs[tip2], f"Raw sequence mismatch for {tip2} in {msa_path}"

    pairs = set()
    i1 = -1
    i2 = -1
    for c1, c2 in zip(s1, s2):
        valid1 = c1 not in ("-", "X")
        valid2 = c2 not in ("-", "X")
        if valid1:
            i1 += 1
        if valid2:
            i2 += 1
        if valid1 and valid2:
            pairs.add((i1, i2))
    return pairs


def find_catalytic_h_positions(seq: str) -> tuple:
    """
    Identify the two conserved catalytic His positions (Motif #1 Hx[ST] and Motif #2 Hx[ST])
    separated by 70..105 aa in a 2H-PDE sequence.
    """
    hits = [m.start() for m in re.finditer(r"H[A-Z][ST][ILVFMVA]", seq)]
    for i, p1 in enumerate(hits):
        for p2 in hits[i + 1 :]:
            if 68 <= (p2 - p1) <= 105:
                return p1, p2
    raise RuntimeError(f"Could not locate canonical Hx[ST] pair in seq: {seq[:80]}...")


def run_part1_3d_msa_benchmark():
    print("=== [WS1-F2a Part 1] 15-Pair 3D Structural MSA Benchmark (US-align <5 A) ===", flush=True)
    raw_seqs = {
        r.id: str(r.seq).upper()
        for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")
    }

    # Map all 6 structural reps -> extant clade tips + verify catalytic His coordinates
    pdb_seqs = {}
    pdb_to_tip = {}
    tip_domain_set = {}
    mapping_audit = {}
    catalytic_h = {}

    for cname, info in CLADE_STRUCT_REPS.items():
        pdb_path = REPO_ROOT / info["pdb_path"]
        pseq = extract_pdb_ca_seq(pdb_path)
        tseq = raw_seqs[info["tip_id"]]
        p2t, audit = map_pdb_to_tip(pseq, tseq)
        pdb_seqs[cname] = pseq
        pdb_to_tip[cname] = p2t
        tip_domain_set[cname] = set(p2t.values())
        h1, h2 = find_catalytic_h_positions(tseq)
        catalytic_h[cname] = (h1, h2)
        audit["struct_name"] = info["struct_name"]
        audit["pdb_path"] = info["pdb_path"]
        audit["tip_id"] = info["tip_id"]
        audit["tip_cat_H1_0idx"] = h1
        audit["tip_cat_H1_motif"] = tseq[h1 : h1 + 4]
        audit["tip_cat_H2_0idx"] = h2
        audit["tip_cat_H2_motif"] = tseq[h2 : h2 + 4]
        mapping_audit[cname] = audit
        print(
            f"  {cname:9s} ({info['struct_name']:16s}) -> {info['tip_id'][:35]:35s} | "
            f"cov={audit['pdb_coverage_pct']:5.1f}% id={audit['identity_pct']:5.1f}% | "
            f"M1={audit['tip_cat_H1_motif']}@{h1+1}, M2={audit['tip_cat_H2_motif']}@{h2+1}",
            flush=True,
        )

    msas = {
        "Deposited_ViralPDEs_Geneious": REPO_ROOT / "original_data" / "phylogenetics" / "ViralPDEs.fasta",
        "MAFFT_LINSi_untrimmed": WS1_DIR / "02_denovo_alignments" / "alignments" / "ViralPDEs_mafft_linsi.fasta",
        "FAMSA_untrimmed": WS1_DIR / "02_denovo_alignments" / "alignments" / "ViralPDEs_famsa.fasta",
    }

    clade_order = ["Embeco", "AlphaCoV", "Merbeco", "ToV", "RVA", "RVBG"]
    usalign_pair_cache = {}
    detail_rows = []

    for c1, c2 in combinations(clade_order, 2):
        i1 = CLADE_STRUCT_REPS[c1]
        i2 = CLADE_STRUCT_REPS[c2]
        ua = run_usalign_pair(REPO_ROOT / i1["pdb_path"], REPO_ROOT / i2["pdb_path"])

        # Project <5 A PDB pairs onto tip residue pairs
        ref_lt5_tip = set()
        for p1, p2 in ua["pairs_lt5_pdb"]:
            if p1 in pdb_to_tip[c1] and p2 in pdb_to_tip[c2]:
                ref_lt5_tip.add((pdb_to_tip[c1][p1], pdb_to_tip[c2][p2]))

        pair_label = f"{c1}_vs_{c2}"
        pair_cat = "CoV_vs_CoV" if ({c1, c2}.issubset({"Embeco", "AlphaCoV", "Merbeco"})) else "Deep_interfamily_or_ToV"
        usalign_pair_cache[pair_label] = {
            "clade1": c1,
            "clade2": c2,
            "struct1": i1["struct_name"],
            "struct2": i2["struct_name"],
            "pair_category": pair_cat,
            "usalign_aligned_len": ua["aligned_length"],
            "usalign_rmsd": ua["rmsd"],
            "usalign_tm_norm_1": ua["tm_norm_1"],
            "usalign_tm_norm_2": ua["tm_norm_2"],
            "n_ref_lt5_pdb": ua["n_pairs_lt5"],
            "n_ref_lt5_mapped_tip": len(ref_lt5_tip),
        }

        h1_a, h2_a = catalytic_h[c1]
        h1_b, h2_b = catalytic_h[c2]
        m1_in_3d = (h1_a, h1_b) in ref_lt5_tip
        m2_in_3d = (h2_a, h2_b) in ref_lt5_tip

        for msa_name, msa_path in msas.items():
            msa_all = extract_msa_tip_pairs(msa_path, i1["tip_id"], i2["tip_id"], raw_seqs)
            # Pairs where BOTH residues belong to the structurally modeled domains
            msa_dom = {
                (a, b) for (a, b) in msa_all
                if a in tip_domain_set[c1] and b in tip_domain_set[c2]
            }
            tp = len(msa_all & ref_lt5_tip)
            recall = tp / len(ref_lt5_tip) if ref_lt5_tip else 0.0
            prec_dom = tp / len(msa_dom) if msa_dom else 0.0
            prec_full = tp / len(msa_all) if msa_all else 0.0
            f1_dom = (2 * recall * prec_dom / (recall + prec_dom)) if (recall + prec_dom) > 0 else 0.0

            detail_rows.append({
                "msa": msa_name,
                "pair": pair_label,
                "clade1": c1,
                "clade2": c2,
                "struct1": i1["struct_name"],
                "struct2": i2["struct_name"],
                "pair_category": pair_cat,
                "usalign_rmsd": ua["rmsd"],
                "usalign_tm_max": round(max(ua["tm_norm_1"], ua["tm_norm_2"]), 5),
                "n_3d_lt5_pairs": len(ref_lt5_tip),
                "n_msa_domain_pairs": len(msa_dom),
                "n_msa_all_pairs": len(msa_all),
                "n_exact_matches": tp,
                "recall_pct": round(100.0 * recall, 2),
                "precision_domain_pct": round(100.0 * prec_dom, 2),
                "precision_full_pct": round(100.0 * prec_full, 2),
                "f1_domain_pct": round(100.0 * f1_dom, 2),
                "motif1_H_aligned_in_3d": m1_in_3d,
                "motif1_H_aligned_in_msa": (h1_a, h1_b) in msa_all,
                "motif2_H_aligned_in_3d": m2_in_3d,
                "motif2_H_aligned_in_msa": (h2_a, h2_b) in msa_all,
            })

    df_det = pd.DataFrame(detail_rows)
    df_det.to_csv(OUT_DIR / "benchmark_15pair_3d_msa_details.csv", index=False)

    # Summary table per MSA
    sum_rows = []
    for msa_name in msas.keys():
        sub = df_det[df_det["msa"] == msa_name]
        sub_deep = sub[sub["pair_category"] != "CoV_vs_CoV"]
        sum_rows.append({
            "msa": msa_name,
            "n_pairs": len(sub),
            "mean_recall_pct": round(float(sub["recall_pct"].mean()), 2),
            "median_recall_pct": round(float(sub["recall_pct"].median()), 2),
            "min_recall_pct": round(float(sub["recall_pct"].min()), 2),
            "max_recall_pct": round(float(sub["recall_pct"].max()), 2),
            "mean_precision_domain_pct": round(float(sub["precision_domain_pct"].mean()), 2),
            "mean_precision_full_pct": round(float(sub["precision_full_pct"].mean()), 2),
            "mean_f1_domain_pct": round(float(sub["f1_domain_pct"].mean()), 2),
            "deep_12pair_mean_recall_pct": round(float(sub_deep["recall_pct"].mean()), 2),
            "deep_12pair_mean_f1_pct": round(float(sub_deep["f1_domain_pct"].mean()), 2),
            "motif1_H_concordant_of_15": int(sub["motif1_H_aligned_in_msa"].sum()),
            "motif2_H_concordant_of_15": int(sub["motif2_H_aligned_in_msa"].sum()),
            "both_motifs_concordant_of_15": int(
                (sub["motif1_H_aligned_in_msa"] & sub["motif2_H_aligned_in_msa"]).sum()
            ),
        })
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(OUT_DIR / "benchmark_15pair_3d_msa_summary.csv", index=False)

    payload = {
        "usalign_command_template": "USalign <pdb1> <pdb2> -mol prot -ter 1 -outfmt 0",
        "distance_threshold_angstrom": 5.0,
        "clade_structure_mapping_audit": mapping_audit,
        "usalign_15_pairs": usalign_pair_cache,
        "summary_by_msa": sum_rows,
    }
    (OUT_DIR / "benchmark_15pair_3d_msa_summary.json").write_text(
        json.dumps(payload, indent=2), encoding="utf-8"
    )
    print("\n--- 15-Pair 3D MSA Benchmark Summary ---")
    print(df_sum.to_string(index=False), flush=True)


def run_part2_mafft_pmsf():
    print("\n=== [WS1-F2a Part 2] IQ-TREE 3 LG+C20+F+G PMSF on ViralPDEs_mafft_linsi.fasta (-T 3) ===", flush=True)
    pmsf_dir = OUT_DIR / "mafft_linsi_LGC20FG_pmsf"
    pmsf_dir.mkdir(parents=True, exist_ok=True)
    prefix = pmsf_dir / "mafft_linsi_LGC20FG_pmsf"
    msa_path = WS1_DIR / "02_denovo_alignments" / "alignments" / "ViralPDEs_mafft_linsi.fasta"
    guide_tree = WS1_DIR / "02_denovo_alignments" / "iqtree3" / "mafft_linsi_untrimmed" / "mafft_linsi_untrimmed.treefile"

    if (prefix.with_suffix(".treefile")).exists() and (prefix.with_suffix(".iqtree")).exists():
        print(f"  [SKIP] Already completed: {prefix}.treefile", flush=True)
    else:
        cmd = [
            "iqtree3",
            "-s", str(msa_path),
            "-st", "AA",
            "-m", "LG+C20+F+G",
            "-ft", str(guide_tree),
            "-B", "1000",
            "-alrt", "1000",
            "-bnni",
            "-wbtl",
            "-T", "3",
            "--seed", "2024",
            "-pre", str(prefix),
            "-redo",
        ]
        print(f"  [RUN] {' '.join(cmd)}", flush=True)
        t0 = time.time()
        proc = subprocess.run(cmd, capture_output=True, text=True)
        dt = time.time() - t0
        if proc.returncode != 0:
            print(f"  [FAIL] rc={proc.returncode} after {dt:.1f}s\nSTDERR:\n{proc.stderr[-2000:]}", flush=True)
            raise RuntimeError("IQ-TREE 3 MAFFT-L-INS-i PMSF failed")
        print(f"  [DONE] Completed in {dt:.1f}s", flush=True)

    # Assemble complete 2x2 Alignment x Substitution-Model grid summary
    meta = load_clade_meta(str(WS1_DIR / "metadata" / "clade_definitions.json"))
    grid_specs = [
        (
            "Geneious_deposited_MFP",
            "Deposited_Geneious",
            "Site-homogeneous MFP",
            WS1_DIR / "01_reinferred_trees" / "ViralPDEs" / "ViralPDEs_mfp",
        ),
        (
            "Geneious_deposited_LGC20FG_PMSF",
            "Deposited_Geneious",
            "Site-heterogeneous LG+C20+F+G PMSF",
            WS1_DIR / "01_reinferred_trees" / "ViralPDEs_LGC20FG" / "ViralPDEs_LGC20FG_pmsf",
        ),
        (
            "MAFFT_LINSi_untrimmed_MFP",
            "MAFFT_LINSi_untrimmed",
            "Site-homogeneous MFP",
            WS1_DIR / "02_denovo_alignments" / "iqtree3" / "mafft_linsi_untrimmed" / "mafft_linsi_untrimmed",
        ),
        (
            "MAFFT_LINSi_untrimmed_LGC20FG_PMSF",
            "MAFFT_LINSi_untrimmed",
            "Site-heterogeneous LG+C20+F+G PMSF",
            prefix,
        ),
    ]

    tns = dendropy.TaxonNamespace()
    t_ref_pmsf = dendropy.Tree.get(
        path=str(WS1_DIR / "01_reinferred_trees" / "ViralPDEs_LGC20FG" / "ViralPDEs_LGC20FG_pmsf.treefile"),
        schema="newick",
        preserve_underscores=True,
        taxon_namespace=tns,
    )
    t_ref_mafft_mfp = dendropy.Tree.get(
        path=str(guide_tree),
        schema="newick",
        preserve_underscores=True,
        taxon_namespace=tns,
    )

    rows = []
    for name, aln_label, model_class, pref in grid_specs:
        iq_rep = parse_iqtree_report(str(pref.with_suffix(".iqtree")))
        sc7 = score_all_7_bipartitions(str(pref.with_suffix(".treefile")), meta)
        t_cur = dendropy.Tree.get(
            path=str(pref.with_suffix(".treefile")),
            schema="newick",
            preserve_underscores=True,
            taxon_namespace=tns,
        )
        _, _, nrf_vs_geneious_pmsf = normalized_rf(t_cur, t_ref_pmsf)
        _, _, nrf_vs_mafft_mfp = normalized_rf(t_cur, t_ref_mafft_mfp)

        row = {
            "cell_name": name,
            "alignment": aln_label,
            "model_class": model_class,
            "iqtree_model": iq_rep["best_model"],
            "n_sites": iq_rep["n_sites"],
            "logL": iq_rep["logL"],
            "BIC": iq_rep["BIC"],
            "tree_length": iq_rep["tree_length"],
            "wall_time_sec": iq_rep["wall_time_sec"],
            "norm_rf_vs_geneious_pmsf": round(nrf_vs_geneious_pmsf, 4),
            "norm_rf_vs_mafft_mfp": round(nrf_vs_mafft_mfp, 4),
            "embeco_alpha_relationship": sc7["embeco_alpha_relationship"],
            "backbone_5clade": "; ".join(f"{p} [{l}]" for p, l, _ in sc7["backbone_5clade_splits"]),
        }
        for bname in ["Merbeco", "RVA+MH285839", "RVBG", "ToV", "AlphaCoV", "Embeco", "Embeco+AlphaCoV"]:
            b = sc7["bipartitions"][bname]
            row[f"{bname}_present"] = b["present"]
            row[f"{bname}_label"] = b["label"]
            row[f"{bname}_sh_alrt"] = b["sh_alrt"]
            row[f"{bname}_boot"] = b["boot"]
        rows.append(row)

    df_grid = pd.DataFrame(rows)
    df_grid.to_csv(OUT_DIR / "grid_2x2_alignment_x_model_summary.csv", index=False)
    (OUT_DIR / "grid_2x2_summary.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")

    print("\n--- Complete 2x2 Alignment x Model Grid ---")
    cols_show = [
        "cell_name", "iqtree_model", "logL", "BIC",
        "Merbeco_label", "RVA+MH285839_label", "RVBG_label", "ToV_label",
        "AlphaCoV_label", "Embeco_label", "Embeco+AlphaCoV_label", "embeco_alpha_relationship",
    ]
    print(df_grid[cols_show].to_string(index=False), flush=True)


if __name__ == "__main__":
    run_part1_3d_msa_benchmark()
    run_part2_mafft_pmsf()
