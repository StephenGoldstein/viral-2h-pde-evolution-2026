#!/usr/bin/env python3
"""
WS1 Step 2: De novo alignment sensitivity analysis on ViralPDEs.fasta.
1. Recovers raw unaligned sequences by stripping all '-' and terminal 'X' padding
   (25,474 of 25,477 'X' chars; explicitly preserving the 3 genuine internal ambiguous
   codons in OM480511_-_Orf2 to avoid introducing artificial 3-aa deletions).
2. Realigns de novo using:
   - MAFFT-L-INS-i (mafft --localpair --maxiterate 1000 --thread 4)
   - FAMSA (famsa -t 4)
3. Evaluates BOTH untrimmed and trimAl-trimmed (-automated1 and -gt 0.5) MSAs
   (6 de novo alignments total).
4. Runs IQ-TREE 3.1.4 (-m MFP -B 1000 -alrt 1000 -bnni -T 4 --seed 2024) on each.
5. Scores all 7 key bipartitions, Embeco-vs-AlphaCoV relationship, 5-clade backbone,
   and RF distance vs deposited & MFP trees on the manual Geneious alignment.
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
    score_all_7_bipartitions,
    parse_iqtree_report,
    normalized_rf,
)

PHY_DIR = "original_data/phylogenetics"
OUT_DIR = "results/ws1_phylogenetics/02_denovo_alignments"
os.makedirs(OUT_DIR, exist_ok=True)


def prepare_unaligned_fasta():
    clade_meta = load_clade_meta()
    recs = list(SeqIO.parse(os.path.join(PHY_DIR, "ViralPDEs.fasta"), "fasta"))
    out_fa = os.path.join(OUT_DIR, "ViralPDEs_unaligned_raw.fasta")

    len_rows = []
    total_x_before = 0
    total_x_after = 0
    with open(out_fa, "w") as fh:
        for r in recs:
            orig = str(r.seq).upper()
            total_x_before += orig.count("X")
            raw = orig.replace("-", "").strip("X")
            total_x_after += raw.count("X")
            fh.write(f">{r.id}\n{raw}\n")
            len_rows.append({
                "seq_id": r.id,
                "clade": clade_meta["taxon_to_clade"][r.id],
                "aligned_len": len(orig),
                "raw_len": len(raw),
                "terminal_X_removed": orig.count("X") - raw.count("X"),
                "internal_X_preserved": raw.count("X"),
            })
    df_len = pd.DataFrame(len_rows)
    df_len.to_csv(os.path.join(OUT_DIR, "unaligned_sequence_lengths.csv"), index=False)
    print(f"[INFO] Wrote {len(recs)} unaligned seqs to {out_fa}: removed {total_x_before - total_x_after} terminal 'X' padding chars; preserved {total_x_after} internal 'X' chars.", flush=True)
    return out_fa


def run_cmd(cmd, label, stdout_to=None):
    print(f"[RUN ] {label}: {' '.join(cmd)}", flush=True)
    t0 = time.time()
    if stdout_to:
        with open(stdout_to, "w") as out_fh:
            proc = subprocess.run(cmd, stdout=out_fh, stderr=subprocess.PIPE, text=True)
    else:
        proc = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    if proc.returncode != 0:
        print(f"[FAIL] {label} (rc={proc.returncode}) after {dt:.1f}s", flush=True)
        print("STDERR:\n", proc.stderr[-2000:], flush=True)
        raise RuntimeError(f"Command failed: {label}")
    print(f"[DONE] {label} in {dt:.1f}s", flush=True)


def check_msa(path):
    recs = list(SeqIO.parse(path, "fasta"))
    lens = {len(r.seq) for r in recs}
    assert len(recs) == 173, f"{path}: expected 173 seqs, got {len(recs)}"
    assert len(lens) == 1, f"{path}: unequal sequence lengths {lens}"
    ncols = next(iter(lens))
    gaps = sum(str(r.seq).count("-") for r in recs) / (len(recs) * ncols) * 100.0
    xs = sum(str(r.seq).upper().count("X") for r in recs)
    return len(recs), ncols, round(gaps, 2), xs


def build_alignments(raw_fa):
    msa_dir = os.path.join(OUT_DIR, "alignments")
    os.makedirs(msa_dir, exist_ok=True)

    mafft_fa = os.path.join(msa_dir, "ViralPDEs_mafft_linsi.fasta")
    if not os.path.exists(mafft_fa):
        run_cmd(
            ["mafft", "--localpair", "--maxiterate", "1000", "--thread", "4", raw_fa],
            "MAFFT-L-INS-i",
            stdout_to=mafft_fa,
        )

    famsa_fa = os.path.join(msa_dir, "ViralPDEs_famsa.fasta")
    if not os.path.exists(famsa_fa):
        run_cmd(
            ["famsa", "-t", "4", raw_fa, famsa_fa],
            "FAMSA",
        )

    alignments = [
        ("mafft_linsi_untrimmed", "MAFFT-L-INS-i", "untrimmed", mafft_fa),
        ("famsa_untrimmed", "FAMSA", "untrimmed", famsa_fa),
    ]

    for base_name, aligner, src_fa in [
        ("mafft_linsi", "MAFFT-L-INS-i", mafft_fa),
        ("famsa", "FAMSA", famsa_fa),
    ]:
        out_auto = os.path.join(msa_dir, f"ViralPDEs_{base_name}_trimal_auto1.fasta")
        if not os.path.exists(out_auto):
            run_cmd(["trimal", "-in", src_fa, "-out", out_auto, "-automated1"], f"trimAl -automated1 ({base_name})")
        alignments.append((f"{base_name}_trimal_auto1", aligner, "trimAl -automated1", out_auto))

        out_gt50 = os.path.join(msa_dir, f"ViralPDEs_{base_name}_trimal_gt05.fasta")
        if not os.path.exists(out_gt50):
            run_cmd(["trimal", "-in", src_fa, "-out", out_gt50, "-gt", "0.5"], f"trimAl -gt 0.5 ({base_name})")
        alignments.append((f"{base_name}_trimal_gt05", aligner, "trimAl -gt 0.5", out_gt50))

    # Reorder nicely
    order = [
        "mafft_linsi_untrimmed",
        "mafft_linsi_trimal_auto1",
        "mafft_linsi_trimal_gt05",
        "famsa_untrimmed",
        "famsa_trimal_auto1",
        "famsa_trimal_gt05",
    ]
    by_name = {x[0]: x for x in alignments}
    return [by_name[k] for k in order]


def is_iqtree_done(prefix):
    iq = prefix + ".iqtree"
    tf = prefix + ".treefile"
    if not (os.path.exists(iq) and os.path.exists(tf)):
        return False
    return "Total wall-clock time used:" in open(iq).read()


def run_trees_and_summarize(alignments):
    clade_meta = load_clade_meta()
    trees_dir = os.path.join(OUT_DIR, "iqtree3")
    os.makedirs(trees_dir, exist_ok=True)

    bip_order = ["Merbeco", "RVA+MH285839", "RVBG", "ToV", "AlphaCoV", "Embeco", "Embeco+AlphaCoV"]
    ref_mfp_tree = "results/ws1_phylogenetics/01_reinferred_trees/ViralPDEs/ViralPDEs_mfp.treefile"
    ref_dep_tree = os.path.join(PHY_DIR, "ViralPDEs.treefile")

    rows = []
    detailed = {}
    for name, aligner, trimming, fa_path in alignments:
        n_taxa, n_cols, pct_gap, n_x = check_msa(fa_path)
        sub_dir = os.path.join(trees_dir, name)
        os.makedirs(sub_dir, exist_ok=True)
        prefix = os.path.join(sub_dir, name)
        if not is_iqtree_done(prefix):
            run_cmd([
                "iqtree3",
                "-s", fa_path,
                "-st", "AA",
                "-m", "MFP",
                "-B", "1000",
                "-alrt", "1000",
                "-bnni",
                "-T", "4",
                "--seed", "2024",
                "-pre", prefix,
                "-redo",
            ], f"IQ-TREE 3 ({name})")
        else:
            print(f"[SKIP] {name} already completed", flush=True)

        rep = parse_iqtree_report(prefix + ".iqtree")
        sc = score_all_7_bipartitions(prefix + ".treefile", clade_meta)

        # RF vs deposited and vs Geneious-MFP
        tns = dendropy.TaxonNamespace()
        t_cur = dendropy.Tree.get(path=prefix + ".treefile", schema="newick", taxon_namespace=tns, preserve_underscores=True)
        t_dep = dendropy.Tree.get(path=ref_dep_tree, schema="newick", taxon_namespace=tns, preserve_underscores=True)
        t_cur.encode_bipartitions()
        t_dep.encode_bipartitions()
        _, _, nrf_dep = normalized_rf(t_cur, t_dep)

        nrf_mfp = None
        if os.path.exists(ref_mfp_tree):
            t_mfp = dendropy.Tree.get(path=ref_mfp_tree, schema="newick", taxon_namespace=tns, preserve_underscores=True)
            t_mfp.encode_bipartitions()
            _, _, nrf_mfp = normalized_rf(t_cur, t_mfp)

        row = {
            "alignment_name": name,
            "aligner": aligner,
            "trimming": trimming,
            "n_taxa": n_taxa,
            "n_cols": n_cols,
            "n_patterns": rep["n_patterns"],
            "n_pars_inf": rep["n_pars_inf"],
            "pct_gap": pct_gap,
            "total_X_in_msa": n_x,
            "best_model": rep["best_model"],
            "logL": rep["logL"],
            "BIC": rep["BIC"],
            "tree_length": rep["tree_length"],
            "norm_rf_vs_deposited": round(nrf_dep, 4),
            "norm_rf_vs_geneious_mfp": round(nrf_mfp, 4) if nrf_mfp is not None else None,
            "embeco_alpha_relationship": sc["embeco_alpha_relationship"],
            "backbone_5clade": "; ".join(f"{p}[{l}]" for p, l, _ in sc["backbone_5clade_splits"]),
            "wall_time_sec": rep["wall_time_sec"],
        }
        for b in bip_order:
            info = sc["bipartitions"][b]
            row[f"{b}_present"] = info["present"]
            row[f"{b}_sh_alrt"] = info["sh_alrt"]
            row[f"{b}_boot"] = info["boot"]
            row[f"{b}_label"] = info["label"]
        rows.append(row)
        detailed[name] = sc

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_DIR, "denovo_alignment_sensitivity_summary.csv"), index=False)
    with open(os.path.join(OUT_DIR, "denovo_alignment_sensitivity_detailed.json"), "w") as fh:
        json.dump(detailed, fh, indent=2)

    print("\n=== DE NOVO ALIGNMENT SENSITIVITY SUMMARY ===")
    cols_show = ["alignment_name", "n_cols", "n_pars_inf", "best_model"] + [f"{b}_label" for b in bip_order] + ["embeco_alpha_relationship"]
    print(df[cols_show].to_string(index=False))


if __name__ == "__main__":
    import fcntl
    lock_path = os.path.join(OUT_DIR, ".ws1_02.lock")
    with open(lock_path, "w") as lfh:
        try:
            fcntl.flock(lfh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("[INFO] Step 2 is already executing in parallel worker; yielding so pipeline proceeds immediately to Steps 3 & 4.", flush=True)
            sys.exit(0)
        raw_fa = prepare_unaligned_fasta()
        alns = build_alignments(raw_fa)
        run_trees_and_summarize(alns)
        fcntl.flock(lfh, fcntl.LOCK_UN)
