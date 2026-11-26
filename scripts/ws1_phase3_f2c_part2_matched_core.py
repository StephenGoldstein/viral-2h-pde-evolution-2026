#!/usr/bin/env python3
"""
[WS1-F2c Part 2] Matched-Length 3D-Anchored 173-Taxon Pan-Viral Core Tree
-------------------------------------------------------------------------
Diagnostic control resolving the asymmetric crystal-truncation artifact discovered
in Part 1: PDB 4Z5V (161 aa) lacks the C-terminal 20-aa beta-strand present in all
55 Embeco NS2s (and present in AncEmbeco_Core_ranked_0.pdb, 181 aa, matched 1:1 to
AncAlphaCoV_Core_ranked_0.pdb, 182 aa), which created 18 AlphaCoV+Merbeco-only
columns in 4Z5V-anchored occ>=2 MSTA.

Here we run USalign -mm 4 with matched-length full cores:
  - Embeco:   AncEmbeco_Core_ranked_0.pdb (181 aa; exact matched length to AlphaCoV)
  - AlphaCoV: AncAlphaCoV_Core_ranked_0.pdb (182 aa)
  - Merbeco:  AncMERS_Core_ranked_0.pdb (207 aa)
  - ToV:      AncToV_ranked_0.pdb (141 aa)
  - RVA:      4RPT_RVA_VP3.pdb (144 aa)
  - RVBG:     AncRVB_ranked_0.pdb (115 aa)

Evaluates BOTH:
  1. `3D_matched_ge2clades` (all MSTA cols occupied in >=2 clades; MFP + LG+C20+F+G PMSF)
  2. `3D_matched_ge4clades` (all MSTA cols occupied in >=4 clades; MFP + LG+C20+F+G PMSF)

Outputs -> results/ws1_phylogenetics/05_phase3_followups/ws1_f2c_3d_anchored_core/
"""

import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import dendropy
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from ws1_phylo_utils import (  # noqa: E402
    load_clade_meta,
    normalized_rf,
    parse_iqtree_report,
    score_all_7_bipartitions,
)

WS1_DIR = REPO_ROOT / "results" / "ws1_phylogenetics"
OUT_DIR = WS1_DIR / "05_phase3_followups" / "ws1_f2c_3d_anchored_core"
MSET_FAST = "LG,WAG,JTT,JTTDCMut,VT,Q.pfam,Q.yeast,Q.insect,Q.mammal,PMB,Dayhoff,Blosum62,rtREV"

MATCHED_STRUCT_REPS = {
    "Embeco": ("AncEmbeco_Core", "original_data/structural_models/AncEmbeco_Core_ranked_0.pdb"),
    "RVA": ("4RPT", "results/ws3_structures/pdb_refs/4RPT_RVA_VP3.pdb"),
    "Merbeco": ("AncMERS_Core", "original_data/structural_models/AncMERS_Core_ranked_0.pdb"),
    "ToV": ("AncToV", "original_data/structural_models/AncToV_ranked_0.pdb"),
    "RVBG": ("AncRVB", "original_data/structural_models/AncRVB_ranked_0.pdb"),
    "AlphaCoV": ("AncAlphaCoV_Core", "original_data/structural_models/AncAlphaCoV_Core_ranked_0.pdb"),
}


def extract_pdb_ca_seq(pdb_path: Path) -> str:
    parser = PDBParser(QUIET=True)
    st = parser.get_structure("s", str(pdb_path))
    ch = next(st.get_chains())
    res = [r for r in ch.get_residues() if r.id[0] == " " and "CA" in r]
    return "".join(seq1(r.resname) for r in res)


def run_iqtree(cmd: list, label: str, prefix: Path):
    if prefix.with_suffix(".treefile").exists() and prefix.with_suffix(".iqtree").exists():
        print(f"  [SKIP] {label} already exists", flush=True)
        return
    print(f"  [RUN ] {label}: {' '.join(cmd)}", flush=True)
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.time() - t0
    if proc.returncode != 0:
        print(f"  [FAIL] {label} rc={proc.returncode} after {dt:.1f}s\nSTDERR:\n{proc.stderr[-2000:]}", flush=True)
        raise RuntimeError(f"IQ-TREE 3 failed on {label}")
    print(f"  [DONE] {label} in {dt:.1f}s", flush=True)


def main():
    msta_dir = OUT_DIR / "alignments_matched_core"
    msta_dir.mkdir(parents=True, exist_ok=True)
    iq_dir = OUT_DIR / "iqtree3_matched_core"
    iq_dir.mkdir(parents=True, exist_ok=True)

    clade_order = ["Embeco", "RVA", "Merbeco", "ToV", "RVBG", "AlphaCoV"]
    list_file = msta_dir / "six_clade_matched_pdbs.list"
    list_file.write_text("\n".join(MATCHED_STRUCT_REPS[c][1] for c in clade_order) + "\n", encoding="utf-8")

    proc = subprocess.run(
        ["USalign", "-dir", str(REPO_ROOT) + "/", str(list_file), "-mm", "4", "-mol", "prot", "-ter", "1", "-outfmt", "1"],
        capture_output=True, text=True, check=True,
    )
    (msta_dir / "usalign_6clade_matched_msta_raw.txt").write_text(proc.stdout, encoding="utf-8")

    msta_seqs = {}
    cur = None
    for line in proc.stdout.splitlines():
        if line.startswith(">"):
            cur = next(c for c in clade_order if Path(MATCHED_STRUCT_REPS[c][1]).name in line)
            msta_seqs[cur] = []
        elif cur and line.strip() and not line.startswith("#") and not line.startswith("$"):
            msta_seqs[cur].append(line.strip())
    msta_aligned = {c: "".join(msta_seqs[c]) for c in clade_order}
    msta_len = len(msta_aligned["Embeco"])

    pdb_seqs = {}
    res2m = {}
    for c in clade_order:
        ps = extract_pdb_ca_seq(REPO_ROOT / MATCHED_STRUCT_REPS[c][1])
        pdb_seqs[c] = ps
        assert msta_aligned[c].replace("-", "") == ps
        mp = {}
        ri = 0
        for ci, ch in enumerate(msta_aligned[c]):
            if ch != "-":
                mp[ri] = ci
                ri += 1
        res2m[c] = mp

    with open(msta_dir / "usalign_6clade_matched_msta.fasta", "w") as fh:
        for c in clade_order:
            fh.write(f">{c}_{MATCHED_STRUCT_REPS[c][0]}\n{msta_aligned[c]}\n")

    col_occ = [sum(1 for c in clade_order if msta_aligned[c][j] != "-") for j in range(msta_len)]
    cols_ge2 = [j for j, o in enumerate(col_occ) if o >= 2]
    cols_ge4 = [j for j, o in enumerate(col_occ) if o >= 4]
    pat_cnt = Counter(
        tuple(c for c in sorted(clade_order) if msta_aligned[c][j] != "-")
        for j in cols_ge2
    )
    print(f"Matched USalign -mm 4 MSTA: raw={msta_len}, occ>=2={len(cols_ge2)}, occ>=4={len(cols_ge4)}", flush=True)
    print("Top occupancy patterns:", pat_cnt.most_common(8), flush=True)

    meta = load_clade_meta(str(WS1_DIR / "metadata" / "clade_definitions.json"))
    raw_seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")}
    ordered_taxa = [r.id for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")]

    proj_full = {}
    for c in clade_order:
        rep_id = f"__REP_MATCHED_{c}__"
        rfa = msta_dir / f"within_{c}_raw.fasta"
        afa = msta_dir / f"within_{c}_mafft_linsi.fasta"
        with open(rfa, "w") as fh:
            fh.write(f">{rep_id}\n{pdb_seqs[c]}\n")
            for tid in meta["clades"][c]:
                fh.write(f">{tid}\n{raw_seqs[tid]}\n")
        if not afa.exists():
            with open(afa, "w") as out_fh:
                subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--thread", "4", "--quiet", str(rfa)], stdout=out_fh, check=True)
        crecs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(afa), "fasta")}
        w2m = {}
        ri = 0
        for wcol, ch in enumerate(crecs[rep_id]):
            if ch != "-":
                w2m[wcol] = res2m[c][ri]
                ri += 1
        for tid in meta["clades"][c]:
            grid = ["-"] * msta_len
            for wcol, mcol in w2m.items():
                grid[mcol] = crecs[tid][wcol]
            proj_full[tid] = "".join(grid)

    aln_paths = {}
    for tag, cols in [("3D_matched_ge2clades", cols_ge2), ("3D_matched_ge4clades", cols_ge4)]:
        fp = msta_dir / f"ViralPDEs_{tag}.fasta"
        gaps = tot = tx = 0
        with open(fp, "w") as fh:
            for tid in ordered_taxa:
                sub = "".join(proj_full[tid][j] for j in cols)
                gaps += sub.count("-")
                tx += sub.count("X")
                tot += len(sub)
                fh.write(f">{tid}\n{sub}\n")
        aln_paths[tag] = {"path": str(fp), "n_cols": len(cols), "pct_gap": round(100.0 * gaps / tot, 2), "total_X": tx}
        print(f"  Wrote {fp.name}: 173 x {len(cols)} cols (gap={aln_paths[tag]['pct_gap']}%, X={tx})", flush=True)

    # Run MFP + LG+C20+F+G PMSF at -T 4 on BOTH matched alignments
    run_specs = []
    for tag in ["3D_matched_ge2clades", "3D_matched_ge4clades"]:
        fa = aln_paths[tag]["path"]
        d_mfp = iq_dir / f"{tag}_mfp"
        d_mfp.mkdir(exist_ok=True)
        p_mfp = d_mfp / f"{tag}_mfp"
        run_iqtree(
            ["iqtree3", "-s", fa, "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6",
             "-B", "1000", "-alrt", "1000", "-bnni", "-T", "4", "--seed", "2024", "-pre", str(p_mfp), "-redo"],
            f"{tag} MFP", p_mfp,
        )
        run_specs.append((f"{tag}_MFP", tag, p_mfp))

        d_c20 = iq_dir / f"{tag}_LGC20FG_pmsf"
        d_c20.mkdir(exist_ok=True)
        p_c20 = d_c20 / f"{tag}_LGC20FG_pmsf"
        run_iqtree(
            ["iqtree3", "-s", fa, "-st", "AA", "-m", "LG+C20+F+G", "-ft", str(p_mfp.with_suffix(".treefile")),
             "-B", "1000", "-alrt", "1000", "-bnni", "-T", "4", "--seed", "2024", "-pre", str(p_c20), "-redo"],
            f"{tag} LG+C20+F+G PMSF", p_c20,
        )
        run_specs.append((f"{tag}_LGC20FG_PMSF", tag, p_c20))

    tns = dendropy.TaxonNamespace()
    t_gen = dendropy.Tree.get(
        path=str(WS1_DIR / "01_reinferred_trees" / "ViralPDEs_LGC20FG" / "ViralPDEs_LGC20FG_pmsf.treefile"),
        schema="newick", preserve_underscores=True, taxon_namespace=tns,
    )
    rows = []
    for rname, tag, pre in run_specs:
        rep = parse_iqtree_report(str(pre.with_suffix(".iqtree")))
        sc7 = score_all_7_bipartitions(str(pre.with_suffix(".treefile")), meta)
        t_cur = dendropy.Tree.get(path=str(pre.with_suffix(".treefile")), schema="newick", preserve_underscores=True, taxon_namespace=tns)
        _, _, nrf = normalized_rf(t_cur, t_gen)
        row = {
            "run_name": rname, "alignment_tag": tag, "n_cols": aln_paths[tag]["n_cols"],
            "pct_gap": aln_paths[tag]["pct_gap"], "iqtree_model": rep["best_model"],
            "logL": rep["logL"], "BIC": rep["BIC"], "tree_length": rep["tree_length"],
            "wall_time_sec": rep["wall_time_sec"], "norm_rf_vs_geneious_pmsf": round(nrf, 4),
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

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "ws1_f2c_matched_core_trees_summary.csv", index=False)
    (OUT_DIR / "ws1_f2c_matched_core_trees_summary.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print("\n=== [WS1-F2c Part 2] Matched-Core 3D-Anchored 173-Taxon Summary ===")
    print(df[["run_name", "n_cols", "iqtree_model", "Merbeco_label", "RVA+MH285839_label", "RVBG_label", "ToV_label", "AlphaCoV_label", "Embeco_label", "Embeco+AlphaCoV_label", "embeco_alpha_relationship"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
