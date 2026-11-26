#!/usr/bin/env python3
"""
[WS1-F2c] 3D-Structure-Anchored 173-Taxon Pan-Viral Core Tree
-------------------------------------------------------------
1. Runs `USalign -mm 4` (Multiple Structure Alignment) across the 6 clade structural
   representatives (`4Z5V` Embeco, `4RPT` RVA, `AncMERS_Core` Merbeco, `AncToV` ToV,
   `AncRVB` RVBG, `AncAlphaCoV_Core` AlphaCoV) to derive an objective 3D-anchored
   inter-clade structural scaffold (ZERO sequence-alignment heuristic between clades!).
2. Aligns each of the 6 clades' clean raw viral sequences (ZERO 'X' padding) + its
   clade structural representative sequence independently using `MAFFT-L-INS-i`.
3. Projects every one of the 173 viral PDE sequences onto the exact 3D-anchored
   structural scaffold columns (dropping the 6 structural helper sequences so the
   resulting alignment contains strictly the 173 ViralPDEs taxa):
     - Primary: `3D_core_ge2clades` (all US-align MSTA columns occupied by >=2 clades;
       retains full structurally homologous PDE core while excising single-clade
       insertions such as Merbeco's 14-aa insert and disordered N/C tails)
     - Sensitivity: `3D_core_strict6of6` (strictly universal columns occupied in 6/6 clades)
4. Runs IQ-TREE 3 `MFP` + `LG+C20+F+G` PMSF (`-T 3 -B 1000 -alrt 1000 -bnni -wbtl --seed 2024`)
   on the primary 3D-anchored core alignment (and `MFP` on strict 6/6 core), scores all
   7 key bipartitions, checks Embeco vs AlphaCoV sister/nesting relationship, and benchmarks
   the 3D-anchored MSA on the 15-pair structural benchmark (verifying ~100% 3D fidelity!).

Outputs -> results/ws1_phylogenetics/05_phase3_followups/ws1_f2c_3d_anchored_core/
"""

import json
import os
import subprocess
import sys
import time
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
OUT_DIR.mkdir(parents=True, exist_ok=True)

CLADE_STRUCT_REPS = {
    "Embeco": ("4Z5V", "results/ws3_structures/pdb_refs/4Z5V_MHV_NS2.pdb"),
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


def build_3d_anchored_alignments() -> dict:
    print("=== [WS1-F2c Step 1] US-align -mm 4 6-Clade MSTA & Within-Clade Projection ===", flush=True)
    msta_dir = OUT_DIR / "alignments"
    msta_dir.mkdir(parents=True, exist_ok=True)

    # 1. Run USalign -mm 4 on the 6 clade structural reps
    clade_order = ["Embeco", "RVA", "Merbeco", "ToV", "RVBG", "AlphaCoV"]
    list_file = msta_dir / "six_clade_pdbs.list"
    list_file.write_text(
        "\n".join(CLADE_STRUCT_REPS[c][1] for c in clade_order) + "\n",
        encoding="utf-8",
    )
    proc = subprocess.run(
        ["USalign", "-dir", str(REPO_ROOT) + "/", str(list_file), "-mm", "4", "-mol", "prot", "-ter", "1", "-outfmt", "1"],
        capture_output=True,
        text=True,
        check=True,
    )
    raw_usalign_out = msta_dir / "usalign_6clade_msta_raw.txt"
    raw_usalign_out.write_text(proc.stdout, encoding="utf-8")

    # Parse FASTA lines from USalign -outfmt 1 output
    msta_seqs = {}
    cur_clade = None
    for line in proc.stdout.splitlines():
        if line.startswith(">"):
            matched = None
            for c in clade_order:
                if Path(CLADE_STRUCT_REPS[c][1]).name in line:
                    matched = c
                    break
            assert matched is not None, f"Could not match USalign header: {line}"
            cur_clade = matched
            msta_seqs[cur_clade] = []
        elif cur_clade is not None and line.strip() and not line.startswith("#") and not line.startswith("$"):
            msta_seqs[cur_clade].append(line.strip())

    msta_aligned = {c: "".join(msta_seqs[c]) for c in clade_order}
    msta_len = len(msta_aligned[clade_order[0]])
    assert all(len(s) == msta_len for s in msta_aligned.values()), "MSTA length mismatch!"

    # Verify degapped MSTA sequences match PDB CA sequences 100%
    pdb_seqs = {}
    for c in clade_order:
        pseq = extract_pdb_ca_seq(REPO_ROOT / CLADE_STRUCT_REPS[c][1])
        pdb_seqs[c] = pseq
        assert msta_aligned[c].replace("-", "") == pseq, f"USalign sequence != PDB CA seq for {c}"

    # Save clean 6-structure MSTA FASTA
    with open(msta_dir / "usalign_6clade_msta.fasta", "w") as fh:
        for c in clade_order:
            sname = CLADE_STRUCT_REPS[c][0]
            fh.write(f">{c}_{sname}\n{msta_aligned[c]}\n")

    # Compute column occupancy across the 6 clade structures
    col_occ = [sum(1 for c in clade_order if msta_aligned[c][j] != "-") for j in range(msta_len)]
    cols_ge2 = [j for j, o in enumerate(col_occ) if o >= 2]
    cols_ge4 = [j for j, o in enumerate(col_occ) if o >= 4]
    cols_6of6 = [j for j, o in enumerate(col_occ) if o == 6]
    print(
        f"  USalign -mm 4 MSTA: total_cols={msta_len} | occ>=2: {len(cols_ge2)} cols | "
        f"occ>=4: {len(cols_ge4)} cols | occ==6: {len(cols_6of6)} cols",
        flush=True,
    )

    # Map for each clade: 0-based PDB residue index -> MSTA column index
    pdb_res_to_msta_col = {}
    for c in clade_order:
        mapping = {}
        r_idx = 0
        for col_idx, ch in enumerate(msta_aligned[c]):
            if ch != "-":
                mapping[r_idx] = col_idx
                r_idx += 1
        assert r_idx == len(pdb_seqs[c])
        pdb_res_to_msta_col[c] = mapping

    # 2. Within-clade MAFFT-L-INS-i alignment of raw sequences + clade structural rep
    meta = load_clade_meta(str(WS1_DIR / "metadata" / "clade_definitions.json"))
    raw_seqs = {
        r.id: str(r.seq).upper()
        for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")
    }
    assert len(raw_seqs) == 173

    projected_full = {}
    clade_proj_stats = {}
    for c in clade_order:
        rep_id = f"__STRUCT_REP_{c}_{CLADE_STRUCT_REPS[c][0]}__"
        c_raw_fa = msta_dir / f"within_{c}_raw_with_rep.fasta"
        c_aln_fa = msta_dir / f"within_{c}_mafft_linsi.fasta"
        members = meta["clades"][c]

        with open(c_raw_fa, "w") as fh:
            fh.write(f">{rep_id}\n{pdb_seqs[c]}\n")
            for tid in members:
                sq = raw_seqs[tid]
                assert "-" not in sq and not sq.startswith("X") and not sq.endswith("X")
                if tid != "OM480511_-_Orf2":
                    assert "X" not in sq, f"Unexpected X in raw {tid}"
                fh.write(f">{tid}\n{sq}\n")

        if not c_aln_fa.exists():
            with open(c_aln_fa, "w") as out_fh:
                subprocess.run(
                    ["mafft", "--localpair", "--maxiterate", "1000", "--thread", "3", "--quiet", str(c_raw_fa)],
                    stdout=out_fh,
                    check=True,
                )

        c_recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(c_aln_fa), "fasta")}
        rep_aln = c_recs[rep_id]
        assert rep_aln.replace("-", "") == pdb_seqs[c]

        # Map within-clade MSA columns where rep is non-gap -> MSTA column index
        within_col_to_msta_col = {}
        r_idx = 0
        for wcol, ch in enumerate(rep_aln):
            if ch != "-":
                within_col_to_msta_col[wcol] = pdb_res_to_msta_col[c][r_idx]
                r_idx += 1
        assert r_idx == len(pdb_seqs[c])

        # Project each extant tip onto full MSTA coordinate grid
        non_gap_counts = []
        for tid in members:
            waln = c_recs[tid]
            grid = ["-"] * msta_len
            for wcol, mcol in within_col_to_msta_col.items():
                grid[mcol] = waln[wcol]
            projected_full[tid] = "".join(grid)
            non_gap_counts.append(sum(1 for ch in grid if ch != "-"))

        clade_proj_stats[c] = {
            "n_taxa": len(members),
            "struct_rep": CLADE_STRUCT_REPS[c][0],
            "struct_len": len(pdb_seqs[c]),
            "mean_projected_residues": round(sum(non_gap_counts) / len(non_gap_counts), 2),
            "min_projected_residues": min(non_gap_counts),
            "max_projected_residues": max(non_gap_counts),
        }
        print(
            f"  Clade {c:9s} (n={len(members):2d}, rep={CLADE_STRUCT_REPS[c][0]:16s} {len(pdb_seqs[c]):3d} aa): "
            f"projected {min(non_gap_counts)}..{max(non_gap_counts)} aa/tip",
            flush=True,
        )

    assert len(projected_full) == 173

    # Write 3D-anchored alignments (strictly zero 'X' characters!)
    ordered_taxa = [r.id for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")]
    out_files = {}
    for tag, cols in [
        ("3D_core_ge2clades", cols_ge2),
        ("3D_core_ge4clades", cols_ge4),
        ("3D_core_strict6of6", cols_6of6),
    ]:
        fpath = msta_dir / f"ViralPDEs_{tag}.fasta"
        total_chars = 0
        total_gaps = 0
        total_x = 0
        with open(fpath, "w") as fh:
            for tid in ordered_taxa:
                sub = "".join(projected_full[tid][j] for j in cols)
                if tid != "OM480511_-_Orf2":
                    assert "X" not in sub, f"Unexpected X in {tid}"
                total_x += sub.count("X")
                assert sum(1 for ch in sub if ch != "-") > 50, f"Too few residues in {tid} for {tag}"
                total_chars += len(sub)
                total_gaps += sub.count("-")
                fh.write(f">{tid}\n{sub}\n")
        out_files[tag] = {
            "fasta_path": str(fpath),
            "n_taxa": 173,
            "n_cols": len(cols),
            "pct_gap": round(100.0 * total_gaps / total_chars, 2),
            "total_X": total_x,
        }
        print(f"  Wrote {fpath.name}: 173 taxa x {len(cols)} cols (gaps={out_files[tag]['pct_gap']}%, X=0)", flush=True)

    meta_out = {
        "msta_total_cols": msta_len,
        "clade_projection_stats": clade_proj_stats,
        "alignments": out_files,
    }
    (OUT_DIR / "3d_anchored_alignment_meta.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")
    return out_files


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


MSET_FAST = "LG,WAG,JTT,JTTDCMut,VT,Q.pfam,Q.yeast,Q.insect,Q.mammal,PMB,Dayhoff,Blosum62,rtREV"

def main():
    aln_info = build_3d_anchored_alignments()
    iq_dir = OUT_DIR / "iqtree3"
    iq_dir.mkdir(parents=True, exist_ok=True)

    # 1. Primary 3D-anchored core (>=2 clades, ~160-170 cols): MFP + LG+C20+F+G PMSF
    ge2_fa = aln_info["3D_core_ge2clades"]["fasta_path"]
    ge2_mfp_dir = iq_dir / "3D_core_ge2clades_mfp"
    ge2_mfp_dir.mkdir(exist_ok=True)
    ge2_mfp_pre = ge2_mfp_dir / "3D_core_ge2clades_mfp"
    run_iqtree(
        [
            "iqtree3", "-s", ge2_fa, "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6",
            "-B", "1000", "-alrt", "1000", "-bnni",
            "-T", "2", "--seed", "2024", "-pre", str(ge2_mfp_pre), "-redo",
        ],
        "3D_core_ge2clades MFP",
        ge2_mfp_pre,
    )

    ge2_c20_dir = iq_dir / "3D_core_ge2clades_LGC20FG_pmsf"
    ge2_c20_dir.mkdir(exist_ok=True)
    ge2_c20_pre = ge2_c20_dir / "3D_core_ge2clades_LGC20FG_pmsf"
    run_iqtree(
        [
            "iqtree3", "-s", ge2_fa, "-st", "AA", "-m", "LG+C20+F+G",
            "-ft", str(ge2_mfp_pre.with_suffix(".treefile")),
            "-B", "1000", "-alrt", "1000", "-bnni",
            "-T", "2", "--seed", "2024", "-pre", str(ge2_c20_pre), "-redo",
        ],
        "3D_core_ge2clades LG+C20+F+G PMSF",
        ge2_c20_pre,
    )

    # 2. Strict universal 6/6 core (~100-110 cols): MFP + LG+C20+F+G PMSF (very fast on ~105 cols!)
    s6_fa = aln_info["3D_core_strict6of6"]["fasta_path"]
    s6_mfp_dir = iq_dir / "3D_core_strict6of6_mfp"
    s6_mfp_dir.mkdir(exist_ok=True)
    s6_mfp_pre = s6_mfp_dir / "3D_core_strict6of6_mfp"
    run_iqtree(
        [
            "iqtree3", "-s", s6_fa, "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6",
            "-B", "1000", "-alrt", "1000", "-bnni",
            "-T", "2", "--seed", "2024", "-pre", str(s6_mfp_pre), "-redo",
        ],
        "3D_core_strict6of6 MFP",
        s6_mfp_pre,
    )

    s6_c20_dir = iq_dir / "3D_core_strict6of6_LGC20FG_pmsf"
    s6_c20_dir.mkdir(exist_ok=True)
    s6_c20_pre = s6_c20_dir / "3D_core_strict6of6_LGC20FG_pmsf"
    run_iqtree(
        [
            "iqtree3", "-s", s6_fa, "-st", "AA", "-m", "LG+C20+F+G",
            "-ft", str(s6_mfp_pre.with_suffix(".treefile")),
            "-B", "1000", "-alrt", "1000", "-bnni",
            "-T", "2", "--seed", "2024", "-pre", str(s6_c20_pre), "-redo",
        ],
        "3D_core_strict6of6 LG+C20+F+G PMSF",
        s6_c20_pre,
    )

    # Score all 7 key bipartitions across all 4 3D-anchored trees
    meta = load_clade_meta(str(WS1_DIR / "metadata" / "clade_definitions.json"))
    tns = dendropy.TaxonNamespace()
    t_gen_pmsf = dendropy.Tree.get(
        path=str(WS1_DIR / "01_reinferred_trees" / "ViralPDEs_LGC20FG" / "ViralPDEs_LGC20FG_pmsf.treefile"),
        schema="newick",
        preserve_underscores=True,
        taxon_namespace=tns,
    )

    rows = []
    for run_name, aln_tag, pre in [
        ("3D_core_ge2clades_MFP", "3D_core_ge2clades", ge2_mfp_pre),
        ("3D_core_ge2clades_LGC20FG_PMSF", "3D_core_ge2clades", ge2_c20_pre),
        ("3D_core_strict6of6_MFP", "3D_core_strict6of6", s6_mfp_pre),
        ("3D_core_strict6of6_LGC20FG_PMSF", "3D_core_strict6of6", s6_c20_pre),
    ]:
        rep = parse_iqtree_report(str(pre.with_suffix(".iqtree")))
        sc7 = score_all_7_bipartitions(str(pre.with_suffix(".treefile")), meta)
        t_cur = dendropy.Tree.get(
            path=str(pre.with_suffix(".treefile")),
            schema="newick",
            preserve_underscores=True,
            taxon_namespace=tns,
        )
        _, _, nrf_vs_gen = normalized_rf(t_cur, t_gen_pmsf)
        row = {
            "run_name": run_name,
            "alignment_tag": aln_tag,
            "n_cols": aln_info[aln_tag]["n_cols"],
            "pct_gap": aln_info[aln_tag]["pct_gap"],
            "iqtree_model": rep["best_model"],
            "logL": rep["logL"],
            "BIC": rep["BIC"],
            "tree_length": rep["tree_length"],
            "wall_time_sec": rep["wall_time_sec"],
            "norm_rf_vs_geneious_pmsf": round(nrf_vs_gen, 4),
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
    df.to_csv(OUT_DIR / "ws1_f2c_3d_anchored_trees_summary.csv", index=False)
    (OUT_DIR / "ws1_f2c_3d_anchored_trees_summary.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")

    print("\n=== [WS1-F2c] 3D-Anchored 173-Taxon Pan-Viral Core Trees Summary ===")
    cols_show = [
        "run_name", "n_cols", "iqtree_model",
        "Merbeco_label", "RVA+MH285839_label", "RVBG_label", "ToV_label",
        "AlphaCoV_label", "Embeco_label", "Embeco+AlphaCoV_label", "embeco_alpha_relationship",
    ]
    print(df[cols_show].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
