#!/usr/bin/env python3
"""
[WS1-F3c] Phylogenetic Placement & Formal AU Tests for Newly Discovered Oct 2026
          Shrew Betacoronavirus (Sobecovirus, PX207553.1) RdRp and ORF3a 2H-PDE

1. NidoRdRp + PX207553_Sobecovirus_RdRp (146 taxa):
   - Align with MAFFT-L-INS-i (zero 'X'), infer IQ-TREE 3 MFP (-B 1000 -alrt 1000 -bnni -T 3 --seed 2024).
   - Confirm exact Betacoronavirus subgenus placement of Sobecovirus (sister to Merbeco vs
     basal Betacoronavirus vs Sarbeco/Nobeco/Hibeco/Embeco).
2. ViralPDEs + KY370053 + PX207553_Sobecovirus_ORF3a (175 taxa, clean MAFFT-L-INS-i, zero 'X'):
   - Infer IQ-TREE 3 MFP (-B 1000 -alrt 1000 -bnni -T 3 --seed 2024) on BOTH:
     (a) Full-length 175-taxon alignment (incl. PX207553 FL 250 aa), and
     (b) Core-trimmed PX207553 (154 aa core79-232) inside 175-taxon alignment (avoids N-term
         length mismatch bias against 141-aa ToV / 142-aa RVA / 115-aa RVBG!).
   - Run formal IQ-TREE 3 AU/SH/KH tests (-zb 10000 -zw -au) testing constrained placement
     of PX207553_Sobecovirus_ORF3a with:
       S1: ToV (Torovirus, #1 BLASTp hit E=1e-09)
       S2: Merbeco (same downstream-of-Spike genome locus in Betacoronavirus)
       S3: Embeco+AlphaCoV (Betacoronavirus NS2 clade)
       S4: RVA
       S5: RVBG
       S6: KY370053_ShrewOrf4 (other shrew CoV PDE)

Outputs -> results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/sobecovirus_phylo/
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
from Bio.Align import PairwiseAligner, substitution_matrices

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from ws1_phylo_utils import (  # noqa: E402
    get_tree_splits_with_support,
    load_clade_meta,
    parse_iqtree_au_table,
    parse_iqtree_report,
    score_bipartition,
)

WS1_DIR = REPO_ROOT / "results" / "ws1_phylogenetics"
F3_DIR = WS1_DIR / "05_phase3_followups" / "ws1_f3_shrew_homologs"
OUT_DIR = F3_DIR / "sobecovirus_phylo"
OUT_DIR.mkdir(parents=True, exist_ok=True)

MSET_FAST = "LG,WAG,JTT,JTTDCMut,VT,Q.pfam,Q.yeast,Q.insect,Q.mammal,PMB,Dayhoff,Blosum62,rtREV"

SOBECO_ID = "PX207553_Sobecovirus_ORF3a"
SOBECO_RDRP_ID = "PX207553_Sobecovirus_RdRp"
RUS_SHREW_IDS = {
    "OR640966": "OR640966_Sobecovirus_Cs711_RUS_RdRp",
    "OR640967": "OR640967_Sobecovirus_Cs764_RUS_RdRp",
}


def run_iqtree(cmd: list, label: str, prefix: Path, retries: int = 3):
    if prefix.with_suffix(".treefile").exists() and prefix.with_suffix(".iqtree").exists():
        print(f"  [SKIP] {label} already exists", flush=True)
        return
    for attempt in range(1, retries + 1):
        print(f"  [RUN ] {label} (attempt {attempt}/{retries}): {' '.join(cmd)}", flush=True)
        t0 = time.time()
        proc = subprocess.run(cmd, capture_output=True, text=True)
        dt = time.time() - t0
        if proc.returncode == 0 and prefix.with_suffix(".iqtree").exists():
            print(f"  [DONE] {label} in {dt:.1f}s", flush=True)
            return
        print(f"  [WARN] {label} attempt {attempt} rc={proc.returncode} after {dt:.1f}s\nSTDERR:\n{proc.stderr[-1000:]}", flush=True)
        if attempt < retries:
            time.sleep(5)
    raise RuntimeError(f"IQ-TREE 3 failed on {label} after {retries} attempts")


def make_single_split_constraint(group: list, all_taxa: list) -> str:
    g = sorted(set(group))
    rest = sorted(set(all_taxa) - set(g))
    return "((" + ",".join(g) + ")," + ",".join(rest) + ");"


def inspect_taxon_placement(tree_path: Path, target_id: str, taxon_to_clade: dict, outgroup_taxon: str) -> dict:
    """Strictly read unmodified split supports BEFORE rooting a clone to identify sister clade."""
    t = dendropy.Tree.get(path=str(tree_path), schema="newick", preserve_underscores=True)
    splits, all_leaves = get_tree_splits_with_support(t)
    bl = t.find_node_with_taxon_label(target_id).edge.length

    t_r = t.clone(depth=2)
    t_r.reroot_at_edge(t_r.find_node_with_taxon_label(outgroup_taxon).edge)
    tn = t_r.find_node_with_taxon_label(target_id)
    par = tn.parent_node
    sib_leaves = [lf.taxon.label for ch in par.child_nodes() if ch is not tn for lf in ch.leaf_iter()]
    sib_clades = dict(Counter(taxon_to_clade.get(x, x) for x in sib_leaves))
    par_sup = score_bipartition(t, set(sib_leaves) | {target_id}, splits, all_leaves)["label"]

    gp_leaves = []
    if par.parent_node:
        for ch in par.parent_node.child_nodes():
            if ch is not par:
                gp_leaves.extend([lf.taxon.label for lf in ch.leaf_iter()])
    gp_clades = dict(Counter(taxon_to_clade.get(x, x) for x in gp_leaves))
    return {
        "target_taxon": target_id,
        "terminal_branch_length": round(float(bl), 6) if bl is not None else None,
        "sister_clades": sib_clades,
        "parent_split_support": par_sup,
        "adjacent_clades": gp_clades,
    }


def main():
    meta = load_clade_meta(str(WS1_DIR / "metadata" / "clade_definitions.json"))
    t2c = dict(meta["taxon_to_clade"])
    t2c[meta["shrew_taxon"]] = "ShrewOrf4"

    # Extract PX207553 sequences
    px_rec = next(r for r in SeqIO.parse(F3_DIR / "eulipotyphla_cov_ge2kb.gb", "genbank") if r.id.startswith("PX207553"))
    px_orf3a = next(f.qualifiers["translation"][0] for f in px_rec.features if f.type == "CDS" and "ORF3a" in f.qualifiers.get("product", []))
    px_orf1ab = next(f.qualifiers["translation"][0] for f in px_rec.features if f.type == "CDS" and "ORF1ab" in f.qualifiers.get("product", [""])[0])
    i0 = px_orf3a.index("AEVPTHFLNLPIT")
    i1 = px_orf3a.index("KLLLCKLGGGR") + len("KLLLCKLGGGR")
    px_core = px_orf3a[i0:i1]  # 154 aa

    # =========================================================================
    # PART 1: NidoRdRp + Sobecovirus RdRp — BOTH 148-taxon (PX207553 + OR640966
    #         + OR640967) AND 146-taxon FL-only (PX207553 only) sensitivity run!
    # =========================================================================
    print("=== [WS1-F3c Part 1] NidoRdRp + Sobecovirus RdRp (148-taxon & 146-taxon FL-only) ===", flush=True)
    rdrp_recs = {
        r.id: str(r.seq).upper().replace("-", "").replace("X", "")
        for r in SeqIO.parse(REPO_ROOT / "original_data" / "phylogenetics" / "NidoRdRp.fasta", "fasta")
    }
    # Align SARS-CoV-2 RdRp to PX207553 ORF1ab to extract exact homologous RdRp segment
    al = PairwiseAligner()
    al.mode = "local"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11.0
    al.extend_gap_score = -1.0
    a_rd = al.align(rdrp_recs["MN908947_-_orf1ab_polyprotein_translation"], px_orf1ab)[0]
    tb = a_rd.aligned[1]
    px_rdrp = px_orf1ab[tb[0][0] : tb[-1][1]]
    print(f"  Extracted PX207553 RdRp: {len(px_rdrp)} aa (ORF1ab {tb[0][0]+1}..{tb[-1][1]})", flush=True)

    # Extract Russian Crocidura sibirica Sobecovirus RdRp fragments OR640966.1 & OR640967.1
    rus_rdrps = {}
    rus_cov_audit = {}
    for rec in SeqIO.parse(F3_DIR / "deep_2026_wild_cov_corpus.gb", "genbank"):
        for acc_pre, label_id in RUS_SHREW_IDS.items():
            if rec.id.startswith(acc_pre):
                tr = next(f.qualifiers["translation"][0] for f in rec.features if f.type == "CDS")
                rus_rdrps[label_id] = tr
                # Compute exact AA identity & coverage vs PX207553 RdRp
                a_r = al.align(tr, px_rdrp)[0]
                qb, pb = a_r.aligned
                aa_id = sum(1 for (qs, qe), (ps, pe) in zip(qb, pb) for x, y in zip(tr[qs:qe], px_rdrp[ps:pe]) if x == y)
                mcols = sum(qe - qs for qs, qe in qb)
                rus_cov_audit[label_id] = {
                    "accession": rec.id,
                    "len_aa": len(tr),
                    "matched_aa_vs_PX207553_RdRp": int(mcols),
                    "identical_aa_vs_PX207553_RdRp": int(aa_id),
                    "aa_identity_vs_PX207553_pct": round(100.0 * aa_id / max(mcols, 1), 2),
                    "px207553_rdrp_pos_1idx": f"{int(pb[0][0])+1}..{int(pb[-1][1])}",
                    "coverage_of_929aa_RdRp_pct": round(100.0 * mcols / len(px_rdrp), 2),
                }
                print(
                    f"  {label_id}: {len(tr)} aa | {aa_id}/{mcols} ({rus_cov_audit[label_id]['aa_identity_vs_PX207553_pct']}% aa ID) "
                    f"at PX207553 RdRp {rus_cov_audit[label_id]['px207553_rdrp_pos_1idx']} "
                    f"({rus_cov_audit[label_id]['coverage_of_929aa_RdRp_pct']}% of 929 aa)",
                    flush=True,
                )
    assert len(rus_rdrps) == 2

    # 1A: 146-taxon FL-only (145 NidoRdRp + PX207553 full-length RdRp)
    rdrp_146_raw = OUT_DIR / "NidoRdRp_plus_Sobecovirus_146_FLonly_raw.fasta"
    with open(rdrp_146_raw, "w") as fh:
        for tid, sq in rdrp_recs.items():
            fh.write(f">{tid}\n{sq}\n")
        fh.write(f">{SOBECO_RDRP_ID}\n{px_rdrp}\n")
    rdrp_146_msa = OUT_DIR / "NidoRdRp_plus_Sobecovirus_146_FLonly_mafft.fasta"
    if not rdrp_146_msa.exists():
        with open(rdrp_146_msa, "w") as out_fh:
            subprocess.run(["mafft", "--auto", "--thread", "3", "--quiet", str(rdrp_146_raw)], stdout=out_fh, check=True)
    rdrp_146_pre = OUT_DIR / "NidoRdRp_plus_Sobecovirus_146_FLonly_mfp"
    run_iqtree(
        [
            "iqtree3", "-s", str(rdrp_146_msa), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST,
            "-B", "1000", "-alrt", "1000", "-bnni", "-T", "2", "--seed", "2024",
            "-pre", str(rdrp_146_pre), "-redo",
        ],
        "NidoRdRp + Sobecovirus 146-taxon FL-only MFP",
        rdrp_146_pre,
    )
    rdrp_146_model = parse_iqtree_report(str(rdrp_146_pre.with_suffix(".iqtree")))["best_model"]
    print(f"  NidoRdRp 146 BIC best-fit model: {rdrp_146_model} (reusing on 148-taxon fragment sensitivity run)", flush=True)

    # 1B: 148-taxon (145 NidoRdRp + PX207553 + OR640966 + OR640967; align fragments cleanly onto 146 MSA via mafft --addfragments!)
    rus_frag_fa = OUT_DIR / "Sobecovirus_RUS_fragments.fasta"
    with open(rus_frag_fa, "w") as fh:
        for lid, sq in rus_rdrps.items():
            fh.write(f">{lid}\n{sq}\n")
    rdrp_148_msa = OUT_DIR / "NidoRdRp_plus_Sobecovirus_148_mafft_addfrag.fasta"
    if not rdrp_148_msa.exists():
        with open(rdrp_148_msa, "w") as out_fh:
            subprocess.run(
                ["mafft", "--addfragments", str(rus_frag_fa), "--thread", "3", "--quiet", str(rdrp_146_msa)],
                stdout=out_fh,
                check=True,
            )
    # Record exact alignment column coverage of OR640966 & OR640967 in the 148-taxon MSA
    aln148 = {r.id: str(r.seq) for r in SeqIO.parse(str(rdrp_148_msa), "fasta")}
    msa148_len = len(next(iter(aln148.values())))
    for lid in rus_rdrps:
        nongap = sum(1 for c in aln148[lid] if c not in ("-", "X"))
        rus_cov_audit[lid]["msa148_total_cols"] = msa148_len
        rus_cov_audit[lid]["msa148_nongap_aa"] = nongap
        rus_cov_audit[lid]["msa148_occupancy_pct"] = round(100.0 * nongap / msa148_len, 2)

    rdrp_148_pre = OUT_DIR / "NidoRdRp_plus_Sobecovirus_148_mfp"
    run_iqtree(
        [
            "iqtree3", "-s", str(rdrp_148_msa), "-st", "AA", "-m", rdrp_146_model,
            "-B", "1000", "-alrt", "1000", "-bnni", "-T", "2", "--seed", "2024",
            "-pre", str(rdrp_148_pre), "-redo",
        ],
        f"NidoRdRp + Sobecovirus 148-taxon (incl. OR640966 & OR640967, {rdrp_146_model})",
        rdrp_148_pre,
    )

    # =========================================================================
    # PART 2: ViralPDEs + KY370053 + PX207553_Sobecovirus_ORF3a (175 taxa)
    # =========================================================================
    print("\n=== [WS1-F3c Part 2] ViralPDEs + ShrewOrf4 + PX207553 Sobecovirus ORF3a (175 taxa) ===", flush=True)
    shrew_raw = {
        r.id: str(r.seq).upper().replace("-", "").replace("X", "")
        for r in SeqIO.parse(REPO_ROOT / "original_data" / "phylogenetics" / "ViralPDEs_Shrew.fasta", "fasta")
    }
    assert len(shrew_raw) == 174

    pde_results = {}
    for variant_name, sob_seq in [("FL_250aa", px_orf3a), ("core_154aa", px_core)]:
        v_raw = OUT_DIR / f"ViralPDEs_175_Sobeco_{variant_name}_raw.fasta"
        with open(v_raw, "w") as fh:
            for tid, sq in shrew_raw.items():
                fh.write(f">{tid}\n{sq}\n")
            fh.write(f">{SOBECO_ID}\n{sob_seq}\n")

        v_msa = OUT_DIR / f"ViralPDEs_175_Sobeco_{variant_name}_mafft_linsi.fasta"
        if not v_msa.exists():
            with open(v_msa, "w") as out_fh:
                subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--thread", "3", "--quiet", str(v_raw)], stdout=out_fh, check=True)

        v_pre = OUT_DIR / f"ViralPDEs_175_Sobeco_{variant_name}_mfp"
        run_iqtree(
            [
                "iqtree3", "-s", str(v_msa), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST,
                "-B", "1000", "-alrt", "1000", "-bnni", "-T", "2", "--seed", "2024",
                "-pre", str(v_pre), "-redo",
            ],
            f"ViralPDEs 175 + Sobecovirus ({variant_name}) MFP",
            v_pre,
        )
        rep = parse_iqtree_report(str(v_pre.with_suffix(".iqtree")))
        plc = inspect_taxon_placement(
            v_pre.with_suffix(".treefile"), SOBECO_ID, t2c, outgroup_taxon="AY700211_-_nonstructural_protein_2a_CDS"
        )
        pde_results[variant_name] = {"report": rep, "placement": plc, "msa": str(v_msa), "prefix": str(v_pre)}
        print(f"  [{variant_name}] Model={rep['best_model']}, placement={plc}", flush=True)

    # =========================================================================
    # PART 3: Formal AU Test (-zb 10000 -zw -au) on 175-taxon core_154aa alignment
    # =========================================================================
    print("\n=== [WS1-F3c Part 3] Formal AU Test for PX207553 Sobecovirus ORF3a Placement ===", flush=True)
    au_dir = OUT_DIR / "au_test_sobeco_175"
    au_dir.mkdir(exist_ok=True)
    v_msa = Path(pde_results["core_154aa"]["msa"])
    unc_pre = Path(pde_results["core_154aa"]["prefix"])
    best_model = pde_results["core_154aa"]["report"]["best_model"]
    all_175 = sorted(list(shrew_raw.keys()) + [SOBECO_ID])
    c = meta["clades"]

    hyps = [
        ("S1_Sobeco_with_ToV", "PX207553 Sobecovirus ORF3a sister to Torovirus (ToV)", [SOBECO_ID] + c["ToV"]),
        ("S2_Sobeco_with_Merbeco", "PX207553 Sobecovirus ORF3a sister to Merbecovirus NS4b", [SOBECO_ID] + c["Merbeco"]),
        ("S3_Sobeco_with_EmbecoAlpha", "PX207553 Sobecovirus ORF3a sister to Embeco+AlphaCoV NS2", [SOBECO_ID] + c["Embeco"] + c["AlphaCoV"]),
        ("S4_Sobeco_with_RVA", "PX207553 Sobecovirus ORF3a sister to Rotavirus A VP3", [SOBECO_ID] + c["RVA"]),
        ("S5_Sobeco_with_RVBG", "PX207553 Sobecovirus ORF3a sister to Rotavirus B/G VP3", [SOBECO_ID] + c["RVBG"]),
        ("S6_Sobeco_with_KY370053", "PX207553 Sobecovirus ORF3a sister to Soracovirus KY370053 ORF4", [SOBECO_ID, meta["shrew_taxon"]]),
    ]
    cands = [("S0_unconstrained_ML", "Unconstrained 175-taxon ML tree", unc_pre.with_suffix(".treefile"))]
    for htag, hdesc, grp in hyps:
        cf = au_dir / f"{htag}.constraint.nwk"
        cf.write_text(make_single_split_constraint(grp, all_175) + "\n")
        cp = au_dir / htag
        run_iqtree(
            ["iqtree3", "-s", str(v_msa), "-st", "AA", "-m", best_model, "-g", str(cf), "-T", "4", "--seed", "2024", "-pre", str(cp), "-redo"],
            f"Sobecovirus AU Constrained {htag}",
            cp,
        )
        cands.append((htag, hdesc, cp.with_suffix(".treefile")))

    cand_file = au_dir / "Sobeco_175_candidates.trees"
    with open(cand_file, "w") as fh:
        for _, _, tf in cands:
            fh.write(tf.read_text().strip() + "\n")

    au_pre = au_dir / "Sobeco_175_AU_test"
    run_iqtree(
        ["iqtree3", "-s", str(v_msa), "-st", "AA", "-m", best_model, "-z", str(cand_file), "-n", "0", "-zb", "10000", "-zw", "-au", "-T", "4", "--seed", "2024", "-pre", str(au_pre), "-redo"],
        "Sobecovirus 175-taxon AU Test",
        au_pre,
    )
    au_rows = parse_iqtree_au_table(str(au_pre.with_suffix(".iqtree")))
    for r, (htag, hdesc, _) in zip(au_rows, cands):
        r["hypothesis"] = htag
        r["description"] = hdesc
        r["model"] = best_model
        r["rejected_AU_0.05"] = bool(r["p_AU"] < 0.05)

    df_au = pd.DataFrame(au_rows)
    df_au.to_csv(OUT_DIR / "sobecovirus_175_au_tests.csv", index=False)

    # Also inspect Sobecovirus placement inside BOTH NidoRdRp 146-taxon FL-only AND 148-taxon trees (rooted at ToV)
    from dash_01_export_ws1 import build_nidordrp_tip_classifier
    nido_tip_info, _, tov_set_145 = build_nidordrp_tip_classifier()
    tov_tip = sorted(tov_set_145)[0]
    rdrp_t2c = {k: v["clade"] for k, v in nido_tip_info.items()}
    rdrp_146_plc = inspect_taxon_placement(
        rdrp_146_pre.with_suffix(".treefile"), SOBECO_RDRP_ID, rdrp_t2c, outgroup_taxon=tov_tip
    )

    # On 148-taxon tree, score monophyly of all 3 Sobecovirus sequences (PX207553 + OR640966 + OR640967)
    # AND their exact sister clade inside Betacoronavirus using strictly unmodified split supports!
    t148 = dendropy.Tree.get(path=str(rdrp_148_pre.with_suffix(".treefile")), schema="newick", preserve_underscores=True)
    sp148, all148 = get_tree_splits_with_support(t148)
    sobeco_3 = {SOBECO_RDRP_ID} | set(rus_rdrps.keys())
    sob3_mono = score_bipartition(t148, sobeco_3, sp148, all148)
    t148_r = t148.clone(depth=2)
    t148_r.reroot_at_edge(t148_r.find_node_with_taxon_label(tov_tip).edge)
    sob3_mrca = t148_r.mrca(taxon_labels=sorted(sobeco_3))
    sob3_par = sob3_mrca.parent_node
    sob3_sib_leaves = [lf.taxon.label for ch in sob3_par.child_nodes() if ch is not sob3_mrca for lf in ch.leaf_iter()]
    sob3_sib_clades = dict(Counter(rdrp_t2c.get(x, x) for x in sob3_sib_leaves))
    sob3_par_sup = score_bipartition(t148, set(sob3_sib_leaves) | sobeco_3, sp148, all148)["label"]
    rdrp_148_plc = {
        "sobecovirus_3_taxa": sorted(sobeco_3),
        "sobecovirus_3_monophyletic": sob3_mono["present"],
        "sobecovirus_3_support": sob3_mono["label"],
        "sobecovirus_3_sister_clades_rooted_ToV": sob3_sib_clades,
        "sobecovirus_3_plus_sister_support": sob3_par_sup,
    }

    # =========================================================================
    # PART 4: Matched-Core Pairwise %ID of PX207553 ORF3a vs Sorex araneus AKAP7,
    #         True Human 5JJ2 AKAP7, Rat 2VFK, and all 6 Viral PDE clades!
    # =========================================================================
    print("\n=== [WS1-F3c Part 4] Matched-Core %ID: PX207553 vs Sorex/Human AKAP7 & Viral PDEs ===", flush=True)
    from Bio.PDB import PDBParser
    from Bio.SeqUtils import seq1
    parser = PDBParser(QUIET=True)
    def get_pdb_seq(relp):
        ch = next(parser.get_structure("s", str(REPO_ROOT / relp)).get_chains())
        return "".join(seq1(r.resname) for r in ch.get_residues() if r.id[0] == " " and "CA" in r)

    human_5jj2 = get_pdb_seq("results/ws3_structures/pdb_refs/AF_Q9P0M2_Human_AKAP7_PDE205.pdb")
    rat_2vfk = get_pdb_seq("results/ws3_structures/pdb_refs/2VFK_HsAKAP7_AMP.pdb")
    sorex_recs = list(SeqIO.parse(F3_DIR / "sorex_araneus_akap7.fasta", "fasta"))
    sorex_fl = str(next(r.seq for r in sorex_recs if "XP_054991277" in r.id))
    a_sh = al.align(human_5jj2, sorex_fl)[0]
    sorex_pde = sorex_fl[a_sh.aligned[1][0][0] : a_sh.aligned[1][-1][1]]

    # Build a clean MAFFT-L-INS-i MSA of PX207553_core + Sorex AKAP7 + Human 5JJ2 + Rat 2VFK + 6 viral clade reps + KY370053
    raw_vpde = {r.id: str(r.seq).upper() for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")}
    cmp_seqs = {
        "PX207553_Sobecovirus_ORF3a_core": px_core,
        "Sorex_araneus_AKAP7_XP054991277_PDE": sorex_pde,
        "TrueHuman_5JJ2_Q9P0M2_AKAP7_PDE205": human_5jj2,
        "Rat_2VFK_Q6JP77_AKAP7_PDE205": rat_2vfk,
        "ToV_Berne_ToV": raw_vpde["Berne_ToV"],
        "ToV_Antelope_ToV": raw_vpde["Antelope_ToV"],
        "Embeco_MHV_AY700211": raw_vpde["AY700211_-_nonstructural_protein_2a_CDS"][:184],
        "AlphaCoV_KY370045": raw_vpde["KY370045_-_Orf2"][:188],
        "Merbeco_NeoCoV_5038": raw_vpde["NeoCoV_5038"][:207],
        "RVA_MK292705": raw_vpde["MK292705"],
        "RVBG_LC185664": raw_vpde["LC185664"],
        "Soracovirus_KY370053_ORF4_core160": shrew_raw[meta["shrew_taxon"]][:160],
    }
    cmp_raw = OUT_DIR / "sobecovirus_vs_akap7_and_clades_raw.fasta"
    with open(cmp_raw, "w") as fh:
        for k, v in cmp_seqs.items():
            fh.write(f">{k}\n{v}\n")
    cmp_msa = OUT_DIR / "sobecovirus_vs_akap7_and_clades_mafft_linsi.fasta"
    with open(cmp_msa, "w") as out_fh:
        subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(cmp_raw)], stdout=out_fh, check=True)

    aln_cmp = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(cmp_msa), "fasta")}
    px_aln = aln_cmp["PX207553_Sobecovirus_ORF3a_core"]
    blosum62 = substitution_matrices.load("BLOSUM62")

    id_rows = []
    for name, seq_a in aln_cmp.items():
        if name == "PX207553_Sobecovirus_ORF3a_core":
            continue
        matched_cols = 0
        ident = 0
        pos_blosum = 0
        blosum_sum = 0.0
        for ca, cb in zip(px_aln, seq_a):
            if ca not in ("-", "X") and cb not in ("-", "X"):
                matched_cols += 1
                if ca == cb:
                    ident += 1
                sc_b = blosum62[ca, cb]
                blosum_sum += float(sc_b)
                if sc_b > 0:
                    pos_blosum += 1
        id_rows.append({
            "target": name,
            "matched_core_cols": matched_cols,
            "identical_aa": ident,
            "pct_identity": round(100.0 * ident / max(matched_cols, 1), 2),
            "pct_positive_blosum62": round(100.0 * pos_blosum / max(matched_cols, 1), 2),
            "mean_blosum62_per_col": round(blosum_sum / max(matched_cols, 1), 3),
        })
    df_id = pd.DataFrame(id_rows).sort_values("pct_identity", ascending=False)
    df_id.to_csv(OUT_DIR / "sobecovirus_vs_akap7_and_clades_core_identity.csv", index=False)

    # =========================================================================
    # PART 5: 3D-Structure-Anchored 174-Taxon Pan-Viral + Sobecovirus Core Tree
    #         & AU Test (using confirmed AF3 model_0 of PX207553 core79_232!)
    # =========================================================================
    print("\n=== [WS1-F3c Part 5] 3D-Structure-Anchored 174-Taxon Pan-Viral + Sobecovirus Core ===", flush=True)
    from Bio.PDB import MMCIFParser, PDBIO, Select

    class ChainASelect(Select):
        def accept_chain(self, chain):
            return chain.id == "A"
        def accept_residue(self, res):
            return res.id[0] == " "

    cif_p = (
        REPO_ROOT / "results" / "ws3c_af3_validation" / "phase3_af3_raw"
        / "px207553_sobecovirus_orf3a_core79_232_amp"
        / "fold_px207553_sobecovirus_orf3a_core79_232_amp_model_0.cif"
    )
    sobeco_pdb = OUT_DIR / "PX207553_Sobecovirus_core79_232_AF3_model0_chainA.pdb"
    if not sobeco_pdb.exists():
        st_px = MMCIFParser(QUIET=True).get_structure("px", str(cif_p))
        io_px = PDBIO()
        io_px.set_structure(st_px)
        io_px.save(str(sobeco_pdb), ChainASelect())

    struct7 = [
        ("Embeco", "original_data/structural_models/AncEmbeco_Core_ranked_0.pdb"),
        ("RVA", "results/ws3_structures/pdb_refs/4RPT_RVA_VP3.pdb"),
        ("Merbeco", "original_data/structural_models/AncMERS_Core_ranked_0.pdb"),
        ("ToV", "original_data/structural_models/AncToV_ranked_0.pdb"),
        ("RVBG", "original_data/structural_models/AncRVB_ranked_0.pdb"),
        ("AlphaCoV", "original_data/structural_models/AncAlphaCoV_Core_ranked_0.pdb"),
        ("Sobecovirus", str(sobeco_pdb.relative_to(REPO_ROOT))),
    ]
    list7 = OUT_DIR / "seven_clade_pdbs.list"
    list7.write_text("\n".join(p for _, p in struct7) + "\n", encoding="utf-8")
    proc7 = subprocess.run(
        ["USalign", "-dir", str(REPO_ROOT) + "/", str(list7), "-mm", "4", "-mol", "prot", "-ter", "1", "-outfmt", "1"],
        capture_output=True, text=True, check=True,
    )
    (OUT_DIR / "usalign_7clade_with_sobeco_msta_raw.txt").write_text(proc7.stdout, encoding="utf-8")

    msta7 = {}
    cur7 = None
    for line in proc7.stdout.splitlines():
        if line.startswith(">"):
            cur7 = next(k for k, p in struct7 if Path(p).name in line)
            msta7[cur7] = []
        elif cur7 and line.strip() and not line.startswith("#") and not line.startswith("$"):
            msta7[cur7].append(line.strip())
    msta7 = {k: "".join(v) for k, v in msta7.items()}
    m7_len = len(msta7["Embeco"])
    cols7_ge2 = [j for j in range(m7_len) if sum(1 for k in msta7 if msta7[k][j] != "-") >= 2]

    # Map each clade rep residue index -> MSTA7 col
    res2m7 = {}
    pdb7_seqs = {}
    for k, p in struct7:
        ps = get_pdb_seq(p)
        pdb7_seqs[k] = ps
        assert msta7[k].replace("-", "") == ps
        mp = {}
        ri = 0
        for ci, ch in enumerate(msta7[k]):
            if ch != "-":
                mp[ri] = ci
                ri += 1
        res2m7[k] = mp

    # Project all 173 viral PDEs + PX207553_Sobecovirus_ORF3a onto cols7_ge2
    proj174 = {}
    for cname in ["Embeco", "RVA", "Merbeco", "ToV", "RVBG", "AlphaCoV"]:
        rep_id = f"__REP7_{cname}__"
        rfa = OUT_DIR / f"tmp7_{cname}_raw.fasta"
        afa = OUT_DIR / f"tmp7_{cname}_aln.fasta"
        with open(rfa, "w") as fh:
            fh.write(f">{rep_id}\n{pdb7_seqs[cname]}\n")
            for tid in meta["clades"][cname]:
                fh.write(f">{tid}\n{raw_vpde[tid]}\n")
        if not afa.exists():
            with open(afa, "w") as out_fh:
                subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--thread", "3", "--quiet", str(rfa)], stdout=out_fh, check=True)
        crecs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(afa), "fasta")}
        w2m = {}
        ri = 0
        for wcol, ch in enumerate(crecs[rep_id]):
            if ch != "-":
                w2m[wcol] = res2m7[cname][ri]
                ri += 1
        for tid in meta["clades"][cname]:
            grid = ["-"] * m7_len
            for wcol, mcol in w2m.items():
                grid[mcol] = crecs[tid][wcol]
            proj174[tid] = "".join(grid[j] for j in cols7_ge2)
    proj174[SOBECO_ID] = "".join(msta7["Sobecovirus"][j] for j in cols7_ge2)

    msa174_3d = OUT_DIR / "ViralPDEs_174_3D_anchored_with_Sobeco.fasta"
    ordered173 = [r.id for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")]
    with open(msa174_3d, "w") as fh:
        for tid in ordered173 + [SOBECO_ID]:
            fh.write(f">{tid}\n{proj174[tid]}\n")
    print(f"  Wrote {msa174_3d.name}: 174 taxa x {len(cols7_ge2)} 3D-anchored core cols", flush=True)

    pre174_3d = OUT_DIR / "ViralPDEs_174_3D_anchored_with_Sobeco_mfp"
    run_iqtree(
        [
            "iqtree3", "-s", str(msa174_3d), "-st", "AA", "-m", "MFP", "-mset", MSET_FAST, "-cmax", "6",
            "-B", "1000", "-alrt", "1000", "-bnni", "-T", "4", "--seed", "2024",
            "-pre", str(pre174_3d), "-redo",
        ],
        "ViralPDEs 174 3D-anchored + Sobecovirus MFP",
        pre174_3d,
    )
    rep174_3d = parse_iqtree_report(str(pre174_3d.with_suffix(".iqtree")))
    plc174_3d = inspect_taxon_placement(
        pre174_3d.with_suffix(".treefile"), SOBECO_ID, t2c, outgroup_taxon="AY700211_-_nonstructural_protein_2a_CDS"
    )
    print(f"  [3D-anchored 174] Model={rep174_3d['best_model']}, placement={plc174_3d}", flush=True)

    # Formal AU test on the 3D-anchored 174-taxon alignment too!
    au3d_dir = OUT_DIR / "au_test_sobeco_174_3D"
    au3d_dir.mkdir(exist_ok=True)
    m3d = rep174_3d["best_model"]
    all_174 = sorted(ordered173 + [SOBECO_ID])
    hyps3d = [
        ("S1_Sobeco_with_ToV", "PX207553 Sobecovirus ORF3a sister to Torovirus (ToV)", [SOBECO_ID] + c["ToV"]),
        ("S2_Sobeco_with_Merbeco", "PX207553 Sobecovirus ORF3a sister to Merbecovirus NS4b", [SOBECO_ID] + c["Merbeco"]),
        ("S3_Sobeco_with_EmbecoAlpha", "PX207553 Sobecovirus ORF3a sister to Embeco+AlphaCoV NS2", [SOBECO_ID] + c["Embeco"] + c["AlphaCoV"]),
        ("S4_Sobeco_with_RVA", "PX207553 Sobecovirus ORF3a sister to Rotavirus A VP3", [SOBECO_ID] + c["RVA"]),
        ("S5_Sobeco_with_RVBG", "PX207553 Sobecovirus ORF3a sister to Rotavirus B/G VP3", [SOBECO_ID] + c["RVBG"]),
    ]
    from concurrent.futures import ThreadPoolExecutor

    cands3d = [("S0_unconstrained_ML", "Unconstrained 174-taxon 3D-anchored ML tree", pre174_3d.with_suffix(".treefile"))]
    jobs3d = []
    for htag, hdesc, grp in hyps3d:
        cf = au3d_dir / f"{htag}.constraint.nwk"
        cf.write_text(make_single_split_constraint(grp, all_174) + "\n")
        cp = au3d_dir / htag
        jobs3d.append((htag, hdesc, cf, cp))
        cands3d.append((htag, hdesc, cp.with_suffix(".treefile")))

    def _run_one_3d(item):
        htag, _, cf, cp = item
        run_iqtree(
            ["iqtree3", "-s", str(msa174_3d), "-st", "AA", "-m", m3d, "-g", str(cf), "-T", "4", "--seed", "2024", "-pre", str(cp), "-redo"],
            f"3D-174 AU Constrained {htag}",
            cp,
        )

    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(_run_one_3d, jobs3d))
    c3d_file = au3d_dir / "Sobeco_174_3D_candidates.trees"
    with open(c3d_file, "w") as fh:
        for _, _, tf in cands3d:
            fh.write(tf.read_text().strip() + "\n")
    au3d_pre = au3d_dir / "Sobeco_174_3D_AU_test"
    run_iqtree(
        ["iqtree3", "-s", str(msa174_3d), "-st", "AA", "-m", m3d, "-z", str(c3d_file), "-n", "0", "-zb", "10000", "-zw", "-au", "-T", "4", "--seed", "2024", "-pre", str(au3d_pre), "-redo"],
        "Sobecovirus 174-taxon 3D-anchored AU Test",
        au3d_pre,
    )
    au3d_rows = parse_iqtree_au_table(str(au3d_pre.with_suffix(".iqtree")))
    for r, (htag, hdesc, _) in zip(au3d_rows, cands3d):
        r["hypothesis"] = htag
        r["description"] = hdesc
        r["model"] = m3d
        r["rejected_AU_0.05"] = bool(r["p_AU"] < 0.05)
    df_au3d = pd.DataFrame(au3d_rows)
    df_au3d.to_csv(OUT_DIR / "sobecovirus_174_3D_au_tests.csv", index=False)

    summary = {
        "rus_fragment_coverage_audit": rus_cov_audit,
        "sobecovirus_rdrp_146_FLonly_placement": rdrp_146_plc,
        "sobecovirus_rdrp_146_FLonly_report": parse_iqtree_report(str(rdrp_146_pre.with_suffix(".iqtree"))),
        "sobecovirus_rdrp_148_with_RUS_placement": rdrp_148_plc,
        "sobecovirus_rdrp_148_with_RUS_report": parse_iqtree_report(str(rdrp_148_pre.with_suffix(".iqtree"))),
        "sobecovirus_pde_175": pde_results,
        "sobecovirus_175_au_tests": au_rows,
        "sobecovirus_pde_174_3D_anchored": {"report": rep174_3d, "placement": plc174_3d, "n_cols": len(cols7_ge2)},
        "sobecovirus_174_3D_au_tests": au3d_rows,
        "sobecovirus_core_identity_vs_akap7_and_clades": id_rows,
    }
    (OUT_DIR / "sobecovirus_phylo_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== Sobecovirus ORF3a Matched-Core %ID vs AKAP7 & Viral PDEs ===", flush=True)
    print(df_id.to_string(index=False), flush=True)
    print("\n=== Sobecovirus RdRp Placement (146-taxon FL-only) ===", flush=True)
    print(json.dumps(rdrp_146_plc, indent=2))
    print("\n=== Sobecovirus RdRp Placement (148-taxon incl. OR640966 & OR640967) ===", flush=True)
    print(json.dumps(rdrp_148_plc, indent=2))
    print("\n=== Sobecovirus ORF3a AU Test (175 taxa MAFFT) ===", flush=True)
    print(df_au[["hypothesis", "logL", "deltaL", "p_KH", "p_SH", "c_ELW", "p_AU", "rejected_AU_0.05"]].to_string(index=False), flush=True)
    print("\n=== Sobecovirus ORF3a AU Test (174 taxa 3D-Anchored) ===", flush=True)
    print(df_au3d[["hypothesis", "logL", "deltaL", "p_KH", "p_SH", "c_ELW", "p_AU", "rejected_AU_0.05"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
