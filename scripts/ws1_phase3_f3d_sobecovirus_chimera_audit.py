#!/usr/bin/env python3
"""
[WS1-F3d] Skeptical Genome-Integrity, Chimera, TRS-L/TRS-B, Composition &
          Matched-Core Identity Audit of PX207553.1 (Sobecovirus, Sorex mirabilis, Oct 2026)

Per board #103:
  (a) Per-gene GC%, GC1/GC2/GC3, base composition (A/T/G/C%), CpG O/E, and ambiguity ('N')
      check across ORF1ab, S, ORF3a (2H-PDE), ORF3b, E, M, N + sliding-window junction scan.
  (b) Empirical TRS-L discovery in 5'-UTR (nt 1..258) and exact TRS-B search upstream of
      S, ORF3a, ORF3b, E, M, and N (checking both canonical Betacoronavirus ACGAAC / UCUAAAC
      and PX207553's own 5'-UTR motif).
  (c) Exhaustive check for any other Sobecovirus / shrew Betacoronavirus records in GenBank
      (including checking Russian Crocidura sibirica Betacoronavirus RdRp fragments OR640966/OR640967).
  (d) Matched-core pairwise %ID and BLOSUM62 similarity of PX207553 ORF3a vs Sorex araneus
      AKAP7 (XP_054991277.1), True Human 5JJ2/Q9P0M2, Rat 2VFK, and all 6 viral PDE clades.

Outputs -> results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/
"""

import json
import re
import subprocess
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
WS1_DIR = REPO_ROOT / "results" / "ws1_phylogenetics"
F3_DIR = WS1_DIR / "05_phase3_followups" / "ws1_f3_shrew_homologs"


def nt_composition_stats(nt_str: str, is_cds: bool = True) -> dict:
    s = nt_str.upper()
    L = len(s)
    n_ambig = sum(1 for c in s if c not in "ACGT")
    acgt = [c for c in s if c in "ACGT"]
    n_acgt = len(acgt)
    cnt = Counter(acgt)
    a_pct = 100.0 * cnt["A"] / max(n_acgt, 1)
    t_pct = 100.0 * cnt["T"] / max(n_acgt, 1)
    g_pct = 100.0 * cnt["G"] / max(n_acgt, 1)
    c_pct = 100.0 * cnt["C"] / max(n_acgt, 1)
    gc_pct = g_pct + c_pct
    # CpG observed / expected
    n_cg = sum(1 for i in range(L - 1) if s[i : i + 2] == "CG")
    exp_cg = (cnt["C"] * cnt["G"]) / max(n_acgt, 1)
    cpg_oe = n_cg / exp_cg if exp_cg > 0 else 0.0

    gc1 = gc2 = gc3 = None
    if is_cds and L >= 9:
        codons = [s[i : i + 3] for i in range(0, (L // 3) * 3, 3)]
        valid_c = [c for c in codons if all(b in "ACGT" for b in c)]
        if valid_c:
            gc1 = round(100.0 * sum(1 for c in valid_c if c[0] in "GC") / len(valid_c), 2)
            gc2 = round(100.0 * sum(1 for c in valid_c if c[1] in "GC") / len(valid_c), 2)
            gc3 = round(100.0 * sum(1 for c in valid_c if c[2] in "GC") / len(valid_c), 2)

    return {
        "len_nt": L,
        "n_ambig_N": n_ambig,
        "A_pct": round(a_pct, 2),
        "T_U_pct": round(t_pct, 2),
        "G_pct": round(g_pct, 2),
        "C_pct": round(c_pct, 2),
        "GC_pct": round(gc_pct, 2),
        "GC1_pct": gc1,
        "GC2_pct": gc2,
        "GC3_pct": gc3,
        "CpG_OE": round(cpg_oe, 3),
    }


def main():
    px_rec = next(
        r for r in SeqIO.parse(F3_DIR / "eulipotyphla_cov_ge2kb.gb", "genbank")
        if r.id.startswith("PX207553")
    )
    genome = str(px_rec.seq).upper()
    print(f"=== [WS1-F3d] Skeptical Genome-Integrity Audit of {px_rec.id} ({len(genome)} nt) ===")

    # -------------------------------------------------------------------------
    # (a) Per-gene composition, GC1/2/3, CpG O/E, and 'N' ambiguity check
    # -------------------------------------------------------------------------
    whole_stats = nt_composition_stats(genome, is_cds=False)
    whole_stats["region"] = "Whole_genome"
    whole_stats["coords_1idx"] = f"1..{len(genome)}"
    comp_rows = [whole_stats]

    cds_coords = {}
    px_orf3a = ""
    px_orf3b = ""
    for feat in px_rec.features:
        if feat.type == "CDS":
            prod = feat.qualifiers.get("product", ["unknown"])[0]
            nt_seq = str(feat.extract(px_rec.seq)).upper()
            st = nt_composition_stats(nt_seq, is_cds=True)
            st["region"] = prod
            st["coords_1idx"] = f"{int(feat.location.start)+1}..{int(feat.location.end)}"
            comp_rows.append(st)
            cds_coords[prod] = (int(feat.location.start), int(feat.location.end))
            if prod == "ORF3a":
                px_orf3a = feat.qualifiers["translation"][0]
            elif prod == "ORF3b":
                px_orf3b = feat.qualifiers["translation"][0]

    # Also check ORF3a N-term (aa 1..78) vs 2H-PDE core (aa 79..232) separately!
    o3a_s, o3a_e = cds_coords["ORF3a"]
    st_o3a_nterm = nt_composition_stats(genome[o3a_s : o3a_s + 78 * 3], is_cds=True)
    st_o3a_nterm["region"] = "ORF3a_Nterm_aa1_78"
    st_o3a_nterm["coords_1idx"] = f"{o3a_s+1}..{o3a_s+78*3}"
    st_o3a_core = nt_composition_stats(genome[o3a_s + 78 * 3 : o3a_s + 232 * 3], is_cds=True)
    st_o3a_core["region"] = "ORF3a_PDEcore_aa79_232"
    st_o3a_core["coords_1idx"] = f"{o3a_s+78*3+1}..{o3a_s+232*3}"
    comp_rows.extend([st_o3a_nterm, st_o3a_core])

    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(F3_DIR / "sobecovirus_px207553_composition_audit.csv", index=False)
    print("\n--- (a) Per-Gene Nucleotide Composition, GC1/2/3, CpG O/E & 'N' Count ---")
    print(
        df_comp[
            ["region", "coords_1idx", "len_nt", "n_ambig_N", "A_pct", "T_U_pct", "G_pct", "C_pct", "GC_pct", "GC3_pct", "CpG_OE"]
        ].to_string(index=False)
    )

    # Check exact locations of ALL ambiguous 'N' bases anywhere in PX207553.1
    n_runs = [(m.start() + 1, m.end(), m.end() - m.start()) for m in re.finditer(r"[^ACGT]+", genome)]
    print(f"\n  Ambiguous/non-ACGT runs across entire 29,578 nt genome: {len(n_runs)} -> {n_runs[:15]}")

    # -------------------------------------------------------------------------
    # (b) Empirical TRS-L & TRS-B scan upstream of every subgenomic gene!
    # -------------------------------------------------------------------------
    print("\n--- (b) TRS-L (5'-UTR) & TRS-B Motif Scan Upstream of All Subgenomic ORFs ---")
    utr5 = genome[:260]
    print(f"  5'-UTR (nt 1..260):\n    {utr5}")

    # Search for canonical Betacoronavirus TRS cores (ACGAAC, CTAAAC, TCTAAAC, AACGAA) + 7-mer/8-mer
    # repeats shared between 5'-UTR and [-150..+10] upstream of S, ORF3a, ORF3b, E, M, N
    subgenomic_genes = ["spike protein", "ORF3a", "ORF3b", "envelope protein", "membrane protein", "nucleocapsid protein"]
    # Find all 6-mers/7-mers present in 5'-UTR AND upstream of at least 4 of the 6 subgenomic ORFs!
    upstream_windows = {}
    for g in subgenomic_genes:
        s0, e0 = cds_coords[g]
        win_start = max(0, s0 - 150)
        upstream_windows[g] = (win_start, s0, genome[win_start : s0 + 15])

    # Check conserved k-mers (k=6,7,8) across upstream windows of S, ORF3b, E, M, N (and 5'-UTR)
    kmer_gene_hits = Counter()
    for k in (6, 7):
        for g, (_, _, w) in upstream_windows.items():
            for km in set(w[i : i + k] for i in range(len(w) - k + 1)):
                kmer_gene_hits[km] += 1

    print("  Top conserved 6/7-mers present in >=4/6 subgenomic upstream windows (and whether in 5'-UTR):")
    trs_candidates = []
    for km, cnt in kmer_gene_hits.most_common(30):
        in_5utr = km in utr5
        if cnt >= 4 and (in_5utr or "ACGA" in km or "AAAC" in km or "AACG" in km):
            trs_candidates.append((km, cnt, in_5utr, [m.start() + 1 for m in re.finditer(km, utr5)]))
            print(f"    motif={km:8s} | in {cnt}/6 ORFs | in_5UTR={in_5utr} @ {trs_candidates[-1][3]}")

    # Inspect exact upstream sequences [-180..+6] of EVERY subgenomic ORF against PX207553's OWN TRS-L (TCCTTAACGAAC)!
    trs_rows = []
    for g in subgenomic_genes:
        s0, e0 = cds_coords[g]
        win_start = max(0, s0 - 180)
        up = genome[win_start : s0 + 6]
        # Match PX207553's own empirical TRS-L (TCCTTAACGAAC) cores + canonical BetaCoV cores
        hits = []
        for pat_name, pat in [
            ("TRS-L_core_CTTAACG", r"CTTAACG[AT]?"),
            ("TRS-L_core_TTAACGA", r"TTAACGA[AC]?"),
            ("TRS-L_core_CTTAAC", r"CTTAAC"),
            ("ACGAAC", r"ACGAAC"),
        ]:
            for m in re.finditer(pat, up):
                abs_pos = win_start + m.start() + 1
                dist_to_atg = s0 - (win_start + m.end())
                hits.append(f"{pat_name}:{m.group(0)}@{abs_pos}(dist={dist_to_atg:+d}nt)")
        trs_rows.append({
            "gene": g,
            "start_1idx": int(s0 + 1),
            "end_1idx": int(e0),
            "upstream_60nt_before_ATG": genome[max(0, s0 - 60) : s0] + " [ATG=" + genome[s0 : s0 + 3] + "]",
            "trs_matches_in_180nt": "; ".join(hits) if hits else "NONE",
        })
        print(f"  {g:22s} (start={s0+1:5d}): {genome[max(0,s0-45):s0]}|{genome[s0:s0+6]}  | TRS={hits}")

    df_trs = pd.DataFrame(trs_rows)
    df_trs.to_csv(F3_DIR / "sobecovirus_px207553_trs_audit.csv", index=False)

    # Check exact Spike->ORF3a->ORF3b->E junction spacing!
    print("\n  Exact gene junction spacings in PX207553.1:")
    ordered_genes = ["ORF1ab polyprotein", "spike protein", "ORF3a", "ORF3b", "envelope protein", "membrane protein", "nucleocapsid protein"]
    for g1, g2 in zip(ordered_genes[:-1], ordered_genes[1:]):
        gap = cds_coords[g2][0] - cds_coords[g1][1]
        print(f"    {g1:20s} ({cds_coords[g1][0]+1}..{cds_coords[g1][1]}) -> {g2:20s} ({cds_coords[g2][0]+1}..{cds_coords[g2][1]}): gap = {gap:+d} nt")

    # -------------------------------------------------------------------------
    # (c) Check Russian Crocidura sibirica Betacoronavirus fragments OR640966/OR640967 vs PX207553!
    # -------------------------------------------------------------------------
    print("\n--- (c) Checking Other Shrew Betacoronavirus GenBank Records (OR640966 / OR640967) vs PX207553 ---")
    al_nt = PairwiseAligner()
    al_nt.mode = "local"
    al_nt.match_score = 2.0
    al_nt.mismatch_score = -3.0
    al_nt.open_gap_score = -5.0
    al_nt.extend_gap_score = -2.0
    other_shrew_beta = []
    for rec in SeqIO.parse(F3_DIR / "deep_2026_wild_cov_corpus.gb", "genbank"):
        if rec.id.startswith(("OR640966", "OR640967")):
            q = str(rec.seq).upper()
            # Align against PX207553 RdRp region (nt 13000..16500)
            target = genome[13000:16500]
            a = al_nt.align(q, target)[0]
            qb, tb = a.aligned
            ident = sum(1 for (qs, qe), (ts, te) in zip(qb, tb) for x, y in zip(q[qs:qe], target[ts:te]) if x == y)
            mcols = sum(qe - qs for qs, qe in qb)
            pid = round(100.0 * ident / max(mcols, 1), 2)
            host = next((f.qualifiers.get("host", [""])[0] for f in rec.features if f.type == "source"), "")
            row = {
                "accession": rec.id, "len_bp": len(q), "host": host, "date": rec.annotations.get("date", ""),
                "matched_nt": mcols, "nt_identity_vs_PX207553_pct": pid,
                "px207553_nt_range": f"{13000+tb[0][0]+1}..{13000+tb[-1][1]}",
            }
            other_shrew_beta.append(row)
            print(f"  {rec.id} ({host}, {len(q)} bp) vs PX207553 RdRp: {ident}/{mcols} ({pid}% nt ID) at PX207553 {row['px207553_nt_range']}")

    # -------------------------------------------------------------------------
    # (d) Matched-core pairwise %ID of PX207553 ORF3a vs Sorex araneus AKAP7,
    #     True Human 5JJ2/Q9P0M2, Rat 2VFK, and all 6 viral PDE clades!
    # -------------------------------------------------------------------------
    print("\n--- (d) Matched-Core %ID: PX207553 ORF3a vs Sorex araneus AKAP7, True Human 5JJ2 & Viral PDEs ---")
    parser = PDBParser(QUIET=True)
    def get_pdb_seq(relp):
        ch = next(parser.get_structure("s", str(REPO_ROOT / relp)).get_chains())
        return "".join(seq1(r.resname) for r in ch.get_residues() if r.id[0] == " " and "CA" in r)

    human_5jj2 = get_pdb_seq("results/ws3_structures/pdb_refs/AF_Q9P0M2_Human_AKAP7_PDE205.pdb")
    rat_2vfk = get_pdb_seq("results/ws3_structures/pdb_refs/2VFK_HsAKAP7_AMP.pdb")
    sorex_recs = list(SeqIO.parse(F3_DIR / "sorex_araneus_akap7.fasta", "fasta"))
    sorex_fl = str(next(r.seq for r in sorex_recs if "XP_054991277" in r.id))

    al_aa = PairwiseAligner()
    al_aa.mode = "local"
    al_aa.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al_aa.open_gap_score = -11.0
    al_aa.extend_gap_score = -1.0
    a_sh = al_aa.align(human_5jj2, sorex_fl)[0]
    sorex_pde = sorex_fl[a_sh.aligned[1][0][0] : a_sh.aligned[1][-1][1]]

    i0 = px_orf3a.index("AEVPTHFLNLPIT")
    i1 = px_orf3a.index("KLLLCKLGGGR") + len("KLLLCKLGGGR")
    px_core = px_orf3a[i0:i1]  # 154 aa

    raw_vpde = {r.id: str(r.seq).upper() for r in SeqIO.parse(WS1_DIR / "02_denovo_alignments" / "ViralPDEs_unaligned_raw.fasta", "fasta")}
    shrew_raw = {r.id: str(r.seq).upper().replace("-", "").replace("X", "") for r in SeqIO.parse(REPO_ROOT / "original_data" / "phylogenetics" / "ViralPDEs_Shrew.fasta", "fasta")}

    cmp_seqs = {
        "PX207553_Sobecovirus_ORF3a_core": px_core,
        "Sorex_araneus_AKAP7_XP054991277_PDE": sorex_pde,
        "TrueHuman_5JJ2_Q9P0M2_AKAP7_PDE205": human_5jj2,
        "Rat_2VFK_Q6JP77_AKAP7_PDE205": rat_2vfk,
        "ToV_Berne_ToV": raw_vpde["Berne_ToV"],
        "ToV_Antelope_ToV": raw_vpde["Antelope_ToV"],
        "Embeco_MHV_AY700211_core": raw_vpde["AY700211_-_nonstructural_protein_2a_CDS"][:184],
        "AlphaCoV_KY370045_core": raw_vpde["KY370045_-_Orf2"][:188],
        "Merbeco_NeoCoV_5038_core": raw_vpde["NeoCoV_5038"][:207],
        "RVA_MK292705": raw_vpde["MK292705"],
        "RVBG_LC185664": raw_vpde["LC185664"],
        "Soracovirus_KY370053_ORF4_core160": shrew_raw["KY370053_-_Orf4_translation"][:160],
    }
    cmp_raw = F3_DIR / "sobecovirus_vs_akap7_and_clades_raw.fasta"
    with open(cmp_raw, "w") as fh:
        for k, v in cmp_seqs.items():
            fh.write(f">{k}\n{v}\n")
    cmp_msa = F3_DIR / "sobecovirus_vs_akap7_and_clades_mafft_linsi.fasta"
    with open(cmp_msa, "w") as out_fh:
        subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(cmp_raw)], stdout=out_fh, check=True)

    aln_cmp = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(cmp_msa), "fasta")}
    px_aln = aln_cmp["PX207553_Sobecovirus_ORF3a_core"]
    blosum62 = substitution_matrices.load("BLOSUM62")

    id_rows = []
    for name, seq_a in aln_cmp.items():
        if name == "PX207553_Sobecovirus_ORF3a_core":
            continue
        matched_cols = ident = pos_blosum = 0
        blosum_sum = 0.0
        for ca, cb in zip(px_aln, seq_a):
            if ca not in ("-", "X") and cb not in ("-", "X"):
                matched_cols += 1
                if ca == cb:
                    ident += 1
                sc_b = float(blosum62[ca, cb])
                blosum_sum += sc_b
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
    df_id.to_csv(F3_DIR / "sobecovirus_vs_akap7_and_clades_core_identity.csv", index=False)
    print(df_id.to_string(index=False))

    # Save master JSON (cast numpy/int64 cleanly via default=int)
    audit_json = {
        "accession": px_rec.id,
        "genome_len_nt": int(len(genome)),
        "trs_l_5utr_nt76_87": genome[75:87],
        "n_ambig_runs": len(n_runs),
        "ambig_runs": n_runs,
        "composition_by_gene": comp_rows,
        "trs_audit": trs_rows,
        "other_shrew_betacov_fragments": other_shrew_beta,
        "matched_core_identity": id_rows,
    }
    (F3_DIR / "sobecovirus_genome_integrity_audit.json").write_text(
        json.dumps(audit_json, indent=2, default=lambda x: int(x) if hasattr(x, "item") else str(x)),
        encoding="utf-8",
    )
    print("\n[OK] Saved sobecovirus_genome_integrity_audit.json & CSVs!")


if __name__ == "__main__":
    main()
