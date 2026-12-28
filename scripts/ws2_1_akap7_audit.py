#!/usr/bin/env python3
"""
Workstream 2 — Script 1: Forensic Audit of AKAP7 Provenance, Naive 'X'=='X' Padding Bias,
Unequal Slicing, AD(D/K/Q) Motif Edits, and Honest Apples-to-Apples Cross-Clade Divergence.

Strictly adheres to AGENTS.md & ANTI_MEMORY_AND_PITFALLS.md:
- Never modifies original_data/ or Supplementary Files/.
- Excludes {'-', 'X', 'x', '?', '.', '*'} from all clean sequence identity calculations.
- Strictly separates Rodent AlphaCoV (n=10, AncAlphaCoV) from Shrew AlphaCoV ORF4 (KY370053, ShrewOrf4).
- Documents exact Mouse NM_018747 vs Rat 2VFK (misannotated as Homo sapiens in PDB) vs true Human NP_057461.2 provenance.
"""

import csv
import glob
import json
import os
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio import PDB, SeqIO
from Bio.Data.PDBData import protein_letters_3to1

ROOT = Path(__file__).resolve().parent.parent
ORIG_PHYLO = ROOT / "original_data" / "phylogenetics"
ORIG_STRUCT = ROOT / "original_data" / "structural_models"
PDB_2VFK = ROOT / "results" / "ws3_structures" / "pdb_refs" / "2VFK_raw.pdb"
OUT_DIR = ROOT / "results" / "ws2_asr_divergence"
OUT_DIR.mkdir(parents=True, exist_ok=True)

BAD_CHARS = set("-Xx?.*")

# Canonical mammalian AKAP7 sequences verified directly from NCBI RefSeq & UniProt (2026-11-21):
# 1. Mouse (Mus musculus) AKAP7 isoform 1: NM_018747.5 -> NP_061217.3 / UniProt Q7TN79 (314 aa)
MOUSE_NP_061217_FL = (
    "MPFAAVDIQDDCGSPDVPQANPKRSKEEEEDRGDKNDHVKKRKKAKKDYQPNYFLSIPIT"
    "NKKITTGIKVLQNSILQQDKRLTKAMVGDGSFHITLLVMQLLNEDEVNIGTDALLELKPF"
    "VEEILEGKHLALPFQGIGTFQGQVGFVKLADGDHVSALLEIAETAKRTFREKGILAGESR"
    "TFKPHLTFMKLSKAPMLRKKGVRKIEPGLYEQFIDHRFGEELLYQIDLCSMLKKKQSNGY"
    "YHCESSIVIGEKDRREPEDAELVRLSKRLVENAVLKAVQQYLEETQNKKQPGEGNSTKAE"
    "EGDRNGDGSDNNRK"
)
# 2. Rat (Rattus norvegicus) AKAP7 isoforms delta/gamma: UniProt Q6JP77 (353 aa)
RAT_Q6JP77_FL = (
    "MERPAAGEIDANKCDHLSRGEEGTGDLETSPVGSLADLPFAAVDIQDDCGLPDVPQGNVP"
    "QGNPKRSKENRGDRNDHVKKRKKAKKDYQPNYFLSIPITNKKITAGIKVLQNSILRQDNR"
    "LTKAMVGDGSFHITLLVMQLLNEDEVNIGTDALLELKPFVEEILEGKHLTLPFHGIGTFQ"
    "GQVGFVKLADGDHVSALLEIAETAKRTFQEKGILAGESRTFKPHLTFMKLSKAPMLWKKG"
    "VRKIEPGLYEQFIDHRFGEEILYQIDLCSMLKKKQSNGYYHCESSIVIGEKDRKEPEDAE"
    "LVRLSKRLVENAVLKAVQQYLEETQNKKQPGEGNSVKAEEGDRNGDGSDNNRK"
)
# 3. Human (Homo sapiens) AKAP7 isoform gamma: NP_057461.2 / UniProt Q9P0M2 (348 aa)
HUMAN_NP_057461_FL = (
    "MERPEAGGINSNECENVSRKKKMSEEFEANTMDSLVDMPFATVDIQDDCGITDEPQINLK"
    "RSQENEWVKSDQVKKRKKKRKDYQPNYFLSIPITNKEIIKGIKILQNAIIQQDERLAKAM"
    "VSDGSFHITLLVMQLLNEDEVNIGIDALLELKPFIEELLQGKHLTLPFQGIGTFGNQVGF"
    "VKLAEGDHVNSLLEIAETANRTFQEKGILVGESRSFKPHLTFMKLSKSPWLRKNGVKKID"
    "PDLYEKFISHRFGEEILYRIDLCSMLKKKQSNGYYHCESSIVIGEKNGGEPDDAELVRLS"
    "KRLVENAVLKAVQQYLEETQNKNKPGEGSSVKTEAADQNGNDNENNRK"
)


def extract_pdb_seq(pdb_path: Path, chain_id: str = "A"):
    parser = PDB.PDBParser(QUIET=True)
    struct = parser.get_structure(pdb_path.stem, str(pdb_path))
    chain = struct[0][chain_id]
    residues = [r for r in chain if r.id[0] == " "]
    seq = "".join(protein_letters_3to1.get(r.get_resname(), "X") for r in residues)
    resnums = [r.id[1] for r in residues]
    return seq, resnums


def strip_clean(seq: str) -> str:
    return "".join(c for c in seq.upper() if c not in BAD_CHARS)


def naive_gap_only_identity(s1: str, s2: str):
    """Reproduces naive unmasked p-distance/identity: ignores only '-', counting 'X'=='X' as match."""
    s1, s2 = s1.upper(), s2.upper()
    paired = [(a, b) for a, b in zip(s1, s2) if a != "-" and b != "-"]
    if not paired:
        return 0.0, 0, 0, 0
    matches = sum(1 for a, b in paired if a == b)
    xx_matches = sum(1 for a, b in paired if a == "X" and b == "X")
    return 100.0 * matches / len(paired), matches, len(paired), xx_matches


def clean_identity(s1: str, s2: str):
    """Strictly excludes BAD_CHARS = {'-', 'X', 'x', '?', '.', '*'}."""
    s1, s2 = s1.upper(), s2.upper()
    paired = [(a, b) for a, b in zip(s1, s2) if a not in BAD_CHARS and b not in BAD_CHARS]
    if not paired:
        return 0.0, 0, 0
    matches = sum(1 for a, b in paired if a == b)
    return 100.0 * matches / len(paired), matches, len(paired)


def run_usalign(mobile_pdb: Path, target_pdb: Path):
    """Run US-align and parse aligned sequences, distance string (':' < 5A), TM-scores, RMSD."""
    cmd = ["USalign", str(mobile_pdb), str(target_pdb), "-outfmt", "0"]
    out = subprocess.check_output(cmd, text=True, stderr=subprocess.STDOUT)
    l_ali = int(re.search(r"Aligned length=\s*(\d+)", out).group(1))
    rmsd = float(re.search(r"RMSD=\s*([0-9.]+)", out).group(1))
    tms = [float(x) for x in re.findall(r"TM-score=\s*([0-9.]+)", out)]
    tm_norm_query, tm_norm_target = tms[0], tms[1]

    lines = out.splitlines()
    marker_idx = None
    for i, line in enumerate(lines):
        if '(":" denotes residue pairs' in line:
            marker_idx = i
            break
    assert marker_idx is not None, f"Could not parse USalign alignment block for {mobile_pdb}"
    aln1 = lines[marker_idx + 1]
    dist = lines[marker_idx + 2]
    aln2 = lines[marker_idx + 3]
    assert len(aln1) == len(aln2) == len(dist), "USalign alignment line length mismatch"
    return {
        "l_ali": l_ali,
        "rmsd": rmsd,
        "tm_norm_query": tm_norm_query,
        "tm_norm_target": tm_norm_target,
        "aln_query": aln1,
        "aln_dist": dist,
        "aln_target": aln2,
    }


def run_mafft_linsi(seqs_dict: dict) -> dict:
    """Run MAFFT-L-INS-i on a dict of {id: clean_seq} and return aligned dict."""
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        in_path = tf.name
        for k, v in seqs_dict.items():
            tf.write(f">{k}\n{v}\n")
    try:
        out = subprocess.check_output(
            ["mafft", "--localpair", "--maxiterate", "1000", "--quiet", in_path],
            text=True,
        )
    finally:
        os.unlink(in_path)
    aligned = {}
    cur_id, buf = None, []
    for line in out.splitlines():
        if line.startswith(">"):
            if cur_id is not None:
                aligned[cur_id] = "".join(buf)
            cur_id = line[1:].strip().split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if cur_id is not None:
        aligned[cur_id] = "".join(buf)
    return aligned


def map_deposited_akap_to_mouse(dep_real: str, mouse_fl: str):
    """Map deposited NM_018747 real sequence onto canonical Mouse NP_061217.3 via MAFFT-L-INS-i."""
    aln = run_mafft_linsi({"Mouse_NP_061217": mouse_fl, "Deposited_NM018747": dep_real})
    m_aln, d_aln = aln["Mouse_NP_061217"], aln["Deposited_NM018747"]
    m_pos = 0
    d_pos = 0
    aligned_mouse_positions = []
    substitutions = []
    insertions_in_dep = []
    for mc, dc in zip(m_aln, d_aln):
        if mc != "-":
            m_pos += 1
        if dc != "-":
            d_pos += 1
        if mc != "-" and dc != "-":
            aligned_mouse_positions.append(m_pos)
            if mc != dc:
                substitutions.append({"mouse_pos": m_pos, "mouse_aa": mc, "dep_pos": d_pos, "dep_aa": dc})
        elif mc == "-" and dc != "-":
            insertions_in_dep.append({"dep_pos": d_pos, "dep_aa": dc, "after_mouse_pos": m_pos})
    # Count internal deletions within [min_pos, max_pos]
    min_p, max_p = min(aligned_mouse_positions), max(aligned_mouse_positions)
    aligned_set = set(aligned_mouse_positions)
    missing_internal = sorted(set(range(min_p, max_p + 1)) - aligned_set)
    # Collapse missing_internal into intervals
    del_blocks = []
    if missing_internal:
        s = prev = missing_internal[0]
        for p in missing_internal[1:]:
            if p == prev + 1:
                prev = p
            else:
                del_blocks.append((s, prev, prev - s + 1))
                s = prev = p
        del_blocks.append((s, prev, prev - s + 1))
    return {
        "mouse_span_1idx": [min_p, max_p],
        "n_mapped_to_mouse": len(aligned_mouse_positions),
        "n_exact_matches_to_mouse": len(aligned_mouse_positions) - len(substitutions),
        "substitutions": substitutions,
        "insertions_in_deposited": insertions_in_dep,
        "n_internal_deleted_mouse_res": len(missing_internal),
        "internal_deletion_blocks": del_blocks,
        "extends_past_pde_domain_253": [p for p in aligned_mouse_positions if p > 253],
    }


def main():
    print("=== WS2-1: Forensic AKAP7 Provenance, 'X'=='X' Audit & Cross-Clade Divergence ===")

    # ------------------------------------------------------------------
    # PART 1: Verify 2VFK vs Rat Q6JP77 vs Mouse NP_061217 vs Human NP_057461
    # ------------------------------------------------------------------
    seq_2vfk, resnums_2vfk = extract_pdb_seq(PDB_2VFK, "A")
    assert len(seq_2vfk) == 205, f"Expected 205 aa in 2VFK chain A, got {len(seq_2vfk)}"

    # Extract 205-aa central PDE domains anchored on YQPNYFL...IGEK(D/N)
    rat_start = RAT_Q6JP77_FL.index("YQPNYFL")
    mouse_start = MOUSE_NP_061217_FL.index("YQPNYFL")
    human_start = HUMAN_NP_057461_FL.index("YQPNYFL")

    rat_205 = RAT_Q6JP77_FL[rat_start : rat_start + 205]
    mouse_205 = MOUSE_NP_061217_FL[mouse_start : mouse_start + 205]
    human_205 = HUMAN_NP_057461_FL[human_start : human_start + 205]

    assert seq_2vfk == rat_205, "2VFK chain A should match Rat Q6JP77 res 88-292!"
    print(f"[VERIFIED] 2VFK chain A (res {resnums_2vfk[0]}-{resnums_2vfk[-1]}, 205 aa) is 100.0% (205/205) identical to RAT Q6JP77 res {rat_start+1}-{rat_start+205}!")

    def pairwise_205_diffs(name_a, sa, name_b, sb):
        diffs = [
            {"pos_205": i + 1, "resnum_2vfk": resnums_2vfk[i], name_a: a, name_b: b}
            for i, (a, b) in enumerate(zip(sa, sb))
            if a != b
        ]
        return {
            "pair": f"{name_a}_vs_{name_b}",
            "identical": 205 - len(diffs),
            "differences": len(diffs),
            "pct_identity": round(100.0 * (205 - len(diffs)) / 205.0, 2),
            "diff_sites": diffs,
        }

    ref_comparisons = {
        "2VFK_vs_Rat_Q6JP77": pairwise_205_diffs("2VFK", seq_2vfk, "Rat_Q6JP77", rat_205),
        "2VFK_vs_Mouse_NP061217": pairwise_205_diffs("2VFK", seq_2vfk, "Mouse_NP061217", mouse_205),
        "2VFK_vs_Human_NP057461": pairwise_205_diffs("2VFK", seq_2vfk, "Human_NP057461", human_205),
        "Mouse_NP061217_vs_Human_NP057461": pairwise_205_diffs("Mouse_NP061217", mouse_205, "Human_NP057461", human_205),
    }
    for k, v in ref_comparisons.items():
        print(f"  {k}: {v['identical']}/205 = {v['pct_identity']}% ({v['differences']} diffs)")

    # Save reference FASTA
    ref_fasta = OUT_DIR / "reference_akap7_sequences.fasta"
    with open(ref_fasta, "w") as fh:
        fh.write(f">2VFK_Rat_AKAP7_205aa PDB_2VFK_chainA_res88_292_annotated_Human_actual_Rat_Q6JP77\n{seq_2vfk}\n")
        fh.write(f">Mouse_NM018747_NP061217_205aa Mus_musculus_Akap7_res{mouse_start+1}_{mouse_start+205}\n{mouse_205}\n")
        fh.write(f">Human_NP057461_Q9P0M2_205aa Homo_sapiens_AKAP7_res{human_start+1}_{human_start+205}\n{human_205}\n")
        fh.write(f">Mouse_NM018747_NP061217_FL Mus_musculus_Akap7_full_{len(MOUSE_NP_061217_FL)}aa\n{MOUSE_NP_061217_FL}\n")
        fh.write(f">Rat_Q6JP77_FL Rattus_norvegicus_Akap7_full_{len(RAT_Q6JP77_FL)}aa\n{RAT_Q6JP77_FL}\n")
        fh.write(f">Human_NP057461_Q9P0M2_FL Homo_sapiens_AKAP7_full_{len(HUMAN_NP_057461_FL)}aa\n{HUMAN_NP_057461_FL}\n")

    # ------------------------------------------------------------------
    # PART 2: Audit AD(D/K/Q) motif in native AKAP7 & deposited *_AKAP.fasta
    # ------------------------------------------------------------------
    motif_audit = {
        "native_mammalian_Nterm_before_YQPNYFL": {
            "Mouse_NP_061217_res1_48": MOUSE_NP_061217_FL[:mouse_start],
            "Mouse_10aa_before_PNYFL": MOUSE_NP_061217_FL[mouse_start - 8 : mouse_start + 7],
            "Rat_Q6JP77_res1_87": RAT_Q6JP77_FL[:rat_start],
            "Rat_10aa_before_PNYFL": RAT_Q6JP77_FL[rat_start - 8 : rat_start + 7],
            "Human_NP_057461_res1_82": HUMAN_NP_057461_FL[:human_start],
            "Human_10aa_before_PNYFL": HUMAN_NP_057461_FL[human_start - 8 : human_start + 7],
            "occurrences_of_ADD_ADK_ADQ_in_full_length": {},
        },
        "deposited_AKAP_files": {},
    }
    for sp_name, sp_seq in [
        ("Mouse_NP_061217", MOUSE_NP_061217_FL),
        ("Rat_Q6JP77", RAT_Q6JP77_FL),
        ("Human_NP_057461", HUMAN_NP_057461_FL),
    ]:
        hits = [
            {"motif": m.group(0), "pos_1idx": m.start() + 1, "context": sp_seq[max(0, m.start()-4):m.end()+4]}
            for m in re.finditer(r"AD[DKQ]", sp_seq)
        ]
        motif_audit["native_mammalian_Nterm_before_YQPNYFL"]["occurrences_of_ADD_ADK_ADQ_in_full_length"][sp_name] = hits

    # ------------------------------------------------------------------
    # PART 3: Forensic Audit of Naive Unmasked 'X'=='X' Padding Bias on all 5 *_AKAP.fasta
    # ------------------------------------------------------------------
    unmasked_ref_values = {
        "Embeco": {"mean": 17.0, "max": 47.0},
        "Merbeco": {"mean": 19.0, "max": 26.0},
        "RVA": {"mean": 44.0, "max": 53.0},
        "RVBG": {"mean": 26.0, "max": 31.0},
        "ToV": {"mean": 48.0, "max": 49.0},
    }

    forensic_rows = []
    deposited_per_seq = {}  # seq_id -> {naive_id, clean_id, ...}
    clade_membership_from_akap = {}

    for clade in ["Embeco", "Merbeco", "RVA", "RVBG", "ToV"]:
        fn = ORIG_PHYLO / f"{clade}_AKAP.fasta"
        recs = list(SeqIO.parse(str(fn), "fasta"))
        akap_rec = [r for r in recs if "NM_018747" in r.id][0]
        viral_recs = [r for r in recs if r.id != akap_rec.id]
        ak_seq = str(akap_rec.seq).upper()
        ak_real = strip_clean(ak_seq)

        # Map deposited NM_018747 onto Mouse NP_061217.3
        mapping = map_deposited_akap_to_mouse(ak_real, MOUSE_NP_061217_FL)
        # Also compute exact 1st 15 non-X/non-gap residues of NM_018747 and viral consensus
        viral_cols_start = []
        for col_i in range(min(25, len(ak_seq))):
            c = Counter(str(r.seq[col_i]).upper() for r in viral_recs if str(r.seq[col_i]).upper() not in BAD_CHARS)
            viral_cols_start.append(c.most_common(1)[0][0] if c else "-")

        motif_audit["deposited_AKAP_files"][clade] = {
            "filename": fn.name,
            "n_viral_seqs": len(viral_recs),
            "alignment_cols": len(ak_seq),
            "akap_x_count": ak_seq.count("X"),
            "akap_gap_count": ak_seq.count("-"),
            "akap_real_aa": len(ak_real),
            "akap_first20_real": ak_real[:20],
            "akap_first25_aligned": ak_seq[:25],
            "viral_consensus_first25_aligned": "".join(viral_cols_start),
            "mapping_to_mouse_NP061217": mapping,
        }

        naive_ids, clean_ids, clean_over_akreal = [], [], []
        best_naive = (-1, "", 0, 0, 0)
        best_clean = (-1, "", 0, 0)
        om937885_info = None

        for r in viral_recs:
            clade_membership_from_akap[r.id] = clade
            v_seq = str(r.seq).upper()
            n_id, n_m, n_p, n_xx = naive_gap_only_identity(v_seq, ak_seq)
            c_id, c_m, c_p = clean_identity(v_seq, ak_seq)
            c_over_ak = 100.0 * c_m / len(ak_real)
            naive_ids.append(n_id)
            clean_ids.append(c_id)
            clean_over_akreal.append(c_over_ak)

            if n_id > best_naive[0]:
                best_naive = (n_id, r.id, n_m, n_p, n_xx)
            if c_id > best_clean[0]:
                best_clean = (c_id, r.id, c_m, c_p)

            deposited_per_seq[r.id] = {
                "deposited_clade_file": clade,
                "seq_x_count_in_clade_aln": v_seq.count("X"),
                "naive_xx_id_pct": round(n_id, 3),
                "naive_matches": n_m,
                "naive_paired": n_p,
                "naive_xx_false_matches": n_xx,
                "clean_deposited_id_pct": round(c_id, 3),
                "clean_deposited_matches": c_m,
                "clean_deposited_paired": c_p,
                "clean_deposited_over_akap_real_pct": round(c_over_ak, 3),
            }
            if "OM937885" in r.id:
                om937885_info = {
                    "id": r.id,
                    "x_count_seq": v_seq.count("X"),
                    "x_count_akap": ak_seq.count("X"),
                    "naive_id_pct": round(n_id, 2),
                    "naive_matches": n_m,
                    "naive_paired": n_p,
                    "xx_false_matches": n_xx,
                    "clean_id_pct": round(c_id, 2),
                    "clean_matches": c_m,
                    "clean_paired": c_p,
                }

        # Check also 'overall alignment cols' naive variant just in case
        row = {
            "clade": clade,
            "n_viral": len(viral_recs),
            "aln_cols": len(ak_seq),
            "akap_real_aa": len(ak_real),
            "akap_x_count": ak_seq.count("X"),
            "akap_gap_count": ak_seq.count("-"),
            "unmasked_ref_values_mean_pct": unmasked_ref_values[clade]["mean"],
            "unmasked_ref_values_max_pct": unmasked_ref_values[clade]["max"],
            "reproduced_naive_xx_mean_pct": round(float(np.mean(naive_ids)), 2),
            "reproduced_naive_xx_max_pct": round(best_naive[0], 2),
            "reproduced_naive_max_taxon": best_naive[1],
            "reproduced_naive_max_xx_matches": best_naive[4],
            "clean_deposited_mean_pct": round(float(np.mean(clean_ids)), 2),
            "clean_deposited_sd_pct": round(float(np.std(clean_ids, ddof=1)), 2),
            "clean_deposited_max_pct": round(best_clean[0], 2),
            "clean_deposited_max_taxon": best_clean[1],
            "clean_deposited_min_pct": round(float(np.min(clean_ids)), 2),
            "bug_shift_mean_pct": round(float(np.mean(naive_ids) - np.mean(clean_ids)), 2),
            "bug_shift_max_pct": round(best_naive[0] - best_clean[0], 2),
        }
        forensic_rows.append(row)
        print(
            f"  [{clade:7s}] AKAP real={len(ak_real):3d}aa (X={ak_seq.count('X'):3d}) | "
            f"UnmaskedRef={unmasked_ref_values[clade]['mean']:.0f}%/{unmasked_ref_values[clade]['max']:.0f}% | "
            f"NaiveXX={row['reproduced_naive_xx_mean_pct']:.1f}%/{row['reproduced_naive_xx_max_pct']:.1f}% ({best_naive[1][:12]}, XX={best_naive[4]}) | "
            f"CleanDep={row['clean_deposited_mean_pct']:.1f}%/{row['clean_deposited_max_pct']:.1f}% ({best_clean[1][:12]})"
        )
        if om937885_info:
            motif_audit["OM937885_smoking_gun"] = om937885_info
            print(f"    [SMOKING GUN OM937885]: {om937885_info}")

    # Note: Check sensitivity of naive RVA denominator variants (44%/53% vs 49.4%/51.2%) (maybe denominator = all 142 cols or excluding gaps differently!)
    # Check alternative naive formula: matches / total_aln_cols or ignoring only where BOTH are gaps
    alt_naive_check = {}
    for clade in ["Embeco", "Merbeco", "RVA", "RVBG", "ToV"]:
        fn = ORIG_PHYLO / f"{clade}_AKAP.fasta"
        recs = list(SeqIO.parse(str(fn), "fasta"))
        akap_rec = [r for r in recs if "NM_018747" in r.id][0]
        viral_recs = [r for r in recs if r.id != akap_rec.id]
        ak = str(akap_rec.seq).upper()
        # Variant A: ignoring '-' in either (already computed above)
        # Variant B: ignoring '-' ONLY when BOTH are '-'
        ids_b = []
        for r in viral_recs:
            vs = str(r.seq).upper()
            p = [(a, b) for a, b in zip(vs, ak) if not (a == "-" and b == "-")]
            ids_b.append(100.0 * sum(a == b for a, b in p) / len(p))
        # Variant C: ignoring 'X' only if mismatch, or matches / len(aln)
        ids_c = [100.0 * sum(a == b for a, b in zip(str(r.seq).upper(), ak) if a != "-" and b != "-") / len(ak) for r in viral_recs]
        alt_naive_check[clade] = {
            "naive_either_gap_mean_max": [
                forensic_rows[[r["clade"] for r in forensic_rows].index(clade)]["reproduced_naive_xx_mean_pct"],
                forensic_rows[[r["clade"] for r in forensic_rows].index(clade)]["reproduced_naive_xx_max_pct"],
            ],
            "naive_both_gap_mean_max": [round(float(np.mean(ids_b)), 2), round(float(np.max(ids_b)), 2)],
            "naive_total_len_mean_max": [round(float(np.mean(ids_c)), 2), round(float(np.max(ids_c)), 2)],
        }
    motif_audit["naive_formula_diagnostics"] = alt_naive_check

    # Save ws2_1_unmasked_x_padding_audit.csv
    with open(OUT_DIR / "ws2_1_unmasked_x_padding_audit.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(forensic_rows[0].keys()))
        w.writeheader()
        w.writerows(forensic_rows)

    # ------------------------------------------------------------------
    # PART 4: Structure-Anchored Coordinate Frame on 2VFK (205 aa) via US-align
    # ------------------------------------------------------------------
    print("\n=== PART 4: US-align Structural Anchoring of All 23 Models onto 2VFK (205 aa) ===")
    all_pdbs = sorted(ORIG_STRUCT.glob("*_ranked_0.pdb"))
    usalign_results = {}
    # Map each model -> dict {pos_205 (1..205): (viral_res_idx_1idx, viral_aa, dist_char)}
    model_to_2vfk_map = {}
    model_seqs = {}

    for pdb_path in all_pdbs:
        name = pdb_path.name.replace("_ranked_0.pdb", "")
        vseq, _ = extract_pdb_seq(pdb_path, "A")
        model_seqs[name] = vseq
        res = run_usalign(pdb_path, PDB_2VFK)
        usalign_results[name] = res

        # Build mapping from 1-indexed 2VFK pos (1..205) -> (viral_pos_1idx, viral_aa, dist_char)
        m_map = {}
        q_pos = 0
        t_pos = 0
        for qc, dc, tc in zip(res["aln_query"], res["aln_dist"], res["aln_target"]):
            if qc != "-":
                q_pos += 1
            if tc != "-":
                t_pos += 1
            if qc != "-" and tc != "-":
                assert seq_2vfk[t_pos - 1] == tc, f"2VFK residue mismatch at {t_pos}"
                assert vseq[q_pos - 1] == qc, f"{name} residue mismatch at {q_pos}"
                m_map[t_pos] = (q_pos, qc, dc)
        model_to_2vfk_map[name] = m_map

    # Define Universal Catalytic Core column sets from the 5 independent capture clade roots!
    five_roots = ["AncEmbeco", "AncMerbeco", "AncToV", "AncRVA", "AncRVBG"]
    core_aligned_5 = sorted(set.intersection(*(set(model_to_2vfk_map[m].keys()) for m in five_roots)))
    core_5A_5 = sorted(
        set.intersection(
            *(set(p for p, (_, _, d) in model_to_2vfk_map[m].items() if d == ":") for m in five_roots)
        )
    )
    # Also check including AncAlphaCoV (6 active clades)
    six_active = five_roots + ["AncAlphaCoV"]
    core_aligned_6 = sorted(set.intersection(*(set(model_to_2vfk_map[m].keys()) for m in six_active)))
    core_5A_6 = sorted(
        set.intersection(
            *(set(p for p, (_, _, d) in model_to_2vfk_map[m].items() if d == ":") for m in six_active)
        )
    )
    print(f"  Universal Core (5 capture roots, all US-aligned cols): {len(core_aligned_5)} / 205 positions")
    print(f"  Universal Core (5 capture roots, strict d<5.0A ':'):   {len(core_5A_5)} / 205 positions")
    print(f"  Universal Core (6 active roots, all US-aligned cols):  {len(core_aligned_6)} / 205 positions")
    print(f"  Universal Core (6 active roots, strict d<5.0A ':'):    {len(core_5A_6)} / 205 positions")

    # Locate the two catalytic HxS/T motifs in 2VFK (1-indexed within 205 aa)
    # Motif 1: HITL (2VFK res 43-46 in 1..205 -> PDB res 130-133)
    # Motif 2: HLTF (2VFK res 135-138 in 1..205 -> PDB res 222-225)
    m1_idx = seq_2vfk.index("HITL") + 1
    m2_idx = seq_2vfk.index("HLTF") + 1
    assert m1_idx in core_5A_5 and m2_idx in core_5A_5, "Both catalytic His should be in Universal Core!"
    print(f"  2VFK Catalytic Motif 1: HITL at 1..205 pos {m1_idx}..{m1_idx+3} (PDB {resnums_2vfk[m1_idx-1]}..{resnums_2vfk[m1_idx+2]})")
    print(f"  2VFK Catalytic Motif 2: HLTF at 1..205 pos {m2_idx}..{m2_idx+3} (PDB {resnums_2vfk[m2_idx-1]}..{resnums_2vfk[m2_idx+2]})")

    # Save universal core column table
    core_cols_rows = []
    for p in range(1, 206):
        row = {
            "pos_205": p,
            "pdb_2vfk_resnum": resnums_2vfk[p - 1],
            "aa_2VFK_rat": seq_2vfk[p - 1],
            "aa_Mouse_NP061217": mouse_205[p - 1],
            "aa_Human_NP057461": human_205[p - 1],
            "in_core_5roots_aligned": int(p in core_aligned_5),
            "in_core_5roots_5A": int(p in core_5A_5),
            "in_core_6active_5A": int(p in core_5A_6),
            "is_catalytic_motif": (
                "HxST_1" if m1_idx <= p <= m1_idx + 3 else ("HxST_2" if m2_idx <= p <= m2_idx + 3 else "")
            ),
        }
        for m in six_active + ["ShrewOrf4"]:
            if p in model_to_2vfk_map[m]:
                qpos, qaa, dch = model_to_2vfk_map[m][p]
                row[f"{m}_aa"] = qaa
                row[f"{m}_dist"] = dch
            else:
                row[f"{m}_aa"] = "-"
                row[f"{m}_dist"] = ""
        core_cols_rows.append(row)

    with open(OUT_DIR / "ws2_1_universal_core_columns.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(core_cols_rows[0].keys()))
        w.writeheader()
        w.writerows(core_cols_rows)

    # Helper to score a map {pos_205: aa} against all 3 references over (full_overlap, /205, core_aligned_5, core_5A_5)
    refs_205 = {
        "2VFK_Rat": seq_2vfk,
        "Mouse_NM018747": mouse_205,
        "Human_NP057461": human_205,
    }

    def score_pos205_map(pos_to_aa: dict):
        out = {}
        out["n_aligned_205"] = len(pos_to_aa)
        core_ali_present = [p for p in core_aligned_5 if p in pos_to_aa]
        core_5a_present = [p for p in core_5A_5 if p in pos_to_aa]
        out["n_core_aligned_present"] = len(core_ali_present)
        out["n_core_5A_present"] = len(core_5a_present)
        for rname, rseq in refs_205.items():
            m_full = sum(1 for p, aa in pos_to_aa.items() if aa == rseq[p - 1])
            m_cali = sum(1 for p in core_ali_present if pos_to_aa[p] == rseq[p - 1])
            m_c5a = sum(1 for p in core_5a_present if pos_to_aa[p] == rseq[p - 1])
            out[f"id_overlap_{rname}"] = round(100.0 * m_full / len(pos_to_aa), 2) if pos_to_aa else 0.0
            out[f"matches_overlap_{rname}"] = m_full
            out[f"id_over205_{rname}"] = round(100.0 * m_full / 205.0, 2)
            out[f"id_core_ali_{rname}"] = round(100.0 * m_cali / len(core_ali_present), 2) if core_ali_present else 0.0
            out[f"id_core_5A_{rname}"] = round(100.0 * m_c5a / len(core_5a_present), 2) if core_5a_present else 0.0
        return out

    # Score all 23 structural models (ancestral + extant + core + ShrewOrf4)
    def classify_model_lineage(name: str) -> str:
        if "Shrew" in name:
            return "Shrew_AlphaCoV_Orf4"
        if "AlphaCoV" in name:
            return "Rodent_AlphaCoV"
        if any(k in name for k in ["Embeco", "Grimso", "HKU24", "MHV"]):
            return "Embeco"
        if any(k in name for k in ["Merbeco", "MERS", "HKU4", "HKU25"]):
            return "Merbeco"
        if "ToV" in name:
            return "ToV"
        if "RVA" in name:
            return "RVA"
        if any(k in name for k in ["RVB", "RVG"]):
            return "RVBG"
        return "Other"

    paper_published_anc_id = {
        "AncEmbeco": 27.3,
        "AncEmbeco_Core": 27.9,
        "AncGrimso": 23.5,
        "AncHKU24": 20.5,
        "AncMHV": 23.5,
        "AncAlphaCoV": 27.3,
        "AncAlphaCoV_Core": 26.2,
        "AncMerbeco": 21.7,
        "AncHKU4": 14.4,
        "AncMERS": 17.8,
        "AncHKU25": 16.9,
        "AncToV": 39.4,
        "AncRVA": 35.9,
        "AncRVBG": 34.8,
        "AncRVB": 25.9,
        "AncRVG": 23.5,
        "AncRVG_chicken": 26.1,
        "AncRVG_waterbird": 33.0,
    }

    anc_rows = []
    for name in sorted(model_seqs.keys()):
        pos_aa = {p: aa for p, (_, aa, _) in model_to_2vfk_map[name].items()}
        sc = score_pos205_map(pos_aa)
        ur = usalign_results[name]
        row = {
            "model": name,
            "lineage": classify_model_lineage(name),
            "len_aa": len(model_seqs[name]),
            "paper_published_id_pct": paper_published_anc_id.get(name, ""),
            "usalign_l_ali": ur["l_ali"],
            "usalign_rmsd": ur["rmsd"],
            "usalign_tm_norm_viral": ur["tm_norm_query"],
            "usalign_tm_norm_2vfk": ur["tm_norm_target"],
        }
        row.update(sc)
        anc_rows.append(row)

    with open(OUT_DIR / "ws2_1_ancestral_divergence.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(anc_rows[0].keys()))
        w.writeheader()
        w.writerows(anc_rows)

    print("\n--- Key Ancestral Models vs 2VFK (Rat), Mouse NM_018747, Human NP_057461 ---")
    for r in anc_rows:
        if r["model"] in ["AncEmbeco", "AncAlphaCoV", "ShrewOrf4", "AncMerbeco", "AncToV", "AncRVA", "AncRVBG"]:
            print(
                f"  {r['model']:14s} (L={r['len_aa']:3d}, ali={r['usalign_l_ali']:3d}) | "
                f"Paper={str(r['paper_published_id_pct']):>4s}% | "
                f"Overlap(2VFK/Ms/Hu)={r['id_overlap_2VFK_Rat']:4.1f}/{r['id_overlap_Mouse_NM018747']:4.1f}/{r['id_overlap_Human_NP057461']:4.1f}% | "
                f"Core5A({len(core_5A_5)}aa)={r['id_core_5A_2VFK_Rat']:4.1f}/{r['id_core_5A_Mouse_NM018747']:4.1f}/{r['id_core_5A_Human_NP057461']:4.1f}% | "
                f"/205(2VFK)={r['id_over205_2VFK_Rat']:4.1f}%"
            )

    # ------------------------------------------------------------------
    # PART 5: Apples-to-Apples Alignment of ALL 174 Extant Viral PDEs
    #         (1) Structure-anchored via clade Anc -> 2VFK (1..205)
    #         (2) Pure sequence MAFFT-L-INS-i vs full 205-aa AKAP7 refs
    # ------------------------------------------------------------------
    print("\n=== PART 5: Apples-to-Apples Identity Across ALL 174 Extant Viral PDEs ===")
    vp_shrew_recs = list(SeqIO.parse(str(ORIG_PHYLO / "ViralPDEs_Shrew.fasta"), "fasta"))
    assert len(vp_shrew_recs) == 174, f"Expected 174 sequences in ViralPDEs_Shrew.fasta, got {len(vp_shrew_recs)}"

    # Determine RVB vs RVG subsets from RVBG_outTreeFileAncestor.txt (N2=RVG, N9=RVB)
    rvg_taxa = {"MT894415", "MW388695", "MH453852", "NC_021589", "KJ752086", "KY689678", "KC876012", "MF768266"}

    # Assign strict 7-group taxonomy (AM-05: NEVER merge Rodent AlphaCoV with Shrew Orf4!)
    extant_by_group = defaultdict(dict)
    extant_subclade = {}
    for rec in vp_shrew_recs:
        clean_s = strip_clean(str(rec.seq))
        if rec.id == "KY370053_-_Orf4_translation":
            grp = "Shrew_AlphaCoV_Orf4"
            sub = "Shrew_AlphaCoV_Orf4"
        elif rec.id == "MH285839":
            grp = "RVA"
            sub = "RVA_extra_in_ViralPDEs"
        elif rec.id in clade_membership_from_akap:
            grp = clade_membership_from_akap[rec.id]
            if grp == "RVBG":
                sub = "RVG" if rec.id in rvg_taxa else "RVB"
            else:
                sub = grp
        else:
            # Remaining 10 taxa in ViralPDEs.fasta are Rodent AlphaCoV ORF2/NS2
            grp = "Rodent_AlphaCoV"
            sub = "Rodent_AlphaCoV"
        extant_by_group[grp][rec.id] = clean_s
        extant_subclade[rec.id] = sub

    expected_counts = {
        "Embeco": 55,
        "Rodent_AlphaCoV": 10,
        "Shrew_AlphaCoV_Orf4": 1,
        "Merbeco": 27,
        "ToV": 18,
        "RVA": 35,
        "RVBG": 28,
    }
    for g, exp_n in expected_counts.items():
        got_n = len(extant_by_group[g])
        assert got_n == exp_n, f"Group {g}: expected {exp_n}, got {got_n}"
    print("  Verified exact 7-group counts:", {g: len(extant_by_group[g]) for g in expected_counts})

    anchor_model_for_group = {
        "Embeco": "AncEmbeco",
        "Rodent_AlphaCoV": "AncAlphaCoV",
        "Shrew_AlphaCoV_Orf4": "ShrewOrf4",
        "Merbeco": "AncMerbeco",
        "ToV": "AncToV",
        "RVA": "AncRVA",
        "RVBG": "AncRVBG",
    }

    extant_rows = []
    # Also track N-terminal AD(D/K/Q) motif prevalence across each viral group!
    ad_motif_prevalence = {}

    for grp in ["Embeco", "Rodent_AlphaCoV", "Shrew_AlphaCoV_Orf4", "Merbeco", "ToV", "RVA", "RVBG"]:
        seqs = extant_by_group[grp]
        anchor_name = anchor_model_for_group[grp]
        anchor_seq = model_seqs[anchor_name]
        anchor_2vfk_map = model_to_2vfk_map[anchor_name]  # pos_205 -> (anchor_pos_1idx, anchor_aa, dist)
        # Invert anchor_2vfk_map: anchor_pos_1idx -> pos_205
        anchor_pos_to_2vfk = {qpos: p205 for p205, (qpos, _, _) in anchor_2vfk_map.items()}

        # Method 1: Structure-anchored projection via intra-clade MAFFT-L-INS-i onto clade anchor
        if grp == "Shrew_AlphaCoV_Orf4":
            # Direct structural alignment of ShrewOrf4_ranked_0.pdb to 2VFK.pdb
            struct_proj = {
                list(seqs.keys())[0]: {p205: aa for p205, (_, aa, _) in anchor_2vfk_map.items()}
            }
        else:
            in_seqs = {"__ANCHOR__": anchor_seq}
            in_seqs.update(seqs)
            intra_aln = run_mafft_linsi(in_seqs)
            anc_aln = intra_aln["__ANCHOR__"]
            # Map alignment column -> anchor_pos_1idx -> pos_205
            col_to_2vfk = {}
            apos = 0
            for ci, c in enumerate(anc_aln):
                if c != "-":
                    apos += 1
                    if apos in anchor_pos_to_2vfk:
                        col_to_2vfk[ci] = anchor_pos_to_2vfk[apos]
            struct_proj = {}
            for tid in seqs:
                taln = intra_aln[tid]
                pmap = {}
                for ci, p205 in col_to_2vfk.items():
                    ch = taln[ci].upper()
                    if ch not in BAD_CHARS:
                        pmap[p205] = ch
                struct_proj[tid] = pmap

        # Method 2: Pure sequence-based MAFFT-L-INS-i aligning clade + all 3 205-aa AKAP7 references
        mafft_in = {
            "__REF_2VFK__": seq_2vfk,
            "__REF_MOUSE__": mouse_205,
            "__REF_HUMAN__": human_205,
        }
        mafft_in.update(seqs)
        seq_aln = run_mafft_linsi(mafft_in)

        # Also check AD(D/K/Q) / ADx motif occurrence in first 25 aa of each extant sequence
        ad_counts = Counter()
        for tid, s in seqs.items():
            # Look in first 30 aa (before catalytic motif) for AD[A-Z] right before P(N/T/K/S)(Y/H/F)
            m = re.search(r"([A-Z]{3})P[NTKSMQ][YHF][FLVI]", s[:40])
            if m:
                ad_counts[m.group(1)] += 1
            elif re.search(r"AD[DKQEN]", s[:25]):
                ad_counts[re.search(r"AD[DKQEN]", s[:25]).group(0)] += 1
            else:
                ad_counts["ABSENT"] += 1
        ad_motif_prevalence[grp] = dict(ad_counts.most_common())

        for tid, clean_s in seqs.items():
            sc_struct = score_pos205_map(struct_proj[tid])
            # MAFFT-L-INS-i pairwise identities against all 3 205-aa refs
            tid_maln = seq_aln[tid]
            m_2vfk_id, m_2vfk_m, m_2vfk_p = clean_identity(tid_maln, seq_aln["__REF_2VFK__"])
            m_ms_id, m_ms_m, m_ms_p = clean_identity(tid_maln, seq_aln["__REF_MOUSE__"])
            m_hu_id, m_hu_m, m_hu_p = clean_identity(tid_maln, seq_aln["__REF_HUMAN__"])

            dep = deposited_per_seq.get(tid, {})
            row = {
                "taxon_id": tid,
                "lineage": grp,
                "subclade": extant_subclade[tid],
                "clean_len_aa": len(clean_s),
                "deposited_naive_xx_id": dep.get("naive_xx_id_pct", ""),
                "deposited_clean_id": dep.get("clean_deposited_id_pct", ""),
                "deposited_paired_aa": dep.get("clean_deposited_paired", ""),
                "struct_aligned_aa": sc_struct["n_aligned_205"],
                "struct_overlap_id_2VFK": sc_struct["id_overlap_2VFK_Rat"],
                "struct_overlap_id_Mouse": sc_struct["id_overlap_Mouse_NM018747"],
                "struct_overlap_id_Human": sc_struct["id_overlap_Human_NP057461"],
                "struct_over205_id_2VFK": sc_struct["id_over205_2VFK_Rat"],
                "struct_over205_id_Mouse": sc_struct["id_over205_Mouse_NM018747"],
                "struct_over205_id_Human": sc_struct["id_over205_Human_NP057461"],
                "struct_core_ali_n": sc_struct["n_core_aligned_present"],
                "struct_core_ali_id_2VFK": sc_struct["id_core_ali_2VFK_Rat"],
                "struct_core_ali_id_Mouse": sc_struct["id_core_ali_Mouse_NM018747"],
                "struct_core_ali_id_Human": sc_struct["id_core_ali_Human_NP057461"],
                "struct_core_5A_n": sc_struct["n_core_5A_present"],
                "struct_core_5A_id_2VFK": sc_struct["id_core_5A_2VFK_Rat"],
                "struct_core_5A_id_Mouse": sc_struct["id_core_5A_Mouse_NM018747"],
                "struct_core_5A_id_Human": sc_struct["id_core_5A_Human_NP057461"],
                "mafft_paired_2VFK": m_2vfk_p,
                "mafft_overlap_id_2VFK": round(m_2vfk_id, 2),
                "mafft_overlap_id_Mouse": round(m_ms_id, 2),
                "mafft_overlap_id_Human": round(m_hu_id, 2),
                "mafft_over205_id_2VFK": round(100.0 * m_2vfk_m / 205.0, 2),
            }
            extant_rows.append(row)

    with open(OUT_DIR / "ws2_1_extant_divergence_per_seq.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(extant_rows[0].keys()))
        w.writeheader()
        w.writerows(extant_rows)

    # ------------------------------------------------------------------
    # PART 6: Clade-level summary CSV (including RVB and RVG sub-rows)
    # ------------------------------------------------------------------
    summary_groups = [
        ("Embeco", lambda r: r["lineage"] == "Embeco"),
        ("Rodent_AlphaCoV", lambda r: r["lineage"] == "Rodent_AlphaCoV"),
        ("Shrew_AlphaCoV_Orf4", lambda r: r["lineage"] == "Shrew_AlphaCoV_Orf4"),
        ("Merbeco", lambda r: r["lineage"] == "Merbeco"),
        ("ToV", lambda r: r["lineage"] == "ToV"),
        ("RVA_all35", lambda r: r["lineage"] == "RVA"),
        ("RVA_34_in_AKAP", lambda r: r["lineage"] == "RVA" and r["deposited_clean_id"] != ""),
        ("RVBG_all28", lambda r: r["lineage"] == "RVBG"),
        ("RVB_20", lambda r: r["subclade"] == "RVB"),
        ("RVG_8", lambda r: r["subclade"] == "RVG"),
    ]

    clade_summary_rows = []
    metrics = [
        "struct_aligned_aa",
        "struct_overlap_id_2VFK",
        "struct_overlap_id_Mouse",
        "struct_overlap_id_Human",
        "struct_over205_id_2VFK",
        "struct_over205_id_Mouse",
        "struct_over205_id_Human",
        "struct_core_ali_id_2VFK",
        "struct_core_ali_id_Mouse",
        "struct_core_ali_id_Human",
        "struct_core_5A_id_2VFK",
        "struct_core_5A_id_Mouse",
        "struct_core_5A_id_Human",
        "mafft_overlap_id_2VFK",
        "mafft_overlap_id_Mouse",
        "mafft_overlap_id_Human",
        "mafft_over205_id_2VFK",
    ]
    for gname, pred in summary_groups:
        sub = [r for r in extant_rows if pred(r)]
        row = {
            "group": gname,
            "n": len(sub),
            "mean_clean_len_aa": round(float(np.mean([r["clean_len_aa"] for r in sub])), 1),
        }
        # Deposited metrics where available
        dep_naive = [float(r["deposited_naive_xx_id"]) for r in sub if r["deposited_naive_xx_id"] != ""]
        dep_clean = [float(r["deposited_clean_id"]) for r in sub if r["deposited_clean_id"] != ""]
        row["deposited_naive_xx_mean"] = round(float(np.mean(dep_naive)), 2) if dep_naive else ""
        row["deposited_naive_xx_max"] = round(float(np.max(dep_naive)), 2) if dep_naive else ""
        row["deposited_clean_mean"] = round(float(np.mean(dep_clean)), 2) if dep_clean else ""
        row["deposited_clean_max"] = round(float(np.max(dep_clean)), 2) if dep_clean else ""
        for m in metrics:
            vals = [float(r[m]) for r in sub]
            row[f"{m}_mean"] = round(float(np.mean(vals)), 2)
            row[f"{m}_sd"] = round(float(np.std(vals, ddof=1)), 2) if len(vals) > 1 else 0.0
            row[f"{m}_min"] = round(float(np.min(vals)), 2)
            row[f"{m}_max"] = round(float(np.max(vals)), 2)
        clade_summary_rows.append(row)

    with open(OUT_DIR / "ws2_1_clade_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(clade_summary_rows[0].keys()))
        w.writeheader()
        w.writerows(clade_summary_rows)

    print("\n--- APPLES-TO-APPLES EXTANT CLADE SUMMARY (% Identity to 205-aa AKAP7) ---")
    print(f"{'Group':20s} {'n':>3s} | {'DepCln':>6s} | {'StrOv2VFK':>9s} {'StrOvHu':>7s} | {'Core5A_2VFK':>11s} {'Core5A_Hu':>9s} | {'/205_2VFK':>9s} | {'MAFFT_2VFK':>10s}")
    for r in clade_summary_rows:
        dc = f"{r['deposited_clean_mean']:5.1f}%" if r["deposited_clean_mean"] != "" else "   N/A"
        print(
            f"{r['group']:20s} {r['n']:3d} | {dc:>6s} | "
            f"{r['struct_overlap_id_2VFK_mean']:8.1f}% {r['struct_overlap_id_Human_mean']:6.1f}% | "
            f"{r['struct_core_5A_id_2VFK_mean']:10.1f}% {r['struct_core_5A_id_Human_mean']:8.1f}% | "
            f"{r['struct_over205_id_2VFK_mean']:8.1f}% | "
            f"{r['mafft_overlap_id_2VFK_mean']:9.1f}%"
        )

    # Save complete provenance + motif + slicing JSON
    provenance_json = {
        "canonical_205aa_references": {
            "2VFK_chainA_res88_292": {
                "pdb_header_source_organism": "HOMO SAPIENS (ANNOTATION ERROR IN PDB 2VFK)",
                "actual_sequence_species": "Rattus norvegicus (UniProt Q6JP77 res 88-292, 205/205 = 100.0% match)",
                "length": 205,
                "sequence": seq_2vfk,
            },
            "Mouse_NM_018747_NP_061217_3": {
                "species": "Mus musculus",
                "full_length": len(MOUSE_NP_061217_FL),
                "pde_domain_1idx": [mouse_start + 1, mouse_start + 205],
                "sequence_205aa": mouse_205,
            },
            "Human_NP_057461_2_Q9P0M2": {
                "species": "Homo sapiens",
                "full_length": len(HUMAN_NP_057461_FL),
                "pde_domain_1idx": [human_start + 1, human_start + 205],
                "sequence_205aa": human_205,
            },
        },
        "reference_pairwise_comparisons": ref_comparisons,
        "universal_core_definitions": {
            "five_capture_roots": five_roots,
            "n_core_5roots_aligned": len(core_aligned_5),
            "core_5roots_aligned_pos205": core_aligned_5,
            "n_core_5roots_5A": len(core_5A_5),
            "core_5roots_5A_pos205": core_5A_5,
            "n_core_6active_5A": len(core_5A_6),
            "catalytic_motif_1_pos205": [m1_idx, m1_idx + 3],
            "catalytic_motif_2_pos205": [m2_idx, m2_idx + 3],
        },
        "motif_and_slicing_audit": motif_audit,
        "extant_viral_AD_motif_prevalence": ad_motif_prevalence,
    }
    with open(OUT_DIR / "akap7_provenance_audit.json", "w") as fh:
        json.dump(provenance_json, fh, indent=2)

    print(f"\n[DONE] Saved all WS2-1 outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
