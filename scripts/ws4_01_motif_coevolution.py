#!/usr/bin/env python3
"""
Workstream 4 — Script 01: Rigorous Sequence Conservation & Co-evolution Audit
of AKAP7-derived and Virus-Specific Motifs across 2H-Phosphodiesterases.

Audits:
  1. All 173 viral PDEs in original_data/phylogenetics/ViralPDEs.fasta
     (7 clades: Embeco n=55, Rodent alpha-CoV n=10, Merbeco n=27, ToV n=18,
      RVA n=35, RVB n=20, RVG n=8), PLUS Sobecovirus PX207553.1 (XZP31214.1)
     and Soracovirus KY370053 ORF4.
  2. All 30 vertebrate AKAP7s in
     results/ws2_asr_divergence/phase3_track3/expanded_vertebrate_akap7/pan_vertebrate_akap7_30_fl.fasta
     (17 mammals, 10 birds, 1 crocodilian, 1 amphibian, 1 teleost).
  3. Four non-AKAP7 2H-PDE superfamily outgroups (3D-anchored to HsAKAP7 5JJ2 via USalign):
     yeast CPD1 (P53314 / AF-P53314), human USB1 (Q9BQ65 / 4H7W),
     human CNPase (P09543 / 1WOJ), and phage Acb1 (A0A868BQY3 / 7T26; T4 P04533).

Outputs (all in results/ws4_motif_coevolution/seq/):
  - motif_per_sequence_master.csv
  - motif_frequency_tables.csv
  - coevolution_lineage_and_exception_audit.csv
  - akap7_nterm_collapse_test.csv
  - akap7_exon_boundaries.json
  - viral_genomic_context_table.csv
  - outgroup_3d_alignment_summary.csv
  - motif_coevolution_summary.json
"""

import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT_DIR = os.path.join(ROOT, "results", "ws4_motif_coevolution", "seq")
CACHE_DIR = os.path.join(OUT_DIR, "cached_refs")
PDB_DIR = os.path.join(OUT_DIR, "outgroup_pdbs")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(PDB_DIR, exist_ok=True)

ENV_BIN = os.path.dirname(sys.executable)
MAFFT_BIN = shutil.which("mafft") or os.path.join(ENV_BIN, "mafft")
USALIGN_BIN = shutil.which("USalign") or os.path.join(ENV_BIN, "USalign")

# UniProtKB/Swiss-Prot release amino acid background frequencies (%)
SWISSPROT_BG = {
    "A": 0.0825, "R": 0.0553, "N": 0.0406, "D": 0.0546, "C": 0.0138,
    "Q": 0.0393, "E": 0.0672, "G": 0.0707, "H": 0.0227, "I": 0.0591,
    "L": 0.0965, "K": 0.0580, "M": 0.0241, "F": 0.0386, "P": 0.0474,
    "S": 0.0665, "T": 0.0536, "W": 0.0110, "Y": 0.0292, "V": 0.0685,
}


def read_fasta(path):
    seqs = {}
    name, buf = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if name is not None:
            seqs[name] = "".join(buf)
    return seqs


def fetch_json_cached(url, cache_name):
    cpath = os.path.join(CACHE_DIR, cache_name)
    if os.path.exists(cpath) and os.path.getsize(cpath) > 10:
        with open(cpath) as f:
            return json.load(f)
    req = urllib.request.Request(url, headers={"User-Agent": "Python/3.11", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=25) as r:
        data = json.loads(r.read().decode("utf-8"))
    with open(cpath, "w") as f:
        json.dump(data, f, indent=2)
    return data


def shannon_entropy(chars):
    """Shannon entropy in bits over non-gap, non-X characters."""
    valid = [c for c in chars if c not in ("-", "X", "?", "")]
    n = len(valid)
    if n == 0:
        return float("nan")
    counts = Counter(valid)
    h = 0.0
    for cnt in counts.values():
        p = cnt / n
        h -= p * math.log2(p)
    return h


def fmt_dist(chars):
    valid = [c for c in chars if c not in ("-", "X", "?", "")]
    n = len(valid)
    if n == 0:
        return ""
    cnt = Counter(valid)
    return "; ".join(f"{aa}:{c}({100.0*c/n:.1f}%)" for aa, c in cnt.most_common())


def load_viral_173():
    """Load all 173 ViralPDEs.fasta sequences with canonical 7-clade mapping."""
    with open(os.path.join(ROOT, "results/ws1_phylogenetics/metadata/clade_definitions.json")) as f:
        cd = json.load(f)
    with open(os.path.join(ROOT, "results/ws1_phylogenetics/00_audit/genbank_host_metadata.json")) as f:
        gb = json.load(f)

    seqs = read_fasta(os.path.join(ROOT, "original_data/phylogenetics/ViralPDEs.fasta"))
    assert len(seqs) == 173, f"Expected 173 sequences, got {len(seqs)}"

    clade_map = {}
    for c, taxa in cd["clades"].items():
        if c == "RVBG":
            for t in taxa:
                org = gb.get(t, {}).get("organism", "")
                if "G" in org.split() or "Rotavirus G" in org or "rotavirus G" in org:
                    clade_map[t] = "RVG"
                else:
                    clade_map[t] = "RVB"
        else:
            for t in taxa:
                clade_map[t] = c

    rows = []
    for tid, aln in seqs.items():
        clade = clade_map[tid]
        info = gb.get(tid, {})

        # Exact 0-based alignment coordinates in ViralPDEs.fasta (verified against 5JJ2/4Z5V/4RPT USalign):
        # PxxF: cols 101-104 (0-based 100:104)
        # Upstream [-3,-2,-1] ungapped immediately preceding col 100:
        pre_ungapped = aln[:100].replace("-", "").replace("X", "")
        up3_ung = pre_ungapped[-3:] if len(pre_ungapped) >= 3 else pre_ungapped.rjust(3, "-")
        up3_aln = aln[97:100]
        pxxf = aln[100:104]
        # Cat-1: cols 142-143 (flank), cols 144-147 (Hx[ST]x) -> 0-based 141:147 (cat1_4 = 143:147)
        cat1_6 = aln[141:147]
        cat1_4 = aln[143:147]
        # Mid beta-hairpin core:
        #   HP1 = col 193 (0-based 192: L/M/F)
        #   HP2 = col 194 (0-based 193: G/S/K)
        #   turn = cols 195-200 (0-based 194:200, ungapped)
        #   HP3 = col 201 (0-based 200: V)
        #   HP4 = col 202 (0-based 201: x)
        #   HP5 = col 203 (0-based 202: x)
        #   HP6 = col 204 (0-based 203: V/I/A/Y)
        hp1, hp2 = aln[192], aln[193]
        hp_turn = aln[194:200].replace("-", "")
        hp3, hp4, hp5, hp6 = aln[200], aln[201], aln[202], aln[203]
        hp_core6 = hp1 + hp2 + hp3 + hp4 + hp5 + hp6
        hp_full = aln[192:204].replace("-", "")
        # (R/Q)xxG: cols 234-237 (0-based 233:237)
        rxxg = aln[233:237]
        # R-loop x-G-[E/Q]-S-R: cols 240-244 (0-based 239:244)
        rloop = aln[239:244]
        # Cat-2: col 248 (flank), cols 249-252 (Hx[ST]x) -> 0-based 247:252
        cat2_5 = aln[247:252]
        cat2_4 = aln[248:252]

        rows.append({
            "seq_id": tid,
            "group": "Viral_173",
            "clade": clade,
            "independent_lineage": "Embeco_AlphaCoV" if clade in ("Embeco", "AlphaCoV") else ("RVBG" if clade in ("RVB", "RVG") else clade),
            "organism": info.get("organism", ""),
            "host": info.get("host", ""),
            "nterm_in_aln_len": len(pre_ungapped),
            "up3_ungapped": up3_ung,
            "up3_aligned": up3_aln,
            "up_m3": up3_ung[0],
            "up_m2": up3_ung[1],
            "up_m1": up3_ung[2],
            "pxxf": pxxf,
            "cat1_4": cat1_4,
            "cat1_6": cat1_6,
            "hp_core6": hp_core6,
            "hp_turn": hp_turn,
            "hp_full": hp_full,
            "rxxg": rxxg,
            "rloop": rloop,
            "cat2_4": cat2_4,
            "cat2_5": cat2_5,
        })
    return rows


def load_shrew_homologs():
    """Load Sobecovirus PX207553.1 ORF3a and Soracovirus KY370053 ORF4 (3D-verified coordinates)."""
    sobeco_seq = next(iter(read_fasta(
        os.path.join(ROOT, "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/PX207553_Sobecovirus_ORF3a.fasta")
    ).values()))
    soraco_seq = next(iter(read_fasta(
        os.path.join(ROOT, "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/KY370053_ORF4_query.fasta")
    ).values()))

    # Verify exact 1-based positions in Sobecovirus PX207553.1 (250 aa):
    # A79-E80-V81 | P82-T83-H84-F85 | A113-P114-H115-L116-T117-F118
    # M151-G152-[NYL]-V156-L157-N158-V159 | R178-V179-L180-G181 | F184-G185-Q186-K187-R188 | A192-H193-I194-T195-L196
    assert len(sobeco_seq) == 250, len(sobeco_seq)
    assert sobeco_seq[78:85] == "AEVPTHF", sobeco_seq[78:85]
    assert sobeco_seq[112:118] == "APHLTF", sobeco_seq[112:118]
    assert sobeco_seq[150:159] == "MGNYLVLNV", sobeco_seq[150:159]
    assert sobeco_seq[177:181] == "RVLG", sobeco_seq[177:181]
    assert sobeco_seq[183:188] == "FGQKR", sobeco_seq[183:188]
    assert sobeco_seq[191:196] == "AHITL", sobeco_seq[191:196]

    sobeco_row = {
        "seq_id": "PX207553.1_XZP31214.1_ORF3a",
        "group": "Viral_Shrew",
        "clade": "Sobecovirus",
        "independent_lineage": "Sobecovirus",
        "organism": "Sobecovirus (Sorex araneus coronavirus PX207553.1)",
        "host": "Sorex araneus",
        "nterm_in_aln_len": 81,
        "up3_ungapped": sobeco_seq[78:81],
        "up3_aligned": sobeco_seq[78:81],
        "up_m3": sobeco_seq[78],
        "up_m2": sobeco_seq[79],
        "up_m1": sobeco_seq[80],
        "pxxf": sobeco_seq[81:85],
        "cat1_4": sobeco_seq[114:118],
        "cat1_6": sobeco_seq[112:118],
        "hp_core6": sobeco_seq[150:152] + sobeco_seq[155:159],
        "hp_turn": sobeco_seq[152:155],
        "hp_full": sobeco_seq[150:159],
        "rxxg": sobeco_seq[177:181],
        "rloop": sobeco_seq[183:188],
        "cat2_4": sobeco_seq[192:196],
        "cat2_5": sobeco_seq[191:196],
    }

    # Verify exact USalign 3D-aligned 1-based positions in Soracovirus KY370053 ORF4 (249 aa, vs 5JJ2 & 2VFK):
    # I3-R4-T5 (aligned -RT on DYQ) | V6-T7-H8-Y9 (on PNYF) | N38-M39-H40-V41-T42-L43 (on SFHITL)
    # F80-G81-[NNLEHVA]-L89-T90-V91-G92 (on FG..VKLA) | C106-S107-W108-G109 (on QEKG)
    # C112-E113-S114-R115-D116 (on VGESR; AF3 collapses into disorder pLDDT 23.5-44.0) | A120-H121-L122-K123-I124 (on PHLTF)
    assert len(soraco_seq) == 249, len(soraco_seq)
    assert soraco_seq[2:9] == "IRTVTHY", soraco_seq[2:9]
    assert soraco_seq[37:43] == "NMHVTL", soraco_seq[37:43]
    assert soraco_seq[79:92] == "FGNNLEHVALTVG", soraco_seq[79:92]
    assert soraco_seq[105:109] == "CSWG", soraco_seq[105:109]
    assert soraco_seq[111:116] == "CESRD", soraco_seq[111:116]
    assert soraco_seq[119:124] == "AHLKI", soraco_seq[119:124]

    soraco_row = {
        "seq_id": "KY370053_ORF4",
        "group": "Viral_Shrew",
        "clade": "Soracovirus",
        "independent_lineage": "Soracovirus_unplaced_degraded",
        "organism": "Soracovirus (Wencheng Sm shrew coronavirus KY370053)",
        "host": "Suncus murinus",
        "nterm_in_aln_len": 5,
        "up3_ungapped": soraco_seq[2:5],
        "up3_aligned": "-RT",
        "up_m3": soraco_seq[2],
        "up_m2": soraco_seq[3],
        "up_m1": soraco_seq[4],
        "pxxf": soraco_seq[5:9],
        "cat1_4": soraco_seq[39:43],
        "cat1_6": soraco_seq[37:43],
        "hp_core6": soraco_seq[79:81] + soraco_seq[88:92],
        "hp_turn": soraco_seq[81:88],
        "hp_full": soraco_seq[79:92],
        "rxxg": soraco_seq[105:109],
        "rloop": soraco_seq[111:116],
        "cat2_4": soraco_seq[120:124],
        "cat2_5": soraco_seq[119:124],
    }
    return [sobeco_row, soraco_row]


def load_vertebrate_akap7_30():
    """Align and extract exact motifs for all 30 vertebrate AKAP7 sequences."""
    akap_path = os.path.join(ROOT, "results/ws2_asr_divergence/phase3_track3/expanded_vertebrate_akap7/pan_vertebrate_akap7_30_fl.fasta")
    raw = read_fasta(akap_path)
    assert len(raw) == 30, f"Expected 30 vertebrate AKAP7s, got {len(raw)}"

    aln_cache = os.path.join(CACHE_DIR, "pan_vertebrate_akap7_30_mafft_linsi.fasta")
    if not os.path.exists(aln_cache):
        r = subprocess.run([MAFFT_BIN, "--localpair", "--maxiterate", "1000", "--quiet", akap_path],
                           capture_output=True, text=True, check=True)
        with open(aln_cache, "w") as f:
            f.write(r.stdout)
    aln = read_fasta(aln_cache)

    # Map Human_5JJ2_Q9P0M2 1-based residue positions to alignment columns
    h_aln = aln["Human_5JJ2_Q9P0M2"]
    pos2col = {}
    aa_i = 0
    for col, ch in enumerate(h_aln):
        if ch != "-":
            aa_i += 1
            pos2col[aa_i] = col

    # Verified Human_5JJ2_Q9P0M2 (348 aa) 1-based positions:
    # DYQ = 82..84, PNYF = 85..88, SFHITL = 125..130 (Cat1 HITL = 127..130)
    # HP: F174, G175, turn N176-Q177-V178-G179-F180, V181, K182, L183, A184 -> Wait check USalign 5JJ2 vs 4RPT/4Z5V!
    # In USalign 4Z5V vs 5JJ2:
    #   5JJ2: F174-G175-N176-Q177-V178-G179-F180-V181-K182-L183
    #   4Z5V: L----G----R----C----L--------------V----L----D----V
    #   4RPT: L----S----D----G----I----Y---------V----A----N----V
    # Notice V181 aligns to V (HP3), K182 to L/A (HP4), L183 to D/N (HP5), A184 to V (HP6)!
    # QEKG = 204..207, VGESR = 210..214, PHLTF = 218..222 (Cat2 HLTF = 219..222)
    h_raw = raw["Human_5JJ2_Q9P0M2"]
    assert h_raw[81:88] == "DYQPNYF"
    assert h_raw[124:130] == "SFHITL"
    assert h_raw[173:184] == "FGNQVGFVKLA"
    assert h_raw[203:207] == "QEKG"
    assert h_raw[209:214] == "VGESR"
    assert h_raw[217:222] == "PHLTF"

    def subtax(k):
        if any(b in k for b in ["Avian_", "Anser_", "Cygnus_", "Meleagris_", "Columba_", "Chroicocephalus_", "Calidris_", "Struthio_", "Dromaius_"]):
            return "AKAP7_Avian"
        if "Alligator_" in k:
            return "AKAP7_Reptile"
        if "Xenopus_" in k:
            return "AKAP7_Amphibian"
        if "Danio_" in k:
            return "AKAP7_Teleost"
        return "AKAP7_Mammal"

    rows = []
    for k, s_aln in aln.items():
        s_raw = raw[k]
        c_p = pos2col[85]
        # Exact ungapped 3 aa immediately upstream of PxxF
        pre_ung = s_aln[:c_p].replace("-", "")
        up3_ung = pre_ung[-3:]
        up3_aln = "".join(s_aln[pos2col[p]] for p in (82, 83, 84))
        pxxf = "".join(s_aln[pos2col[p]] for p in (85, 86, 87, 88))
        cat1_6 = "".join(s_aln[pos2col[p]] for p in (125, 126, 127, 128, 129, 130))
        cat1_4 = cat1_6[2:]
        hp1, hp2 = s_aln[pos2col[174]], s_aln[pos2col[175]]
        hp_turn = "".join(s_aln[pos2col[p]] for p in (176, 177, 178, 179, 180)).replace("-", "")
        hp3, hp4, hp5, hp6 = (s_aln[pos2col[p]] for p in (181, 182, 183, 184))
        hp_core6 = hp1 + hp2 + hp3 + hp4 + hp5 + hp6
        hp_full = hp1 + hp2 + hp_turn + hp3 + hp4 + hp5 + hp6
        rxxg = "".join(s_aln[pos2col[p]] for p in (204, 205, 206, 207))
        rloop = "".join(s_aln[pos2col[p]] for p in (210, 211, 212, 213, 214))
        cat2_5 = "".join(s_aln[pos2col[p]] for p in (218, 219, 220, 221, 222))
        cat2_4 = cat2_5[1:]

        rows.append({
            "seq_id": k,
            "group": "Vertebrate_AKAP7",
            "clade": subtax(k),
            "independent_lineage": "Vertebrate_AKAP7",
            "organism": k,
            "host": subtax(k).replace("AKAP7_", ""),
            "nterm_in_aln_len": len(pre_ung),
            "up3_ungapped": up3_ung,
            "up3_aligned": up3_aln,
            "up_m3": up3_ung[0],
            "up_m2": up3_ung[1],
            "up_m1": up3_ung[2],
            "pxxf": pxxf,
            "cat1_4": cat1_4,
            "cat1_6": cat1_6,
            "hp_core6": hp_core6,
            "hp_turn": hp_turn,
            "hp_full": hp_full,
            "rxxg": rxxg,
            "rloop": rloop,
            "cat2_4": cat2_4,
            "cat2_5": cat2_5,
        })
    return rows, raw


def run_outgroup_3d_audit():
    """Run USalign of non-AKAP7 2H-PDE outgroups (+ 4Z5V, 4RPT, Soracovirus) against 5JJ2_raw.pdb."""
    ref_pdb = os.path.join(ROOT, "results/ws3_structures/pdb_refs/5JJ2_raw.pdb")
    specs = [
        ("yeast_CPD1_P53314", "Outgroup_2HPDE", "Saccharomyces cerevisiae", "AF-P53314-F1-model_v6.pdb",
         os.path.join(PDB_DIR, "AF_P53314_yeast_CPD1.pdb")),
        ("human_USB1_Q9BQ65", "Outgroup_2HPDE", "Homo sapiens", "PDB 4H7W",
         os.path.join(PDB_DIR, "4H7W_human_USB1.pdb")),
        ("human_CNPase_P09543", "Outgroup_2HPDE", "Homo sapiens", "PDB 1WOJ",
         os.path.join(PDB_DIR, "1WOJ_human_CNPase.pdb")),
        ("phage_Acb1_A0A868BQY3", "Outgroup_2HPDE", "Erwinia phage FBB1 (T4 ortholog P04533)", "PDB 7T26",
         os.path.join(PDB_DIR, "7T26_phage_Acb1.pdb")),
        ("MHV_NS2_4Z5V", "Viral_RefCrystal", "Murine hepatitis virus (Embeco)", "PDB 4Z5V",
         os.path.join(ROOT, "results/ws3_structures/pdb_refs/4Z5V_raw.pdb")),
        ("RVA_VP3_4RPT", "Viral_RefCrystal", "Rotavirus A (RVA)", "PDB 4RPT",
         os.path.join(ROOT, "results/ws3_structures/pdb_refs/4RPT_RVA_VP3.pdb")),
        ("Soracovirus_KY370053", "Viral_Shrew", "Wencheng Sm shrew coronavirus", "AF2 ShrewOrf4",
         os.path.join(ROOT, "original_data/structural_models/ShrewOrf4_ranked_0.pdb")),
    ]

    summary_rows = []
    outgroup_master_rows = []
    for name, grp, org, struct_src, pdb_path in specs:
        assert os.path.exists(pdb_path), (
            f"Missing PDB: {pdb_path}. Run `bash scripts/fetch_external_data.sh` first."
        )
        r = subprocess.run([USALIGN_BIN, pdb_path, ref_pdb, "-outfmt", "0"],
                           capture_output=True, text=True, check=True)
        lines = r.stdout.splitlines()
        tm1 = tm2 = rmsd = seqid = float("nan")
        lali = 0
        for l in lines:
            if "Aligned length=" in l:
                m = re.search(r"Aligned length=\s*(\d+),\s*RMSD=\s*([\d.]+),\s*Seq_ID=[^=]+=\s*([\d.]+)", l)
                if m:
                    lali, rmsd, seqid = int(m.group(1)), float(m.group(2)), float(m.group(3))
            elif "TM-score=" in l and "Structure_1" in l:
                tm1 = float(re.search(r"TM-score=\s*([\d.]+)", l).group(1))
            elif "TM-score=" in l and "Structure_2" in l:
                tm2 = float(re.search(r"TM-score=\s*([\d.]+)", l).group(1))

        aln_idx = [i for i, l in enumerate(lines) if l.startswith('(":" denotes')][0]
        q_aln = lines[aln_idx + 1].strip()
        r_aln = lines[aln_idx + 3].strip()

        # Map 5JJ2 residues (chain A starts at R76 in 5JJ2_raw.pdb)
        r_ung = r_aln.replace("-", "")
        assert r_ung.startswith("RKKKRKDYQPNYF"), f"Unexpected 5JJ2 start: {r_ung[:20]}"
        # 1-based human AKAP7 Q9P0M2 residue numbering: R76 is index 0 -> resnum = idx + 76
        res2col = {}
        k = 0
        for col, ch in enumerate(r_aln):
            if ch != "-":
                res2col[76 + k] = col
                k += 1

        def extract_span(res_list):
            return "".join(q_aln[res2col[res]] for res in res_list)

        up3 = extract_span([82, 83, 84])
        pxxf = extract_span([85, 86, 87, 88])
        cat1_6 = extract_span([125, 126, 127, 128, 129, 130])
        hp_core6 = extract_span([174, 175, 181, 182, 183, 184])
        hp_turn = "".join(q_aln[res2col[175] + 1:res2col[181]]).replace("-", "")
        rxxg = extract_span([204, 205, 206, 207])
        rloop = extract_span([210, 211, 212, 213, 214])
        cat2_5 = extract_span([218, 219, 220, 221, 222])

        # Also get raw 12-aa context before Cat2 H in query for CNPase / Acb1 accuracy
        c_h2 = res2col[219]
        q_pre_cat2 = q_aln[max(0, c_h2 - 20):c_h2 + 4].replace("-", "")

        summary_rows.append({
            "protein": name,
            "group": grp,
            "organism": org,
            "structure_source": struct_src,
            "aligned_length": lali,
            "rmsd_A": rmsd,
            "tm_score_norm_query": tm1,
            "tm_score_norm_5jj2": tm2,
            "seq_id_3d": seqid,
            "equiv_up3_DYQ": up3,
            "equiv_PxxF": pxxf,
            "equiv_Cat1_SFHITL": cat1_6,
            "equiv_HP_core6_FGVKLA": hp_core6,
            "equiv_HP_turn": hp_turn,
            "equiv_RxxG_QEKG": rxxg,
            "equiv_Rloop_VGESR": rloop,
            "equiv_Cat2_PHLTF": cat2_5,
            "query_preCat2_ungapped": q_pre_cat2,
        })

        if grp == "Outgroup_2HPDE":
            outgroup_master_rows.append({
                "seq_id": name,
                "group": "Outgroup_2HPDE",
                "clade": "Outgroup_2HPDE",
                "independent_lineage": name,
                "organism": org,
                "host": "Non-AKAP7 2H-PDE",
                "nterm_in_aln_len": -1,
                "up3_ungapped": up3,
                "up3_aligned": up3,
                "up_m3": up3[0],
                "up_m2": up3[1],
                "up_m1": up3[2],
                "pxxf": pxxf,
                "cat1_4": cat1_6[2:],
                "cat1_6": cat1_6,
                "hp_core6": hp_core6,
                "hp_turn": hp_turn,
                "hp_full": hp_core6[:2] + hp_turn + hp_core6[2:],
                "rxxg": rxxg,
                "rloop": rloop,
                "cat2_4": cat2_5[1:],
                "cat2_5": cat2_5,
            })

    return summary_rows, outgroup_master_rows


def build_frequency_tables(df):
    """Build exact per-clade, per-position AA frequency & entropy tables for all 6 motifs."""
    clade_order = [
        "Embeco", "AlphaCoV", "ToV", "RVA", "RVB", "RVG", "Sobecovirus",
        "Merbeco", "Soracovirus",
        "AKAP7_All30", "AKAP7_Mammal", "AKAP7_Avian", "Outgroup_2HPDE"
    ]
    motifs = [
        ("Upstream_m3_m1", "up3_ungapped", ["-3", "-2", "-1"]),
        ("PxxF", "pxxf", ["P1", "x2", "x3", "F4"]),
        ("Cat1", "cat1_6", ["flank-2", "flank-1", "H1", "x2", "S/T3", "phi4"]),
        ("Mid_BetaHairpin", "hp_core6", ["HP1(L/M/F)", "HP2(G/S)", "HP3(V)", "HP4", "HP5", "HP6(V/I/A/Y/L)"]),
        ("RxxG", "rxxg", ["R/Q1", "x2", "x3", "G4"]),
        ("R_loop", "rloop", ["x1", "G/D/Q2", "E/Q3", "S4", "R5"]),
        ("Cat2", "cat2_5", ["flank-1", "H1", "x2", "S/T3", "phi4"]),
    ]

    freq_rows = []
    for cl in clade_order:
        if cl == "AKAP7_All30":
            sub = df[df["group"] == "Vertebrate_AKAP7"]
        else:
            sub = df[df["clade"] == cl]
        n = len(sub)
        if n == 0:
            continue
        for mname, col, pos_labels in motifs:
            vals = sub[col].tolist()
            # Full motif consensus
            motif_counts = Counter(vals)
            top_motif, top_motif_n = motif_counts.most_common(1)[0]
            for idx, plab in enumerate(pos_labels):
                chars = [v[idx] if idx < len(v) else "-" for v in vals]
                valid = [c for c in chars if c not in ("-", "X", "?")]
                nv = len(valid)
                if nv > 0:
                    top_aa, top_c = Counter(valid).most_common(1)[0]
                    cons_pct = 100.0 * top_c / nv
                else:
                    top_aa, top_c, cons_pct = "-", 0, 0.0
                freq_rows.append({
                    "clade": cl,
                    "n_seqs": n,
                    "motif": mname,
                    "pos_index": idx + 1,
                    "pos_label": plab,
                    "n_nongap": nv,
                    "consensus_aa": top_aa,
                    "consensus_count": top_c,
                    "consensus_pct": round(cons_pct, 2),
                    "shannon_entropy_bits": round(shannon_entropy(chars), 4) if nv > 0 else float("nan"),
                    "aa_distribution": fmt_dist(chars),
                    "clade_top_full_motif": f"{top_motif} ({top_motif_n}/{n}, {100.0*top_motif_n/n:.1f}%)",
                })
    return pd.DataFrame(freq_rows)


def run_coevolution_and_exception_audit(df):
    """
    1. Independent-lineage co-evolution test (avoiding phylogenetic pseudoreplication).
    2. Complete within-clade exception scan across all 173 viral PDEs + Sobecovirus + Soracovirus.
    """
    viral = df[df["group"].isin(["Viral_173", "Viral_Shrew"])].copy()

    # Flag EVERY individual viral sequence deviating from A@-3, D/E@-2, Q@Rloop[2],
    # plus secondary flags for Rloop[1]!=G, Rloop[4]!=R, RxxG[3]!=G, PxxF[0]!=P, Cat1/Cat2 loss.
    exc_rows = []
    for _, r in viral.iterrows():
        m3 = r["up_m3"]
        m2 = r["up_m2"]
        rl_p2 = r["rloop"][1]
        rl_p3 = r["rloop"][2]
        rl_p5 = r["rloop"][4]
        rxxg_p4 = r["rxxg"][3]
        pxxf_p1 = r["pxxf"][0]
        cat1_ok = (r["cat1_4"][0] == "H" and r["cat1_4"][2] in ("S", "T"))
        cat2_ok = (r["cat2_4"][0] == "H" and r["cat2_4"][2] in ("S", "T"))

        dev_m3 = (m3 != "A")
        dev_m2 = (m2 not in ("D", "E"))
        dev_rlq = (rl_p3 != "Q")
        is_primary_exc = (dev_m3 or dev_m2 or dev_rlq)

        # In Merbeco, also flag tips that HAVE D/E at -2 or R at R-loop pos 5
        merbeco_note = ""
        if r["clade"] == "Merbeco":
            notes = []
            if m2 in ("D", "E"):
                notes.append(f"Merbeco_has_{m2}_at_-2")
            if m3 in ("D", "E"):
                notes.append(f"Merbeco_has_{m3}_at_-3")
            if rl_p5 == "R":
                notes.append("Merbeco_retains_R_at_Rloop5")
            if rxxg_p4 != "G":
                notes.append(f"Merbeco_RxxG_pos4={rxxg_p4}")
            merbeco_note = ";".join(notes)

        secondary_flags = []
        if rl_p2 != "G":
            secondary_flags.append(f"Rloop_p2={rl_p2}")
        if rl_p5 != "R":
            secondary_flags.append(f"Rloop_p5={rl_p5}")
        if rxxg_p4 != "G":
            secondary_flags.append(f"RxxG_p4={rxxg_p4}")
        if pxxf_p1 != "P":
            secondary_flags.append(f"PxxF_p1={pxxf_p1}")
        if not cat1_ok:
            secondary_flags.append(f"Cat1_noncanon={r['cat1_4']}")
        if not cat2_ok:
            secondary_flags.append(f"Cat2_noncanon={r['cat2_4']}")

        exc_rows.append({
            "seq_id": r["seq_id"],
            "clade": r["clade"],
            "independent_lineage": r["independent_lineage"],
            "organism": r["organism"],
            "host": r["host"],
            "up3_ungapped": r["up3_ungapped"],
            "pxxf": r["pxxf"],
            "rxxg": r["rxxg"],
            "rloop": r["rloop"],
            "cat1_4": r["cat1_4"],
            "cat2_4": r["cat2_4"],
            "dev_m3_not_A": dev_m3,
            "dev_m2_not_DE": dev_m2,
            "dev_rloop3_not_Q": dev_rlq,
            "any_primary_exception": is_primary_exc,
            "secondary_motif_deviations": ";".join(secondary_flags),
            "special_note": merbeco_note,
        })
    exc_df = pd.DataFrame(exc_rows)

    # Lineage-level contingency tests (ZERO pseudoreplication!)
    # PRIMARY: 6 established independent lineages (5 established viral captures + vertebrate AKAP7):
    #   Present (A-(D/E)-x AND Rloop-Q): Embeco/AlphaCoV, ToV, RVA, RVB/G (4)
    #   Absent  (neither):               Vertebrate AKAP7, Merbeco (2)
    tab_6_primary = [[4, 0], [0, 2]]
    _, p_6_two = stats.fisher_exact(tab_6_primary, alternative="two-sided")
    _, p_6_gt = stats.fisher_exact(tab_6_primary, alternative="greater")

    # Viral-only established captures (excluding vertebrate AKAP7):
    tab_5_viral = [[4, 0], [0, 1]]
    _, p_5_viral = stats.fisher_exact(tab_5_viral, alternative="two-sided")

    # CONDITIONAL SENSITIVITY: 7 lineages IF Sobecovirus is an independent 6th host capture
    # (origin remains unresolved in Finding 2; 0/6 AU topology hypotheses rejected):
    tab_7_cond = [[5, 0], [0, 2]]
    _, p_7_two = stats.fisher_exact(tab_7_cond, alternative="two-sided")
    _, p_7_gt = stats.fisher_exact(tab_7_cond, alternative="greater")

    # Note: Soracovirus KY370053 ORF4 is excluded from Fisher tests (unplaced, catalytically dead
    # singleton with disordered AF3 R-loop pLDDT 23.5-44.0).

    # Contrast with NAIVE PSEUDOREPLICATED TIP-LEVEL test (173 viral + Sobeco + 30 AKAP7 = 204 tips, excl degraded Soracovirus):
    all_204 = df[(df["group"] != "Outgroup_2HPDE") & (df["clade"] != "Soracovirus")]
    has_ade = (all_204["up_m3"] == "A") & (all_204["up_m2"].isin(["D", "E"]))
    has_rlq = all_204["rloop"].str[2] == "Q"
    a = int((has_ade & has_rlq).sum())
    b = int((has_ade & ~has_rlq).sum())
    c = int((~has_ade & has_rlq).sum())
    d = int((~has_ade & ~has_rlq).sum())
    _, p_tip_naive = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")

    # Within-clade co-variation among the 147 non-Merbeco viral tips (146 + Sobecovirus):
    non_merb = exc_df[~exc_df["clade"].isin(["Merbeco", "Soracovirus"])]
    nm_m3_exc = non_merb[non_merb["dev_m3_not_A"]]
    nm_m2_exc = non_merb[non_merb["dev_m2_not_DE"]]
    nm_rlq_exc = non_merb[non_merb["dev_rloop3_not_Q"]]

    # Within-Merbeco scan:
    merb = exc_df[exc_df["clade"] == "Merbeco"]
    merb_has_m3A = merb[~merb["dev_m3_not_A"]]
    merb_has_m2DE = merb[~merb["dev_m2_not_DE"]]
    merb_has_rlQ = merb[~merb["dev_rloop3_not_Q"]]

    # Check within-RVA exception KY055418 explicitly & compare against sister HM534674
    rva = exc_df[exc_df["clade"] == "RVA"]
    rva_exc = rva[rva["any_primary_exception"]]
    vseqs = read_fasta(os.path.join(ROOT, "original_data/phylogenetics/ViralPDEs.fasta"))
    s_ky = vseqs["KY055418"].replace("-", "").replace("X", "")
    s_hm = vseqs["HM534674"].replace("-", "").replace("X", "")
    ky_diffs = [i + 1 for i, (x, y) in enumerate(zip(s_ky, s_hm)) if x != y]
    ky_diffs_n21 = [p for p in ky_diffs if p <= 21]

    coev_stats = {
        "established_lineages_6_primary": {
            "lineages_ADEx_and_Q": ["Embeco+AlphaCoV", "ToV", "RVA", "RVB/G"],
            "lineages_neither": ["Vertebrate_AKAP7", "Merbecovirus"],
            "table_2x2": tab_6_primary,
            "fisher_two_sided_p": round(float(p_6_two), 6),
            "fisher_one_sided_p": round(float(p_6_gt), 6),
            "exact_fraction": "1/15",
            "note": "Primary phylogenetically controlled test across 5 established viral captures + vertebrate AKAP7 (perfect 6/6 concordance, underpowered to cross 0.05 due to small N=6).",
        },
        "established_viral_only_5": {
            "table_2x2": tab_5_viral,
            "fisher_two_sided_p": round(float(p_5_viral), 6),
            "exact_fraction": "1/5",
        },
        "conditional_lineages_7_if_Sobecovirus_independent": {
            "lineages_ADEx_and_Q": ["Embeco+AlphaCoV", "ToV", "RVA", "RVB/G", "Sobecovirus"],
            "lineages_neither": ["Vertebrate_AKAP7", "Merbecovirus"],
            "table_2x2": tab_7_cond,
            "fisher_two_sided_p": round(float(p_7_two), 6),
            "fisher_one_sided_p": round(float(p_7_gt), 6),
            "exact_fraction": "1/21",
            "note": "Conditional sensitivity ONLY if Sobecovirus PX207553.1 is an independent 6th host capture (unresolved in Finding 2; 0/6 3D-anchored AU topology hypotheses rejected).",
        },
        "soracovirus_exclusion_note": "Soracovirus KY370053 ORF4 is excluded from Fisher tests: unplaced catalytically dead singleton (Cat-2 HLKI) whose USalign 3D register is V6-T7-H8-Y9 / C112-E113-S114-R115-D116 and whose AF3 ensemble collapses into disorder across the R-loop (pLDDT 23.5-44.0).",
        "naive_pseudoreplicated_tip_level_204": {
            "table_2x2": [[a, b], [c, d]],
            "fisher_two_sided_p": float(p_tip_naive),
            "warning": "Pseudoreplicated across tips within clades; reported ONLY to contrast with lineage-level test.",
        },
        "within_non_merbeco_147_tips": {
            "n_total": int(len(non_merb)),
            "n_dev_m3_not_A": int(len(nm_m3_exc)),
            "n_dev_m2_not_DE": int(len(nm_m2_exc)),
            "n_dev_rloop3_not_Q": int(len(nm_rlq_exc)),
            "exception_ids": nm_m2_exc["seq_id"].tolist(),
            "rva_exceptions": rva_exc[["seq_id", "up3_ungapped", "pxxf", "rxxg", "rloop", "host"]].to_dict(orient="records"),
            "ky055418_vs_hm534674_audit": {
                "aligned_len": len(s_ky),
                "total_mismatches": len(ky_diffs),
                "mismatches_in_residues_1_to_21": len(ky_diffs_n21),
                "mismatch_positions_1based": ky_diffs,
                "caveat": "11/13 mismatches between KY055418 and sister HM534674 cluster in N-terminal residues 2-21 (AGD-PGNF...RSEEHTPC vs ADD-PNYF...NIPYEYDV), raising the possibility of a single-isolate sequencing/assembly artifact rather than a confirmed natural D->G escape variant.",
            },
        },
        "within_merbeco_27_tips": {
            "n_total": int(len(merb)),
            "n_with_A_at_m3": int(len(merb_has_m3A)),
            "n_with_DE_at_m2": int(len(merb_has_m2DE)),
            "ids_with_DE_at_m2": merb_has_m2DE[["seq_id", "up3_ungapped", "rloop"]].to_dict(orient="records"),
            "n_with_Q_at_rloop3": int(len(merb_has_rlQ)),
            "ids_retaining_R_at_rloop5": merb[merb["rloop"].str[4] == "R"][["seq_id", "up3_ungapped", "rloop"]].to_dict(orient="records"),
        },
    }
    return exc_df, coev_stats


def test_akap7_nterm_collapse(akap_raw):
    """
    Formal quantitative test of the Goldstein & Elde (2024) "AKAP7 N-terminal collapse (AA 1-48)" hypothesis.
    Tests A, D, E, K, Q (and A+D+K+Q, A+D, AD/AE dipeptides) across ALL 30 vertebrate AKAP7s in:
      (1) Full pre-PNYF N-terminal region (AA 1..PNYF-1)
      (2) Conserved proximal N-terminal region homologous to mouse AKAP7gamma AA 1-48 (last 48 aa before YQ-PNYF, or [MPFA/LPFA/IPFA..D])
      (3) Specific Mouse NP_061217 AA 1-48 & Human Q9P0M2 AA 1-84 / AA 35-82
    Compared against:
      (a) Paired AKAP7 PDE core domain (PNYF..+205 aa) via paired Wilcoxon signed-rank test & pooled Fisher's exact test
      (b) UniProt/Swiss-Prot proteome background frequencies via exact binomial test.
    """
    rows = []
    for k, seq in akap_raw.items():
        p_idx = seq.find("PNYF")
        if p_idx == -1:
            p_idx = seq.find("ANYF")
        assert p_idx > 0, f"Cannot find PNYF/ANYF in {k}"
        nterm_full = seq[:p_idx]
        # Conserved proximal N-term matching mouse AA 1-48 (starts at [M/L/I/K]PFA/ELPF/EMPF or last 48 aa before YQ):
        # Specifically: in Mouse NP_061217, seq[0:48] is MPFAAV...KKRKKAKKD (ends at D48, immediately before Y49-Q50-P51)
        m_pfa = re.search(r"[MLIKTE][PL]F[AV]", nterm_full)
        if m_pfa:
            prox_start = m_pfa.start()
        else:
            prox_start = max(0, len(nterm_full) - 50)
        # End at p_idx - 2 (excluding YQ, matching mouse AA 1-48 which ends at D48!)
        nterm_prox = nterm_full[prox_start:max(prox_start + 1, p_idx - 2)]
        # PDE core domain: 205 aa starting at PNYF (or to end of seq if shorter)
        core = seq[p_idx:min(len(seq), p_idx + 205)]

        if any(b in k for b in ["Avian_", "Anser_", "Cygnus_", "Meleagris_", "Columba_", "Chroicocephalus_", "Calidris_", "Struthio_", "Dromaius_"]):
            tax = "Avian"
        elif "Alligator_" in k:
            tax = "Reptile"
        elif "Xenopus_" in k:
            tax = "Amphibian"
        elif "Danio_" in k:
            tax = "Teleost"
        else:
            tax = "Mammal"

        rec = {
            "seq_id": k,
            "taxon_group": tax,
            "full_len": len(seq),
            "nterm_full_len": len(nterm_full),
            "nterm_prox_len": len(nterm_prox),
            "core_len": len(core),
            "prox_seq_head12": nterm_prox[:12],
            "prox_seq_tail12": nterm_prox[-12:],
            "ad_count_full": nterm_full.count("AD"),
            "ae_count_full": nterm_full.count("AE"),
            "ad_count_prox": nterm_prox.count("AD"),
            "ae_count_prox": nterm_prox.count("AE"),
        }
        for reg_name, reg_seq in [("full", nterm_full), ("prox", nterm_prox), ("core", core)]:
            L = len(reg_seq)
            for aa in ["A", "D", "E", "K", "Q"]:
                c = reg_seq.count(aa)
                rec[f"{reg_name}_{aa}_n"] = c
                rec[f"{reg_name}_{aa}_pct"] = round(100.0 * c / L, 3)
            adkq = sum(reg_seq.count(x) for x in "ADKQ")
            ad = reg_seq.count("A") + reg_seq.count("D")
            rec[f"{reg_name}_ADKQ_n"] = adkq
            rec[f"{reg_name}_ADKQ_pct"] = round(100.0 * adkq / L, 3)
            rec[f"{reg_name}_AD_sum_n"] = ad
            rec[f"{reg_name}_AD_sum_pct"] = round(100.0 * ad / L, 3)
        rows.append(rec)

    df_nt = pd.DataFrame(rows)

    # Aggregate statistical tests (All 30 vertebrates + Mammals n=17 + Birds n=10 + Mouse AA 1-48 + Human AA 1-84)
    summary = {}
    for subset_name, sub in [
        ("All_30_Vertebrates", df_nt),
        ("Mammals_17", df_nt[df_nt["taxon_group"] == "Mammal"]),
        ("Birds_10", df_nt[df_nt["taxon_group"] == "Avian"]),
    ]:
        s_dict = {"n_species": int(len(sub))}
        for reg in ["prox", "full"]:
            reg_dict = {
                "total_aa": int(sub[f"nterm_{reg}_len"].sum()),
                "core_total_aa": int(sub["core_len"].sum()),
                "ad_dipeptide_total": int(sub[f"ad_count_{reg}"].sum()),
                "species_with_zero_AD_dipeptide": int((sub[f"ad_count_{reg}"] == 0).sum()),
                "ae_dipeptide_total": int(sub[f"ae_count_{reg}"].sum()),
                "residues": {},
            }
            for aa_key, bg_p in [
                ("A", SWISSPROT_BG["A"]),
                ("D", SWISSPROT_BG["D"]),
                ("E", SWISSPROT_BG["E"]),
                ("K", SWISSPROT_BG["K"]),
                ("Q", SWISSPROT_BG["Q"]),
                ("AD_sum", SWISSPROT_BG["A"] + SWISSPROT_BG["D"]),
                ("ADKQ", sum(SWISSPROT_BG[x] for x in "ADKQ")),
            ]:
                n_obs = int(sub[f"{reg}_{aa_key}_n"].sum())
                n_tot = int(sub[f"nterm_{reg}_len"].sum())
                c_obs = int(sub[f"core_{aa_key}_n"].sum())
                c_tot = int(sub["core_len"].sum())
                obs_pct = 100.0 * n_obs / n_tot
                core_pct = 100.0 * c_obs / c_tot
                # Exact binomial vs Swiss-Prot background
                p_binom_bg = float(stats.binomtest(n_obs, n_tot, bg_p, alternative="two-sided").pvalue)
                # Fisher exact vs PDE core
                _, p_fisher_core = stats.fisher_exact([[n_obs, n_tot - n_obs], [c_obs, c_tot - c_obs]])
                # Paired Wilcoxon across species (reg_pct vs core_pct)
                diffs = sub[f"{reg}_{aa_key}_pct"].values - sub[f"core_{aa_key}_pct"].values
                if np.all(diffs == 0):
                    p_wilcox = 1.0
                else:
                    _, p_wilcox = stats.wilcoxon(sub[f"{reg}_{aa_key}_pct"].values, sub[f"core_{aa_key}_pct"].values)
                reg_dict["residues"][aa_key] = {
                    "nterm_count": n_obs,
                    "nterm_pct": round(obs_pct, 2),
                    "nterm_median_pct": round(float(sub[f"{reg}_{aa_key}_pct"].median()), 2),
                    "core_pct": round(core_pct, 2),
                    "swissprot_bg_pct": round(100.0 * bg_p, 2),
                    "fold_vs_bg": round(obs_pct / (100.0 * bg_p), 3),
                    "fold_vs_core": round(obs_pct / core_pct, 3) if core_pct > 0 else float("nan"),
                    "binom_p_vs_bg": p_binom_bg,
                    "fisher_p_vs_core": float(p_fisher_core),
                    "wilcoxon_p_vs_core": float(p_wilcox),
                }
            s_dict[f"nterm_{reg}"] = reg_dict
        summary[subset_name] = s_dict

    # Specific exact stats for Mouse NP_061217 AA 1-48 and Human Q9P0M2 AA 1-84 & AA 38-82 (45 aa, MPFA..D82)
    mouse_seq = akap_raw["Mouse_NM018747_NP061217"]
    m1_48 = mouse_seq[:48]  # MPFAAV...KKRKKAKKD (ends at D48 of DYQ!)
    human_seq = akap_raw["Human_5JJ2_Q9P0M2"]
    h1_84 = human_seq[:84]  # MERPEA...KKRKKKRKDYQ
    h38_82 = human_seq[37:82]  # MPFATV...KKRKKKRKD (45 aa; matches m_pfa proximal cassette in akap7_nterm_collapse_test.csv)
    assert h38_82.startswith("MPFATV") and h38_82.endswith("KKKRKD") and len(h38_82) == 45

    focal = {}
    for fname, fseq in [("Mouse_NP061217_AA1_48", m1_48), ("Human_Q9P0M2_AA1_84", h1_84), ("Human_Q9P0M2_AA38_82_prox", h38_82)]:
        L = len(fseq)
        d = {"length": L, "sequence": fseq, "AD_dipeptides": fseq.count("AD"), "AE_dipeptides": fseq.count("AE")}
        for aa in "ADEKQ":
            c = fseq.count(aa)
            p_b = float(stats.binomtest(c, L, SWISSPROT_BG[aa], alternative="two-sided").pvalue)
            d[aa] = {"n": c, "pct": round(100.0 * c / L, 2), "bg_pct": round(100.0 * SWISSPROT_BG[aa], 2),
                     "fold_vs_bg": round((c / L) / SWISSPROT_BG[aa], 2), "binom_p": round(p_b, 5)}
        adkq = sum(fseq.count(x) for x in "ADKQ")
        bg_adkq = sum(SWISSPROT_BG[x] for x in "ADKQ")
        d["ADKQ"] = {"n": adkq, "pct": round(100.0 * adkq / L, 2), "bg_pct": round(100.0 * bg_adkq, 2),
                     "fold_vs_bg": round((adkq / L) / bg_adkq, 2),
                     "binom_p": round(float(stats.binomtest(adkq, L, bg_adkq, alternative="two-sided").pvalue), 5)}
        focal[fname] = d
    summary["focal_mammals"] = focal
    return df_nt, summary


def fetch_exon_boundaries():
    """Fetch and map exact Ensembl exon boundaries onto protein AA coordinates for Human & Mouse AKAP7."""
    targets = [
        ("Human_AKAP7_delta_canonical_348aa", "ENST00000431975"),
        ("Human_AKAP7_208_350aa", "ENST00000541650"),
        ("Mouse_Akap7_gamma_canonical_314aa", "ENSMUST00000041984"),
    ]
    out = {}
    for label, tid in targets:
        tr = fetch_json_cached(f"https://rest.ensembl.org/lookup/id/{tid}?expand=1;content-type=application/json", f"ensembl_{tid}_lookup.json")
        prot = fetch_json_cached(f"https://rest.ensembl.org/sequence/id/{tid}?type=protein;content-type=application/json", f"ensembl_{tid}_prot.json")["seq"]
        tl = tr["Translation"]
        tl_s, tl_e = tl["start"], tl["end"]
        pnyf_idx = prot.find("PNYF") + 1  # 1-based
        nls_m = re.search(r"KK[RK]{2}K[AKR]{3}", prot)
        nls_span = [nls_m.start() + 1, nls_m.end()] if nls_m else None
        dyq_idx = prot.find("DYQPNYF") + 1

        ex_list = []
        cds_pos = 0
        for i, ex in enumerate(tr["Exon"], 1):
            ov_s, ov_e = max(ex["start"], tl_s), min(ex["end"], tl_e)
            if ov_s <= ov_e:
                ov_len = ov_e - ov_s + 1
                nt_s, nt_e = cds_pos + 1, cds_pos + ov_len
                aa_s, aa_e = (nt_s - 1) // 3 + 1, (nt_e - 1) // 3 + 1
                phase_end = nt_e % 3
                seg = prot[aa_s - 1:aa_e]
                ex_list.append({
                    "exon_num": i,
                    "exon_id": ex["id"],
                    "genomic_start": ex["start"],
                    "genomic_end": ex["end"],
                    "exon_bp": ex["end"] - ex["start"] + 1,
                    "cds_nt_start": nt_s,
                    "cds_nt_end": nt_e,
                    "end_phase": phase_end,
                    "aa_start": aa_s,
                    "aa_end": aa_e,
                    "contains_NLS": bool(nls_span and aa_s <= nls_span[0] and nls_span[1] <= aa_e),
                    "contains_DYQ": bool(aa_s <= dyq_idx and dyq_idx + 2 <= aa_e),
                    "contains_PNYF": bool(aa_s <= pnyf_idx and pnyf_idx + 3 <= aa_e),
                    "protein_segment": seg,
                })
                cds_pos += ov_len
            else:
                ex_list.append({
                    "exon_num": i,
                    "exon_id": ex["id"],
                    "genomic_start": ex["start"],
                    "genomic_end": ex["end"],
                    "exon_bp": ex["end"] - ex["start"] + 1,
                    "cds_nt_start": None,
                    "cds_nt_end": None,
                    "aa_start": None,
                    "aa_end": None,
                    "contains_NLS": False,
                    "contains_DYQ": False,
                    "contains_PNYF": False,
                    "protein_segment": "UTR_only",
                })
        out[label] = {
            "transcript_id": tid,
            "gene_id": tr.get("Parent"),
            "chromosome": tr.get("seq_region_name"),
            "strand": tr.get("strand"),
            "protein_len_aa": len(prot),
            "NLS_aa_1based": nls_span,
            "DYQ_aa_1based": [dyq_idx, dyq_idx + 2],
            "PNYF_aa_1based": [pnyf_idx, pnyf_idx + 3],
            "exons": ex_list,
        }
    return out


def build_viral_genomic_context_table():
    """Document full-length genomic & polyprotein architecture of every viral PDE clade."""
    rows = [
        {
            "clade": "Embecovirus",
            "independent_capture": "Capture 1 (shared with AlphaCoV via HGT)",
            "representative_acc": "NC_001846 (MHV-A59)",
            "locus_and_architecture": "Autonomous accessory ORF2a (NS2)",
            "full_protein_len_aa": 261,
            "up3_start_aa": 4,
            "upstream_aa_before_up3": 3,
            "upstream_context_seq": "M1-A2-F3 | A4-D5-K6 | P7-N8-H9-F10",
            "is_internal_polyprotein": False,
            "has_intact_long_Nterm": False,
            "has_ADEx_motif": True,
            "has_Rloop_Q": True,
            "notes": "Short 3-6 aa N-term (MAF or MAVA[F/Y]) before ADK-P[NT]HF; cytoplasmic.",
        },
        {
            "clade": "Rodent_AlphaCoV",
            "independent_capture": "HGT from Embecovirus (Capture 1)",
            "representative_acc": "MT820626 (Lucheng Rn CoV)",
            "locus_and_architecture": "Autonomous accessory ORF2 (NS2)",
            "full_protein_len_aa": 274,
            "up3_start_aa": 4,
            "upstream_aa_before_up3": 3,
            "upstream_context_seq": "M1-A2-F3 | A4-D5-K6 | P7-T8-H9-F10",
            "is_internal_polyprotein": False,
            "has_intact_long_Nterm": False,
            "has_ADEx_motif": True,
            "has_Rloop_Q": True,
            "notes": "Short 3 aa N-term (MAF) before AD[KNR]-P[TN][HY]F; cytoplasmic.",
        },
        {
            "clade": "Torovirus",
            "independent_capture": "Capture 2",
            "representative_acc": "NC_007447 / AY427798 (Breda virus)",
            "locus_and_architecture": "Internal C-terminal domain of replicase polyprotein ORF1a (pp1a / pp1ab)",
            "full_protein_len_aa": 4445,
            "up3_start_aa": 4279,
            "upstream_aa_before_up3": 4278,
            "upstream_context_seq": "...PIFQ4272|SQSVAY | A4279-D4280-E4281 | P4282-T-H-F",
            "is_internal_polyprotein": True,
            "has_intact_long_Nterm": True,
            "has_ADEx_motif": True,
            "has_Rloop_Q": True,
            "notes": "Internal polyprotein domain (aa 4279/4445); Mpro cleavage Q4272|S4273 leaves 6 aa linker (SQSVAY/SVRY) before AD[QED]-PTHF.",
        },
        {
            "clade": "Rotavirus_A",
            "independent_capture": "Capture 3",
            "representative_acc": "AB792646 / PDB 4RPT / 6O6B (VP3)",
            "locus_and_architecture": "Internal C-terminal domain of RNA capping enzyme VP3 (uncut fusion)",
            "full_protein_len_aa": 835,
            "up3_start_aa": 694,
            "upstream_aa_before_up3": 693,
            "upstream_context_seq": "...NKVYSITY | A694-D695-D696 | P697-N-Y-F",
            "is_internal_polyprotein": True,
            "has_intact_long_Nterm": True,
            "has_ADEx_motif": True,
            "has_Rloop_Q": True,
            "notes": "C-terminal domain fused continuously to 693 aa GTase/MTase VP3 core (no proteolytic cleavage); ADD sits at interdomain linker.",
        },
        {
            "clade": "Rotavirus_B",
            "independent_capture": "Capture 4 (shared RVB/RVG ancestor)",
            "representative_acc": "GU391303 (Human RVB VP3)",
            "locus_and_architecture": "Internal C-terminal domain of RNA capping enzyme VP3 (uncut fusion)",
            "full_protein_len_aa": 763,
            "up3_start_aa": 649,
            "upstream_aa_before_up3": 648,
            "upstream_context_seq": "...SNLVTNKF | A649-D650-D651 | P652-K-F-A",
            "is_internal_polyprotein": True,
            "has_intact_long_Nterm": True,
            "has_ADEx_motif": True,
            "has_Rloop_Q": True,
            "notes": "C-terminal domain fused continuously to 648 aa VP3 core; 20/20 RVB have AD[DKE] + CQQ[HT]R.",
        },
        {
            "clade": "Rotavirus_G",
            "independent_capture": "Capture 4 (shared RVB/RVG ancestor)",
            "representative_acc": "NC_021589 (Chicken RVG VP3)",
            "locus_and_architecture": "Internal C-terminal domain of RNA capping enzyme VP3 (uncut fusion)",
            "full_protein_len_aa": 768,
            "up3_start_aa": 653,
            "upstream_aa_before_up3": 652,
            "upstream_context_seq": "...DLIECSGI | A653-D654-Y655 | P656-Q-Y-Y",
            "is_internal_polyprotein": True,
            "has_intact_long_Nterm": True,
            "has_ADEx_motif": True,
            "has_Rloop_Q": True,
            "notes": "C-terminal domain fused continuously to 652 aa VP3 core; 8/8 RVG have AD[HDRNY] + CQQ[SH]R (5/8 Cat-2 inactivated).",
        },
        {
            "clade": "Sobecovirus",
            "independent_capture": "Capture 6 (independent shrew CoV)",
            "representative_acc": "PX207553.1 / XZP31214.1 (ORF3a)",
            "locus_and_architecture": "Autonomous accessory ORF3a with 78-aa folded N-terminal extension",
            "full_protein_len_aa": 250,
            "up3_start_aa": 79,
            "upstream_aa_before_up3": 78,
            "upstream_context_seq": "...RYDVEALR | A79-E80-V81 | P82-T-H-F",
            "is_internal_polyprotein": False,
            "has_intact_long_Nterm": True,
            "has_ADEx_motif": True,
            "has_Rloop_Q": True,
            "notes": "CRITICAL TEST CASE: Retains 78-aa N-terminal extension (NO N-terminal collapse!) yet convergently evolved A-E-V + F-G-Q-K-R!",
        },
        {
            "clade": "Merbecovirus",
            "independent_capture": "Capture 5",
            "representative_acc": "NC_019843 (MERS-CoV ORF4b)",
            "locus_and_architecture": "Autonomous accessory ORF4b (NS4b) with 52-91 aa N-terminal NLS domain",
            "full_protein_len_aa": 246,
            "up3_start_aa": 50,
            "upstream_aa_before_up3": 49,
            "upstream_context_seq": "...RHEDLSV | I50-V51-Q52 | P53-T-H-Y",
            "is_internal_polyprotein": False,
            "has_intact_long_Nterm": True,
            "has_ADEx_motif": False,
            "has_Rloop_Q": False,
            "notes": "Retains functional nuclear localization signal (NLS) in 52-91 aa N-term; lacks BOTH A-(D/E)-x (0/27) and R-loop Q (0/27).",
        },
        {
            "clade": "Soracovirus",
            "independent_capture": "Unplaced degraded singleton (excluded from Fisher tests)",
            "representative_acc": "KY370053 (Wencheng Sm shrew CoV ORF4)",
            "locus_and_architecture": "Autonomous accessory ORF4 (short N-term, degraded Cat-2 HLKI)",
            "full_protein_len_aa": 249,
            "up3_start_aa": 3,
            "upstream_aa_before_up3": 2,
            "upstream_context_seq": "M1-K2 | I3-R4-T5 | V6-T7-H8-Y9",
            "is_internal_polyprotein": False,
            "has_intact_long_Nterm": False,
            "has_ADEx_motif": False,
            "has_Rloop_Q": False,
            "notes": "Degraded Cat-2 (HLKI) & PxxF (VTHY); USalign 3D register places C112-E113-S114-R115-D116 on VGESR and AF3 collapses into disorder across R-loop (pLDDT 23.5-44.0). Excluded from Fisher tests.",
        },
    ]
    return pd.DataFrame(rows)


def main():
    print("Loading ViralPDEs (173), Shrew homologs (2), Vertebrate AKAP7 (30), and 2H-PDE Outgroups (4)...")
    viral_rows = load_viral_173()
    shrew_rows = load_shrew_homologs()
    akap_rows, akap_raw = load_vertebrate_akap7_30()
    outgroup_3d_rows, outgroup_master_rows = run_outgroup_3d_audit()

    master_df = pd.DataFrame(viral_rows + shrew_rows + akap_rows + outgroup_master_rows)
    master_path = os.path.join(OUT_DIR, "motif_per_sequence_master.csv")
    master_df.to_csv(master_path, index=False)
    print(f"Wrote {master_path} ({len(master_df)} rows)")

    # Per-clade frequency tables
    freq_df = build_frequency_tables(master_df)
    freq_path = os.path.join(OUT_DIR, "motif_frequency_tables.csv")
    freq_df.to_csv(freq_path, index=False)
    print(f"Wrote {freq_path} ({len(freq_df)} rows)")

    # Co-evolution & exception scan
    exc_df, coev_stats = run_coevolution_and_exception_audit(master_df)
    exc_path = os.path.join(OUT_DIR, "coevolution_lineage_and_exception_audit.csv")
    exc_df.to_csv(exc_path, index=False)
    print(f"Wrote {exc_path} ({len(exc_df)} rows)")

    # Formal AKAP7 N-terminal collapse test
    df_nt, collapse_stats = test_akap7_nterm_collapse(akap_raw)
    nt_path = os.path.join(OUT_DIR, "akap7_nterm_collapse_test.csv")
    df_nt.to_csv(nt_path, index=False)
    print(f"Wrote {nt_path} ({len(df_nt)} rows)")

    # Exon boundaries
    exons = fetch_exon_boundaries()
    exon_path = os.path.join(OUT_DIR, "akap7_exon_boundaries.json")
    with open(exon_path, "w") as f:
        json.dump(exons, f, indent=2)
    print(f"Wrote {exon_path}")

    # Genomic context table
    gctx_df = build_viral_genomic_context_table()
    gctx_path = os.path.join(OUT_DIR, "viral_genomic_context_table.csv")
    gctx_df.to_csv(gctx_path, index=False)
    print(f"Wrote {gctx_path}")

    # Outgroup 3D alignment table
    og_df = pd.DataFrame(outgroup_3d_rows)
    og_path = os.path.join(OUT_DIR, "outgroup_3d_alignment_summary.csv")
    og_df.to_csv(og_path, index=False)
    print(f"Wrote {og_path}")

    # Build clade-level summary stats for JSON
    clade_counts = master_df.groupby(["group", "clade"]).size().to_dict()
    clade_counts_str = {f"{k[0]}::{k[1]}": int(v) for k, v in clade_counts.items()}

    # Key motif conservation rates per clade
    clade_motif_summary = {}
    for cl in ["Embeco", "AlphaCoV", "ToV", "RVA", "RVB", "RVG", "Sobecovirus", "Merbeco", "Soracovirus", "AKAP7_All30", "Outgroup_2HPDE"]:
        sub = master_df[master_df["group"] == "Vertebrate_AKAP7"] if cl == "AKAP7_All30" else master_df[master_df["clade"] == cl]
        n = len(sub)
        clade_motif_summary[cl] = {
            "n": int(n),
            "m3_A_n": int((sub["up_m3"] == "A").sum()),
            "m2_DE_n": int(sub["up_m2"].isin(["D", "E"]).sum()),
            "ADEx_n": int(((sub["up_m3"] == "A") & (sub["up_m2"].isin(["D", "E"]))).sum()),
            "PxxF_P1_n": int((sub["pxxf"].str[0] == "P").sum()),
            "PxxF_F4_n": int((sub["pxxf"].str[3] == "F").sum()),
            "PxxF_FYCA4_n": int(sub["pxxf"].str[3].isin(["F", "Y", "C", "A"]).sum()),
            "HP_G2_n": int((sub["hp_core6"].str[1] == "G").sum()),
            "HP_V3_n": int((sub["hp_core6"].str[2] == "V").sum()),
            "RxxG_G4_n": int((sub["rxxg"].str[3] == "G").sum()),
            "Rloop_G2_n": int((sub["rloop"].str[1] == "G").sum()),
            "Rloop_D2_n": int((sub["rloop"].str[1] == "D").sum()),
            "Rloop_Q2_n": int((sub["rloop"].str[1] == "Q").sum()),
            "Rloop_Q3_n": int((sub["rloop"].str[2] == "Q").sum()),
            "Rloop_E3_n": int((sub["rloop"].str[2] == "E").sum()),
            "Rloop_S4_n": int((sub["rloop"].str[3] == "S").sum()),
            "Rloop_R5_n": int((sub["rloop"].str[4] == "R").sum()),
            "Cat1_HxST_n": int(((sub["cat1_4"].str[0] == "H") & (sub["cat1_4"].str[2].isin(["S", "T"]))).sum()),
            "Cat2_HxST_n": int(((sub["cat2_4"].str[0] == "H") & (sub["cat2_4"].str[2].isin(["S", "T"]))).sum()),
            "top_up3": Counter(sub["up3_ungapped"]).most_common(5),
            "top_pxxf": Counter(sub["pxxf"]).most_common(5),
            "top_rxxg": Counter(sub["rxxg"]).most_common(5),
            "top_rloop": Counter(sub["rloop"]).most_common(5),
        }

    master_summary = {
        "dataset_counts": clade_counts_str,
        "total_sequences_audited": int(len(master_df)),
        "clade_motif_summary": clade_motif_summary,
        "coevolution_and_exception_audit": coev_stats,
        "akap7_nterm_collapse_test": collapse_stats,
        "exon_boundary_verdict": {
            "human_exon3_id": "ENSE00003694064",
            "human_exon3_aa_span": "51..97 (348aa delta)",
            "mouse_exon3_id": "ENSMUSE00000437480",
            "mouse_exon3_aa_span": "14..63 (314aa gamma)",
            "spans_boundary": False,
            "summary": "In both human AKAP7delta and mouse AKAP7gamma, a SINGLE contiguous exon (Exon 3) encodes the acidic linker, the entire NLS, DYQ, PNYF, and the first 9 residues of the PDE core. No exon boundary separates the NLS/DYQ/PNYF cassette.",
        },
        "outgroup_3d_alignment": outgroup_3d_rows,
    }
    sum_path = os.path.join(OUT_DIR, "motif_coevolution_summary.json")
    with open(sum_path, "w") as f:
        json.dump(master_summary, f, indent=2)
    print(f"Wrote {sum_path}")

    # Print crisp verification summary to stdout
    print("\n================ VERIFICATION SUMMARY ================")
    print("Clade motif conservation counts:")
    for cl, d in clade_motif_summary.items():
        print(f"  {cl:14s} (n={d['n']:2d}) | ADEx={d['ADEx_n']:2d} (A={d['m3_A_n']:2d},DE={d['m2_DE_n']:2d}) | P1={d['PxxF_P1_n']:2d} F4={d['PxxF_F4_n']:2d} | HP_G={d['HP_G2_n']:2d} V={d['HP_V3_n']:2d} | RxxG_G={d['RxxG_G4_n']:2d} | RL_G2={d['Rloop_G2_n']:2d} D2={d['Rloop_D2_n']:2d} Q2={d['Rloop_Q2_n']:2d} | RL_Q3={d['Rloop_Q3_n']:2d} E3={d['Rloop_E3_n']:2d} | RL_R5={d['Rloop_R5_n']:2d} | C1={d['Cat1_HxST_n']:2d} C2={d['Cat2_HxST_n']:2d}")

    print("\nLineage-level co-evolution tests:")
    print("  6 established lineages (PRIMARY, 4 vs 2):", coev_stats["established_lineages_6_primary"]["table_2x2"], "p =", coev_stats["established_lineages_6_primary"]["fisher_two_sided_p"])
    print("  5 established viral-only (4 vs 1):", coev_stats["established_viral_only_5"]["table_2x2"], "p =", coev_stats["established_viral_only_5"]["fisher_two_sided_p"])
    print("  7 lineages (CONDITIONAL if Sobecovirus independent, 5 vs 2):", coev_stats["conditional_lineages_7_if_Sobecovirus_independent"]["table_2x2"], "p =", coev_stats["conditional_lineages_7_if_Sobecovirus_independent"]["fisher_two_sided_p"])
    print("  Naive tip-level (204, PSEUDOREPLICATED):", coev_stats["naive_pseudoreplicated_tip_level_204"]["table_2x2"], "p =", coev_stats["naive_pseudoreplicated_tip_level_204"]["fisher_two_sided_p"])
    print("  KY055418 vs HM534674 mismatch audit:", coev_stats["within_non_merbeco_147_tips"]["ky055418_vs_hm534674_audit"])

    print("\nAKAP7 N-terminal collapse test (Proximal mouse AA 1-48 homolog, Mammals n=17, Birds n=10, All 30):")
    for subk in ["Mammals_17", "Birds_10", "All_30_Vertebrates"]:
        for reg in ["nterm_prox", "nterm_full"]:
            rdict = collapse_stats[subk][reg]
            print(f"  {subk} {reg} (total_aa={rdict['total_aa']}, AD_dipeptides={rdict['ad_dipeptide_total']}, zero_AD_species={rdict['species_with_zero_AD_dipeptide']}/{collapse_stats[subk]['n_species']}):")
            for aa in ["A", "D", "K", "Q", "AD_sum", "ADKQ"]:
                st = rdict["residues"][aa]
                print(f"    {aa:6s}: nterm={st['nterm_pct']:5.2f}% (med={st['nterm_median_pct']:5.2f}%) vs core={st['core_pct']:5.2f}% (Wilcoxon p={st['wilcoxon_p_vs_core']:.2e}) vs bg={st['swissprot_bg_pct']:5.2f}% (fold={st['fold_vs_bg']:.2f}x, binom p={st['binom_p_vs_bg']:.2e})")


if __name__ == "__main__":
    main()
