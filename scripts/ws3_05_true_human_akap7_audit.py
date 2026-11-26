#!/usr/bin/env python3
"""
Workstream 3 - Step 5: Complete RCSB PDB Survey of Mammalian AKAP7 Structures
& True Human AKAP7 (5JJ2 1.25A X-ray + AF-Q9P0M2 205-aa AFDB v6) Structural Benchmark.

Resolves the 2007 RCSB PDB header misannotation discovered across WS2/WS3:
- PDB 2VFK (1.50A, AMP), 2VFY (1.80A, apo), 2VFL (2.25A, CMP), 3J4Q/3J4R all list
  SOURCE: HOMO SAPIENS (taxid 9606) in the PDB header, but their actual sequence is
  100.0% Rat (Rattus norvegicus) AKAP18delta (UniProt Q6JP77; 83.4% / 34 diffs vs Human).
- PDB 5JJ2 (1.25A, Bjerregaard-Andersen et al. 2016) is the ONLY true experimental
  Human (Homo sapiens, Q9P0M2 / NP_057461.2) AKAP7 PDE crystal structure in RCSB PDB.
- AlphaFoldDB AF-Q9P0M2-F1-model_v6 provides the full-length 348-aa true Human AKAP7
  model, from which the exact homologous 205-aa PDE central domain (res 83-287) is extracted.

Outputs:
  - results/ws3_structures/pdb_refs/5JJ2_raw.pdb & 5JJ2_TrueHuman_AKAP7_MLI.pdb
  - results/ws3_structures/pdb_refs/AF_Q9P0M2_Human_AKAP7_FL.pdb & AF_Q9P0M2_Human_AKAP7_PDE205.pdb
  - results/ws3_structures/akap7_pdb_survey.json
  - results/ws3_structures/akap7_ortholog_struct_comparison.csv
  - results/ws3_structures/vs_true_HsAKAP7_all_regimes.csv
  - results/ws3_structures/true_human_akap7_hypothesis_tests.json
"""

import concurrent.futures
import json
import re
import subprocess
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.SeqUtils import seq1
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = REPO_ROOT / "results" / "ws3_structures"
PDB_REF_DIR = OUT_DIR / "pdb_refs"
WS2_REF_FASTA = REPO_ROOT / "results" / "ws2_asr_divergence" / "reference_akap7_sequences.fasta"

RE_LEN1 = re.compile(r"Length of Structure_1:\s+(\d+)\s+residues")
RE_LEN2 = re.compile(r"Length of Structure_2:\s+(\d+)\s+residues")
RE_STATS = re.compile(
    r"Aligned length=\s*(\d+),\s*RMSD=\s*([0-9.]+),\s*Seq_ID=n_identical/n_aligned=\s*([0-9.]+)"
)
RE_TM = re.compile(
    r"TM-score=\s*([0-9.]+)\s*\(normalized by length of Structure_([12]):\s*L=(\d+)"
)


def seq_identity_ungapped(s1: str, s2: str) -> tuple[int, int, float]:
    """Exact ungapped identity over overlapping substring (if one contains the other) or equal length."""
    if len(s1) == len(s2):
        matches = sum(a == b for a, b in zip(s1, s2))
        return matches, len(s1), round(100.0 * matches / len(s1), 2)
    # Find best ungapped window alignment (all mammalian AKAP7 PDE domains are colinear, zero indels)
    short, long_s = (s1, s2) if len(s1) <= len(s2) else (s2, s1)
    best_m = -1
    for i in range(len(long_s) - len(short) + 1):
        m = sum(a == b for a, b in zip(short, long_s[i : i + len(short)]))
        if m > best_m:
            best_m = m
    return best_m, len(short), round(100.0 * best_m / len(short), 2)


def run_usalign_pair(args):
    m1, p1, m2, p2 = args
    cmd = ["USalign", "-mol", "prot", str(p1), str(p2)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    out = res.stdout
    len1 = int(RE_LEN1.search(out).group(1))
    len2 = int(RE_LEN2.search(out).group(1))
    st = RE_STATS.search(out)
    tms = {int(i): float(v) for v, i, _ in RE_TM.findall(out)}
    return {
        "model": m1,
        "target": m2,
        "len_query": len1,
        "len_target": len2,
        "L_ali": int(st.group(1)),
        "RMSD": float(st.group(2)),
        "seq_id_struct": round(float(st.group(3)), 4),
        "TM_norm_query": round(tms[1], 5),
        "TM_norm_target": round(tms[2], 5),
        "TM_max": round(max(tms[1], tms[2]), 5),
        "TM_min": round(min(tms[1], tms[2]), 5),
    }


def survey_rcsb_akap7(ref_seqs: dict[str, str]):
    """Exhaustive RCSB sequence search (>=40% id) + UniProt check for ALL AKAP7 structures."""
    hs_205 = ref_seqs["Human_NP057461_Q9P0M2_205aa"]
    rat_205 = ref_seqs["2VFK_Rat_AKAP7_205aa"]
    mus_205 = ref_seqs["Mouse_NM018747_NP061217_205aa"]
    hs_fl = ref_seqs["Human_NP057461_Q9P0M2_FL"]
    rat_fl = ref_seqs["Rat_Q6JP77_FL"]
    mus_fl = ref_seqs["Mouse_NM018747_NP061217_FL"]

    q = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "evalue_cutoff": 1e-5,
                "identity_cutoff": 0.40,
                "sequence_type": "protein",
                "value": hs_205,
            },
        },
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 50}},
    }
    req = urllib.request.Request(
        "https://search.rcsb.org/rcsbsearch/v2/query",
        data=json.dumps(q).encode(),
        headers={"Content-Type": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=15) as r:
        hits = [x["identifier"] for x in json.loads(r.read()).get("result_set", [])]

    entries = []
    for eid in hits:
        pdb_id, ent_num = eid.split("_")
        with urllib.request.urlopen(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{ent_num}", timeout=10) as r2:
            d = json.loads(r2.read())
        with urllib.request.urlopen(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", timeout=10) as r3:
            e = json.loads(r3.read())

        seq = d.get("entity_poly", {}).get("pdbx_seq_one_letter_code_can", "")
        orgs = [s.get("ncbi_scientific_name") for s in d.get("rcsb_entity_source_organism", [])]
        taxids = [s.get("ncbi_taxonomy_id") for s in d.get("rcsb_entity_source_organism", [])]
        uniprots = d.get("rcsb_polymer_entity_container_identifiers", {}).get("uniprot_ids", [])

        m_hs, n_hs, id_hs = seq_identity_ungapped(seq, hs_fl)
        m_rat, n_rat, id_rat = seq_identity_ungapped(seq, rat_fl)
        m_mus, n_mus, id_mus = seq_identity_ungapped(seq, mus_fl)

        true_species = (
            "Homo sapiens (true human)"
            if id_hs == 100.0
            else ("Rattus norvegicus (RAT — header misannotated!)" if id_rat == 100.0 else "Other/divergent")
        )
        cite = e.get("rcsb_primary_citation", {})
        entries.append({
            "entity_id": eid,
            "pdb_id": pdb_id,
            "method": e.get("exptl", [{}])[0].get("method"),
            "resolution_A": e.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0],
            "deposition_year": e.get("rcsb_accession_info", {}).get("deposit_date", "")[:4],
            "title": e.get("struct", {}).get("title"),
            "citation": f"{', '.join(cite.get('rcsb_authors', [])[:2])} ({cite.get('year')}) {cite.get('rcsb_journal_abbrev')} {cite.get('journal_volume')}:{cite.get('page_first')}",
            "pdb_header_organism": orgs,
            "pdb_header_taxid": taxids,
            "rcsb_mapped_uniprot": uniprots,
            "entity_length_aa": len(seq),
            "pct_id_true_human_Q9P0M2": id_hs,
            "pct_id_rat_Q6JP77": id_rat,
            "pct_id_mouse_NM018747": id_mus,
            "true_species_verdict": true_species,
            "header_misannotated": (orgs == ["Homo sapiens"] and id_rat == 100.0 and id_hs < 90.0),
        })

    return {
        "query_sequence": "Human_NP057461_Q9P0M2_205aa (res 83-287)",
        "n_rcsb_hits_ge40pct_id": len(entries),
        "n_true_human_experimental_structures": sum(1 for x in entries if x["pct_id_true_human_Q9P0M2"] == 100.0),
        "n_misannotated_rat_entries": sum(1 for x in entries if x["header_misannotated"]),
        "entries": entries,
    }


def download_and_prepare_human_refs(ref_seqs: dict[str, str]):
    """Download 5JJ2 (1.25A true human crystal) and AF-Q9P0M2-F1-model_v6 (true human AFDB)."""
    hs_205 = ref_seqs["Human_NP057461_Q9P0M2_205aa"]
    hs_fl = ref_seqs["Human_NP057461_Q9P0M2_FL"]

    # 1. Download 5JJ2.pdb from RCSB
    raw_5jj2 = PDB_REF_DIR / "5JJ2_raw.pdb"
    urllib.request.urlretrieve("https://files.rcsb.org/download/5JJ2.pdb", raw_5jj2)

    # Inspect chains & ligands and write clean chain A PDB (altloc ' ' or 'A')
    parser = PDBParser(QUIET=True)
    st5 = parser.get_structure("5JJ2", str(raw_5jj2))
    model5 = next(st5.get_models())
    chains_5 = {}
    for ch in model5:
        std = [r for r in ch if r.id[0] == " " and "CA" in r]
        hets = [f"{r.get_resname().strip()}:{ch.id}{r.id[1]}" for r in ch if r.id[0] != " " and r.get_resname().strip() != "HOH"]
        if std:
            chains_5[ch.id] = {
                "n_ca": len(std),
                "res_min": std[0].id[1],
                "res_max": std[-1].id[1],
                "seq": "".join(seq1(r.get_resname()) for r in std),
                "ligands": hets,
            }
    best_ch = max(chains_5, key=lambda c: chains_5[c]["n_ca"])
    clean_5jj2 = PDB_REF_DIR / "5JJ2_TrueHuman_AKAP7_MLI.pdb"
    seen = set()
    clean_lines = []
    with open(raw_5jj2) as fh:
        for line in fh:
            if line.startswith("ATOM  "):
                ch = line[21]
                alt = line[16]
                an = line[12:16].strip()
                rseq = line[22:26]
                ic = line[26]
                if ch != best_ch or alt not in (" ", "A"):
                    continue
                k = (rseq, ic, an)
                if k in seen:
                    continue
                seen.add(k)
                clean_lines.append(line[:16] + " " + line[17:])
    clean_lines.append("TER\nEND\n")
    clean_5jj2.write_text("".join(clean_lines))

    seq_5jj2 = chains_5[best_ch]["seq"]
    m_hs, n_hs, id_hs = seq_identity_ungapped(seq_5jj2, hs_fl)
    assert id_hs == 100.0, f"5JJ2 sequence is not 100% human! Got {id_hs}%"

    # 2. Download AF-Q9P0M2-F1-model_v6.pdb from AlphaFoldDB
    af_fl_path = PDB_REF_DIR / "AF_Q9P0M2_Human_AKAP7_FL.pdb"
    urllib.request.urlretrieve("https://alphafold.ebi.ac.uk/files/AF-Q9P0M2-F1-model_v6.pdb", af_fl_path)

    st_af = parser.get_structure("AF_Q9P0M2", str(af_fl_path))
    ch_af = next(next(st_af.get_models()).get_chains())
    res_af = [r for r in ch_af if r.id[0] == " " and "CA" in r]
    seq_af_fl = "".join(seq1(r.get_resname()) for r in res_af)
    assert seq_af_fl == hs_fl, "AF-Q9P0M2 sequence mismatch with Human_NP057461_Q9P0M2_FL!"

    # Locate exact 205-aa PDE central domain (YQPNY...IGEKN) = res 83-287 (1-based)
    start_idx = seq_af_fl.index(hs_205)
    res_start = res_af[start_idx].id[1]
    res_end = res_af[start_idx + len(hs_205) - 1].id[1]
    assert (res_start, res_end) == (83, 287), f"Unexpected human PDE span: {res_start}-{res_end}"

    pde_res = res_af[start_idx : start_idx + len(hs_205)]
    plddts_fl = np.array([float(r["CA"].get_bfactor()) for r in res_af])
    plddts_205 = np.array([float(r["CA"].get_bfactor()) for r in pde_res])

    class RangeSel(Select):
        def accept_residue(self, r):
            return r.id[0] == " " and res_start <= r.id[1] <= res_end

    af_205_path = PDB_REF_DIR / "AF_Q9P0M2_Human_AKAP7_PDE205.pdb"
    io = PDBIO()
    io.set_structure(st_af)
    io.save(str(af_205_path), RangeSel())

    meta = {
        "5JJ2_TrueHuman_AKAP7_MLI": {
            "pdb_id": "5JJ2",
            "resolution_A": 1.25,
            "selected_chain": best_ch,
            "all_chains": {k: {kk: vv for kk, vv in v.items() if kk != "seq"} for k, v in chains_5.items()},
            "length_aa": len(seq_5jj2),
            "res_start": chains_5[best_ch]["res_min"],
            "res_end": chains_5[best_ch]["res_max"],
            "ligands": chains_5[best_ch]["ligands"],
            "pct_id_human_Q9P0M2": id_hs,
            "clean_pdb": str(clean_5jj2.relative_to(REPO_ROOT)),
            "sequence": seq_5jj2,
        },
        "AF_Q9P0M2_Human_AKAP7_PDE205": {
            "afdb_id": "AF-Q9P0M2-F1-model_v6",
            "uniprot": "Q9P0M2",
            "full_length_aa": len(seq_af_fl),
            "full_mean_plddt": round(float(np.mean(plddts_fl)), 2),
            "pde_length_aa": len(pde_res),
            "res_start": res_start,
            "res_end": res_end,
            "pde_mean_plddt": round(float(np.mean(plddts_205)), 2),
            "pde_median_plddt": round(float(np.median(plddts_205)), 2),
            "pde_min_plddt": round(float(np.min(plddts_205)), 2),
            "pde_pct_ge70": round(100.0 * float(np.mean(plddts_205 >= 70.0)), 2),
            "pde_pct_ge90": round(100.0 * float(np.mean(plddts_205 >= 90.0)), 2),
            "clean_pdb": str(af_205_path.relative_to(REPO_ROOT)),
            "sequence": hs_205,
        },
    }
    print(f"[5JJ2] chain={best_ch}, len={len(seq_5jj2)} aa ({chains_5[best_ch]['res_min']}-{chains_5[best_ch]['res_max']}), id_human={id_hs}%, ligs={chains_5[best_ch]['ligands']}")
    print(f"[AF-Q9P0M2] PDE 205 aa ({res_start}-{res_end}), mean pLDDT={meta['AF_Q9P0M2_Human_AKAP7_PDE205']['pde_mean_plddt']}, min={meta['AF_Q9P0M2_Human_AKAP7_PDE205']['pde_min_plddt']}, >=90={meta['AF_Q9P0M2_Human_AKAP7_PDE205']['pde_pct_ge90']}%")
    return clean_5jj2, af_205_path, meta


def active_site_geom_single(pdb_path: Path, label: str):
    """Extract catalytic H1-H2 CA/NE2 distances and motif residues directly from a single AKAP7 structure."""
    parser = PDBParser(QUIET=True)
    ch = next(next(parser.get_structure(label, str(pdb_path)).get_models()).get_chains())
    res = [r for r in ch if r.id[0] == " " and "CA" in r]
    seq = "".join(seq1(r.get_resname()) for r in res)
    i1 = seq.index("HITL")
    i2 = seq.index("HLTF")
    r1, r2 = res[i1], res[i2]
    return {
        "structure": label,
        "length_aa": len(res),
        "motif1": f"{seq[i1:i1+3]} (H{r1.id[1]})",
        "motif2": f"{seq[i2:i2+3]} (H{r2.id[1]})",
        "H1_H2_CA_dist_A": round(float(np.linalg.norm(r1["CA"].get_coord() - r2["CA"].get_coord())), 3),
        "H1_H2_NE2_dist_A": round(float(np.linalg.norm(r1["NE2"].get_coord() - r2["NE2"].get_coord())), 3),
        "H1_H2_ND1_dist_A": round(float(np.linalg.norm(r1["ND1"].get_coord() - r2["ND1"].get_coord())), 3),
    }


def main():
    ref_seqs = {r.id: str(r.seq) for r in SeqIO.parse(WS2_REF_FASTA, "fasta")}

    print("=== 1. Exhaustive RCSB PDB Survey of Mammalian AKAP7 ===")
    survey = survey_rcsb_akap7(ref_seqs)

    print("\n=== 2. Downloading True Human 5JJ2 (1.25A) & AF-Q9P0M2 (205-aa PDE) ===")
    p_5jj2, p_af_hs, human_meta = download_and_prepare_human_refs(ref_seqs)
    survey["downloaded_true_human_refs"] = human_meta
    with open(OUT_DIR / "akap7_pdb_survey.json", "w") as fh:
        json.dump(survey, fh, indent=2)

    # 3. Ortholog-to-Ortholog structural & active-site comparison
    p_2vfk = PDB_REF_DIR / "2VFK_HsAKAP7_AMP.pdb"
    p_2vfy = PDB_REF_DIR / "2VFY_HsAKAP7_apo.pdb"
    orth_refs = [
        ("2VFK_Rat_AKAP7_AMP", p_2vfk),
        ("2VFY_Rat_AKAP7_apo", p_2vfy),
        ("5JJ2_TrueHuman_AKAP7_MLI", p_5jj2),
        ("AF_Q9P0M2_Human_AKAP7_PDE205", p_af_hs),
    ]
    orth_pairs = []
    for i in range(len(orth_refs)):
        for j in range(i + 1, len(orth_refs)):
            orth_pairs.append((orth_refs[i][0], orth_refs[i][1], orth_refs[j][0], orth_refs[j][1]))
    orth_res = [run_usalign_pair(x) for x in orth_pairs]
    orth_df = pd.DataFrame(orth_res)
    orth_df.to_csv(OUT_DIR / "akap7_ortholog_struct_comparison.csv", index=False)

    geom_orth = [active_site_geom_single(p, lbl) for lbl, p in orth_refs]
    print("\n=== AKAP7 Ortholog Pairwise Structural Comparison ===")
    print(orth_df.to_string(index=False))
    print("\n=== AKAP7 Ortholog Active-Site Catalytic Geometry ===")
    print(pd.DataFrame(geom_orth).to_string(index=False))

    # 4. Run FULL 4-regime viral-vs-TrueHuman benchmark (against BOTH 5JJ2 and AF-Q9P0M2)
    inv = pd.read_csv(OUT_DIR / "model_inventory.csv")
    vs_2vfk = pd.read_csv(OUT_DIR / "vs_2VFK_all_regimes.csv")

    all_queries = inv["model"].tolist()
    core_queries = inv[inv["domain_type"].isin(["core", "compact", "crystal"])]["model"].tolist()
    meta_map = inv.set_index("model").to_dict(orient="index")

    regimes_spec = [
        ("A_full", all_queries, "pdb_path"),
        ("B_plddt70", all_queries, "masked_pdb_path"),
        ("C_core_compact", core_queries, "pdb_path"),
        ("C_core_plddt70", core_queries, "masked_pdb_path"),
    ]
    targets_spec = [
        ("5JJ2_TrueHuman_AKAP7_MLI", p_5jj2),
        ("AF_Q9P0M2_Human_AKAP7_PDE205", p_af_hs),
    ]

    jobs = []
    job_meta = []
    for reg_name, qlist, pcol in regimes_spec:
        for tname, tpath in targets_spec:
            for qm in qlist:
                qpath = REPO_ROOT / meta_map[qm][pcol]
                jobs.append((qm, qpath, tname, tpath))
                job_meta.append((reg_name, qm, tname))

    print(f"\n=== Running {len(jobs)} US-align benchmarks against True Human AKAP7 (5JJ2 & AF-Q9P0M2) ===")
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        raw_rows = list(ex.map(run_usalign_pair, jobs))

    out_rows = []
    for (reg_name, qm, tname), r in zip(job_meta, raw_rows):
        mm = meta_map[qm]
        out_rows.append({
            "regime": reg_name,
            "target_human_ref": tname,
            "model": qm,
            "clade": mm["clade"],
            "domain_type": mm["domain_type"],
            "source_type": mm["source_type"],
            "mean_plddt": mm["mean_plddt"],
            "len_query": r["len_query"],
            "len_target": r["len_target"],
            "L_ali": r["L_ali"],
            "RMSD": r["RMSD"],
            "seq_id_struct": r["seq_id_struct"],
            "TM_norm_query": r["TM_norm_query"],
            "TM_norm_target": r["TM_norm_target"],
            "TM_max": r["TM_max"],
            "TM_min": r["TM_min"],
        })
    hs_df = pd.DataFrame(out_rows)

    # Merge exact Rat 2VFK metrics to compute per-model deltas (TrueHuman - Rat2VFK)
    vfk_small = vs_2vfk[["regime", "model", "RMSD", "TM_norm_query", "TM_norm_target", "seq_id_struct"]].rename(columns={
        "RMSD": "Rat2VFK_RMSD",
        "TM_norm_query": "Rat2VFK_TM_norm_query",
        "TM_norm_target": "Rat2VFK_TM_norm_target",
        "seq_id_struct": "Rat2VFK_seq_id_struct",
    })
    hs_df = hs_df.merge(vfk_small, on=["regime", "model"], how="left")
    hs_df["delta_RMSD_vs_Rat2VFK"] = (hs_df["RMSD"] - hs_df["Rat2VFK_RMSD"]).round(3)
    hs_df["delta_TM_query_vs_Rat2VFK"] = (hs_df["TM_norm_query"] - hs_df["Rat2VFK_TM_norm_query"]).round(5)
    hs_df["delta_TM_target_vs_Rat2VFK"] = (hs_df["TM_norm_target"] - hs_df["Rat2VFK_TM_norm_target"]).round(5)
    hs_df.to_csv(OUT_DIR / "vs_true_HsAKAP7_all_regimes.csv", index=False)

    # 5. Measure 5JJ2 active-site malonate (MLI:A301) overlay vs 2VFK AMP phosphorus
    mat_5jj2 = OUT_DIR / "superposed_rvbg" / "5JJ2_to_2VFK_matrix.txt"
    subprocess.run(["USalign", "-mol", "prot", str(p_5jj2), str(p_2vfk), "-m", str(mat_5jj2)], capture_output=True, text=True, check=True)
    t5 = np.zeros(3)
    U5 = np.zeros((3, 3))
    with open(mat_5jj2) as fh:
        for line in fh:
            ps = line.strip().split()
            if len(ps) == 5 and ps[0] in ("0", "1", "2"):
                ri = int(ps[0])
                t5[ri] = float(ps[1])
                U5[ri] = [float(ps[2]), float(ps[3]), float(ps[4])]
    amp_P = None
    with open(PDB_REF_DIR / "2VFK_raw.pdb") as fh:
        for line in fh:
            if line.startswith("HETATM") and line[17:20].strip() == "AMP" and line[12:16].strip() == "P" and line[21] == "A":
                amp_P = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                break
    mli301_pts = []
    with open(PDB_REF_DIR / "5JJ2_raw.pdb") as fh:
        for line in fh:
            if line.startswith("HETATM") and line[17:20].strip() == "MLI" and line[21] == "A" and line[22:26].strip() == "301" and line[16] in (" ", "A"):
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                mli301_pts.append(t5 + U5 @ xyz)
    mli301_ampP_dist = round(min(float(np.linalg.norm(p - amp_P)) for p in mli301_pts), 3)

    # 6. Re-run ALL WS3 statistical tests on True Human 5JJ2 and AF-Q9P0M2
    hyp_out = {
        "5JJ2_MLI_A301_to_2VFK_AMP_P_dist_A": mli301_ampP_dist,
        "ortholog_active_site_geometry": geom_orth,
        "ortholog_pairwise": orth_res,
    }
    for tname in ("5JJ2_TrueHuman_AKAP7_MLI", "AF_Q9P0M2_Human_AKAP7_PDE205"):
        tdict = {}
        tdf = hs_df[hs_df["target_human_ref"] == tname]
        for reg_name, allowed_doms in [
            ("A_full", {"full-length", "compact"}),
            ("B_plddt70", {"full-length", "compact"}),
            ("C_core_compact", {"core", "compact"}),
            ("C_core_plddt70", {"core", "compact"}),
        ]:
            sub_all = tdf[(tdf["regime"] == reg_name) & (tdf["source_type"] == "AF2_v2.1.2") & (tdf["domain_type"].isin(allowed_doms))]
            sub_func = sub_all[sub_all["clade"] != "Shrew_AlphaCoV"]
            mer = sub_func[sub_func["clade"] == "Merbeco"]
            oth = sub_func[sub_func["clade"] != "Merbeco"]

            u_rmsd = stats.mannwhitneyu(mer["RMSD"], oth["RMSD"], alternative="greater")
            u_tmq = stats.mannwhitneyu(mer["TM_norm_query"], oth["TM_norm_query"], alternative="less")
            sr_tmq = stats.spearmanr(sub_func["seq_id_struct"], sub_func["TM_norm_query"])
            sr_rmsd = stats.spearmanr(sub_func["seq_id_struct"], sub_func["RMSD"])
            pr_rmsd_vs_2vfk = stats.pearsonr(sub_all["RMSD"], sub_all["Rat2VFK_RMSD"])
            pr_tmq_vs_2vfk = stats.pearsonr(sub_all["TM_norm_query"], sub_all["Rat2VFK_TM_norm_query"])

            clade_means = {}
            for cl, grp in sub_all.groupby("clade"):
                clade_means[cl] = {
                    "n": int(len(grp)),
                    "RMSD_mean": round(float(grp["RMSD"].mean()), 3),
                    "Rat2VFK_RMSD_mean": round(float(grp["Rat2VFK_RMSD"].mean()), 3),
                    "TM_norm_viral_mean": round(float(grp["TM_norm_query"].mean()), 4),
                    "TM_norm_AKAP7_mean": round(float(grp["TM_norm_target"].mean()), 4),
                    "seq_id_struct_mean": round(float(grp["seq_id_struct"].mean()), 4),
                }

            tdict[reg_name] = {
                "clade_means": clade_means,
                "Merbeco_mean_RMSD": round(float(mer["RMSD"].mean()), 3),
                "Other_func_mean_RMSD": round(float(oth["RMSD"].mean()), 3),
                "Merbeco_vs_other_func_RMSD_MWU_p": float(f"{u_rmsd.pvalue:.4e}"),
                "Merbeco_vs_other_func_TM_viral_MWU_p": float(f"{u_tmq.pvalue:.4e}"),
                "seqid_vs_TM_viral_spearman_rho": round(float(sr_tmq.statistic), 4),
                "seqid_vs_TM_viral_spearman_p": float(f"{sr_tmq.pvalue:.4e}"),
                "seqid_vs_RMSD_spearman_rho": round(float(sr_rmsd.statistic), 4),
                "corr_RMSD_with_Rat2VFK_r": round(float(pr_rmsd_vs_2vfk.statistic), 4),
                "corr_TM_viral_with_Rat2VFK_r": round(float(pr_tmq_vs_2vfk.statistic), 4),
                "mean_abs_delta_RMSD_vs_Rat2VFK": round(float(np.mean(np.abs(sub_all["delta_RMSD_vs_Rat2VFK"]))), 3),
                "mean_abs_delta_TM_viral_vs_Rat2VFK": round(float(np.mean(np.abs(sub_all["delta_TM_query_vs_Rat2VFK"]))), 4),
            }
        hyp_out[tname] = tdict

    with open(OUT_DIR / "true_human_akap7_hypothesis_tests.json", "w") as fh:
        json.dump(hyp_out, fh, indent=2)

    print("\n=== STABILITY SUMMARY: True Human AKAP7 (5JJ2 & AF-Q9P0M2) vs Rat 2VFK ===")
    for tname in ("5JJ2_TrueHuman_AKAP7_MLI", "AF_Q9P0M2_Human_AKAP7_PDE205"):
        print(f"\n--- Target: {tname} ---")
        for reg in ("A_full", "B_plddt70", "C_core_compact", "C_core_plddt70"):
            d = hyp_out[tname][reg]
            print(
                f"  {reg:14s}: Merbeco={d['Merbeco_mean_RMSD']:.3f}A vs Other={d['Other_func_mean_RMSD']:.3f}A "
                f"(MWU p={d['Merbeco_vs_other_func_RMSD_MWU_p']:.4g}) | r(RMSD,Rat2VFK)={d['corr_RMSD_with_Rat2VFK_r']:.4f} "
                f"| mean|dRMSD|={d['mean_abs_delta_RMSD_vs_Rat2VFK']:.3f}A | seqid~TM_viral rho={d['seqid_vs_TM_viral_spearman_rho']:.3f} (p={d['seqid_vs_TM_viral_spearman_p']:.3g})"
            )


if __name__ == "__main__":
    main()
