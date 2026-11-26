#!/usr/bin/env python3
"""
[WS2-F3] Balanced Pan-Vertebrate & Reservoir-Matched AKAP7 Expansion on Track III
=================================================================================
Expands Track III (blind zero-AKAP7 viral-only ASR + 3D 5JJ2 <5.0 A homologous map)
uniformly across ALL 5 viral clades (zero cherry-picking) using a phylogenetically
balanced 26-species vertebrate AKAP7 panel spanning:
  - Primate (Human 5JJ2)
  - Muridae rodents (Mouse, Rat 2VFK, Wood Mouse Apodemus)
  - Cricetidae rodents (Bank Vole Myodes, Prairie Vole Microtus, Deer Mouse Peromyscus)
  - Bats (Pipistrellus kuhlii, Rhinolophus ferrumequinum) & Shrew (Sorex araneus)
  - Equids & Ungulates (Horse, Cow, Pig, Sheep, Goat)
  - Broad Avian / Fowl across 6 orders (Mallard Duck, Goose, Swan, Chicken, Turkey,
    Rock Pigeon, Black-headed Gull, Ruff, Ostrich, Emu)
  - Non-avian Archosaur outgroup (American Alligator)
(Plus Frog Xenopus & Zebrafish Danio saved in the 30-species PDE205 FASTA for 181-3D.)

Reuses the EXACT verified 3D US-align <5.0 A mapping and 10,000-replicate paired
site-bootstrap logic from scripts/ws2_p3_02_track3_and_diffs.py.
"""

import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import substitution_matrices

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import ws2_p3_02_track3_and_diffs as t3base

P3_DIR = REPO_ROOT / "results" / "ws2_asr_divergence" / "phase3_track3"
EXP_DIR = P3_DIR / "expanded_vertebrate_akap7"
EXP_DIR.mkdir(parents=True, exist_ok=True)


def build_pan_vertebrate_akap7_pde205():
    """Combine existing 9 + newly harvested 21 RefSeq AKAP7s -> 30-species PDE205 FASTA."""
    # Load existing 9 full-length records & provenance (split pipe-separated IDs cleanly)
    orig_fl = {}
    orig_acc = {}
    for r in SeqIO.parse(P3_DIR / "vertebrate_akap7_fulllength.fasta", "fasta"):
        parts = r.id.split("|")
        orig_fl[parts[0]] = str(r.seq).upper()
        orig_acc[parts[0]] = parts[1] if len(parts) > 1 else ""
    orig_pde = {r.id.split("|")[0]: str(r.seq).upper() for r in SeqIO.parse(P3_DIR / "vertebrate_akap7_pde205.fasta", "fasta")}

    # Map existing keys cleanly to group/common labels
    orig_meta_map = {
        "Human_5JJ2_Q9P0M2": ("Human (5JJ2)", "Primate"),
        "Mouse_NM018747_NP061217": ("Mouse (Mus)", "Rodentia_Muridae"),
        "Rat_2VFK_Q6JP77": ("Rat (2VFK)", "Rodentia_Muridae"),
        "Bat_Pipistrellus_kuhlii": ("Vesper Bat (P. kuhlii)", "Chiroptera"),
        "Bat_Myotis_lucifugus": ("Little Brown Bat (M. lucifugus)", "Chiroptera"),
        "Bat_Eptesicus_fuscus": ("Big Brown Bat (E. fuscus)", "Chiroptera"),
        "Bat_Rhinolophus_ferrumequinum": ("Horseshoe Bat (R. ferr.)", "Chiroptera"),
        "Avian_Gallus_gallus": ("Chicken (Gallus)", "Aves_Galliformes"),
        "Avian_Anas_platyrhynchos": ("Mallard Duck (Anas)", "Aves_Anseriformes"),
    }

    # Load newly harvested 21 records
    new_list = json.loads((EXP_DIR / "harvested_new_akap7.json").read_text())

    all_fl = {}
    meta_rows = []

    # Add existing 9
    for k, seq in orig_fl.items():
        common, grp = orig_meta_map.get(k, (k, "Other"))
        acc = orig_acc.get(k, "")
        all_fl[k] = seq
        meta_rows.append({
            "akap7_key": k,
            "common_name": common,
            "taxon_group": grp,
            "accession": acc,
            "fl_len": len(seq),
            "include_track3": k not in ("Bat_Myotis_lucifugus", "Bat_Eptesicus_fuscus"),
        })

    # Add new 21
    for item in new_list:
        k = f"{item['key']}_{item['accession'].split('.')[0]}"
        all_fl[k] = item["seq"].upper()
        meta_rows.append({
            "akap7_key": k,
            "common_name": item["common"],
            "taxon_group": item["group"],
            "accession": item["accession"],
            "fl_len": item["len"],
            "include_track3": item["group"] not in ("Amphibia", "Actinopterygii"),
        })

    # Trim each full-length AKAP7 cleanly to its PDE central domain window (±12 aa margin)
    # before MAFFT-L-INS-i so divergent N-/C-terminal splice exons (Frog 537 aa, Turkey 493 aa)
    # cannot drag boundary residues out of register!
    fl_fa = EXP_DIR / "pan_vertebrate_akap7_30_fl.fasta"
    trim_fa = EXP_DIR / "pan_vertebrate_akap7_30_pde_window.fasta"
    with open(fl_fa, "w") as fh_fl, open(trim_fa, "w") as fh_tr:
        for k, s in all_fl.items():
            fh_fl.write(f">{k}\n{s}\n")
            m = re.search(r"[FY][QKNR]P[KNRTQ][YF][FY]", s) or re.search(r"P[KNRTQ][YF][FY]", s)
            if m:
                st = max(0, m.start() - 10)
                en = min(len(s), m.start() + 225)
                fh_tr.write(f">{k}\n{s[st:en]}\n")
            else:
                fh_tr.write(f">{k}\n{s}\n")

    msa_fa = EXP_DIR / "pan_vertebrate_akap7_30_pde_mafft.fasta"
    with open(msa_fa, "w") as out_fh:
        subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(trim_fa)], stdout=out_fh, check=True)

    aln = {r.id: str(r.seq).upper() for r in SeqIO.parse(msa_fa, "fasta")}
    # Anchor exact 205-aa PDE coordinate system onto Human_5JJ2_Q9P0M2 (res 83..287 = orig_pde['Human_5JJ2_Q9P0M2'])
    h_pde205 = orig_pde["Human_5JJ2_Q9P0M2"].replace("-", "")
    assert len(h_pde205) == 205, f"Expected 205-aa Human PDE, got {len(h_pde205)}"
    h_fl_ungapped = aln["Human_5JJ2_Q9P0M2"].replace("-", "")
    start_pos = h_fl_ungapped.find(h_pde205)
    assert start_pos >= 0, "Could not locate exact 205-aa Human PDE inside aligned Human FL!"

    # Find exact MSA columns corresponding to the 205 non-gap residues of Human_5JJ2_Q9P0M2
    h_cols = []
    ri = 0
    for ci, ch in enumerate(aln["Human_5JJ2_Q9P0M2"]):
        if ch != "-":
            if start_pos <= ri < start_pos + 205:
                h_cols.append(ci)
            ri += 1
    assert len(h_cols) == 205

    pde205_map = {}
    for row in meta_rows:
        k = row["akap7_key"]
        s205 = "".join(aln[k][ci] for ci in h_cols)
        pde205_map[k] = s205
        # Compute %ID to True Human 5JJ2 on 205-aa PDE
        pairs = [(a, b) for a, b in zip(h_pde205, s205) if b not in ("-", "X")]
        row["pde_ungapped_aa"] = len(pairs)
        row["id_vs_human5jj2_pct"] = round(100.0 * sum(a == b for a, b in pairs) / len(pairs), 2)
        # Check Motif 1 & Motif 2
        m1 = s205[10:14]  # check actual indices dynamically below
        row["pde205_seq"] = s205

    # Verify exact residue match against Phase 3 vertebrate_akap7_pde205.fasta for all 6 original Track III orthologs
    for k in ["Human_5JJ2_Q9P0M2", "Mouse_NM018747_NP061217", "Rat_2VFK_Q6JP77", "Bat_Pipistrellus_kuhlii", "Avian_Gallus_gallus", "Avian_Anas_platyrhynchos"]:
        if k in orig_pde:
            assert pde205_map[k].replace("-", "") == orig_pde[k].replace("-", ""), f"PDE205 mismatch on {k}!"

    pde_fa = EXP_DIR / "pan_vertebrate_akap7_30_pde205.fasta"
    with open(pde_fa, "w") as fh:
        for k, s in pde205_map.items():
            fh.write(f">{k}\n{s}\n")

    meta_df = pd.DataFrame([{kk: vv for kk, vv in r.items() if kk != "pde205_seq"} for r in meta_rows])
    meta_df.to_csv(EXP_DIR / "pan_vertebrate_akap7_30_catalog.csv", index=False)
    print(f"[WS2-F3] Built exact 205-aa PDE coordinate map for {len(pde205_map)} vertebrate AKAP7 orthologs (6/6 original verified identical!).")
    return meta_rows, pde205_map


def score_expanded_track3(meta_rows, pde205_map):
    """Score ALL 5 blind viral-only clades against ALL 26 Track-III vertebrate AKAP7 orthologs on locked 5JJ2 <5A map."""
    b62 = substitution_matrices.load("BLOSUM62")
    aa_to_idx = {aa: i for i, aa in enumerate(t3base.STD_AA)}
    b62_mat = np.zeros((20, 20), dtype=np.float64)
    for i, a in enumerate(t3base.STD_AA):
        for j, b in enumerate(t3base.STD_AA):
            b62_mat[i, j] = float(b62[a, b])

    anchor_pdb = REPO_ROOT / "results/ws3_structures/pdb_refs/5JJ2_TrueHuman_AKAP7_MLI.pdb"
    res_offset = 83  # Exact 5JJ2 resnum offset for 205-aa PDE (83..287 -> 0..204)

    # Load saved pure_viral_only IQ-TREE 3 runs directly (zero recomputation!)
    pure_runs = {}
    for clade in t3base.CLADE_SPECS:
        cdir = P3_DIR / "iqtree3_pure_viral_only" / clade
        recs = list(SeqIO.parse(cdir / "pure_viral_probed.fa", "fasta"))
        aln_seqs = {r.id: str(r.seq)[:-1].upper() for r in recs if r.id != "__ROOT_PROBE__"}
        aln_len = len(next(iter(aln_seqs.values())))
        node_lbl, st_df, left_tips, right_tips = t3base.extract_probed_node_state(cdir, "pure_viral_probed")
        st_df = st_df[st_df["Site"] <= aln_len].reset_index(drop=True)
        iq_txt = (cdir / "pure_viral_base.iqtree").read_text()
        model = re.search(r"Best-fit model according to BIC:\s*(\S+)", iq_txt).group(1)
        pure_runs[clade] = {
            "model": model,
            "n_viral": len(aln_seqs),
            "aln_len": aln_len,
            "aln_seqs": aln_seqs,
            "state_df": st_df,
            "left_tips": left_tips,
            "right_tips": right_tips,
        }

    meta_by_key = {r["akap7_key"]: r for r in meta_rows}
    t3_keys = [r["akap7_key"] for r in meta_rows if r["include_track3"]]

    rng = np.random.default_rng(t3base.BOOT_SEED)
    rows = []

    for clade, spec in t3base.CLADE_SPECS.items():
        us = t3base.run_usalign_3d_map(spec["struct_pdb"], anchor_pdb, f"exp_5JJ2_{clade}")
        valid_3d = [(p["mob_idx0"], p["ref_resnum"] - res_offset, p["ca_dist_A"]) for p in us["pairs_lt5"] if 0 <= p["ref_resnum"] - res_offset < 205]

        rd = pure_runs[clade]
        aln_seqs = rd["aln_seqs"]
        tip_ids = sorted(aln_seqs.keys())
        n_v = len(tip_ids)
        v_list = [aln_seqs[t] for t in tip_ids]
        cons = t3base.get_clade_msa_consensus(v_list)
        s2c = t3base.map_struct_seq_to_msa_cols(us["mob_seq"], cons, f"exp_5JJ2_{clade}_pure")

        st_df = rd["state_df"]
        prob_mat = st_df[[f"p_{aa}" for aa in t3base.STD_AA]].to_numpy(dtype=np.float64)
        map_states = st_df["State"].tolist()

        left_set, right_set = set(rd["left_tips"]), set(rd["right_tips"])
        w_bal_all = np.array([0.5 / len(left_set) if t in left_set else 0.5 / len(right_set) for t in tip_ids], dtype=np.float64)
        w_unw_all = np.full(n_v, 1.0 / n_v, dtype=np.float64)

        for ak_key in t3_keys:
            ak_seq205 = pde205_map[ak_key]
            mrec = meta_by_key[ak_key]
            scored_cols = []
            for mob_i0, ak_i0, ca_d in valid_3d:
                if mob_i0 not in s2c:
                    continue
                col0 = s2c[mob_i0]
                ak_aa = ak_seq205[ak_i0]
                if ak_aa in t3base.NON_AA or ak_aa not in aa_to_idx:
                    continue
                if sum(1 for s in v_list if s[col0] not in t3base.NON_AA) < 0.5 * n_v:
                    continue
                scored_cols.append((col0, ak_aa, ca_d))

            L = len(scored_cols)
            n1_map_id = np.zeros(L)
            n1_awp_id = np.zeros(L)
            n1_awp_b62 = np.zeros(L)
            ext_unw_id = np.zeros(L)
            ext_bal_id = np.zeros(L)
            ext_unw_b62 = np.zeros(L)
            ext_bal_b62 = np.zeros(L)

            for s_idx, (col0, ak_aa, _) in enumerate(scored_cols):
                ak_i = aa_to_idx[ak_aa]
                probs = prob_mat[col0]
                n1_map_id[s_idx] = 100.0 if map_states[col0] == ak_aa else 0.0
                n1_awp_id[s_idx] = 100.0 * float(probs[ak_i])
                n1_awp_b62[s_idx] = float(np.dot(probs, b62_mat[:, ak_i]))

                vm = np.array([aln_seqs[t][col0] not in t3base.NON_AA and aln_seqs[t][col0] in aa_to_idx for t in tip_ids], dtype=bool)
                tm = np.array([100.0 if aln_seqs[t][col0] == ak_aa else 0.0 for t in tip_ids], dtype=np.float64)
                tb = np.array([b62_mat[aa_to_idx[aln_seqs[t][col0]], ak_i] if vm[k] else 0.0 for k, t in enumerate(tip_ids)], dtype=np.float64)
                wu = w_unw_all[vm]; wu /= wu.sum()
                wb = w_bal_all[vm]; wb /= wb.sum()
                ext_unw_id[s_idx] = float(np.dot(wu, tm[vm]))
                ext_bal_id[s_idx] = float(np.dot(wb, tm[vm]))
                ext_unw_b62[s_idx] = float(np.dot(wu, tb[vm]))
                ext_bal_b62[s_idx] = float(np.dot(wb, tb[vm]))

            boot_idx = rng.integers(0, L, size=(t3base.N_BOOT, L))

            def bstat(dv):
                obs = float(np.mean(dv))
                bm = dv[boot_idx].mean(axis=1)
                lo, hi = np.percentile(bm, [2.5, 97.5])
                p2 = min(1.0, max(2.0 * min(float(np.mean(bm <= 0.0)), float(np.mean(bm >= 0.0))), 1.0 / t3base.N_BOOT))
                return round(obs, 3), round(float(lo), 3), round(float(hi), 3), round(p2, 5)

            d_ai_u, lo_ai_u, hi_ai_u, p_ai_u = bstat(n1_awp_id - ext_unw_id)
            d_ai_b, lo_ai_b, hi_ai_b, p_ai_b = bstat(n1_awp_id - ext_bal_id)
            d_ab_u, lo_ab_u, hi_ab_u, p_ab_u = bstat(n1_awp_b62 - ext_unw_b62)
            d_ab_b, lo_ab_b, hi_ab_b, p_ab_b = bstat(n1_awp_b62 - ext_bal_b62)
            d_mi_b, _, _, p_mi_b = bstat(n1_map_id - ext_bal_id)

            rows.append({
                "clade": clade,
                "sister_split": f"{len(left_set)}|{len(right_set)}",
                "akap7_key": ak_key,
                "common_name": mrec["common_name"],
                "taxon_group": mrec["taxon_group"],
                "accession": mrec["accession"],
                "n_3d_sites": L,
                "N1_AWP_id_pct": round(float(np.mean(n1_awp_id)), 2),
                "Extant_unw_id_pct": round(float(np.mean(ext_unw_id)), 2),
                "Extant_bal_id_pct": round(float(np.mean(ext_bal_id)), 2),
                "delta_AWP_id_unw": d_ai_u,
                "p_AWP_id_unw": p_ai_u,
                "delta_AWP_id_bal": d_ai_b,
                "ci95_lo_AWP_id_bal": lo_ai_b,
                "ci95_hi_AWP_id_bal": hi_ai_b,
                "p_AWP_id_bal": p_ai_b,
                "N1_AWP_B62": round(float(np.mean(n1_awp_b62)), 3),
                "delta_AWP_B62_unw": d_ab_u,
                "p_AWP_B62_unw": p_ab_u,
                "delta_AWP_B62_bal": d_ab_b,
                "ci95_lo_AWP_B62_bal": lo_ab_b,
                "ci95_hi_AWP_B62_bal": hi_ab_b,
                "p_AWP_B62_bal": p_ab_b,
                "delta_MAP_id_bal": d_mi_b,
                "p_MAP_id_bal": p_mi_b,
            })

    df = pd.DataFrame(rows)
    df.to_csv(EXP_DIR / "track3_pan_vertebrate_26species_scores.csv", index=False)

    # Print crisp top-5 & bottom-3 summary per viral clade!
    print("\n=== [WS2-F3] PAN-VERTEBRATE TRACK III RESULTS (26 Species, 5JJ2 <5A Map, Balanced Δb) ===")
    for clade in ["RVBG", "Embeco", "RVA", "ToV", "Merbeco"]:
        sub = df[df["clade"] == clade].sort_values("delta_AWP_B62_bal", ascending=False)
        print(f"\n--- {clade} (split {sub.iloc[0]['sister_split']}, L~{sub.iloc[0]['n_3d_sites']}) ---")
        print("  Top 6 by AWP E[BLOSUM62] Δb:")
        for _, r in sub.head(6).iterrows():
            print(f"    {r['common_name']:26s} ({r['taxon_group']:20s}): N1_AWP={r['N1_AWP_id_pct']:5.2f}% | Δb_AWP_ID={r['delta_AWP_id_bal']:+5.2f} (p={r['p_AWP_id_bal']:.3f}) | Δb_B62={r['delta_AWP_B62_bal']:+.3f} (p={r['p_AWP_B62_bal']:.4f}) [Δu_B62 p={r['p_AWP_B62_unw']:.4f}]")
        print("  Bottom 3:")
        for _, r in sub.tail(3).iterrows():
            print(f"    {r['common_name']:26s} ({r['taxon_group']:20s}): N1_AWP={r['N1_AWP_id_pct']:5.2f}% | Δb_AWP_ID={r['delta_AWP_id_bal']:+5.2f} | Δb_B62={r['delta_AWP_B62_bal']:+.3f} (p={r['p_AWP_B62_bal']:.4f})")
        # Also print top 5 by raw N1_AWP_id_pct!
        sub_raw = df[df["clade"] == clade].sort_values("N1_AWP_id_pct", ascending=False)
        print("  Highest raw N1_AWP_id_pct:", ", ".join(f"{r['common_name']}={r['N1_AWP_id_pct']:.2f}%" for _, r in sub_raw.head(5).iterrows()))


def main():
    meta_rows, pde205_map = build_pan_vertebrate_akap7_pde205()
    score_expanded_track3(meta_rows, pde205_map)


if __name__ == "__main__":
    main()
