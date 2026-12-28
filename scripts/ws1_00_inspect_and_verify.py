#!/usr/bin/env python3
"""
WS1 Step 0: Comprehensive data inspection, clade taxonomy verification,
internal-'X' check, deposited IQ-TREE 1.6.11 log parsing, and collision-free
89-taxon PDE-vs-RdRp matching (plus audit of naive 80-taxon prefix-collision splitting).
Saves canonical metadata to results/ws1_phylogenetics/metadata/.
"""

import json
import os
import re
import glob
from collections import Counter, defaultdict
import pandas as pd
from Bio import SeqIO
import dendropy

PHY_DIR = "original_data/phylogenetics"
OUT_DIR = "results/ws1_phylogenetics/metadata"
os.makedirs(OUT_DIR, exist_ok=True)


def extract_accession_prefix(seq_id: str) -> str:
    """
    Extract canonical GenBank/RefSeq accession prefix when present;
    otherwise preserve the full taxon identifier (avoiding split('_') collisions
    on named strains like BToV_Kagoshima vs BToV_Yak or PToV_*).
    """
    m = re.match(r"^([A-Z]{2}_\d{6,})(?:\.\d+)?(?:$|[^0-9A-Za-z])", seq_id)
    if m:
        return m.group(1)
    m = re.match(r"^([A-Z]{1,2}\d{5,6})(?:\.\d+)?(?:$|[^0-9A-Za-z])", seq_id)
    if m:
        return m.group(1)
    return seq_id


def naive_prefix_key(lbl: str) -> str:
    """Naive prefix-split key function demonstrating accession/strain prefix collisions."""
    m = re.match(r"^([A-Z]{1,2}_?\d{5,8})", lbl)
    return m.group(1) if m else lbl.split("_")[0]


def check_internal_x():
    print("=== 1. INTERNAL 'X' AND SPECIAL CHARACTER AUDIT ===")
    records_out = []
    file_stats = []
    for f in sorted(glob.glob(os.path.join(PHY_DIR, "*.fasta"))):
        fname = os.path.basename(f)
        recs = list(SeqIO.parse(f, "fasta"))
        total_chars = sum(len(r.seq) for r in recs)
        total_x = sum(str(r.seq).upper().count("X") for r in recs)
        total_gap = sum(str(r.seq).count("-") for r in recs)
        n_int_x_seqs = 0
        total_int_x = 0
        n_star_seqs = 0
        for r in recs:
            s = str(r.seq).upper()
            ungapped = s.replace("-", "")
            stripped = ungapped.strip("X")
            x_pos_stripped = [i for i, c in enumerate(stripped) if c == "X"]
            star_pos = [i for i, c in enumerate(ungapped) if c == "*"]
            if x_pos_stripped:
                n_int_x_seqs += 1
                total_int_x += len(x_pos_stripped)
            if star_pos:
                n_star_seqs += 1
            if x_pos_stripped or star_pos:
                info = {
                    "file": fname,
                    "seq_id": r.id,
                    "aligned_len": len(s),
                    "ungapped_len": len(ungapped),
                    "stripped_len": len(stripped),
                    "total_X": s.count("X"),
                    "terminal_X": s.count("X") - len(x_pos_stripped),
                    "internal_X_count": len(x_pos_stripped),
                    "internal_X_positions_in_stripped": x_pos_stripped,
                    "star_count": len(star_pos),
                    "star_positions_in_ungapped": star_pos,
                    "context": (
                        stripped[max(0, x_pos_stripped[0] - 10):x_pos_stripped[0] + 15]
                        if x_pos_stripped
                        else ungapped[max(0, star_pos[0] - 10):star_pos[0] + 15]
                    ),
                }
                records_out.append(info)
        file_stats.append({
            "file": fname,
            "n_taxa": len(recs),
            "n_cols": len(recs[0].seq),
            "total_X": total_x,
            "pct_X": round(100.0 * total_x / total_chars, 2),
            "pct_gap": round(100.0 * total_gap / total_chars, 2),
            "seqs_with_internal_X": n_int_x_seqs,
            "total_internal_X": total_int_x,
            "seqs_with_stop_star": n_star_seqs,
        })
    pd.DataFrame(file_stats).to_csv(os.path.join(OUT_DIR, "alignment_char_audit.csv"), index=False)
    with open(os.path.join(OUT_DIR, "internal_x_audit.json"), "w") as fh:
        json.dump(records_out, fh, indent=2)
    print(pd.DataFrame(file_stats).to_string(index=False))
    return records_out


def verify_clade_memberships():
    print("\n=== 2. CLADE MEMBERSHIP VERIFICATION ===")
    vpde_recs = list(SeqIO.parse(os.path.join(PHY_DIR, "ViralPDEs.fasta"), "fasta"))
    shrew_recs = list(SeqIO.parse(os.path.join(PHY_DIR, "ViralPDEs_Shrew.fasta"), "fasta"))
    vpde_ids = {r.id for r in vpde_recs}
    shrew_ids = {r.id for r in shrew_recs}

    clade_files = {
        "Embeco": "Embeco_AKAP.fasta",
        "Merbeco": "Merbeco_AKAP.fasta",
        "RVA_file": "RVA_AKAP.fasta",
        "RVBG": "RVBG_AKAP.fasta",
        "ToV": "ToV_AKAP.fasta",
    }
    clade_sets = {}
    for cname, fname in clade_files.items():
        recs = list(SeqIO.parse(os.path.join(PHY_DIR, fname), "fasta"))
        ids = {r.id for r in recs if "NM_018747" not in r.id and "Akap7" not in r.id}
        clade_sets[cname] = ids

    all_assigned = set().union(*clade_sets.values())
    unassigned = sorted(vpde_ids - all_assigned)
    alpha_ids = {u for u in unassigned if "MH285839" not in u}
    extra_rva = {u for u in unassigned if "MH285839" in u}

    clades = {
        "Merbeco": sorted(clade_sets["Merbeco"]),
        "RVA": sorted(clade_sets["RVA_file"] | extra_rva),
        "RVBG": sorted(clade_sets["RVBG"]),
        "ToV": sorted(clade_sets["ToV"]),
        "AlphaCoV": sorted(alpha_ids),
        "Embeco": sorted(clade_sets["Embeco"]),
    }

    bipartitions = {
        "Merbeco": clades["Merbeco"],
        "RVA+MH285839": clades["RVA"],
        "RVBG": clades["RVBG"],
        "ToV": clades["ToV"],
        "AlphaCoV": clades["AlphaCoV"],
        "Embeco": clades["Embeco"],
        "Embeco+AlphaCoV": sorted(clades["Embeco"] + clades["AlphaCoV"]),
    }
    expected_counts = {
        "Merbeco": 27,
        "RVA+MH285839": 35,
        "RVBG": 28,
        "ToV": 18,
        "AlphaCoV": 10,
        "Embeco": 55,
        "Embeco+AlphaCoV": 65,
    }
    for k, exp_n in expected_counts.items():
        assert len(bipartitions[k]) == exp_n, f"{k}: {len(bipartitions[k])} != {exp_n}"

    shrew_taxon = sorted(shrew_ids - vpde_ids)[0]
    meta = {
        "total_vpde_taxa": len(vpde_ids),
        "total_shrew_taxa": len(shrew_ids),
        "shrew_taxon": shrew_taxon,
        "clades": clades,
        "bipartitions_7": bipartitions,
        "taxon_to_clade": {tid: c for c, tids in clades.items() for tid in tids},
    }
    with open(os.path.join(OUT_DIR, "clade_definitions.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    print(f"Saved clade_definitions.json: 173 ViralPDEs taxa, shrew={shrew_taxon}")
    return meta


def verify_89_taxon_matching(clade_meta):
    print("\n=== 3. VERIFYING COLLISION-FREE 89-TAXON MATCHING & NAIVE PREFIX-COLLISION AUDIT ===")
    vpde_recs = list(SeqIO.parse(os.path.join(PHY_DIR, "ViralPDEs.fasta"), "fasta"))
    rdrp_recs = list(SeqIO.parse(os.path.join(PHY_DIR, "NidoRdRp.fasta"), "fasta"))

    vpde_by_acc = defaultdict(list)
    for r in vpde_recs:
        vpde_by_acc[extract_accession_prefix(r.id)].append(r.id)
    rdrp_by_acc = defaultdict(list)
    for r in rdrp_recs:
        rdrp_by_acc[extract_accession_prefix(r.id)].append(r.id)

    assert all(len(v) == 1 for v in vpde_by_acc.values()), "Unexpected duplicate in ViralPDEs!"
    assert all(len(v) == 1 for v in rdrp_by_acc.values()), "Unexpected duplicate in NidoRdRp!"

    shared_accs = sorted(set(vpde_by_acc.keys()) & set(rdrp_by_acc.keys()))
    rows = []
    for acc in shared_accs:
        vid = vpde_by_acc[acc][0]
        rid = rdrp_by_acc[acc][0]
        rows.append({
            "canonical_key": acc,
            "pde_id": vid,
            "rdrp_id": rid,
            "clade": clade_meta["taxon_to_clade"][vid],
            "exact_name_match": vid == rid,
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_DIR, "matched_89_nido_taxa.csv"), index=False)

    # Remove old filename if present
    old_csv = os.path.join(OUT_DIR, "matched_80_nido_taxa.csv")
    if os.path.exists(old_csv):
        os.remove(old_csv)

    # Audit naive dict-comprehension prefix-collision behavior
    naive_pde_all = defaultdict(list)
    naive_pde_winner = {}
    for r in vpde_recs:
        k = naive_prefix_key(r.id)
        naive_pde_all[k].append(r.id)
        naive_pde_winner[k] = r.id

    rdrp_tree = dendropy.Tree.get(path=os.path.join(PHY_DIR, "NidoRdRp.treefile"), schema="newick", preserve_underscores=True)
    naive_rdrp_all = defaultdict(list)
    naive_rdrp_winner = {}
    for lf in rdrp_tree.leaf_node_iter():
        lbl = lf.taxon.label
        k = naive_prefix_key(lbl)
        naive_rdrp_all[k].append(lbl)
        naive_rdrp_winner[k] = lbl

    naive_shared = sorted(set(naive_pde_winner) & set(naive_rdrp_winner))
    collisions = {}
    for k in naive_shared:
        if len(naive_pde_all[k]) > 1 or len(naive_rdrp_all[k]) > 1:
            collisions[k] = {
                "pde_all": naive_pde_all[k],
                "pde_kept_by_dict": naive_pde_winner[k],
                "rdrp_all": naive_rdrp_all[k],
                "rdrp_kept_by_dict": naive_rdrp_winner[k],
                "chimeric_mismatch": naive_pde_winner[k] != naive_rdrp_winner[k],
            }

    audit = {
        "true_collision_free_matches": len(df),
        "true_by_clade": dict(Counter(df["clade"])),
        "naive_matches_after_collision": len(naive_shared),
        "taxa_silently_dropped_by_naive_split": len(df) - len(naive_shared),
        "naive_shared_key_collisions": collisions,
    }
    with open(os.path.join(OUT_DIR, "naive_prefix_collision_audit.json"), "w") as fh:
        json.dump(audit, fh, indent=2)
    print(f"True collision-free matches: {len(df)} {audit['true_by_clade']}")
    print(f"Naive prefix-split matches after silent collisions: {len(naive_shared)} (dropped {audit['taxa_silently_dropped_by_naive_split']} ToV taxa)")
    for k, v in collisions.items():
        print(f"  Collision {k!r}: PDE kept={v['pde_kept_by_dict']}, RdRp kept={v['rdrp_kept_by_dict']}, chimeric={v['chimeric_mismatch']}")
    return df


def parse_deposited_logs():
    print("\n=== 4. PARSING ALL 9 DEPOSITED IQ-TREE 1.6.11 LOGS ===")
    mapping = [
        ("ViralPDEs", "ViralPDEs.fasta", "iqt_ViralPDEs.log", "ViralPDEs.treefile"),
        ("ViralPDEs_Shrew", "ViralPDEs_Shrew.fasta", "iqt_ViralPDEs_Shrew.log", "ViralPDEs_Shrew.treefile"),
        ("NidoRdRp", "NidoRdRp.fasta", "iqt_NidoRdRp.log", "NidoRdRp.treefile"),
        ("AllVP3_2", "AllVP3_2.fasta", "iqt_VP3.log", "VP3.treefile"),
        ("Embeco_AKAP", "Embeco_AKAP.fasta", "iqt_EmbecoPDE.log", "Embeco_AKAP.treefile"),
        ("Merbeco_AKAP", "Merbeco_AKAP.fasta", "iqt_Merbeco.log", "Merbeco_AKAP.treefile"),
        ("RVA_AKAP", "RVA_AKAP.fasta", "iqt_RVA.log", "RVA_AKAP.treefile"),
        ("RVBG_AKAP", "RVBG_AKAP.fasta", "iqt_RVBG.log", "RVBG_AKAP.treefile"),
        ("ToV_AKAP", "ToV_AKAP.fasta", "iqt_ToV.log", "ToV_AKAP.treefile"),
    ]
    rows = []
    for ds, fa, logf, tf in mapping:
        txt = open(os.path.join(PHY_DIR, logf)).read()
        ver = re.search(r"IQ-TREE multicore version (\S+)", txt)
        cmd = re.search(r"Command:\s*(.+)", txt)
        best_bic = re.search(r"Best-fit model(?:\s+according to BIC)?:\s*(\S+)", txt)
        # Extract from the ORIGINAL ALIGNMENT section (after bootstrap replicates)
        orig_section = txt.split("===> ANALYZE ORIGINAL ALIGNMENT")[-1] if "===> ANALYZE ORIGINAL ALIGNMENT" in txt else txt
        opt_ll_matches = re.findall(r"BEST SCORE FOUND\s*:\s*(-?\d+\.\d+)", orig_section)
        tlen_matches = re.findall(r"Total tree length:\s*(\d+\.\d+)", orig_section)
        opt_ll = float(opt_ll_matches[-1]) if opt_ll_matches else None
        tlen = float(tlen_matches[-1]) if tlen_matches else None
        n_taxa_cols = re.search(r"Alignment has (\d+) sequences with (\d+) columns, (\d+) distinct patterns", txt)
        pars_inf = re.search(r"(\d+) parsimony-informative", txt)
        m_flag = re.search(r"-m\s+(\S+)", cmd.group(1)) if cmd else None
        model_used = best_bic.group(1) if best_bic else (m_flag.group(1) if m_flag else "UNKNOWN")
        has_rate_het = bool(re.search(r"\+(G|R|I)", model_used))
        rows.append({
            "dataset": ds,
            "fasta": fa,
            "deposited_log": logf,
            "deposited_tree": tf,
            "iqtree_version": ver.group(1) if ver else None,
            "command": cmd.group(1).strip() if cmd else None,
            "modelfinder_used": best_bic is not None,
            "model_used": model_used,
            "has_rate_het": has_rate_het,
            "n_taxa": int(n_taxa_cols.group(1)) if n_taxa_cols else None,
            "n_cols": int(n_taxa_cols.group(2)) if n_taxa_cols else None,
            "n_patterns": int(n_taxa_cols.group(3)) if n_taxa_cols else None,
            "parsimony_informative": int(pars_inf.group(1)) if pars_inf else None,
            "deposited_logL": opt_ll,
            "deposited_tree_length": tlen,
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_DIR, "deposited_iqtree_logs_summary.csv"), index=False)
    print(df[["dataset", "iqtree_version", "modelfinder_used", "model_used", "has_rate_het", "deposited_logL", "deposited_tree_length"]].to_string(index=False))
    return df


if __name__ == "__main__":
    check_internal_x()
    meta = verify_clade_memberships()
    verify_89_taxon_matching(meta)
    parse_deposited_logs()
