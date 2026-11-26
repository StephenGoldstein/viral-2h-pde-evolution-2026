#!/usr/bin/env python3
"""
WS1 Step 4b: Reproducible Per-Clade Hard-Conflict Split Audit & Bidirectional
PDE <-> RdRp AU Congruence Decomposition (89 Shared Nidoviruses).

Persists every intermediate clade alignment, candidate tree file, IQ-TREE 3
.iqtree/.log report, and machine-readable CSV/JSON summary under:
  results/ws1_phylogenetics/04_pde_rdrp_congruence/per_clade_audit/

Audits:
  1. Identical-sequence (IQ-TREE uniqueseq) duplicate groups in PDE and RdRp
     (exposing zero-branch-length deterministic bootstrap artifacts such as
     EF446615 = LC061273 = LC061274 in RdRp).
  2. Root-invariant empirical UFBoot2 split frequencies directly from the 1,000
     pruned PDE and RdRp UFBoot2 replicates, plus strict non-zero-branch
     hard-conflict counts (SH-aLRT >= 80%, UFBoot2 >= 85%, bl > 1e-4; and
     SH-aLRT >= 90%, UFBoot2 >= 95%, bl > 1e-4) in BOTH genes simultaneously.
  3. Bidirectional per-clade IQ-TREE 3 AU/KH/SH tests (-n 0 -zb 10000 -zw -au
     --seed 2024) on each clade's own PDE alignment (JTT+F+G4) and RdRp
     alignment (Q.INSECT+R4) comparing PDE173_pruned vs RdRp_MFP_pruned vs
     RdRp_ICTV_pruned (plus clade-only ML on PDE).
  4. Raw gap/X-excluded pairwise amino-acid differences for key recombinant
     pairs in Embecovirus, Rodent Alphacoronavirus, and Torovirus.
"""

import hashlib
import json
import os
import re
import subprocess
from collections import defaultdict

import dendropy
import pandas as pd
from Bio import SeqIO

BASE_DIR = "results/ws1_phylogenetics/04_pde_rdrp_congruence"
AUDIT_DIR = os.path.join(BASE_DIR, "per_clade_audit")
META_CSV = "results/ws1_phylogenetics/metadata/matched_89_nido_taxa.csv"
PDE_89_FA = os.path.join(BASE_DIR, "pde_89_shared.fasta")
RDRP_FULL_FA = "original_data/phylogenetics/NidoRdRp.fasta"
PDE_FULL_FA = "original_data/phylogenetics/ViralPDEs.fasta"

PDE_TREE = os.path.join(BASE_DIR, "pde_89_from_full173_mfp.nwk")
RDRP_MFP_TREE = os.path.join(BASE_DIR, "rdrp_89_new_iqtree3_mfp.nwk")
RDRP_ICTV_TREE = os.path.join(BASE_DIR, "rdrp_89_new_iqtree3_ictv_rooted.nwk")
PDE_BOOTS = os.path.join(BASE_DIR, "pde_89_from_full173_ufboot.trees")
RDRP_BOOTS = os.path.join(BASE_DIR, "rdrp_89_new_ufboot.trees")

SEED = "2024"
THREADS = "4"


def md5_file(path: str) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def get_iqtree_version() -> str:
    out = subprocess.check_output(["iqtree3", "--version"], text=True, stderr=subprocess.STDOUT)
    for line in out.splitlines():
        if "IQ-TREE" in line:
            return line.strip()
    return out.strip().splitlines()[0]


def canonical_split(leaf_set: frozenset, all_taxa: set) -> frozenset:
    comp = all_taxa - leaf_set
    if len(leaf_set) < len(comp):
        return frozenset(leaf_set)
    if len(comp) < len(leaf_set):
        return frozenset(comp)
    return frozenset(leaf_set) if min(leaf_set) < min(comp) else frozenset(comp)


def get_splits(tree: dendropy.Tree, all_taxa: set) -> dict:
    """Root-safe extraction of non-trivial unrooted splits -> (label, branch_length)."""
    splits = {}
    for nd in tree.postorder_node_iter():
        if nd is tree.seed_node or nd.is_leaf():
            continue
        ls = frozenset(lf.taxon.label for lf in nd.leaf_nodes())
        if len(ls) <= 1 or len(ls) >= len(all_taxa) - 1:
            continue
        sp = canonical_split(ls, all_taxa)
        bl = nd.edge.length or 0.0
        if sp in splits:
            old_lbl, old_bl = splits[sp]
            splits[sp] = (nd.label if nd.label is not None else old_lbl, old_bl + bl)
        else:
            splits[sp] = (nd.label, bl)
    return splits


def get_empirical_boot_freqs(treelist: dendropy.TreeList, all_taxa: set) -> dict:
    counts = defaultdict(int)
    n = len(treelist)
    for tr in treelist:
        seen = set()
        for nd in tr.postorder_node_iter():
            if nd is tr.seed_node or nd.is_leaf():
                continue
            ls = frozenset(lf.taxon.label for lf in nd.leaf_nodes())
            if len(ls) <= 1 or len(ls) >= len(all_taxa) - 1:
                continue
            seen.add(canonical_split(ls, all_taxa))
        for sp in seen:
            counts[sp] += 1
    return {sp: 100.0 * c / n for sp, c in counts.items()}


def parse_sh_ufb(lbl) -> tuple:
    if not lbl:
        return (0.0, 0.0)
    m = re.match(r"([0-9.]+)/([0-9.]+)", str(lbl))
    if m:
        return (float(m.group(1)), float(m.group(2)))
    return (0.0, 0.0)


def splits_conflict(s1: frozenset, s2: frozenset, all_taxa: set) -> bool:
    a1, b1 = s1, all_taxa - s1
    a2, b2 = s2, all_taxa - s2
    return bool((a1 & a2) and (a1 & b2) and (b1 & a2) and (b1 & b2))


def classify_split(sp: frozenset, clades: dict, all_taxa: set) -> str:
    comp = all_taxa - sp
    for cname, cset in clades.items():
        if sp < cset or comp < cset:
            return cname
    return "Inter-clade"


def pw_aa_diffs(seq1: str, seq2: str) -> tuple:
    n_diff = n_comp = 0
    for a, b in zip(seq1, seq2):
        if a in "-X?" or b in "-X?":
            continue
        n_comp += 1
        if a != b:
            n_diff += 1
    return n_diff, n_comp


def parse_au_rows(iqtree_path: str, names: list) -> dict:
    txt = open(iqtree_path).read()
    rows = {}
    for line in txt.splitlines():
        m = re.match(
            r"^\s*(\d+)\s+(-[0-9.]+)\s+([0-9.eE+-]+)\s+"
            r"([0-9.eE+-]+)\s+[+-]\s+"
            r"([0-9.eE+-]+)\s+[+-]\s+"
            r"([0-9.eE+-]+)\s+[+-]\s+"
            r"([0-9.eE+-]+)\s+[+-]\s+"
            r"([0-9.eE+-]+)\s+[+-]\s+"
            r"([0-9.eE+-]+)\s+[+-]\s+"
            r"([0-9.eE+-]+)\s+([+-])\s*$",
            line,
        )
        if m:
            idx = int(m.group(1))
            if 1 <= idx <= len(names):
                rows[names[idx - 1]] = {
                    "logL": float(m.group(2)),
                    "deltaL": float(m.group(3)),
                    "bp_RELL": float(m.group(4)),
                    "p_KH": float(m.group(5)),
                    "p_SH": float(m.group(6)),
                    "p_WKH": float(m.group(7)),
                    "p_WSH": float(m.group(8)),
                    "c_ELW": float(m.group(9)),
                    "p_AU": float(m.group(10)),
                    "rejected_AU_0.05": float(m.group(10)) < 0.05,
                }
    assert len(rows) == len(names), f"Expected {len(names)} AU rows in {iqtree_path}, got {len(rows)}"
    return rows


def main():
    os.makedirs(AUDIT_DIR, exist_ok=True)
    iq_ver = get_iqtree_version()
    print(f"[INFO] {iq_ver}", flush=True)

    meta = pd.read_csv(META_CSV)
    assert len(meta) == 89
    clades = {c: set(grp["canonical_key"]) for c, grp in meta.groupby("clade")}

    pde_89_seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(PDE_89_FA, "fasta")}
    pde_full = {r.id: str(r.seq).upper() for r in SeqIO.parse(PDE_FULL_FA, "fasta")}
    rdrp_full = {r.id.replace("/", "_"): str(r.seq).upper() for r in SeqIO.parse(RDRP_FULL_FA, "fasta")}
    rdrp_89_seqs = {row["canonical_key"]: rdrp_full[row["rdrp_id"].replace("/", "_")] for _, row in meta.iterrows()}

    # 1. Identical sequence (uniqueseq) audit
    dup_groups = {}
    for gene, seqdict in [("PDE", pde_89_seqs), ("RdRp", rdrp_89_seqs)]:
        grp = defaultdict(list)
        for k in sorted(seqdict):
            grp[seqdict[k].replace("X", "-")].append(k)
        dup_groups[gene] = [sorted(v) for v in grp.values() if len(v) > 1]
    print(f"[INFO] Identical sequence groups: PDE={len(dup_groups['PDE'])}, RdRp={len(dup_groups['RdRp'])}", flush=True)

    # 2. Load trees & empirical UFBoot2 replicates
    tns = dendropy.TaxonNamespace()
    t_pde = dendropy.Tree.get(path=PDE_TREE, schema="newick", taxon_namespace=tns, preserve_underscores=True)
    t_rdrp = dendropy.Tree.get(path=RDRP_MFP_TREE, schema="newick", taxon_namespace=tns, preserve_underscores=True)
    t_rdrp_ictv = dendropy.Tree.get(path=RDRP_ICTV_TREE, schema="newick", taxon_namespace=tns, preserve_underscores=True)
    pde_boots = dendropy.TreeList.get(path=PDE_BOOTS, schema="newick", taxon_namespace=tns, preserve_underscores=True)
    rdrp_boots = dendropy.TreeList.get(path=RDRP_BOOTS, schema="newick", taxon_namespace=tns, preserve_underscores=True)
    all_taxa = {t.label for t in tns}

    ps = get_splits(t_pde, all_taxa)
    rs = get_splits(t_rdrp, all_taxa)
    pbf = get_empirical_boot_freqs(pde_boots, all_taxa)
    rbf = get_empirical_boot_freqs(rdrp_boots, all_taxa)

    # 3. Hard-conflict counts across thresholds (raw empirical, non-zero-branch empirical, strict SH+UFB)
    count_rows = []
    for thr in [70, 80, 85, 90, 95]:
        for mode in ["emp_UFB_all", "emp_UFB_bl_gt_1e4"]:
            p_cnt = defaultdict(int)
            r_cnt = defaultdict(int)
            for sp1, (l1, bl1) in ps.items():
                if sp1 in rs:
                    continue
                if mode == "emp_UFB_bl_gt_1e4" and bl1 <= 1e-4:
                    continue
                if pbf.get(sp1, 0.0) < thr:
                    continue
                if any(
                    splits_conflict(sp1, sp2, all_taxa)
                    and (mode != "emp_UFB_bl_gt_1e4" or bl2 > 1e-4)
                    and rbf.get(sp2, 0.0) >= thr
                    for sp2, (l2, bl2) in rs.items()
                ):
                    p_cnt[classify_split(sp1, clades, all_taxa)] += 1
            for sp2, (l2, bl2) in rs.items():
                if sp2 in ps:
                    continue
                if mode == "emp_UFB_bl_gt_1e4" and bl2 <= 1e-4:
                    continue
                if rbf.get(sp2, 0.0) < thr:
                    continue
                if any(
                    splits_conflict(sp1, sp2, all_taxa)
                    and (mode != "emp_UFB_bl_gt_1e4" or bl1 > 1e-4)
                    and pbf.get(sp1, 0.0) >= thr
                    for sp1, (l1, bl1) in ps.items()
                ):
                    r_cnt[classify_split(sp2, clades, all_taxa)] += 1
            count_rows.append({
                "criterion": f"{mode}_ge_{thr}",
                "pde_total": sum(p_cnt.values()),
                "pde_Embeco": p_cnt["Embeco"],
                "pde_AlphaCoV": p_cnt["AlphaCoV"],
                "pde_ToV": p_cnt["ToV"],
                "pde_Merbeco": p_cnt["Merbeco"],
                "pde_InterClade": p_cnt["Inter-clade"],
                "rdrp_total": sum(r_cnt.values()),
                "rdrp_Embeco": r_cnt["Embeco"],
                "rdrp_AlphaCoV": r_cnt["AlphaCoV"],
                "rdrp_ToV": r_cnt["ToV"],
                "rdrp_Merbeco": r_cnt["Merbeco"],
                "rdrp_InterClade": r_cnt["Inter-clade"],
            })

    strict_85_details = []
    strict_95_details = []
    for label, sh_t, ufb_t in [("strict_SH80_UFB85_bl_gt_1e4", 80, 85), ("strict_SH90_UFB95_bl_gt_1e4", 90, 95)]:
        p_cnt = defaultdict(int)
        r_cnt = defaultdict(int)
        for sp1, (l1, bl1) in ps.items():
            if sp1 in rs or bl1 <= 1e-4:
                continue
            sh1, u1 = parse_sh_ufb(l1)
            if sh1 < sh_t or u1 < ufb_t:
                continue
            hits = []
            for sp2, (l2, bl2) in rs.items():
                if bl2 <= 1e-4:
                    continue
                sh2, u2 = parse_sh_ufb(l2)
                if splits_conflict(sp1, sp2, all_taxa) and sh2 >= sh_t and u2 >= ufb_t:
                    hits.append((min(u1, u2), sh2, u2, l2, bl2, sp2))
            if hits:
                hits.sort(reverse=True)
                h = hits[0]
                cname = classify_split(sp1, clades, all_taxa)
                p_cnt[cname] += 1
                cs = clades[cname]
                s1_in = sorted(sp1 if sp1 < cs else (all_taxa - sp1))
                s2_in = sorted(h[5] if h[5] < cs else (all_taxa - h[5]))
                rec = {
                    "clade": cname,
                    "pde_sh_ufb": l1,
                    "pde_emp_ufb_pct": round(pbf.get(sp1, 0.0), 1),
                    "pde_bl": round(bl1, 5),
                    "pde_split_n": len(s1_in),
                    "pde_split_sample": ",".join(s1_in[:5]),
                    "best_conf_rdrp_sh_ufb": h[3],
                    "best_conf_rdrp_emp_ufb_pct": round(rbf.get(h[5], 0.0), 1),
                    "best_conf_rdrp_bl": round(h[4], 5),
                    "best_conf_rdrp_split_n": len(s2_in),
                    "best_conf_rdrp_split_sample": ",".join(s2_in[:5]),
                }
                if sh_t == 80:
                    strict_85_details.append(rec)
                else:
                    strict_95_details.append(rec)
        for sp2, (l2, bl2) in rs.items():
            if sp2 in ps or bl2 <= 1e-4:
                continue
            sh2, u2 = parse_sh_ufb(l2)
            if sh2 < sh_t or u2 < ufb_t:
                continue
            if any(
                splits_conflict(sp1, sp2, all_taxa)
                and bl1 > 1e-4
                and parse_sh_ufb(l1)[0] >= sh_t
                and parse_sh_ufb(l1)[1] >= ufb_t
                for sp1, (l1, bl1) in ps.items()
            ):
                r_cnt[classify_split(sp2, clades, all_taxa)] += 1
        count_rows.append({
            "criterion": label,
            "pde_total": sum(p_cnt.values()),
            "pde_Embeco": p_cnt["Embeco"],
            "pde_AlphaCoV": p_cnt["AlphaCoV"],
            "pde_ToV": p_cnt["ToV"],
            "pde_Merbeco": p_cnt["Merbeco"],
            "pde_InterClade": p_cnt["Inter-clade"],
            "rdrp_total": sum(r_cnt.values()),
            "rdrp_Embeco": r_cnt["Embeco"],
            "rdrp_AlphaCoV": r_cnt["AlphaCoV"],
            "rdrp_ToV": r_cnt["ToV"],
            "rdrp_Merbeco": r_cnt["Merbeco"],
            "rdrp_InterClade": r_cnt["Inter-clade"],
        })

    df_counts = pd.DataFrame(count_rows)
    df_counts.to_csv(os.path.join(AUDIT_DIR, "per_clade_hard_conflict_counts.csv"), index=False)
    pd.DataFrame(strict_85_details).to_csv(os.path.join(AUDIT_DIR, "strict_hard_conflicts_SH80_UFB85.csv"), index=False)

    # 4. Bidirectional per-clade AU tests persisted under AUDIT_DIR
    au_table_rows = []
    au_cli_log = {}
    rf_df = pd.read_csv(os.path.join(BASE_DIR, "intraclade_rf_decomposition.csv")).set_index("clade")

    for cname in ["Embeco", "AlphaCoV", "ToV", "Merbeco"]:
        taxa = sorted(clades[cname])
        for gene, seqdict, model in [("PDE", pde_89_seqs, "JTT+F+G4"), ("RdRp", rdrp_89_seqs, "Q.INSECT+R4")]:
            ncols = len(next(iter(seqdict.values())))
            keep = [i for i in range(ncols) if ({seqdict[t][i] for t in taxa} - {"-", "X", "?"})]
            fa_path = os.path.join(AUDIT_DIR, f"{cname}_{gene}.fasta")
            with open(fa_path, "w") as fh:
                for t in taxa:
                    fh.write(f">{t}\n{''.join(seqdict[t][i] for i in keep)}\n")

            cand_path = os.path.join(AUDIT_DIR, f"{cname}_{gene}_candidates.trees")
            cand_names = ["PDE173_pruned", "RdRp_MFP_pruned", "RdRp_ICTV_pruned"]
            with open(cand_path, "w") as fh:
                for tr_src in [t_pde, t_rdrp, t_rdrp_ictv]:
                    tr = tr_src.clone(depth=2)
                    tr.retain_taxa_with_labels(set(taxa))
                    for nd in tr.preorder_node_iter():
                        if not nd.is_leaf():
                            nd.label = None
                        nd.edge.length = None
                    fh.write(tr.as_string(schema="newick", suppress_rooting=True, unquoted_underscores=True).strip() + "\n")

            au_pre = os.path.join(AUDIT_DIR, f"{cname}_{gene}_AU")
            cmd = [
                "iqtree3", "-s", fa_path, "-st", "AA", "-m", model,
                "-z", cand_path, "-n", "0", "-zb", "10000", "-zw", "-au",
                "-T", THREADS, "--seed", SEED, "-pre", au_pre, "-redo", "-quiet",
            ]
            subprocess.run(cmd, check=True)
            au_cli_log[f"{cname}_{gene}"] = " ".join(cmd)
            parsed = parse_au_rows(au_pre + ".iqtree", cand_names)

            own_key = "PDE173_pruned" if gene == "PDE" else "RdRp_ICTV_pruned"
            other_key = "RdRp_ICTV_pruned" if gene == "PDE" else "PDE173_pruned"
            row = {
                "clade": cname,
                "n_taxa": len(taxa),
                "alignment_gene": gene,
                "n_cols": len(keep),
                "model": model,
                "raw_norm_rf": float(rf_df.loc[cname, "ML_norm_rf_PDE173_vs_RdRp_ICTV"]),
                "pde_boot_noise_rf": float(rf_df.loc[cname, "PDE173_internal_mean_rf"]),
                "rdrp_boot_noise_rf": float(rf_df.loc[cname, "RdRp_internal_mean_rf"]),
                "own_tree": own_key,
                "own_logL": parsed[own_key]["logL"],
                "own_deltaL": parsed[own_key]["deltaL"],
                "own_p_AU": parsed[own_key]["p_AU"],
                "other_tree": other_key,
                "other_logL": parsed[other_key]["logL"],
                "other_deltaL": parsed[other_key]["deltaL"],
                "other_p_KH": parsed[other_key]["p_KH"],
                "other_p_SH": parsed[other_key]["p_SH"],
                "other_p_AU": parsed[other_key]["p_AU"],
                "other_rejected_AU_0.05": parsed[other_key]["rejected_AU_0.05"],
                "iqtree_report": au_pre + ".iqtree",
            }
            au_table_rows.append(row)
            print(
                f"[AU ] {cname:8s} on {gene:4s} ({len(keep):4d} cols, {model:11s}): "
                f"other={other_key} dL={row['other_deltaL']:7.2f}, p_AU={row['other_p_AU']:.4g}, "
                f"rejected={row['other_rejected_AU_0.05']}",
                flush=True,
            )

    df_au = pd.DataFrame(au_table_rows)
    df_au.to_csv(os.path.join(AUDIT_DIR, "per_clade_bidirectional_au_tests.csv"), index=False)

    # 5. Pairwise AA divergence check for smoking-gun recombinants (gap/X excluded)
    all_p_ids = dict(zip(meta["canonical_key"], meta["pde_id"]))
    all_r_ids = dict(zip(meta["canonical_key"], meta["rdrp_id"]))
    key_pairs = [
        ("Embeco", "MH687968", "MH687970", "PDE sister (99.8/100) vs distant in RdRp"),
        ("Embeco", "MH687970", "MH687976", "RdRp clade-mates (99.9/100) vs 45.7% diverged in PDE"),
        ("Embeco", "MW773844", "MZ328295", "PDE sister (95.7/91) vs distant in RdRp"),
        ("Embeco", "MW773844", "AY700211", "RdRp clade-mates (99.3/100) vs 26.5% diverged in PDE"),
        ("Embeco", "MW773844", "NC_012936", "RdRp clade-mates (99.3/100) vs 25.8% diverged in PDE"),
        ("Embeco", "MT820628", "MT820629", "PDE sister (100/100, 1 aa diff) vs RdRp non-sister"),
        ("Embeco", "MT820628", "MT820630", "RdRp sister (86.4/85, 8 aa diff) vs 16.0% diverged in PDE"),
        ("Embeco", "EF446615", "LC061273", "Identical in RdRp (0/923 aa, uniqueseq duplicate) vs 3/194 in PDE"),
        ("AlphaCoV", "KY370054", "MT549854", "High PDE divergence (19.3%) vs low RdRp divergence (1.52%)"),
        ("AlphaCoV", "MT549854", "MT820626", "Closest RdRp pair (2/919 aa, 0.22%) vs 20/274 (7.3%) in PDE"),
        ("AlphaCoV", "KY370045", "KY370054", "Swap basal crown placement (78.9% PDE vs 96.1% RdRp)"),
        ("ToV", "PToV_SH1", "PToV_HB1", "Sole ToV SH>=80/UFB>=85 split (PToV_SH1 placement)"),
    ]
    pair_rows = []
    for cl, k1, k2, note in key_pairs:
        pd_, pc = pw_aa_diffs(pde_full[all_p_ids[k1]], pde_full[all_p_ids[k2]])
        rd_, rc = pw_aa_diffs(rdrp_full[all_r_ids[k1].replace("/", "_")], rdrp_full[all_r_ids[k2].replace("/", "_")])
        pair_rows.append({
            "clade": cl, "taxon_1": k1, "taxon_2": k2,
            "pde_diffs": pd_, "pde_compared_cols": pc, "pde_pct_diff": round(100.0 * pd_ / pc, 2),
            "rdrp_diffs": rd_, "rdrp_compared_cols": rc, "rdrp_pct_diff": round(100.0 * rd_ / rc, 2),
            "note": note,
        })
    pd.DataFrame(pair_rows).to_csv(os.path.join(AUDIT_DIR, "smoking_gun_pairwise_aa_diffs.csv"), index=False)

    # 6. Master provenance-stamped JSON
    summary = {
        "script": "scripts/ws1_04b_per_clade_congruence_audit.py",
        "iqtree_version": iq_ver,
        "seed": int(SEED),
        "input_md5": {
            "pde_89_shared.fasta": md5_file(PDE_89_FA),
            "NidoRdRp.fasta": md5_file(RDRP_FULL_FA),
            "pde_89_from_full173_mfp.nwk": md5_file(PDE_TREE),
            "rdrp_89_new_iqtree3_mfp.nwk": md5_file(RDRP_MFP_TREE),
            "rdrp_89_new_iqtree3_ictv_rooted.nwk": md5_file(RDRP_ICTV_TREE),
            "pde_89_from_full173_ufboot.trees": md5_file(PDE_BOOTS),
            "rdrp_89_new_ufboot.trees": md5_file(RDRP_BOOTS),
        },
        "identical_sequence_groups_89taxa": dup_groups,
        "hard_conflict_counts": count_rows,
        "strict_hard_conflicts_SH80_UFB85_bl_gt_1e4": strict_85_details,
        "strict_hard_conflicts_SH90_UFB95_bl_gt_1e4": strict_95_details,
        "bidirectional_per_clade_AU_tests": au_table_rows,
        "au_cli_commands": au_cli_log,
        "smoking_gun_pairwise_aa_diffs": pair_rows,
    }
    out_json = os.path.join(BASE_DIR, "per_clade_hard_conflict_and_au_audit.json")
    with open(out_json, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"[DONE] Saved reproducible audit artifacts in {AUDIT_DIR} and {out_json}", flush=True)


if __name__ == "__main__":
    main()
