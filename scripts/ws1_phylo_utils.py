#!/usr/bin/env python3
"""
Shared phylogenetic parsing, bipartition scoring, topology inspection,
and IQ-TREE 3 report extraction utilities for Workstream 1.
"""

import json
import os
import re
from collections import Counter
import dendropy


def load_clade_meta(meta_path="results/ws1_phylogenetics/metadata/clade_definitions.json"):
    with open(meta_path) as fh:
        return json.load(fh)


def parse_support_label(lbl):
    """
    Parse IQ-TREE support string:
      - '98.5/100' -> (sh_alrt=98.5, boot=100.0)
      - '52'       -> (sh_alrt=None, boot=52.0)
      - None / ''  -> (None, None)
    """
    if lbl is None:
        return None, None
    s = str(lbl).strip()
    if not s:
        return None, None
    if "/" in s:
        parts = s.split("/")
        try:
            a = float(parts[0])
            b = float(parts[1])
            return a, b
        except ValueError:
            return None, None
    try:
        return None, float(s)
    except ValueError:
        return None, None


def get_tree_splits_with_support(tree: dendropy.Tree):
    """
    Return a dict mapping frozenset(smaller_side) -> (label_str, sh_alrt, boot, edge_length)
    for every non-trivial split in an unrooted tree.
    Handles both trifurcating and bifurcating seed nodes cleanly.
    """
    all_leaves = frozenset(lf.taxon.label for lf in tree.leaf_node_iter())
    n_all = len(all_leaves)
    splits = {}

    def canonical_side(leaf_set):
        comp = all_leaves - leaf_set
        if len(leaf_set) < len(comp):
            return frozenset(leaf_set)
        elif len(comp) < len(leaf_set):
            return frozenset(comp)
        else:
            # Tie-breaker: lexicographically smallest sorted tuple
            return frozenset(leaf_set) if sorted(leaf_set)[0] < sorted(comp)[0] else frozenset(comp)

    seed = tree.seed_node
    seed_deg = len(seed.child_nodes())

    for node in tree.postorder_node_iter():
        if node is seed or node.is_leaf():
            continue
        leaf_set = frozenset(lf.taxon.label for lf in node.leaf_iter())
        if len(leaf_set) <= 1 or len(leaf_set) >= n_all - 1:
            continue
        key = canonical_side(leaf_set)
        lbl = node.label
        elen = node.edge.length if node.edge else None
        # If seed has degree 2 and this node is a direct child of seed, combine edge lengths & pick non-None label
        if key in splits:
            prev_lbl, prev_a, prev_b, prev_len = splits[key]
            use_lbl = prev_lbl if prev_lbl is not None else lbl
            use_len = (prev_len or 0.0) + (elen or 0.0)
            a, b = parse_support_label(use_lbl)
            splits[key] = (use_lbl, a, b, use_len)
        else:
            a, b = parse_support_label(lbl)
            splits[key] = (lbl, a, b, elen)
    return splits, all_leaves


def score_bipartition(tree: dendropy.Tree, target_taxa: set, splits=None, all_leaves=None):
    """
    Check if target_taxa defines an exact bipartition in unrooted tree.
    Returns dict: present, label, sh_alrt, boot, edge_length.
    """
    if splits is None or all_leaves is None:
        splits, all_leaves = get_tree_splits_with_support(tree)
    target = frozenset(target_taxa)
    comp = all_leaves - target
    if not target.issubset(all_leaves):
        missing = target - all_leaves
        raise ValueError(f"Target taxa missing from tree: {list(missing)[:5]}")
    key = target if len(target) < len(comp) else (
        comp if len(comp) < len(target) else (
            target if sorted(target)[0] < sorted(comp)[0] else comp
        )
    )
    if key in splits:
        lbl, a, b, elen = splits[key]
        return {
            "present": True,
            "label": lbl,
            "sh_alrt": a,
            "boot": b,
            "edge_length": round(elen, 6) if elen is not None else None,
        }
    return {
        "present": False,
        "label": None,
        "sh_alrt": None,
        "boot": None,
        "edge_length": None,
    }


def score_all_7_bipartitions(tree_path: str, clade_meta: dict, exclude_shrew: bool = False):
    """
    Score all 7 canonical bipartitions on a ViralPDEs (or ViralPDEs_Shrew) tree.
    Also determines Embeco-vs-AlphaCoV relationship (sister vs nested_in_Embeco vs non_monophyletic)
    and the 5-clade unrooted backbone topology.
    """
    t = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    if exclude_shrew:
        shrew = clade_meta["shrew_taxon"]
        if any(lf.taxon.label == shrew for lf in t.leaf_node_iter()):
            t.prune_taxa_with_labels([shrew])
    splits, all_leaves = get_tree_splits_with_support(t)

    res = {}
    for bname, members in clade_meta["bipartitions_7"].items():
        res[bname] = score_bipartition(t, set(members), splits, all_leaves)

    # Determine Embeco vs AlphaCoV relationship
    ea_ok = res["Embeco+AlphaCoV"]["present"]
    e_ok = res["Embeco"]["present"]
    a_ok = res["AlphaCoV"]["present"]
    if ea_ok and e_ok and a_ok:
        embeco_alpha_rel = "sister (both monophyletic inside Embeco+AlphaCoV)"
    elif ea_ok and a_ok and not e_ok:
        # Identify exact immediate sister of AlphaCoV inside Embeco+AlphaCoV using unmodified split set
        # (NEVER read .label from a rerooted DendroPy tree because reroot_at_edge shifts node labels!)
        alpha_set = set(clade_meta["clades"]["AlphaCoV"])
        ea_set = set(clade_meta["bipartitions_7"]["Embeco+AlphaCoV"])
        # Smallest split strictly containing AlphaCoV and strictly inside Embeco+AlphaCoV
        candidates = []
        for k, v in splits.items():
            side = k if alpha_set.issubset(k) else ((all_leaves - k) if alpha_set.issubset(all_leaves - k) else None)
            if side is not None and side.issubset(ea_set) and len(side) > len(alpha_set):
                candidates.append((len(side), side, v[0]))
        if candidates:
            candidates.sort(key=lambda x: x[0])
            _, smallest_side, true_sup = candidates[0]
            sib_leaves = sorted(smallest_side - alpha_set)
            embeco_alpha_rel = f"nested_in_Embeco (Embeco paraphyletic; AlphaCoV sister to {len(sib_leaves)} Embeco taxa, sup={true_sup})"
        else:
            embeco_alpha_rel = "nested_in_Embeco (Embeco paraphyletic)"
    elif not ea_ok:
        embeco_alpha_rel = "Embeco+AlphaCoV NOT monophyletic"
    else:
        embeco_alpha_rel = "AlphaCoV NOT monophyletic"

    # Determine unrooted 5-clade backbone (Merbeco, RVA, RVBG, ToV, Embeco+AlphaCoV)
    clades5 = {
        "Merbeco": set(clade_meta["clades"]["Merbeco"]),
        "RVA": set(clade_meta["clades"]["RVA"]),
        "RVBG": set(clade_meta["clades"]["RVBG"]),
        "ToV": set(clade_meta["clades"]["ToV"]),
        "Embeco+AlphaCoV": set(clade_meta["bipartitions_7"]["Embeco+AlphaCoV"]),
    }
    backbone_splits = []
    if all(score_bipartition(t, s, splits, all_leaves)["present"] for s in clades5.values()):
        # Check all 10 pairwise unions of the 5 clades to find the 2 internal backbone splits
        cnames = sorted(clades5.keys())
        for i in range(len(cnames)):
            for j in range(i + 1, len(cnames)):
                u = clades5[cnames[i]] | clades5[cnames[j]]
                sc = score_bipartition(t, u, splits, all_leaves)
                if sc["present"]:
                    pair = f"({cnames[i]}+{cnames[j]})"
                    backbone_splits.append((pair, sc["label"], sc["edge_length"]))

    return {
        "n_taxa": len(all_leaves),
        "bipartitions": res,
        "embeco_alpha_relationship": embeco_alpha_rel,
        "backbone_5clade_splits": backbone_splits,
    }


def analyze_shrew_placement(tree_path: str, clade_meta: dict):
    """
    Determine exact topological placement of ShrewOrf4 (KY370053_-_Orf4_translation)
    in an unrooted 174-taxon ViralPDEs_Shrew tree.
    Reads support STRICTLY from the unmodified tree's split table (never from a rerooted tree!).
    """
    t = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    splits, all_leaves = get_tree_splits_with_support(t)
    shrew = clade_meta["shrew_taxon"]
    t2c = clade_meta["taxon_to_clade"]

    # Terminal branch length from unmodified tree
    shrew_bl = t.find_node_with_taxon_label(shrew).edge.length

    # Root a clone at RVA[0] ONLY to identify topological sister leaf set (NOT to read labels!)
    t_r = t.clone(depth=2)
    out = clade_meta["clades"]["RVA"][0]
    t_r.reroot_at_edge(t_r.find_node_with_taxon_label(out).edge)
    sn = t_r.find_node_with_taxon_label(shrew)
    parent = sn.parent_node
    sib_leaves = []
    for ch in parent.child_nodes():
        if ch is not sn:
            sib_leaves.extend([lf.taxon.label for lf in ch.leaf_iter()])
    sib_clades = dict(Counter(t2c.get(x, x) for x in sib_leaves))

    # Look up the EXACT unmodified support of the bipartition (Shrew + sib_leaves) | rest
    shrew_plus_sib = set(sib_leaves) | {shrew}
    true_parent_sup = score_bipartition(t, shrew_plus_sib, splits, all_leaves)["label"]

    gp_leaves = []
    if parent.parent_node:
        for ch in parent.parent_node.child_nodes():
            if ch is not parent:
                gp_leaves.extend([lf.taxon.label for lf in ch.leaf_iter()])
    gp_clades = dict(Counter(t2c.get(x, x) for x in gp_leaves))
    return {
        "shrew_taxon": shrew,
        "shrew_branch_length": round(shrew_bl, 6) if shrew_bl is not None else None,
        "attachment_parent_support": true_parent_sup,
        "sister_clades_when_rooted_at_RVA": sib_clades,
        "adjacent_clades_when_rooted_at_RVA": gp_clades,
    }


def parse_iqtree_report(iqtree_path: str):
    """Parse key metrics from an IQ-TREE 3 .iqtree report file."""
    txt = open(iqtree_path).read()

    def grab(pattern, cast=str):
        m = re.search(pattern, txt)
        if not m:
            return None
        return cast(m.group(1))

    return {
        "iqtree_file": iqtree_path,
        "best_model": grab(r"Best-fit model according to BIC:\s*(\S+)") or grab(r"Model of substitution:\s*(\S+)"),
        "logL": grab(r"Log-likelihood of the tree:\s*(-?\d+\.\d+)", float),
        "unconstrained_logL": grab(r"Unconstrained log-likelihood \(without tree\):\s*(-?\d+\.\d+)", float),
        "n_free_params": grab(r"Number of free parameters[^:]*:\s*(\d+)", int),
        "AIC": grab(r"Akaike information criterion \(AIC\) score:\s*(\d+\.\d+)", float),
        "AICc": grab(r"Corrected Akaike information criterion \(AICc\) score:\s*(\d+\.\d+)", float),
        "BIC": grab(r"Bayesian information criterion \(BIC\) score:\s*(\d+\.\d+)", float),
        "tree_length": grab(r"Total tree length \(sum of branch lengths\):\s*(\d+\.\d+)", float),
        "internal_len": grab(r"Sum of internal branch lengths:\s*(\d+\.\d+)", float),
        "n_taxa": grab(r"Input data:\s*(\d+)\s+sequences", int),
        "n_sites": grab(r"Input data:\s*\d+\s+sequences with\s*(\d+)\s+amino-acid sites", int),
        "n_patterns": grab(r"Number of distinct site patterns:\s*(\d+)", int),
        "n_pars_inf": grab(r"Number of parsimony informative sites:\s*(\d+)", int),
        "wall_time_sec": grab(r"Total wall-clock time used:\s*(\d+\.\d+)\s+sec", float),
    }


def parse_iqtree_au_table(iqtree_path: str):
    """
    Parse the IQ-TREE -z -zb -au topology test table from a .iqtree file.
    Returns list of dicts with exact tree index, logL, deltaL, bp-RELL, p-KH, p-SH, p-WKH, p-WSH, c-ELW, p-AU.
    """
    txt = open(iqtree_path).read()
    lines = txt.splitlines()
    start_idx = None
    for i, line in enumerate(lines):
        if re.match(r"^\s*Tree\s+logL\s+deltaL", line):
            start_idx = i + 2  # skip dashed separator
            break
    if start_idx is None:
        raise RuntimeError(f"Could not find AU test table in {iqtree_path}")

    rows = []
    for line in lines[start_idx:]:
        if not line.strip() or line.strip().startswith("deltaL") or line.strip().startswith("bp-RELL"):
            break
        # Format:  1  -18123.456  0  0.987 +  1 +  1 + ...
        toks = line.split()
        if not toks or not toks[0].isdigit():
            break
        tree_idx = int(toks[0])
        logL = float(toks[1])
        deltaL = float(toks[2])
        # Remaining tokens alternate value and '+'/'-' sign
        vals = []
        signs = []
        j = 3
        while j < len(toks):
            if toks[j] in ("+", "-"):
                j += 1
                continue
            val = float(toks[j])
            sign = toks[j + 1] if (j + 1 < len(toks) and toks[j + 1] in ("+", "-")) else ""
            vals.append(val)
            signs.append(sign)
            j += 2 if sign else 1
        # Expected order for -zb 10000 -au -zw:
        # bp-RELL, p-KH, p-SH, p-WKH, p-WSH, c-ELW, p-AU (7 columns)
        # Or without -zw: bp-RELL, p-KH, p-SH, c-ELW, p-AU (5 columns)
        row = {"tree_idx": tree_idx, "logL": logL, "deltaL": deltaL}
        if len(vals) == 7:
            cols = ["bp_RELL", "p_KH", "p_SH", "p_WKH", "p_WSH", "c_ELW", "p_AU"]
        elif len(vals) == 5:
            cols = ["bp_RELL", "p_KH", "p_SH", "c_ELW", "p_AU"]
        else:
            cols = [f"stat_{k}" for k in range(len(vals))]
        for c, v, sg in zip(cols, vals, signs):
            row[c] = v
            row[f"{c}_sign"] = sg
        rows.append(row)
    return rows


def normalized_rf(tree1: dendropy.Tree, tree2: dendropy.Tree):
    """Compute unrooted symmetric difference (RF) and normalized RF between two trees sharing a taxon namespace."""
    n = len(tree1.leaf_nodes())
    max_rf = 2 * (n - 3)
    rf = dendropy.calculate.treecompare.symmetric_difference(tree1, tree2)
    return rf, max_rf, rf / max_rf if max_rf > 0 else 0.0
