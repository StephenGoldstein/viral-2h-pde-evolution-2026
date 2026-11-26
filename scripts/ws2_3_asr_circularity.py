#!/usr/bin/env python3
"""
Workstream 2 — Script 3: ASR Rooting-Circularity Experiment
(IQ-TREE 3.1.4 `-m MFP -asr` WITH vs WITHOUT AKAP7 Outgroup).

Tests the PNAS 2024 claim (Figs. 3 & 7) that deeper reconstructed ancestors show higher
amino-acid identity to AKAP7 than shallower nodes or extant sequences, and decomposes that
gradient into:
  (1) Genuine viral evolutionary rewind signal (preserved WITHOUT AKAP7 in the alignment/tree),
  (2) Pure outgroup-state pull circularity (With_AKAP vs ViralOnly on the EXACT same viral topology
      and basal split, reconstructed via a mathematically verified zero-information root probe),
  (3) Combined outgroup-rooting + state-pull shift (With_AKAP vs completely blind ViralOnly
      unconstrained ML + midpoint rooting).

Runs TWO complete tracks across all 5 clades (Embeco, Merbeco, RVA, RVBG, ToV):
  - Track I  (`dep_aln`):   Deposited *_AKAP.fasta alignments (cleaning 'X'/'*' -> '-'), comparing
                            Deposited FastML N1 vs IQ-TREE 3 With NM_018747 vs ViralOnly.
  - Track II (`denovo_2vfk`): Clean de novo MAFFT-L-INS-i alignments of unpadded viral sequences
                            + full-length 205-aa 2VFK (eliminating unequal slicing & manual ADD/ADQ/PKYF),
                            scored against 2VFK (Rat), Mouse NP_061217.3, and true Human NP_057461.2!

CPU budget: strictly `-T 2` for all IQ-TREE 3 calls.
"""

import csv
import json
import math
import os
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import dendropy
import numpy as np
from Bio import SeqIO
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parent.parent
ORIG_PHYLO = ROOT / "original_data" / "phylogenetics"
ORIG_ASR = ROOT / "original_data" / "ancestral_reconstructions"
OUT_DIR = ROOT / "results" / "ws2_asr_divergence"
IQT_DIR = OUT_DIR / "iqtree3_asr"
IQT_DIR.mkdir(parents=True, exist_ok=True)

BAD_CHARS = set("-Xx?.*")
AA_ORDER = list("ARNDCQEGHILKMFPSTWYV")
CLADES = ["Embeco", "Merbeco", "RVA", "RVBG", "ToV"]
BOOT_SEED = 20240126
N_BOOT = 10000


def strip_clean(seq: str) -> str:
    return "".join(c for c in seq.upper() if c not in BAD_CHARS)


def clean_for_iqtree(seq: str) -> str:
    """Replace 'X', 'x', '*', '?', '.' with '-' so zero ambiguous X chars remain."""
    return "".join("-" if c in BAD_CHARS else c for c in seq.upper())


def run_mafft_linsi(seqs_dict: dict) -> dict:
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


def write_fasta(seqs_dict: dict, path: Path):
    with open(path, "w") as fh:
        for k, v in seqs_dict.items():
            fh.write(f">{k}\n{v}\n")


def tree_to_unquoted_newick(tree) -> str:
    """Export DendroPy tree to clean unquoted Newick compatible with IQ-TREE 3."""
    return tree.as_string(schema="newick", suppress_rooting=True, unquoted_underscores=True).strip().replace("'", "")


def run_iqtree3(cmd_args: list, prefix: Path, reuse_if_done: bool = True):
    if reuse_if_done and all(prefix.with_suffix(ext).exists() for ext in (".iqtree", ".treefile", ".state")):
        return prefix
    cmd = ["iqtree3"] + cmd_args + ["-T", "2", "-pre", str(prefix), "-redo", "-quiet"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"IQ-TREE 3 failed ({res.returncode}): {' '.join(cmd)}\nSTDERR:\n{res.stderr}\nSTDOUT:\n{res.stdout[-500:]}")
    return prefix


def parse_iqtree_model_and_params(iqtree_path: Path):
    """
    Parse best-fit model name and exact fitted rate/frequency parameters from an .iqtree file
    so we can lock exact model parameters when adding the zero-information __ROOT_PROBE__.
    """
    text = iqtree_path.read_text()
    m_model = re.search(r"Model of substitution:\s*(\S+)", text)
    if not m_model:
        m_model = re.search(r"Best-fit model according to BIC:\s*(\S+)", text)
    assert m_model, f"Could not parse model from {iqtree_path}"
    model_str = m_model.group(1).strip()

    # Parse components
    # Base matrix is before first '+'
    parts = model_str.split("+")
    base = parts[0]
    mods = parts[1:]

    # Empirical/optimized frequencies?
    freq_part = None
    if any(m in ("F", "FO", "FQ") for m in mods):
        # Extract pi(A) = ... pi(V) = ...
        freqs = {}
        for aa, val in re.findall(r"pi\(([A-Z])\)\s*=\s*([0-9.]+)", text):
            freqs[aa] = float(val)
        if len(freqs) == 20:
            # Order in IQ-TREE +F{...} is A,R,N,D,C,Q,E,G,H,I,L,K,M,F,P,S,T,W,Y,V
            fvals = [freqs[a] for a in AA_ORDER]
            # Normalize strictly to 1.0
            s = sum(fvals)
            fvals = [v / s for v in fvals]
            freq_part = "F{" + ",".join(f"{v:.6f}" for v in fvals) + "}"
        else:
            freq_part = [m for m in mods if m in ("F", "FO", "FQ")][0]

    # Invariable sites?
    inv_part = None
    if any(m == "I" for m in mods):
        mi = re.search(r"Proportion of invariable sites:\s*([0-9.eE+-]+)", text)
        if mi:
            inv_part = f"I{{{float(mi.group(1)):.6f}}}"
        else:
            inv_part = "I"

    # Rate heterogeneity (+G4, +R2, +R3, +R4, ...)
    rate_part = None
    for m in mods:
        if re.match(r"^G\d*$", m):
            mg = re.search(r"Gamma shape alpha:\s*([0-9.eE+-]+)", text)
            if mg:
                rate_part = f"{m}{{{float(mg.group(1)):.6f}}}"
            else:
                rate_part = m
        elif re.match(r"^R\d+$", m):
            mr = re.search(r"Site proportion and rates:\s*(.+)", text)
            if mr:
                pairs = re.findall(r"\(([0-9.eE+-]+),([0-9.eE+-]+)\)", mr.group(1))
                # Normalize weights to sum cleanly
                if pairs:
                    flat = []
                    for w, r in pairs:
                        flat.extend([f"{float(w):.6f}", f"{float(r):.6f}"])
                    rate_part = f"{m}{{{','.join(flat)}}}"
                else:
                    rate_part = m
            else:
                rate_part = m

    fixed_tokens = [base]
    if freq_part:
        fixed_tokens.append(freq_part)
    if inv_part:
        fixed_tokens.append(inv_part)
    if rate_part:
        fixed_tokens.append(rate_part)
    fixed_model_str = "+".join(fixed_tokens)

    # Also extract log-likelihood
    ml = re.search(r"Log-likelihood of the tree:\s*([0-9.eE+-]+)", text)
    logl = float(ml.group(1)) if ml else None
    return model_str, fixed_model_str, logl


def parse_iqtree_state(state_path: Path, max_site: int = None):
    """
    Parse IQ-TREE .state file into:
      states[node][site_1idx] = (map_aa, map_pp, pvec_20)
    """
    states = defaultdict(dict)
    with open(state_path) as fh:
        header = None
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if header is None:
                header = parts
                # Verify p_A..p_V order
                p_aas = [h.replace("p_", "") for h in header[3:]]
                assert p_aas == AA_ORDER, f"Unexpected state header AA order: {p_aas}"
                continue
            node = parts[0]
            site = int(parts[1])
            if max_site is not None and site > max_site:
                continue
            aa = parts[2]
            pvec = np.array([float(x) for x in parts[3:]], dtype=np.float64)
            # MAP pp corresponds to aa (or max)
            pp = float(pvec[AA_ORDER.index(aa)]) if aa in AA_ORDER else float(np.max(pvec))
            states[node][site] = (aa, pp, pvec)
    return states


def get_labeled_tree_bipartitions(treefile: Path, outgroup_label: str = None):
    """
    Load IQ-TREE .treefile (with Node1, Node2... internal labels) in DendroPy.
    If outgroup_label is provided, root at outgroup_label edge and return:
      - root_node_label (the internal node directly connected to outgroup_label!)
      - split_children_sets: (frozenset(left_viral_tips), frozenset(right_viral_tips))
      - split_branch_lengths: (t_L, t_R)
      - node_to_viral_descendants: dict[node_label -> frozenset(viral_tips)]
    """
    tree = dendropy.Tree.get(
        path=str(treefile),
        schema="newick",
        preserve_underscores=True,
        rooting="force-unrooted",
    )
    all_tips = {nd.taxon.label for nd in tree.leaf_node_iter()}

    if outgroup_label is not None:
        og_node = tree.find_node_with_taxon_label(outgroup_label)
        assert og_node is not None, f"Outgroup {outgroup_label} not found in {treefile}"
        # In IQ-TREE unrooted tree with internal labels, rerooting ON the edge to og_node
        # creates a new anonymous root whose two children are og_node and the basal viral MRCA node!
        # Wait: if og_node is directly attached to an internal labeled node (e.g. Node1),
        # its neighbor internal node IS the basal viral MRCA node!
        # Let's grab the exact neighbor node label BEFORE rerooting!
        og_parent = og_node.parent_node
        if og_parent is not None and len(og_parent.child_nodes()) >= 3:
            basal_label = og_parent.label
        elif og_parent is not None:
            # find sibling
            sibs = [c for c in og_parent.child_nodes() if c is not og_node]
            basal_label = sibs[0].label if len(sibs) == 1 else og_parent.label
        else:
            basal_label = None

        tree.reroot_at_edge(og_node.edge, update_bipartitions=False)
        # Now root has two children: og_node and viral_mrca_node
        viral_mrca = [c for c in tree.seed_node.child_nodes() if c is not og_node][0]
        # Note: DendroPy moves edge labels carefully; verify basal_label!
        if viral_mrca.label is None and basal_label is not None:
            viral_mrca.label = basal_label
        root_label = viral_mrca.label
        assert root_label is not None, f"Could not determine basal viral MRCA node label in {treefile}"

        # Children of viral_mrca define the exact two basal viral subtrees (L, R)!
        mrca_children = viral_mrca.child_nodes()
        assert len(mrca_children) == 2, f"Expected bifurcating viral MRCA, got {len(mrca_children)} children"
        sub_tips = []
        sub_bls = []
        for ch in mrca_children:
            tips = frozenset(nd.taxon.label for nd in ch.leaf_iter())
            sub_tips.append(tips)
            sub_bls.append(max(float(ch.edge_length or 1e-6), 1e-6))

        node_to_desc = {}
        for nd in tree.preorder_node_iter():
            if nd.is_internal() and nd.label:
                desc = frozenset(l.taxon.label for l in nd.leaf_iter() if l.taxon.label != outgroup_label)
                if desc:
                    node_to_desc[nd.label] = desc

        return tree, root_label, (sub_tips[0], sub_tips[1]), (sub_bls[0], sub_bls[1]), node_to_desc
    else:
        return tree, None, None, None, {}


def make_probed_newick_at_split(viral_treefile: Path, left_tips: frozenset, right_tips: frozenset, frac_left: float = 0.5, probe_name: str = "__ROOT_PROBE__"):
    """
    Take an unrooted viral-only IQ-TREE .treefile, find the edge separating `left_tips`
    and `right_tips`, split that edge into (frac_left * b, (1 - frac_left) * b), and attach
    `probe_name:0.01` at the split point!
    Returns Newick string with exact branch lengths preserved!
    """
    tree = dendropy.Tree.get(
        path=str(viral_treefile),
        schema="newick",
        preserve_underscores=True,
        rooting="force-unrooted",
    )
    all_tips = frozenset(nd.taxon.label for nd in tree.leaf_node_iter())
    assert left_tips | right_tips == all_tips and not (left_tips & right_tips), "Invalid basal split partition"

    # Find the exact edge whose clade set equals left_tips or right_tips
    target_edge = None
    target_is_left = None
    for edge in tree.postorder_edge_iter():
        if edge.head_node is tree.seed_node:
            continue
        clade_tips = frozenset(nd.taxon.label for nd in edge.head_node.leaf_iter())
        if clade_tips == left_tips:
            target_edge = edge
            target_is_left = True
            break
        elif clade_tips == right_tips:
            target_edge = edge
            target_is_left = False
            break
    assert target_edge is not None, "Target basal split edge not found in viral tree!"

    total_bl = max(float(target_edge.length or 1e-6), 1e-6)
    f_head = frac_left if target_is_left else (1.0 - frac_left)
    f_head = min(max(f_head, 0.005), 0.995)
    # In DendroPy reroot_at_edge(edge, length1, length2):
    #   length2 is assigned to the edge leading to edge.head_node (clade_tips),
    #   length1 is assigned to the edge leading to edge.tail_node (complement)!
    len_to_head = total_bl * f_head
    len_to_tail = total_bl * (1.0 - f_head)

    tree.reroot_at_edge(target_edge, length1=len_to_tail, length2=len_to_head, update_bipartitions=False)

    # STRICT ASSERTION: verify the branch lengths to left_tips and right_tips match frac_left!
    c0, c1 = tree.seed_node.child_nodes()
    s0 = frozenset(nd.taxon.label for nd in c0.leaf_iter())
    bl_left = float(c0.edge_length) if s0 == left_tips else float(c1.edge_length)
    bl_right = float(c1.edge_length) if s0 == left_tips else float(c0.edge_length)
    actual_frac = bl_left / (bl_left + bl_right)
    expected_frac = min(max(frac_left, 0.005), 0.995)
    assert abs(actual_frac - expected_frac) < 1e-3, (
        f"Branch length orientation mismatch! actual_frac={actual_frac:.4f} vs expected={expected_frac:.4f}"
    )
    # Now seed_node is bifurcating with exact lengths len1 (to head) and len2 (to tail)!
    # Attach probe_name as 3rd child of seed_node -> unrooted trifurcating tree with probe at exact split!
    probe_taxon = tree.taxon_namespace.new_taxon(label=probe_name)
    probe_node = dendropy.Node(taxon=probe_taxon, edge_length=0.01)
    tree.seed_node.add_child(probe_node)
    # Strip internal labels so IQ-TREE assigns fresh clean Node1.. labels
    for nd in tree.preorder_node_iter():
        if nd.is_internal():
            nd.label = None
    return tree_to_unquoted_newick(tree)


def make_probed_newick_at_midpoint(viral_treefile: Path, probe_name: str = "__ROOT_PROBE__"):
    """
    Midpoint-root a viral-only IQ-TREE .treefile using DendroPy, record the resulting
    basal viral bipartition (L, R), and attach `probe_name:0.01` at the exact midpoint root!
    """
    tree = dendropy.Tree.get(
        path=str(viral_treefile),
        schema="newick",
        preserve_underscores=True,
        rooting="force-unrooted",
    )
    tree.reroot_at_midpoint(update_bipartitions=False)
    root_children = tree.seed_node.child_nodes()
    assert len(root_children) == 2, f"Expected bifurcating midpoint root, got {len(root_children)}"
    left_tips = frozenset(nd.taxon.label for nd in root_children[0].leaf_iter())
    right_tips = frozenset(nd.taxon.label for nd in root_children[1].leaf_iter())
    # Ensure positive branch lengths
    for ch in root_children:
        if ch.edge_length is None or ch.edge_length <= 0:
            ch.edge_length = 1e-6

    probe_taxon = tree.taxon_namespace.new_taxon(label=probe_name)
    probe_node = dendropy.Node(taxon=probe_taxon, edge_length=0.01)
    tree.seed_node.add_child(probe_node)
    for nd in tree.preorder_node_iter():
        if nd.is_internal():
            nd.label = None
    nwk = tree_to_unquoted_newick(tree)
    return nwk, (left_tips, right_tips)


def run_probed_viral_asr(
    viral_seqs: dict,
    probed_newick: str,
    fixed_model_str: str,
    base_viral_states: dict,
    base_viral_treefile: Path,
    run_prefix: Path,
    probe_name: str = "__ROOT_PROBE__",
):
    """
    Run IQ-TREE 3 `-asr -blfix` with the zero-information __ROOT_PROBE__ attached at the
    target viral root position, and mathematically verify that EVERY shared internal viral
    node's marginal posterior probabilities match the direct viral-only run!
    """
    seq_len = len(next(iter(viral_seqs.values())))
    # Append 1 trailing constant 'A' dummy site so IQ-TREE accepts the all-gap probe;
    # sites 1..seq_len are 100% independent of site seq_len+1 under -blfix and fixed model params!
    probed_seqs = {k: v + "A" for k, v in viral_seqs.items()}
    probed_seqs[probe_name] = ("-" * seq_len) + "A"

    fa_path = run_prefix.with_suffix(".fa")
    nwk_path = run_prefix.with_suffix(".nwk")
    write_fasta(probed_seqs, fa_path)
    nwk_path.write_text(probed_newick + "\n")

    run_iqtree3(
        ["-s", str(fa_path), "-st", "AA", "-te", str(nwk_path), "-blfix", "-m", fixed_model_str, "-asr"],
        run_prefix,
    )

    states = parse_iqtree_state(run_prefix.with_suffix(".state"), max_site=seq_len)
    _, root_label, split_sets, split_bls, node_to_desc = get_labeled_tree_bipartitions(
        run_prefix.with_suffix(".treefile"), outgroup_label=probe_name
    )

    # Cross-verify internal viral nodes against base_viral_states (run WITHOUT probe)!
    # Map base_viral_treefile internal nodes -> unrooted bipartitions (min(clade, complement))
    base_tree = dendropy.Tree.get(
        path=str(base_viral_treefile), schema="newick", preserve_underscores=True, rooting="force-unrooted"
    )
    all_v = frozenset(viral_seqs.keys())
    base_bipart_to_label = {}
    for nd in base_tree.preorder_node_iter():
        if nd.is_internal() and nd.label:
            # An internal node in an unrooted tree is uniquely identified by the set of 3 incident splits!
            # Simpler: collect descendant clades of its incident edges
            # Use taxon sets of the 3 branches around nd!
            pass

    # Cleanest verification: map every node in probed tree that has a matching unrooted 3-partition in base_tree
    def node_tripartition(tree_obj, nd_obj, skip_label=None):
        parts = []
        # children clades
        covered = set()
        for ch in nd_obj.child_nodes():
            s = frozenset(l.taxon.label for l in ch.leaf_iter() if l.taxon.label != skip_label)
            if s:
                parts.append(s)
                covered |= s
        rem = all_v - covered
        if rem:
            parts.append(rem)
        return frozenset(parts)

    base_tri = {}
    for nd in base_tree.preorder_node_iter():
        if nd.is_internal() and nd.label:
            tp = node_tripartition(base_tree, nd)
            if len(tp) >= 3:
                base_tri[tp] = nd.label

    probed_tree = dendropy.Tree.get(
        path=str(run_prefix.with_suffix(".treefile")), schema="newick", preserve_underscores=True, rooting="force-unrooted"
    )
    max_pp_diff = 0.0
    n_nodes_verified = 0
    for nd in probed_tree.preorder_node_iter():
        if nd.is_internal() and nd.label and nd.label != root_label:
            tp = node_tripartition(probed_tree, nd, skip_label=probe_name)
            if tp in base_tri:
                bn = base_tri[tp]
                for site in range(1, seq_len + 1):
                    d = float(np.max(np.abs(states[nd.label][site][2] - base_viral_states[bn][site][2])))
                    if d > max_pp_diff:
                        max_pp_diff = d
                n_nodes_verified += 1

    assert n_nodes_verified > 0, f"Zero nodes verified in {run_prefix}"
    assert max_pp_diff < 5e-3, f"Probe altered internal posteriors in {run_prefix}: max_diff={max_pp_diff}"
    return states, root_label, split_sets, node_to_desc, max_pp_diff, n_nodes_verified


def build_node_seq(states_dict, node_label: str, n_cols: int):
    return "".join(states_dict[node_label][s][0] for s in range(1, n_cols + 1))


def bootstrap_circularity_stats(
    seq_A: str,
    seq_B: str,
    ref_seq: str,
    extant_seqs: list,
    valid_cols: list,
    rng: np.random.Generator,
    n_boot: int = N_BOOT,
):
    """
    Compute exact site-resampling bootstrap 95% CIs and exact McNemar's test on `valid_cols`
    (0-indexed alignment positions where ref_seq is non-gap and viral clade is non-gap).
    """
    m = len(valid_cols)
    assert m > 0
    a_match = np.array([1 if seq_A[c] == ref_seq[c] else 0 for c in valid_cols], dtype=np.float64)
    b_match = np.array([1 if seq_B[c] == ref_seq[c] else 0 for c in valid_cols], dtype=np.float64)

    # For extant tips, per-site mean identity across extant sequences (ignoring gaps in individual tips)
    ext_site_id = np.zeros(m, dtype=np.float64)
    for j, c in enumerate(valid_cols):
        vals = [1.0 if s[c] == ref_seq[c] else 0.0 for s in extant_seqs if s[c] not in BAD_CHARS]
        ext_site_id[j] = float(np.mean(vals)) if vals else 0.0

    # Also compute exact tip-wise mean across extant sequences on valid_cols
    ext_tip_ids = []
    for s in extant_seqs:
        p = [1 if s[c] == ref_seq[c] else 0 for c in valid_cols if s[c] not in BAD_CHARS]
        ext_tip_ids.append(100.0 * sum(p) / len(p) if p else 0.0)
    ext_mean_exact = float(np.mean(ext_tip_ids))
    ext_sd_exact = float(np.std(ext_tip_ids, ddof=1)) if len(ext_tip_ids) > 1 else 0.0

    id_A = 100.0 * float(np.mean(a_match))
    id_B = 100.0 * float(np.mean(b_match))
    # Use site-averaged extant mean for exact paired site bootstrap (typically matches ext_mean_exact to <0.1%)
    id_ext_site = 100.0 * float(np.mean(ext_site_id))

    delta_pull = id_A - id_B
    delta_total = id_A - id_ext_site
    delta_genuine = id_B - id_ext_site
    pull_share_pct = (100.0 * delta_pull / delta_total) if abs(delta_total) > 1e-6 else float("nan")

    # Discordant site counts for exact McNemar's test
    n_10 = int(np.sum((a_match == 1) & (b_match == 0)))  # pulled TO match AKAP7
    n_01 = int(np.sum((a_match == 0) & (b_match == 1)))  # ViralOnly matched AKAP7, WithAKAP did not
    n_11 = int(np.sum((a_match == 1) & (b_match == 1)))
    n_00 = int(np.sum((a_match == 0) & (b_match == 0)))
    mcnemar_p = float(binomtest(n_10, n_10 + n_01, 0.5, alternative="two-sided").pvalue) if (n_10 + n_01) > 0 else 1.0

    # Vectorized site-resampling bootstrap (10,000 replicates)
    idx = rng.integers(0, m, size=(n_boot, m))
    boot_A = 100.0 * a_match[idx].mean(axis=1)
    boot_B = 100.0 * b_match[idx].mean(axis=1)
    boot_E = 100.0 * ext_site_id[idx].mean(axis=1)
    boot_pull = boot_A - boot_B
    boot_total = boot_A - boot_E
    boot_genuine = boot_B - boot_E

    def ci95(arr):
        lo, hi = np.percentile(arr, [2.5, 97.5])
        return round(float(lo), 2), round(float(hi), 2)

    return {
        "n_sites": m,
        "id_A_pct": round(id_A, 2),
        "id_A_ci95": ci95(boot_A),
        "id_B_pct": round(id_B, 2),
        "id_B_ci95": ci95(boot_B),
        "id_extant_tip_mean_pct": round(ext_mean_exact, 2),
        "id_extant_tip_sd_pct": round(ext_sd_exact, 2),
        "id_extant_site_mean_pct": round(id_ext_site, 2),
        "delta_total_pct": round(delta_total, 2),
        "delta_total_ci95": ci95(boot_total),
        "delta_genuine_pct": round(delta_genuine, 2),
        "delta_genuine_ci95": ci95(boot_genuine),
        "delta_pull_pct": round(delta_pull, 2),
        "delta_pull_ci95": ci95(boot_pull),
        "pull_share_of_total_pct": round(pull_share_pct, 1) if not math.isnan(pull_share_pct) else "",
        "n_10_pulled_to_AKAP": n_10,
        "n_01_viral_only_matched_AKAP": n_01,
        "n_11_both_matched_AKAP": n_11,
        "n_00_neither_matched_AKAP": n_00,
        "mcnemar_p": mcnemar_p,
    }


def main():
    print("=== WS2-3: ASR Rooting-Circularity Experiment (IQ-TREE 3 `-m MFP -asr`) ===")
    rng = np.random.default_rng(BOOT_SEED)

    # Load canonical 205-aa references from WS2-1
    ref_recs = {r.id: str(r.seq) for r in SeqIO.parse(str(OUT_DIR / "reference_akap7_sequences.fasta"), "fasta")}
    seq_2vfk = ref_recs["2VFK_Rat_AKAP7_205aa"]
    seq_mouse = ref_recs["Mouse_NM018747_NP061217_205aa"]
    seq_human = ref_recs["Human_NP057461_Q9P0M2_205aa"]
    assert len(seq_2vfk) == len(seq_mouse) == len(seq_human) == 205

    # Load Universal Core 5A columns (1-indexed 1..205) from WS2-1
    with open(OUT_DIR / "ws2_1_universal_core_columns.csv") as fh:
        core_5a_pos205 = {int(r["pos_205"]) for r in csv.DictReader(fh) if int(r["in_core_5roots_5A"]) == 1}

    # Load named clades from FastML node mapping so we can trace the EXACT same shallow clades!
    # Map (clade, fastml_node) -> (paper_name, frozenset(viral_leaves))
    fastml_named_clades = defaultdict(dict)
    fastml_n1_seqs = {}
    for clade in CLADES:
        # Parse FastML outTreeFileAncestor to get exact leaf sets
        parent, children = {}, defaultdict(list)
        with open(ORIG_ASR / f"{clade}_outTreeFileAncestor.txt") as fh:
            fh.readline()
            for line in fh:
                p = line.strip().split()
                if p:
                    parent[p[0]] = p[1]
                    children[p[0]] = p[2:] if len(p) > 2 else []

        def get_leaves(u):
            if not children[u]:
                return [u]
            res = []
            for c in children[u]:
                res.extend(get_leaves(c))
            return res

        fml_seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(ORIG_ASR / f"{clade}_outFile_seq_marginal.txt"), "fasta")}
        fastml_n1_seqs[clade] = fml_seqs

        # Selected named nodes matching Figs. 3 & 7
        target_nodes = {
            "Embeco": [("N1", "AncEmbeco"), ("N2", "AncEqCoV"), ("N8", "AncOC43+Rodent"), ("N9", "AncOC43"), ("N22", "AncRodent"), ("N24", "AncGrimso"), ("N25", "AncHKU24"), ("N34", "AncMHV")],
            "Merbeco": [("N1", "AncMerbeco"), ("N2", "AncHKU4+HKU5"), ("N3", "AncHKU5"), ("N5", "AncHKU4"), ("N9", "AncMERS+Euro+HKU25"), ("N13", "AncMERS"), ("N16", "AncHKU25"), ("N25", "AncEuro")],
            "RVA": [("N1", "AncRVA"), ("N2", "AncRVA_noNC040408"), ("N3", "AncRVA_core"), ("N4", "AncRVA_CladeA"), ("N19", "AncRVA_CladeB")],
            "RVBG": [("N1", "AncRVBG"), ("N2", "AncRVG"), ("N3", "AncRVG_Waterbird"), ("N4", "AncRVG_Chicken"), ("N9", "AncRVB"), ("N10", "AncRVB_Clade1"), ("N16", "AncRVB_Clade2"), ("N17", "AncRVB_Bovine"), ("N20", "AncRVB_Human")],
            "ToV": [("N1", "AncToV"), ("N2", "AncToV_noAntelope"), ("N3", "AncToV_BerneBreV"), ("N6", "AncToV_AsianPToV_BToV")],
        }[clade]
        for nid, label in target_nodes:
            vleaves = frozenset(l for l in get_leaves(nid) if "NM_018747" not in l)
            fastml_named_clades[clade][label] = (nid, vleaves)

    summary_rows = []
    trajectory_rows = []
    pulled_site_rows = []
    full_metadata = {"track1_deposited_aln": {}, "track2_denovo_2vfk": {}}

    # ==================================================================
    # RUN TRACK I (Deposited Clade Alignments) & TRACK II (De Novo Full 2VFK)
    # ==================================================================
    for clade in CLADES:
        print(f"\n==================== CLADE: {clade} ====================")
        dep_recs = list(SeqIO.parse(str(ORIG_PHYLO / f"{clade}_AKAP.fasta"), "fasta"))
        akap_rec = [r for r in dep_recs if "NM_018747" in r.id][0]
        viral_dep_recs = [r for r in dep_recs if r.id != akap_rec.id]
        akap_id = akap_rec.id

        # --------------------------------------------------------------
        # TRACK I: Deposited Alignment Columns (cleaned 'X'/'*' -> '-')
        # --------------------------------------------------------------
        t1_dir = IQT_DIR / "track1_dep_aln" / clade
        t1_dir.mkdir(parents=True, exist_ok=True)

        dep_all_seqs = {r.id: clean_for_iqtree(str(r.seq)) for r in dep_recs}
        dep_viral_seqs = {r.id: clean_for_iqtree(str(r.seq)) for r in viral_dep_recs}
        dep_akap_seq = dep_all_seqs[akap_id]
        dep_len = len(dep_akap_seq)

        # Valid scoring columns in Track I: where NM_018747 is real AA AND >=50% of viral tips are real AA
        dep_valid_cols = [
            c
            for c in range(dep_len)
            if dep_akap_seq[c] not in BAD_CHARS
            and sum(1 for v in dep_viral_seqs.values() if v[c] not in BAD_CHARS) >= 0.5 * len(dep_viral_seqs)
        ]
        # Also track valid columns EXCLUDING the manually grafted N-term ADD/ADQ/PKYF in RVA/RVBG/ToV!
        manual_graft_cols_0idx = {
            "Embeco": set(),
            "Merbeco": set(),
            "RVA": {0, 1, 2},        # manually prepended ADD
            "RVBG": {0, 1, 2, 4},    # manually prepended ADD + N->K in PKYF
            "ToV": {4, 5, 6},        # XXXXADQ... -> cols 4,5,6 are manually prepended ADQ!
        }[clade]
        dep_valid_cols_nograft = [c for c in dep_valid_cols if c not in manual_graft_cols_0idx]

        # Arm A1: IQ-TREE 3 -m MFP -asr WITH NM_018747
        a1_fa = t1_dir / "A1_with_NM018747.fa"
        write_fasta(dep_all_seqs, a1_fa)
        a1_pre = run_iqtree3(["-s", str(a1_fa), "-st", "AA", "-m", "MFP", "-asr"], t1_dir / "A1_with_NM018747")
        a1_model, a1_fixed_model, a1_logl = parse_iqtree_model_and_params(a1_pre.with_suffix(".iqtree"))
        a1_states = parse_iqtree_state(a1_pre.with_suffix(".state"), max_site=dep_len)
        a1_tree, a1_root, (a1_L, a1_R), (a1_blL, a1_blR), a1_node_desc = get_labeled_tree_bipartitions(
            a1_pre.with_suffix(".treefile"), outgroup_label=akap_id
        )
        a1_root_seq = build_node_seq(a1_states, a1_root, dep_len)
        frac_L_a1 = a1_blL / (a1_blL + a1_blR)

        # Arm B1_FixedTopo: EXACT same viral topology from A1, WITHOUT NM_018747!
        b1_v_fa = t1_dir / "B1_viral_only.fa"
        write_fasta(dep_viral_seqs, b1_v_fa)
        # Prune NM_018747 from A1 treefile to get exact unrooted viral topology
        v_topo_tree = dendropy.Tree.get(
            path=str(a1_pre.with_suffix(".treefile")), schema="newick", preserve_underscores=True, rooting="force-unrooted"
        )
        v_topo_tree.prune_taxa_with_labels([akap_id])
        for nd in v_topo_tree.preorder_node_iter():
            if nd.is_internal():
                nd.label = None
        b1_topo_nwk = t1_dir / "B1_fixed_viral_topo.nwk"
        b1_topo_nwk.write_text(tree_to_unquoted_newick(v_topo_tree) + "\n")

        b1_base_pre = run_iqtree3(
            ["-s", str(b1_v_fa), "-st", "AA", "-te", str(b1_topo_nwk), "-m", a1_model, "-asr"],
            t1_dir / "B1_fixed_base",
        )
        b1_model, b1_fixed_model, b1_logl = parse_iqtree_model_and_params(b1_base_pre.with_suffix(".iqtree"))
        b1_base_states = parse_iqtree_state(b1_base_pre.with_suffix(".state"), max_site=dep_len)

        # Reconstruct exact basal viral split (a1_L | a1_R) via zero-info __ROOT_PROBE__ (at proportional A1 root fraction AND 50/50)!
        probed_nwk_prop = make_probed_newick_at_split(b1_base_pre.with_suffix(".treefile"), a1_L, a1_R, frac_left=frac_L_a1)
        b1_states, b1_root, _, b1_node_desc, b1_probe_err, b1_nver = run_probed_viral_asr(
            dep_viral_seqs, probed_nwk_prop, b1_fixed_model, b1_base_states, b1_base_pre.with_suffix(".treefile"), t1_dir / "B1_fixed_probed"
        )
        b1_root_seq = build_node_seq(b1_states, b1_root, dep_len)

        # Also check 50/50 split on exact same basal branch as sensitivity check!
        probed_nwk_5050 = make_probed_newick_at_split(b1_base_pre.with_suffix(".treefile"), a1_L, a1_R, frac_left=0.5)
        b1_5050_states, b1_5050_root, _, _, _, _ = run_probed_viral_asr(
            dep_viral_seqs, probed_nwk_5050, b1_fixed_model, b1_base_states, b1_base_pre.with_suffix(".treefile"), t1_dir / "B1_fixed_probed_5050"
        )
        b1_5050_root_seq = build_node_seq(b1_5050_states, b1_5050_root, dep_len)

        # Arm B1_FreeMidpoint: Completely unconstrained viral-only MFP + midpoint root!
        b1_free_base_pre = run_iqtree3(["-s", str(b1_v_fa), "-st", "AA", "-m", "MFP", "-asr"], t1_dir / "B1_free_base")
        b1f_model, b1f_fixed_model, b1f_logl = parse_iqtree_model_and_params(b1_free_base_pre.with_suffix(".iqtree"))
        b1f_base_states = parse_iqtree_state(b1_free_base_pre.with_suffix(".state"), max_site=dep_len)
        probed_nwk_mid, (mid_L, mid_R) = make_probed_newick_at_midpoint(b1_free_base_pre.with_suffix(".treefile"))
        b1f_states, b1f_root, _, b1f_node_desc, b1f_probe_err, b1f_nver = run_probed_viral_asr(
            dep_viral_seqs, probed_nwk_mid, b1f_fixed_model, b1f_base_states, b1_free_base_pre.with_suffix(".treefile"), t1_dir / "B1_free_probed"
        )
        b1f_root_seq = build_node_seq(b1f_states, b1f_root, dep_len)
        midpoint_matches_akap_split = ({mid_L, mid_R} == {a1_L, a1_R})

        # Compute bootstrap circularity statistics for Track I!
        dep_viral_list = list(dep_viral_seqs.values())
        st_t1_fixed = bootstrap_circularity_stats(a1_root_seq, b1_root_seq, dep_akap_seq, dep_viral_list, dep_valid_cols, rng)
        st_t1_fixed_5050 = bootstrap_circularity_stats(a1_root_seq, b1_5050_root_seq, dep_akap_seq, dep_viral_list, dep_valid_cols, rng)
        st_t1_free = bootstrap_circularity_stats(a1_root_seq, b1f_root_seq, dep_akap_seq, dep_viral_list, dep_valid_cols, rng)
        st_t1_nograft = bootstrap_circularity_stats(a1_root_seq, b1_root_seq, dep_akap_seq, dep_viral_list, dep_valid_cols_nograft, rng)

        # Also score Deposited FastML N1 on exact same dep_valid_cols (aligning Merbeco 337->314 by non-X NM_018747!)
        fml_n1 = fastml_n1_seqs[clade]["N1"]
        fml_ak = fastml_n1_seqs[clade]["NM_018747_-_Akap7_FL"]
        fml_pairs = [(a, b) for a, b in zip(fml_n1, fml_ak) if a not in BAD_CHARS and b not in BAD_CHARS]
        fml_n1_id = round(100.0 * sum(a == b for a, b in fml_pairs) / len(fml_pairs), 2)

        print(
            f"  [Track I DepAln] Model={a1_model} | valid={len(dep_valid_cols)}aa | Midpt==AKAPsplit: {midpoint_matches_akap_split} | "
            f"ProbeMaxErr={max(b1_probe_err, b1f_probe_err):.2e}"
        )
        print(
            f"    FastML_N1={fml_n1_id:5.1f}% | A1(WithNM018747)={st_t1_fixed['id_A_pct']:5.1f}% | "
            f"B1_Fixed={st_t1_fixed['id_B_pct']:5.1f}% (50/50={st_t1_fixed_5050['id_B_pct']:5.1f}%) | "
            f"B1_FreeMid={st_t1_free['id_B_pct']:5.1f}% | Extant={st_t1_fixed['id_extant_site_mean_pct']:5.1f}%"
        )
        print(
            f"    TotalGain={st_t1_fixed['delta_total_pct']:+5.1f}pp | Genuine={st_t1_fixed['delta_genuine_pct']:+5.1f}pp | "
            f"PurePull={st_t1_fixed['delta_pull_pct']:+5.1f}pp (95%CI {st_t1_fixed['delta_pull_ci95']}, "
            f"n10={st_t1_fixed['n_10_pulled_to_AKAP']} vs n01={st_t1_fixed['n_01_viral_only_matched_AKAP']}, McNemar p={st_t1_fixed['mcnemar_p']:.3e}, "
            f"PullShare={st_t1_fixed['pull_share_of_total_pct']}%)"
        )

        # Record EVERY pulled site in Track I (A1 == NM_018747 != B1_Fixed)
        for c in dep_valid_cols:
            aa_ak = dep_akap_seq[c]
            aa_a1, pp_a1, _ = a1_states[a1_root][c + 1]
            aa_b1, pp_b1, pvec_b1 = b1_states[b1_root][c + 1]
            if (aa_a1 == aa_ak and aa_b1 != aa_ak) or (aa_b1 == aa_ak and aa_a1 != aa_ak):
                tip_counts = Counter(v[c] for v in dep_viral_seqs.values() if v[c] not in BAD_CHARS)
                top3_tips = ";".join(f"{k}:{cnt}" for k, cnt in tip_counts.most_common(4))
                # Split tip counts by basal left vs right subclade!
                l_cnt = Counter(dep_viral_seqs[t][c] for t in a1_L if dep_viral_seqs[t][c] not in BAD_CHARS).most_common(2)
                r_cnt = Counter(dep_viral_seqs[t][c] for t in a1_R if dep_viral_seqs[t][c] not in BAD_CHARS).most_common(2)
                pulled_site_rows.append({
                    "track": "TrackI_DepositedAln",
                    "clade": clade,
                    "aln_col_1idx": c + 1,
                    "direction": "PULLED_TO_AKAP" if aa_a1 == aa_ak else "VIRAL_ONLY_MATCHED_AKAP",
                    "akap_aa": aa_ak,
                    "with_akap_aa": aa_a1,
                    "with_akap_pp": round(pp_a1, 4),
                    "viral_only_aa": aa_b1,
                    "viral_only_pp": round(pp_b1, 4),
                    "viral_only_pp_of_akap_aa": round(float(pvec_b1[AA_ORDER.index(aa_ak)]), 4),
                    "is_manual_graft_col": int(c in manual_graft_cols_0idx),
                    "basal_left_top2": ";".join(f"{k}:{n}" for k, n in l_cnt),
                    "basal_right_top2": ";".join(f"{k}:{n}" for k, n in r_cnt),
                    "all_viral_top4": top3_tips,
                })

        # Record summary rows for Track I
        for arm_cmp, st_obj, alt_name in [
            ("A1_WithNM018747_vs_B1_ViralOnly_FixedTopo", st_t1_fixed, "B1_FixedTopo"),
            ("A1_WithNM018747_vs_B1_ViralOnly_FixedTopo_5050", st_t1_fixed_5050, "B1_FixedTopo_5050"),
            ("A1_WithNM018747_vs_B1_ViralOnly_FreeMidpoint", st_t1_free, "B1_FreeMidpoint"),
            ("A1_WithNM018747_vs_B1_FixedTopo_NoManualGraft", st_t1_nograft, "B1_FixedTopo_NoGraft"),
        ]:
            summary_rows.append({
                "track": "TrackI_DepositedAln",
                "clade": clade,
                "reference_scored": "Deposited_NM018747",
                "comparison": arm_cmp,
                "model_with_akap": a1_model,
                "model_viral_only": b1f_model if "Free" in arm_cmp else b1_model,
                "midpoint_matches_akap_split": int(midpoint_matches_akap_split),
                "fastml_N1_id_pct": fml_n1_id,
                "n_sites": st_obj["n_sites"],
                "id_with_akap_pct": st_obj["id_A_pct"],
                "id_with_akap_ci95_lo": st_obj["id_A_ci95"][0],
                "id_with_akap_ci95_hi": st_obj["id_A_ci95"][1],
                "id_viral_only_pct": st_obj["id_B_pct"],
                "id_viral_only_ci95_lo": st_obj["id_B_ci95"][0],
                "id_viral_only_ci95_hi": st_obj["id_B_ci95"][1],
                "id_extant_mean_pct": st_obj["id_extant_site_mean_pct"],
                "id_extant_tip_sd_pct": st_obj["id_extant_tip_sd_pct"],
                "delta_total_pct": st_obj["delta_total_pct"],
                "delta_total_ci95_lo": st_obj["delta_total_ci95"][0],
                "delta_total_ci95_hi": st_obj["delta_total_ci95"][1],
                "delta_genuine_pct": st_obj["delta_genuine_pct"],
                "delta_genuine_ci95_lo": st_obj["delta_genuine_ci95"][0],
                "delta_genuine_ci95_hi": st_obj["delta_genuine_ci95"][1],
                "delta_pull_pct": st_obj["delta_pull_pct"],
                "delta_pull_ci95_lo": st_obj["delta_pull_ci95"][0],
                "delta_pull_ci95_hi": st_obj["delta_pull_ci95"][1],
                "pull_share_of_total_pct": st_obj["pull_share_of_total_pct"],
                "n_10_pulled_to_AKAP": st_obj["n_10_pulled_to_AKAP"],
                "n_01_viral_only_matched": st_obj["n_01_viral_only_matched_AKAP"],
                "mcnemar_p": f"{st_obj['mcnemar_p']:.4e}",
            })

        # Track node trajectories across named clades in Track I (A1 vs B1_Fixed vs FastML vs Extant)
        desc_to_a1 = {v: k for k, v in a1_node_desc.items()}
        desc_to_b1 = {v: k for k, v in b1_node_desc.items()}
        desc_to_b1f = {v: k for k, v in b1f_node_desc.items()}

        for nlabel, (fml_nid, target_leaves) in fastml_named_clades[clade].items():
            # Score FastML node on FastML non-X paired columns
            fn_seq = fastml_n1_seqs[clade][fml_nid]
            fp = [(a, b) for a, b in zip(fn_seq, fml_ak) if a not in BAD_CHARS and b not in BAD_CHARS]
            fml_id = round(100.0 * sum(a == b for a, b in fp) / len(fp), 2) if fp else ""

            def score_matched(desc_map, st_dict):
                if target_leaves in desc_map:
                    nd = desc_map[target_leaves]
                    s = build_node_seq(st_dict, nd, dep_len)
                    # Restrict to dep_valid_cols where >=50% of target_leaves are non-gap
                    vcols = [
                        c for c in dep_valid_cols
                        if sum(1 for t in target_leaves if dep_viral_seqs[t][c] not in BAD_CHARS) >= 0.5 * len(target_leaves)
                    ]
                    if not vcols:
                        return "", ""
                    return nd, round(100.0 * sum(s[c] == dep_akap_seq[c] for c in vcols) / len(vcols), 2)
                return "", ""

            a1_nd, a1_id = score_matched(desc_to_a1, a1_states)
            b1_nd, b1_id = score_matched(desc_to_b1, b1_states)
            b1f_nd, b1f_id = score_matched(desc_to_b1f, b1f_states)

            # Extant mean of leaves inside this subclade
            sub_ext_ids = []
            for t in target_leaves:
                vs = dep_viral_seqs[t]
                p = [1 if vs[c] == dep_akap_seq[c] else 0 for c in dep_valid_cols if vs[c] not in BAD_CHARS]
                if p:
                    sub_ext_ids.append(100.0 * sum(p) / len(p))

            trajectory_rows.append({
                "track": "TrackI_DepositedAln",
                "clade": clade,
                "named_ancestor": nlabel,
                "fastml_node": fml_nid,
                "n_viral_leaves": len(target_leaves),
                "is_clade_root": int(fml_nid == "N1"),
                "fastml_id_pct": fml_id,
                "iqtree_with_akap_node": a1_nd,
                "iqtree_with_akap_id_pct": a1_id,
                "iqtree_viral_only_fixed_node": b1_nd,
                "iqtree_viral_only_fixed_id_pct": b1_id,
                "iqtree_viral_only_free_node": b1f_nd,
                "iqtree_viral_only_free_id_pct": b1f_id,
                "descendant_extant_mean_id_pct": round(float(np.mean(sub_ext_ids)), 2) if sub_ext_ids else "",
                "pull_delta_fixed_pct": round(a1_id - b1_id, 2) if (a1_id != "" and b1_id != "") else "",
            })

        full_metadata["track1_deposited_aln"][clade] = {
            "n_viral": len(dep_viral_seqs),
            "aln_cols": dep_len,
            "valid_scoring_cols": len(dep_valid_cols),
            "A1_model": a1_model,
            "A1_fixed_model": a1_fixed_model,
            "A1_logL": a1_logl,
            "A1_basal_split_sizes": [len(a1_L), len(a1_R)],
            "A1_basal_branch_lengths": [round(a1_blL, 5), round(a1_blR, 5)],
            "B1_fixed_model": b1_model,
            "B1_fixed_probe_max_pp_err": round(b1_probe_err, 6),
            "B1_fixed_probe_nodes_verified": b1_nver,
            "B1_free_model": b1f_model,
            "B1_free_midpoint_split_sizes": [len(mid_L), len(mid_R)],
            "midpoint_matches_AKAP_split": midpoint_matches_akap_split,
            "B1_free_probe_max_pp_err": round(b1f_probe_err, 6),
        }

        # --------------------------------------------------------------
        # TRACK II: Clean De Novo MAFFT-L-INS-i Alignment + Full 205-aa 2VFK
        #           (NO unequal slicing, NO manual ADD/ADQ/PKYF!)
        # --------------------------------------------------------------
        t2_dir = IQT_DIR / "track2_denovo_2vfk" / clade
        t2_dir.mkdir(parents=True, exist_ok=True)

        clean_viral_unaligned = {r.id: strip_clean(str(r.seq)) for r in viral_dep_recs}
        mafft_in = {"__2VFK_205__": seq_2vfk}
        mafft_in.update(clean_viral_unaligned)
        dn_aln = run_mafft_linsi(mafft_in)

        dn_2vfk_seq = dn_aln["__2VFK_205__"]
        dn_len = len(dn_2vfk_seq)
        dn_viral_seqs = {k: dn_aln[k] for k in clean_viral_unaligned}

        # Construct 1-to-1 aligned Mouse & Human 205-aa references on exact same columns as 2VFK!
        dn_mouse_chars, dn_human_chars = [], []
        col_to_pos205 = {}
        p205 = 0
        for ci, ch in enumerate(dn_2vfk_seq):
            if ch != "-":
                p205 += 1
                col_to_pos205[ci] = p205
                dn_mouse_chars.append(seq_mouse[p205 - 1])
                dn_human_chars.append(seq_human[p205 - 1])
            else:
                dn_mouse_chars.append("-")
                dn_human_chars.append("-")
        assert p205 == 205
        dn_mouse_seq = "".join(dn_mouse_chars)
        dn_human_seq = "".join(dn_human_chars)

        # Valid scoring columns in Track II: where 2VFK is non-gap AND >=50% of viral tips are non-gap
        dn_valid_cols = [
            c
            for c in range(dn_len)
            if dn_2vfk_seq[c] not in BAD_CHARS
            and sum(1 for v in dn_viral_seqs.values() if v[c] not in BAD_CHARS) >= 0.5 * len(dn_viral_seqs)
        ]
        dn_core_cols = [c for c in dn_valid_cols if col_to_pos205.get(c) in core_5a_pos205]

        # Arm A2: IQ-TREE 3 -m MFP -asr WITH full-length 205-aa 2VFK
        a2_fa = t2_dir / "A2_with_2VFK.fa"
        write_fasta(dn_aln, a2_fa)
        a2_pre = run_iqtree3(["-s", str(a2_fa), "-st", "AA", "-m", "MFP", "-asr"], t2_dir / "A2_with_2VFK")
        a2_model, a2_fixed_model, a2_logl = parse_iqtree_model_and_params(a2_pre.with_suffix(".iqtree"))
        a2_states = parse_iqtree_state(a2_pre.with_suffix(".state"), max_site=dn_len)
        a2_tree, a2_root, (a2_L, a2_R), (a2_blL, a2_blR), a2_node_desc = get_labeled_tree_bipartitions(
            a2_pre.with_suffix(".treefile"), outgroup_label="__2VFK_205__"
        )
        a2_root_seq = build_node_seq(a2_states, a2_root, dn_len)
        frac_L_a2 = a2_blL / (a2_blL + a2_blR)

        # Arm B2_FixedTopo: exact same de novo alignment & viral topology WITHOUT 2VFK!
        b2_v_fa = t2_dir / "B2_viral_only.fa"
        write_fasta(dn_viral_seqs, b2_v_fa)
        v2_topo_tree = dendropy.Tree.get(
            path=str(a2_pre.with_suffix(".treefile")), schema="newick", preserve_underscores=True, rooting="force-unrooted"
        )
        v2_topo_tree.prune_taxa_with_labels(["__2VFK_205__"])
        for nd in v2_topo_tree.preorder_node_iter():
            if nd.is_internal():
                nd.label = None
        b2_topo_nwk = t2_dir / "B2_fixed_viral_topo.nwk"
        b2_topo_nwk.write_text(tree_to_unquoted_newick(v2_topo_tree) + "\n")

        b2_base_pre = run_iqtree3(
            ["-s", str(b2_v_fa), "-st", "AA", "-te", str(b2_topo_nwk), "-m", a2_model, "-asr"],
            t2_dir / "B2_fixed_base",
        )
        b2_model, b2_fixed_model, b2_logl = parse_iqtree_model_and_params(b2_base_pre.with_suffix(".iqtree"))
        b2_base_states = parse_iqtree_state(b2_base_pre.with_suffix(".state"), max_site=dn_len)
        probed_nwk_2 = make_probed_newick_at_split(b2_base_pre.with_suffix(".treefile"), a2_L, a2_R, frac_left=frac_L_a2)
        b2_states, b2_root, _, b2_node_desc, b2_probe_err, b2_nver = run_probed_viral_asr(
            dn_viral_seqs, probed_nwk_2, b2_fixed_model, b2_base_states, b2_base_pre.with_suffix(".treefile"), t2_dir / "B2_fixed_probed"
        )
        b2_root_seq = build_node_seq(b2_states, b2_root, dn_len)

        # Arm B2_FreeMidpoint: completely unconstrained viral-only MFP + midpoint root on de novo alignment!
        b2f_base_pre = run_iqtree3(["-s", str(b2_v_fa), "-st", "AA", "-m", "MFP", "-asr"], t2_dir / "B2_free_base")
        b2f_model, b2f_fixed_model, b2f_logl = parse_iqtree_model_and_params(b2f_base_pre.with_suffix(".iqtree"))
        b2f_base_states = parse_iqtree_state(b2f_base_pre.with_suffix(".state"), max_site=dn_len)
        probed_nwk_2mid, (mid2_L, mid2_R) = make_probed_newick_at_midpoint(b2f_base_pre.with_suffix(".treefile"))
        b2f_states, b2f_root, _, b2f_node_desc, b2f_probe_err, b2f_nver = run_probed_viral_asr(
            dn_viral_seqs, probed_nwk_2mid, b2f_fixed_model, b2f_base_states, b2f_base_pre.with_suffix(".treefile"), t2_dir / "B2_free_probed"
        )
        b2f_root_seq = build_node_seq(b2f_states, b2f_root, dn_len)
        mid2_matches_2vfk = ({mid2_L, mid2_R} == {a2_L, a2_R})

        dn_viral_list = list(dn_viral_seqs.values())
        for ref_label, ref_s in [
            ("2VFK_Rat_205aa", dn_2vfk_seq),
            ("Mouse_NP061217_205aa", dn_mouse_seq),
            ("Human_NP057461_205aa", dn_human_seq),
        ]:
            st_f = bootstrap_circularity_stats(a2_root_seq, b2_root_seq, ref_s, dn_viral_list, dn_valid_cols, rng)
            st_m = bootstrap_circularity_stats(a2_root_seq, b2f_root_seq, ref_s, dn_viral_list, dn_valid_cols, rng)
            for arm_cmp, st_obj in [
                ("A2_WithFull2VFK_vs_B2_ViralOnly_FixedTopo", st_f),
                ("A2_WithFull2VFK_vs_B2_ViralOnly_FreeMidpoint", st_m),
            ]:
                summary_rows.append({
                    "track": "TrackII_DeNovo_Full2VFK",
                    "clade": clade,
                    "reference_scored": ref_label,
                    "comparison": arm_cmp,
                    "model_with_akap": a2_model,
                    "model_viral_only": b2f_model if "Free" in arm_cmp else b2_model,
                    "midpoint_matches_akap_split": int(mid2_matches_2vfk),
                    "fastml_N1_id_pct": "",
                    "n_sites": st_obj["n_sites"],
                    "id_with_akap_pct": st_obj["id_A_pct"],
                    "id_with_akap_ci95_lo": st_obj["id_A_ci95"][0],
                    "id_with_akap_ci95_hi": st_obj["id_A_ci95"][1],
                    "id_viral_only_pct": st_obj["id_B_pct"],
                    "id_viral_only_ci95_lo": st_obj["id_B_ci95"][0],
                    "id_viral_only_ci95_hi": st_obj["id_B_ci95"][1],
                    "id_extant_mean_pct": st_obj["id_extant_site_mean_pct"],
                    "id_extant_tip_sd_pct": st_obj["id_extant_tip_sd_pct"],
                    "delta_total_pct": st_obj["delta_total_pct"],
                    "delta_total_ci95_lo": st_obj["delta_total_ci95"][0],
                    "delta_total_ci95_hi": st_obj["delta_total_ci95"][1],
                    "delta_genuine_pct": st_obj["delta_genuine_pct"],
                    "delta_genuine_ci95_lo": st_obj["delta_genuine_ci95"][0],
                    "delta_genuine_ci95_hi": st_obj["delta_genuine_ci95"][1],
                    "delta_pull_pct": st_obj["delta_pull_pct"],
                    "delta_pull_ci95_lo": st_obj["delta_pull_ci95"][0],
                    "delta_pull_ci95_hi": st_obj["delta_pull_ci95"][1],
                    "pull_share_of_total_pct": st_obj["pull_share_of_total_pct"],
                    "n_10_pulled_to_AKAP": st_obj["n_10_pulled_to_AKAP"],
                    "n_01_viral_only_matched": st_obj["n_01_viral_only_matched_AKAP"],
                    "mcnemar_p": f"{st_obj['mcnemar_p']:.4e}",
                })
            if ref_label == "2VFK_Rat_205aa":
                print(
                    f"  [Track II DeNovo 2VFK] Model={a2_model} | valid={len(dn_valid_cols)}aa | Midpt==2VFKsplit: {mid2_matches_2vfk} | "
                    f"ProbeMaxErr={max(b2_probe_err, b2f_probe_err):.2e}"
                )
                print(
                    f"    A2(With2VFK)={st_f['id_A_pct']:5.1f}% | B2_Fixed={st_f['id_B_pct']:5.1f}% | "
                    f"B2_FreeMid={st_m['id_B_pct']:5.1f}% | Extant={st_f['id_extant_site_mean_pct']:5.1f}% | "
                    f"TotalGain={st_f['delta_total_pct']:+5.1f}pp | Genuine={st_f['delta_genuine_pct']:+5.1f}pp | "
                    f"PurePull={st_f['delta_pull_pct']:+5.1f}pp (n10={st_f['n_10_pulled_to_AKAP']} vs n01={st_f['n_01_viral_only_matched_AKAP']}, p={st_f['mcnemar_p']:.3e}, share={st_f['pull_share_of_total_pct']}%)"
                )

        # Record pulled sites in Track II (A2 == 2VFK != B2_Fixed)
        for c in dn_valid_cols:
            aa_ak = dn_2vfk_seq[c]
            aa_a2, pp_a2, _ = a2_states[a2_root][c + 1]
            aa_b2, pp_b2, pvec_b2 = b2_states[b2_root][c + 1]
            if (aa_a2 == aa_ak and aa_b2 != aa_ak) or (aa_b2 == aa_ak and aa_a2 != aa_ak):
                tip_counts = Counter(v[c] for v in dn_viral_seqs.values() if v[c] not in BAD_CHARS)
                l_cnt = Counter(dn_viral_seqs[t][c] for t in a2_L if dn_viral_seqs[t][c] not in BAD_CHARS).most_common(2)
                r_cnt = Counter(dn_viral_seqs[t][c] for t in a2_R if dn_viral_seqs[t][c] not in BAD_CHARS).most_common(2)
                pulled_site_rows.append({
                    "track": "TrackII_DeNovo_Full2VFK",
                    "clade": clade,
                    "aln_col_1idx": c + 1,
                    "direction": "PULLED_TO_AKAP" if aa_a2 == aa_ak else "VIRAL_ONLY_MATCHED_AKAP",
                    "akap_aa": aa_ak,
                    "with_akap_aa": aa_a2,
                    "with_akap_pp": round(pp_a2, 4),
                    "viral_only_aa": aa_b2,
                    "viral_only_pp": round(pp_b2, 4),
                    "viral_only_pp_of_akap_aa": round(float(pvec_b2[AA_ORDER.index(aa_ak)]), 4),
                    "is_manual_graft_col": 0,
                    "basal_left_top2": ";".join(f"{k}:{n}" for k, n in l_cnt),
                    "basal_right_top2": ";".join(f"{k}:{n}" for k, n in r_cnt),
                    "all_viral_top4": ";".join(f"{k}:{cnt}" for k, cnt in tip_counts.most_common(4)),
                })

        # Track node trajectories in Track II (vs 2VFK_Rat_205aa)
        desc_to_a2 = {v: k for k, v in a2_node_desc.items()}
        desc_to_b2 = {v: k for k, v in b2_node_desc.items()}
        desc_to_b2f = {v: k for k, v in b2f_node_desc.items()}
        for nlabel, (fml_nid, target_leaves) in fastml_named_clades[clade].items():
            def score_matched2(desc_map, st_dict):
                if target_leaves in desc_map:
                    nd = desc_map[target_leaves]
                    s = build_node_seq(st_dict, nd, dn_len)
                    vcols = [
                        c for c in dn_valid_cols
                        if sum(1 for t in target_leaves if dn_viral_seqs[t][c] not in BAD_CHARS) >= 0.5 * len(target_leaves)
                    ]
                    if not vcols:
                        return "", ""
                    return nd, round(100.0 * sum(s[c] == dn_2vfk_seq[c] for c in vcols) / len(vcols), 2)
                return "", ""

            a2_nd, a2_id = score_matched2(desc_to_a2, a2_states)
            b2_nd, b2_id = score_matched2(desc_to_b2, b2_states)
            b2f_nd, b2f_id = score_matched2(desc_to_b2f, b2f_states)
            sub_ext_ids = []
            for t in target_leaves:
                vs = dn_viral_seqs[t]
                p = [1 if vs[c] == dn_2vfk_seq[c] else 0 for c in dn_valid_cols if vs[c] not in BAD_CHARS]
                if p:
                    sub_ext_ids.append(100.0 * sum(p) / len(p))
            trajectory_rows.append({
                "track": "TrackII_DeNovo_Full2VFK",
                "clade": clade,
                "named_ancestor": nlabel,
                "fastml_node": fml_nid,
                "n_viral_leaves": len(target_leaves),
                "is_clade_root": int(fml_nid == "N1"),
                "fastml_id_pct": "",
                "iqtree_with_akap_node": a2_nd,
                "iqtree_with_akap_id_pct": a2_id,
                "iqtree_viral_only_fixed_node": b2_nd,
                "iqtree_viral_only_fixed_id_pct": b2_id,
                "iqtree_viral_only_free_node": b2f_nd,
                "iqtree_viral_only_free_id_pct": b2f_id,
                "descendant_extant_mean_id_pct": round(float(np.mean(sub_ext_ids)), 2) if sub_ext_ids else "",
                "pull_delta_fixed_pct": round(a2_id - b2_id, 2) if (a2_id != "" and b2_id != "") else "",
            })

        full_metadata["track2_denovo_2vfk"][clade] = {
            "n_viral": len(dn_viral_seqs),
            "aln_cols": dn_len,
            "valid_scoring_cols": len(dn_valid_cols),
            "core_5A_scoring_cols": len(dn_core_cols),
            "A2_model": a2_model,
            "A2_fixed_model": a2_fixed_model,
            "A2_logL": a2_logl,
            "A2_basal_split_sizes": [len(a2_L), len(a2_R)],
            "A2_basal_branch_lengths": [round(a2_blL, 5), round(a2_blR, 5)],
            "B2_fixed_model": b2_model,
            "B2_fixed_probe_max_pp_err": round(b2_probe_err, 6),
            "B2_fixed_probe_nodes_verified": b2_nver,
            "B2_free_model": b2f_model,
            "B2_free_midpoint_split_sizes": [len(mid2_L), len(mid2_R)],
            "midpoint_matches_2VFK_split": mid2_matches_2vfk,
            "B2_free_probe_max_pp_err": round(b2f_probe_err, 6),
        }

    # Write all CSV & JSON outputs
    with open(OUT_DIR / "ws2_3_circularity_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    with open(OUT_DIR / "ws2_3_node_trajectories.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(trajectory_rows[0].keys()))
        w.writeheader()
        w.writerows(trajectory_rows)

    with open(OUT_DIR / "ws2_3_pulled_sites.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pulled_site_rows[0].keys()))
        w.writeheader()
        w.writerows(pulled_site_rows)

    with open(OUT_DIR / "ws2_3_circularity_full.json", "w") as fh:
        json.dump(full_metadata, fh, indent=2)

    print(f"\n[DONE] Saved all WS2-3 ASR circularity outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
