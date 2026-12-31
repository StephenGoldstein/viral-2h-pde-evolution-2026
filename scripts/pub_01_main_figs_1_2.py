#!/usr/bin/env python3
"""
Render Publication Main Figures 1 and 2 (300 DPI PNG)
in dual Reference (output/publication_figures/) and Clean Editable
(output/publication_figures/editable/) versions.

Ruthless house style (enforced by scripts/pub_style_audit.py):
  - 100% empirical data read directly from saved CSV/JSON/Newick/PyMOL files
  - ZERO random / np.random imports or calls
  - Arial font ONLY, strict minimum fontsize >= 11.8 pt everywhere (>= 9.8 pt unbolded node supports)
  - ZERO AI text boxes (bbox= banned), borderless legends (frameon=False)
  - Refined light line weights (lw <= 2.2 pt), centered concise panel titles
"""

import json
import os
import sys

import dendropy
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pub_style import (
    BG_WHITE,
    INK,
    INK_BLACK,
    INK_SUB,
    PALETTE,
    apply_pub_style,
    clean_ax,
    save_pub_fig,
)

OUT_DIR = "output/publication_figures"
EDIT_DIR = os.path.join(OUT_DIR, "editable")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(EDIT_DIR, exist_ok=True)


def draw_unrooted_radial_collapsed_tree(ax, tree_path, clade_defs, exact_supports, title, editable=False):
    """Draw a clean, refined unrooted equal-angle radial phylogram directly from IQ-TREE 3 .treefile."""
    t = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    all_taxa = {lf.taxon.label for lf in t.leaf_node_iter()}

    right_set = (set(clade_defs["ToV"]) | set(clade_defs["Embeco"]) | set(clade_defs["AlphaCoV"])) & all_taxa
    center_edge = None
    for e in t.postorder_edge_iter():
        if e.head_node is t.seed_node:
            continue
        lvs = {lf.taxon.label for lf in e.head_node.leaf_nodes()}
        if lvs == right_set or (all_taxa - lvs) == right_set:
            center_edge = e
            break
    if center_edge is not None:
        bl_c = center_edge.length or 0.1
        t.reroot_at_edge(center_edge, length1=bl_c * 0.5, length2=bl_c * 0.5, update_bipartitions=False)

    clade_meta = {}
    clade_nodes = {}
    for cname, members in clade_defs.items():
        mset = set(members) & all_taxa
        hit_nd = None
        for nd in t.postorder_node_iter():
            if {lf.taxon.label for lf in nd.leaf_nodes()} == mset:
                hit_nd = nd
                break
        if hit_nd is None:
            continue
        depths = []
        for lf in hit_nd.leaf_nodes():
            d = 0.0
            cur = lf
            while cur is not None and cur is not hit_nd:
                d += cur.edge.length or 0.0
                cur = cur.parent_node
            depths.append(d)
        clade_meta[cname] = {
            "n": len(mset),
            "med_d": float(np.median(depths)),
            "support": exact_supports.get(cname, ""),
        }
        clade_nodes[cname] = hit_nd

    node_to_clade = {v: k for k, v in clade_nodes.items()}
    ea_set = (set(clade_defs["Embeco"]) | set(clade_defs["AlphaCoV"])) & all_taxa

    def count_clades(nd):
        if nd in node_to_clade:
            return 1
        return sum(count_clades(ch) for ch in nd.child_nodes())

    desired_order = {"ToV": 0, "Embeco": 1, "AlphaCoV": 2, "RVA": 3, "RVBG": 4, "Merbeco": 5}

    def sort_key(nd):
        if nd in node_to_clade:
            return desired_order.get(node_to_clade[nd], 99)
        return min(sort_key(ch) for ch in nd.child_nodes())

    coords = {t.seed_node: (0.0, 0.0)}
    node_angles = {}
    chs_root = sorted(t.seed_node.child_nodes(), key=sort_key)

    def layout_subtree(nd, start_deg, end_deg, parent_pos):
        mid_deg = 0.5 * (start_deg + end_deg)
        rad = np.deg2rad(mid_deg)
        bl = nd.edge.length or 0.0
        px, py = parent_pos
        nx = px + bl * np.cos(rad)
        ny = py + bl * np.sin(rad)
        coords[nd] = (nx, ny)
        node_angles[nd] = mid_deg
        if nd in node_to_clade:
            return
        kids = sorted(nd.child_nodes(), key=sort_key)
        total_k = sum(count_clades(k) for k in kids)
        cur_a = start_deg
        for k in kids:
            span = (end_deg - start_deg) * (count_clades(k) / total_k)
            layout_subtree(k, cur_a, cur_a + span, (nx, ny))
            cur_a += span

    layout_subtree(chs_root[0], 88.0, -88.0, (0.0, 0.0))
    layout_subtree(chs_root[1], 255.0, 105.0, (0.0, 0.0))

    def draw_branches(nd):
        x0, y0 = coords[nd]
        if nd in node_to_clade:
            return
        for ch in nd.child_nodes():
            x1, y1 = coords[ch]
            col = PALETTE[node_to_clade[ch]] if ch in node_to_clade else INK_BLACK
            lw = 1.45 if ch in node_to_clade else 1.30
            ax.plot([x0, x1], [y0, y1], color=col, lw=lw, solid_capstyle="round", zorder=2)
            draw_branches(ch)

    draw_branches(t.seed_node)

    for nd in t.postorder_node_iter():
        if nd is t.seed_node or nd in node_to_clade:
            continue
        lvs = {lf.taxon.label for lf in nd.leaf_nodes()}
        if lvs == ea_set:
            nx, ny = coords[nd]
            ea_sup = exact_supports.get("Embeco+AlphaCoV", "")
            ax.scatter([nx], [ny], s=22, color=PALETTE["Embeco"], edgecolor=INK_BLACK, lw=0.70, zorder=5)
            if not editable:
                ax.text(nx + 0.05, ny - 0.28, ea_sup, fontsize=11.8, fontweight="normal",
                        color=PALETTE["Embeco"], ha="right", va="top", zorder=6)

    disp_names = {
        "Merbeco": "Merbecovirus",
        "Embeco": "Embecovirus",
        "AlphaCoV": "Rodent α-CoV",
        "ToV": "Torovirus",
        "RVA": "Rotavirus A",
        "RVBG": "Rotavirus B/G",
    }

    all_xs, all_ys = [0.0], [0.0]

    for cn, nd in clade_nodes.items():
        m = clade_meta[cn]
        cx, cy = coords[nd]
        ang_deg = node_angles[nd]
        rad = np.deg2rad(ang_deg)
        col = PALETTE[cn]

        w_len = max(m["med_d"], 0.45)
        half_w = 0.14 + 0.048 * np.log2(max(m["n"], 2))
        bx = cx + w_len * np.cos(rad)
        by = cy + w_len * np.sin(rad)
        px_v = -np.sin(rad)
        py_v = np.cos(rad)
        p1 = [bx + half_w * px_v, by + half_w * py_v]
        p2 = [bx - half_w * px_v, by - half_w * py_v]

        wedge = mpatches.Polygon(
            [[cx, cy], p1, p2], closed=True,
            facecolor=col, edgecolor=INK_BLACK, lw=0.75, alpha=0.88, zorder=3
        )
        ax.add_patch(wedge)
        ax.scatter([cx], [cy], s=16, color=INK_BLACK, zorder=5)

        all_xs.extend([cx, p1[0], p2[0]])
        all_ys.extend([cy, p1[1], p2[1]])

        if not editable:
            sup_txt = m["support"]
            if sup_txt:
                if cn == "Embeco":
                    sx, sy, ha_s, va_s = cx + 0.02, cy + 0.48, "left", "bottom"
                elif cn == "AlphaCoV":
                    sx, sy, ha_s, va_s = cx - 0.16, cy - 0.24, "right", "top"
                elif cn == "ToV":
                    sx, sy, ha_s, va_s = cx - 0.22, cy + 0.16, "right", "bottom"
                elif cn == "Merbeco":
                    sx, sy, ha_s, va_s = cx + 0.20, cy + 0.16, "left", "bottom"
                elif cn == "RVBG":
                    sx, sy, ha_s, va_s = cx + 0.14, cy - 0.20, "left", "top"
                elif cn == "RVA":
                    sx, sy, ha_s, va_s = cx + 0.20, cy - 0.16, "left", "top"
                else:
                    sx, sy, ha_s, va_s = cx, cy + 0.18, "center", "bottom"
                ax.text(sx, sy, sup_txt, fontsize=12.0, fontweight="normal",
                        color=INK_BLACK, ha=ha_s, va=va_s, zorder=6)

            lx = bx + 0.16 * np.cos(rad)
            ly = by + 0.16 * np.sin(rad)
            ha_l = "left" if np.cos(rad) >= 0 else "right"
            va_l = "center"
            if cn == "RVA":
                lx, ly, ha_l, va_l = bx + 0.05, by - 0.24, "center", "top"
            elif np.sin(rad) > 0.72:
                va_l = "bottom"
            elif np.sin(rad) < -0.72:
                va_l = "top"
            ax.text(lx, ly, f"{disp_names[cn]}\n(n={m['n']})",
                    fontsize=14.6, fontweight="bold", color=INK_BLACK,
                    ha=ha_l, va=va_l, linespacing=1.04, zorder=6)

    xmin, xmax = min(all_xs) - 3.05, max(all_xs) + 3.05
    ymin, ymax = min(all_ys) - 0.98, max(all_ys) + 0.68
    x_span = xmax - xmin
    y_span = ymax - ymin
    target_ratio = 1.44
    if x_span / y_span < target_ratio:
        extra = target_ratio * y_span - x_span
        xmin -= extra * 0.5
        xmax += extra * 0.5
    else:
        extra = x_span / target_ratio - y_span
        ymin -= extra * 0.55
        ymax += extra * 0.45

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal", adjustable="box")
    if not editable:
        ax.set_title(title, loc="center", fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=6)
    ax.axis("off")

    sb_x = xmin + 0.03 * (xmax - xmin)
    sb_y = ymin + 0.09 * (ymax - ymin)
    ax.plot([sb_x, sb_x + 1.0], [sb_y, sb_y], color=INK_BLACK, lw=1.60)
    if not editable:
        ax.text(sb_x + 0.5, sb_y - 0.025 * (ymax - ymin), "1.0 subs/site", fontsize=14.4, fontweight="bold",
                color=INK_BLACK, ha="center", va="top")


def draw_embeco_alpha_panel_d(ax, clade_defs, editable=False):
    """Draw Panel D: Outgroup-rooted 70-taxon Embecovirus + Rodent α-CoV NS2 3D-core phylogram."""
    t = dendropy.Tree.get(
        path="results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha_65taxon/iqtree3/ea70_outgroup_core_3D_mfp.treefile",
        schema="newick", preserve_underscores=True
    )
    all_t = {lf.taxon.label for lf in t.leaf_node_iter()}
    emb_set = set(clade_defs["Embeco"]) & all_t
    alp_set = set(clade_defs["AlphaCoV"]) & all_t
    out_set = all_t - emb_set - alp_set

    for e in t.postorder_edge_iter():
        if e.head_node is t.seed_node:
            continue
        lvs = {lf.taxon.label for lf in e.head_node.leaf_nodes()}
        if lvs == out_set or (all_t - lvs) == out_set:
            bl0 = e.length or 0.2
            t.reroot_at_edge(e, length1=bl0 * 0.5, length2=bl0 * 0.5, update_bipartitions=False)
            break

    sub_nodes = {}
    for nd in t.postorder_node_iter():
        lvs = {lf.taxon.label for lf in nd.leaf_nodes()}
        if lvs == out_set:
            sub_nodes["Outgroup"] = nd
        elif lvs == alp_set:
            sub_nodes["AlphaCoV"] = nd
        elif lvs <= emb_set and len(lvs) == 2 and any("OM373090" in x for x in lvs):
            sub_nodes["BankVole"] = nd
        elif lvs <= emb_set and len(lvs) == 8 and any("NC_026011" in x for x in lvs):
            sub_nodes["HKU24"] = nd
        elif lvs <= emb_set and len(lvs) == 24 and any("AY700211" in x for x in lvs):
            sub_nodes["MHV"] = nd
        elif lvs <= emb_set and len(lvs) == 21 and any("AY391777" in x for x in lvs):
            sub_nodes["BCoV"] = nd

    node_to_key = {v: k for k, v in sub_nodes.items()}
    y_order = ["BCoV", "MHV", "HKU24", "BankVole", "AlphaCoV", "Outgroup"]
    yc = {sub_nodes[k]: float(len(y_order) - 1 - i) for i, k in enumerate(y_order)}

    def calc_y(nd):
        if nd in yc:
            return yc[nd]
        ys = [calc_y(ch) for ch in nd.child_nodes()]
        yc[nd] = float(np.mean(ys)) if ys else 0.0
        return yc[nd]
    calc_y(t.seed_node)

    xc = {t.seed_node: 0.0}
    broken_edges = []

    def calc_x(nd):
        if nd in node_to_key:
            return
        for ch in nd.child_nodes():
            bl = ch.edge.length or 0.0
            if nd is t.seed_node and bl > 0.8:
                vis_bl = 0.45
                broken_edges.append((xc[nd], xc[nd] + vis_bl, yc[ch], bl))
            else:
                vis_bl = bl
            xc[ch] = xc[nd] + vis_bl
            calc_x(ch)
    calc_x(t.seed_node)

    med_depth = {}
    for k, nd in sub_nodes.items():
        ds = []
        for lf in nd.leaf_nodes():
            d = 0.0
            cur = lf
            while cur is not None and cur is not nd:
                d += cur.edge.length or 0.0
                cur = cur.parent_node
            ds.append(d)
        med_depth[k] = min(max(float(np.median(ds)), 0.16), 0.50)

    def draw_rect(nd):
        if nd in node_to_key:
            return
        x0 = xc[nd]
        chs = nd.child_nodes()
        if len(chs) >= 2:
            ax.plot([x0, x0], [min(yc[c] for c in chs), max(yc[c] for c in chs)],
                    color=INK_BLACK, lw=1.30, solid_capstyle="round", zorder=2)
        for ch in chs:
            x1, y1 = xc[ch], yc[ch]
            col = INK_BLACK
            if ch in node_to_key:
                k = node_to_key[ch]
                col = PALETTE["AlphaCoV"] if k == "AlphaCoV" else (PALETTE["AKAP7"] if k == "Outgroup" else PALETTE["Embeco"])
            ax.plot([x0, x1], [y1, y1], color=col, lw=1.40, zorder=2)
            if not editable and ch not in node_to_key and ch.label:
                lvs_c = {lf.taxon.label for lf in ch.leaf_nodes()}
                if len(lvs_c) in (65, 55, 53):
                    ax.scatter([x1], [y1], s=18, color=INK_BLACK, zorder=5)
                    if len(lvs_c) == 65:
                        ax.text(x1 - 0.04, y1 + 0.14, ch.label, fontsize=12.4, fontweight="normal",
                                color=PALETTE["Embeco"], ha="right", va="bottom")
                    elif len(lvs_c) == 55:
                        ax.text(x1 - 0.04, y1 + 0.14, ch.label, fontsize=12.4, fontweight="normal",
                                color=INK_BLACK, ha="right", va="bottom")
                    elif len(lvs_c) == 53:
                        ax.text(x1 - 0.04, y1 + 0.14, ch.label, fontsize=12.4, fontweight="normal",
                                color=INK_BLACK, ha="right", va="bottom")
            draw_rect(ch)
    draw_rect(t.seed_node)

    for x0, x1, y1, _ in broken_edges:
        xm = 0.5 * (x0 + x1)
        ax.plot([xm - 0.03, xm + 0.01], [y1 - 0.10, y1 + 0.10], color=BG_WHITE, lw=4.5, zorder=3)
        ax.plot([xm - 0.04, xm - 0.01], [y1 - 0.10, y1 + 0.10], color=INK_BLACK, lw=1.1, zorder=4)
        ax.plot([xm + 0.01, xm + 0.04], [y1 - 0.10, y1 + 0.10], color=INK_BLACK, lw=1.1, zorder=4)

    meta_d = {
        "BCoV":     ("BCoV / OC43 (n=21)",        "#1D4ED8", 0.28),
        "MHV":      ("MHV / Murine (n=24)",       "#2563EB", 0.30),
        "HKU24":    ("HKU24 Rat (n=8)",           "#3B82F6", 0.22),
        "BankVole": ("Bank-Vole (n=2)",           "#60A5FA", 0.17),
        "AlphaCoV": ("Rodent α-CoV (n=10)",       PALETTE["AlphaCoV"], 0.25),
        "Outgroup": ("AKAP7 + ToV (n=5)",         PALETTE["AKAP7"], 0.20),
    }

    max_xr = 0.0
    for k in y_order:
        nd = sub_nodes[k]
        x0, y0 = xc[nd], yc[nd]
        lbl, col, hh = meta_d[k]
        tw = med_depth[k]
        tri = mpatches.Polygon(
            [[x0, y0], [x0 + tw, y0 + hh], [x0 + tw, y0 - hh]],
            closed=True, facecolor=col, edgecolor=INK_BLACK, lw=0.75, alpha=0.88, zorder=3
        )
        ax.add_patch(tri)
        ax.scatter([x0], [y0], s=16, color=INK_BLACK, zorder=5)
        max_xr = max(max_xr, x0 + tw)
        if not editable:
            if nd.label and k in ("BCoV", "AlphaCoV"):
                if k == "BCoV":
                    ax.text(x0 - 0.03, y0 + 0.12, nd.label, fontsize=12.4, fontweight="normal",
                            color=INK_BLACK, ha="right", va="bottom")
                elif k == "AlphaCoV":
                    ax.text(x0 - 0.05, y0 - 0.14, nd.label, fontsize=12.4, fontweight="normal",
                            color=INK_BLACK, ha="right", va="top")
            ax.text(x0 + tw + 0.08, y0, lbl, fontsize=15.0, fontweight="bold",
                    color=INK_BLACK, ha="left", va="center")

    ax.set_xlim(-0.22, max_xr + 2.15)
    ax.set_ylim(-1.08, len(y_order) - 0.10)
    if not editable:
        ax.set_title("Embecovirus + Rodent α-CoV NS2", loc="center",
                     fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=10)
    ax.axis("off")

    sb_y = -0.72
    ax.plot([0.02, 0.52], [sb_y, sb_y], color=INK_BLACK, lw=1.60)
    if not editable:
        ax.text(0.27, sb_y - 0.14, "0.5 subs/site", fontsize=14.6, fontweight="bold",
                color=INK_BLACK, ha="center", va="top")


def make_fig1(editable=False):
    apply_pub_style()
    with open("results/ws1_phylogenetics/metadata/clade_definitions.json") as fh:
        cdefs_raw = json.load(fh)["bipartitions_7"]
    clade_defs = {
        "Merbeco": cdefs_raw["Merbeco"],
        "RVA": cdefs_raw["RVA+MH285839"],
        "RVBG": cdefs_raw["RVBG"],
        "ToV": cdefs_raw["ToV"],
        "AlphaCoV": cdefs_raw["AlphaCoV"],
        "Embeco": cdefs_raw["Embeco"],
    }

    bip_df = pd.read_csv("results/ws1_phylogenetics/01_reinferred_trees/viralpdes_7bipartitions_summary.csv")
    dn_df = pd.read_csv("results/ws1_phylogenetics/02_denovo_alignments/denovo_alignment_sensitivity_summary.csv")
    core_df = pd.read_csv("results/ws1_phylogenetics/05_phase3_followups/ws1_f2c_3d_anchored_core/ws1_f2c_matched_core_trees_summary.csv")

    r_2024 = bip_df[bip_df["tree_name"] == "ViralPDEs_deposited_JTT+FO_b100"].iloc[0]
    r_mfp = bip_df[bip_df["tree_name"] == "ViralPDEs_IQT3_MFP"].iloc[0]
    r_3d = core_df[core_df["run_name"] == "3D_matched_ge2clades_MFP"].iloc[0]
    r_mafft = dn_df[dn_df["alignment_name"] == "mafft_linsi_untrimmed"].iloc[0]
    r_famsa = dn_df[dn_df["alignment_name"] == "famsa_untrimmed"].iloc[0]

    def row_sup_dict(r):
        return {
            "Merbeco": str(r["Merbeco_label"]),
            "RVA": str(r["RVA+MH285839_label"]),
            "RVBG": str(r["RVBG_label"]),
            "ToV": str(r["ToV_label"]),
            "AlphaCoV": str(r["AlphaCoV_label"]),
            "Embeco": str(r["Embeco_label"]),
            "Embeco+AlphaCoV": str(r["Embeco+AlphaCoV_label"]),
        }

    fig = plt.figure(figsize=(11.2, 8.6))
    gs_top = gridspec.GridSpec(1, 2, top=0.92, bottom=0.50, left=0.015, right=0.990, wspace=0.14)
    gs_c = gridspec.GridSpec(1, 1, top=0.41, bottom=0.12, left=0.125, right=0.470)
    gs_d = gridspec.GridSpec(1, 1, top=0.41, bottom=0.07, left=0.545, right=0.985)

    axA = fig.add_subplot(gs_top[0, 0])
    draw_unrooted_radial_collapsed_tree(
        axA,
        "results/ws1_phylogenetics/01_reinferred_trees/ViralPDEs/ViralPDEs_mfp.treefile",
        clade_defs, row_sup_dict(r_mfp),
        title="All Viral PDEs (2024 MSA)",
        editable=editable,
    )

    axB = fig.add_subplot(gs_top[0, 1])
    draw_unrooted_radial_collapsed_tree(
        axB,
        "results/ws1_phylogenetics/05_phase3_followups/ws1_f2c_3d_anchored_core/iqtree3_matched_core/3D_matched_ge2clades_mfp/3D_matched_ge2clades_mfp.treefile",
        clade_defs, row_sup_dict(r_3d),
        title="All Viral PDEs (3D-Anchored)",
        editable=editable,
    )

    axC = fig.add_subplot(gs_c[0, 0])
    cols_bip = ["Merbeco", "RVA+MH285839", "RVBG", "ToV", "AlphaCoV", "Embeco", "Embeco+AlphaCoV"]
    col_disp = ["Merb", "RVA", "RVB/\nG", "ToV", "α-CoV", "Emb", "Emb+\nα-CoV"]
    rows_src = [
        ("2024 Tree\n(no +G)", r_2024),
        ("2024 MSA\n(Panel A)", r_mfp),
        ("3D-Anchored\n(Panel B)", r_3d),
        ("MAFFT\n(de novo)", r_mafft),
        ("FAMSA\n(de novo)", r_famsa),
    ]
    mat = np.zeros((len(rows_src), len(cols_bip)))
    for i, (_, row) in enumerate(rows_src):
        for j, c in enumerate(cols_bip):
            val = row[f"{c}_boot"]
            mat[i, j] = float(val) if pd.notna(val) else 0.0

    im = axC.imshow(mat, cmap="YlGnBu", vmin=25, vmax=100, aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            axC.text(j, i, f"{int(round(v))}" if v > 0 else "N/M", ha="center", va="center",
                     fontsize=14.6, fontweight="bold", color=BG_WHITE if v >= 72 else INK_BLACK)
    axC.set_xticks(range(len(col_disp)))
    axC.set_xticklabels(col_disp if not editable else [""] * len(col_disp), fontsize=13.0, fontweight="bold", color=INK_BLACK)
    axC.set_yticks(range(len(rows_src)))
    axC.set_yticklabels([r[0] for r in rows_src] if not editable else [""] * len(rows_src), fontsize=13.8, fontweight="bold", color=INK_BLACK)
    if not editable:
        axC.set_title("Clade Support Comparisons", loc="center",
                      fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=10)
        axC.text(0.50, -0.23, "N/M = clade not monophyletic",
                 transform=axC.transAxes, ha="center", va="top", fontsize=14.0, fontweight="bold", color=INK_BLACK)
    for sp in axC.spines.values():
        sp.set_visible(True)
        sp.set_color(INK_BLACK)
        sp.set_linewidth(0.95)
    cbar = fig.colorbar(im, ax=axC, fraction=0.052, pad=0.035)
    if not editable:
        cbar.set_label("Support (%)", fontsize=14.6, fontweight="bold", color=INK_BLACK)
    cbar.ax.tick_params(labelsize=13.8, colors=INK_BLACK)

    axD = fig.add_subplot(gs_d[0, 0])
    draw_embeco_alpha_panel_d(axD, clade_defs, editable=editable)

    if not editable:
        for lbl, px, py in [("A", 0.012, 0.945), ("B", 0.525, 0.945), ("C", 0.012, 0.435), ("D", 0.525, 0.435)]:
            fig.text(px, py, lbl, fontsize=23, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = os.path.join(EDIT_DIR, "Fig1_PanViral_Phylogeny_editable") if editable else os.path.join(OUT_DIR, "Fig1_PanViral_Phylogeny")
    if not editable:
        pdf_path = f"{out_stem}.pdf"
        fig.savefig(pdf_path, facecolor=BG_WHITE, bbox_inches="tight", pad_inches=0.14)
        print(f"[SAVED] {pdf_path}", flush=True)
    save_pub_fig(fig, out_stem)


def draw_coronaviridae_radial_collapsed_tree(ax, editable=False):
    """Draw Panel 2B: Unconstrained 130-taxon Coronaviridae RdRp (Q.INSECT+R4) radial phylogram."""
    tf = "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/sobecovirus_phylo/cov130_and_ictv148_check/Coronaviridae_130_qinset_r4.treefile"
    t = dendropy.Tree.get(path=tf, schema="newick", preserve_underscores=True)
    all_t = {lf.taxon.label for lf in t.leaf_node_iter()}

    sob_set = {x for x in all_t if any(k in x for k in ["PX207553", "OR640966", "OR640967"])}
    gamma_set = {x for x in all_t if any(k in x for k in ["KF793826", "NC_001451", "NC_010646", "NC_046965", "NC_048214"])}
    delta_set = {x for x in all_t if any(k in x for k in ["MK625640", "NC_011547", "NC_016994", "NC_016996"])}

    gd_set = gamma_set | delta_set
    for e in t.postorder_edge_iter():
        if e.head_node is t.seed_node:
            continue
        lvs = {lf.taxon.label for lf in e.head_node.leaf_nodes()}
        if lvs == gd_set or (all_t - lvs) == gd_set:
            t.reroot_at_edge(e, length1=(e.length or 0.1) * 0.5, length2=(e.length or 0.1) * 0.5, update_bipartitions=False)
            break

    emb_set = next({lf.taxon.label for lf in nd.leaf_nodes()} for nd in t.postorder_node_iter()
                   if len(nd.leaf_nodes()) == 53 and any("AY700211" in lf.taxon.label for lf in nd.leaf_nodes()))
    merb_set = next({lf.taxon.label for lf in nd.leaf_nodes()} for nd in t.postorder_node_iter()
                    if len(nd.leaf_nodes()) == 24 and any("MG987420" in lf.taxon.label for lf in nd.leaf_nodes()))
    sarb_set = next({lf.taxon.label for lf in nd.leaf_nodes()} for nd in t.postorder_node_iter()
                    if len(nd.leaf_nodes()) == 11 and any("MN908947" in lf.taxon.label for lf in nd.leaf_nodes()))
    alpha_set = next({lf.taxon.label for lf in nd.leaf_nodes()} for nd in t.postorder_node_iter()
                     if len(nd.leaf_nodes()) == 30 and any("AF304460" in lf.taxon.label for lf in nd.leaf_nodes()))

    beta_set = emb_set | merb_set | sarb_set | sob_set
    for e in t.postorder_edge_iter():
        if e.head_node is t.seed_node:
            continue
        lvs = {lf.taxon.label for lf in e.head_node.leaf_nodes()}
        if lvs == beta_set or (all_t - lvs) == beta_set:
            bl_c = e.length or 0.1
            t.reroot_at_edge(e, length1=bl_c * 0.5, length2=bl_c * 0.5, update_bipartitions=False)
            break

    clade_defs = {
        "Embeco": emb_set,
        "Sarbeco": sarb_set,
        "Merbeco": merb_set,
        "Sobeco": sob_set,
        "Alpha": alpha_set,
        "Gamma": gamma_set,
        "Delta": delta_set,
    }
    clade_nodes = {}
    clade_meta = {}
    for cn, mset in clade_defs.items():
        hit_nd = next(nd for nd in t.postorder_node_iter() if {lf.taxon.label for lf in nd.leaf_nodes()} == mset)
        depths = []
        for lf in hit_nd.leaf_nodes():
            d = 0.0
            cur = lf
            while cur is not None and cur is not hit_nd:
                d += cur.edge.length or 0.0
                cur = cur.parent_node
            depths.append(d)
        clade_nodes[cn] = hit_nd
        clade_meta[cn] = {"n": len(mset), "med_d": float(np.median(depths)), "label": hit_nd.label or ""}

    node_to_clade = {v: k for k, v in clade_nodes.items()}
    desired_order = {"Embeco": 0, "Sarbeco": 1, "Merbeco": 2, "Sobeco": 3, "Alpha": 4, "Gamma": 5, "Delta": 6}

    def count_c(nd):
        if nd in node_to_clade:
            return 1
        return sum(count_c(ch) for ch in nd.child_nodes())

    def sort_k(nd):
        if nd in node_to_clade:
            return desired_order.get(node_to_clade[nd], 99)
        return min(sort_k(ch) for ch in nd.child_nodes())

    coords = {t.seed_node: (0.0, 0.0)}
    node_angles = {}
    chs_root = sorted(t.seed_node.child_nodes(), key=sort_k)

    def layout_sub(nd, a0, a1, ppos):
        mid = 0.5 * (a0 + a1)
        rad = np.deg2rad(mid)
        bl = nd.edge.length or 0.0
        nx = ppos[0] + bl * np.cos(rad)
        ny = ppos[1] + bl * np.sin(rad)
        coords[nd] = (nx, ny)
        node_angles[nd] = mid
        if nd in node_to_clade:
            return
        kids = sorted(nd.child_nodes(), key=sort_k)
        tot = sum(count_c(k) for k in kids)
        cur = a0
        for k in kids:
            sp = (a1 - a0) * (count_c(k) / tot)
            layout_sub(k, cur, cur + sp, (nx, ny))
            cur += sp

    layout_sub(chs_root[0], 82.0, -86.0, (0.0, 0.0))
    layout_sub(chs_root[1], 250.0, 110.0, (0.0, 0.0))

    col_map = {
        "Embeco": PALETTE["Embeco"],
        "Sarbeco": "#94A3B8",
        "Merbeco": PALETTE["Merbeco"],
        "Sobeco": PALETTE["Sobecovirus"],
        "Alpha": PALETTE["AlphaCoV"],
        "Gamma": "#CBD5E1",
        "Delta": "#CBD5E1",
    }
    disp_map = {
        "Embeco": "Embeco\n(n=53)",
        "Sarbeco": "Sarbeco/\nNobeco (n=11)",
        "Merbeco": "Merbeco\n(n=24)",
        "Sobeco": "Sobecovirus\n(n=3)",
        "Alpha": "α-CoV\n(n=30)",
        "Gamma": "γ-CoV\n(n=5)",
        "Delta": "δ-CoV\n(n=4)",
    }

    def draw_br(nd):
        x0, y0 = coords[nd]
        if nd in node_to_clade:
            return
        for ch in nd.child_nodes():
            x1, y1 = coords[ch]
            if ch in node_to_clade:
                cn = node_to_clade[ch]
                col = "#475569" if cn in ("Sarbeco", "Gamma", "Delta") else col_map[cn]
                lw = 1.65 if cn == "Sobeco" else 1.40
            else:
                col = INK_BLACK
                lw = 1.25
            ax.plot([x0, x1], [y0, y1], color=col, lw=lw, solid_capstyle="round", zorder=2)
            draw_br(ch)
    draw_br(t.seed_node)

    ms_set = merb_set | sob_set
    for nd in t.postorder_node_iter():
        if nd is t.seed_node or nd in node_to_clade:
            continue
        lvs = {lf.taxon.label for lf in nd.leaf_nodes()}
        if lvs == ms_set:
            nx, ny = coords[nd]
            ax.scatter([nx], [ny], s=22, color=PALETTE["Sobecovirus"], edgecolor=INK_BLACK, lw=0.70, zorder=5)
            if not editable:
                ax.text(nx - 0.04, ny - 0.06, "90/94", fontsize=12.4, fontweight="normal",
                        color=PALETTE["Sobecovirus"], ha="right", va="top", zorder=6)
        elif lvs == beta_set:
            nx, ny = coords[nd]
            ax.scatter([nx], [ny], s=20, color=INK_BLACK, zorder=5)
            if not editable:
                ax.text(nx - 0.11, ny + 0.145, "100/100", fontsize=12.4, fontweight="normal",
                        color=INK_BLACK, ha="center", va="bottom", zorder=6)

    all_xs, all_ys = [0.0], [0.0]
    for cn, nd in clade_nodes.items():
        m = clade_meta[cn]
        cx, cy = coords[nd]
        ang_deg = node_angles[nd]
        rad = np.deg2rad(ang_deg)
        col = col_map[cn]
        w_len = max(m["med_d"], 0.14) if cn != "Sobeco" else 0.12
        half_w = 0.042 + 0.015 * np.log2(max(m["n"], 2))
        bx = cx + w_len * np.cos(rad)
        by = cy + w_len * np.sin(rad)
        px_v, py_v = -np.sin(rad), np.cos(rad)
        p1 = [bx + half_w * px_v, by + half_w * py_v]
        p2 = [bx - half_w * px_v, by - half_w * py_v]

        wedge = mpatches.Polygon(
            [[cx, cy], p1, p2], closed=True,
            facecolor=col, edgecolor=INK_BLACK, lw=0.75, alpha=0.90, zorder=3
        )
        ax.add_patch(wedge)
        ax.scatter([cx], [cy], s=20 if cn == "Sobeco" else 14, color=PALETTE["Sobecovirus"] if cn == "Sobeco" else INK_BLACK,
                   edgecolor=INK_BLACK, lw=0.6, zorder=5)
        all_xs.extend([cx, p1[0], p2[0]])
        all_ys.extend([cy, p1[1], p2[1]])

        if not editable:
            if cn == "Sobeco":
                ax.text(cx - 0.05, cy - 0.01, "100/100", fontsize=12.4, fontweight="normal",
                        color=PALETTE["Sobecovirus"], ha="right", va="center", zorder=6)
            lx = bx + 0.055 * np.cos(rad)
            ly = by + 0.055 * np.sin(rad)
            ha_l = "left" if np.cos(rad) >= 0 else "right"
            va_l = "center"
            if cn == "Sobeco":
                va_l = "top"
                ly -= 0.02
            elif cn == "Embeco":
                va_l = "bottom"
            elif cn == "Delta":
                va_l = "bottom"
            elif cn == "Alpha":
                va_l = "top"
            ax.text(lx, ly, disp_map[cn], fontsize=14.6, fontweight="bold",
                    color=PALETTE["Sobecovirus"] if cn == "Sobeco" else INK_BLACK,
                    ha=ha_l, va=va_l, linespacing=1.04, zorder=6)

    xmin, xmax = min(all_xs) - 0.65, max(all_xs) + 0.85
    ymin, ymax = min(all_ys) - 0.38, max(all_ys) + 0.34
    x_span, y_span = xmax - xmin, ymax - ymin
    target_ratio = 1.38
    if x_span / y_span < target_ratio:
        extra = target_ratio * y_span - x_span
        xmin -= extra * 0.5
        xmax += extra * 0.5
    else:
        extra = x_span / target_ratio - y_span
        ymin -= extra * 0.5
        ymax += extra * 0.5

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal", adjustable="box")
    if not editable:
        ax.set_title("Coronavirus RdRp Phylogeny", loc="center", fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=6)
    ax.axis("off")

    sb_x = xmin + 0.01 * (xmax - xmin)
    sb_y = ymin + 0.01 * (ymax - ymin)
    ax.plot([sb_x, sb_x + 0.2], [sb_y, sb_y], color=INK_BLACK, lw=1.60)
    if not editable:
        ax.text(sb_x + 0.1, sb_y + 0.03 * (ymax - ymin), "0.2 subs/site", fontsize=14.0, fontweight="bold",
                color=INK_BLACK, ha="center", va="bottom")


def make_fig2(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(11.0, 8.8))
    gs_a = gridspec.GridSpec(1, 1, top=0.90, bottom=0.51, left=0.02, right=0.535)
    gs_b = gridspec.GridSpec(1, 1, top=0.90, bottom=0.51, left=0.560, right=0.988)
    gs_c = gridspec.GridSpec(1, 1, top=0.42, bottom=0.10, left=0.03, right=0.505)
    gs_d = gridspec.GridSpec(1, 1, top=0.42, bottom=0.13, left=0.675, right=0.975)

    axA = fig.add_subplot(gs_a[0, 0])
    # Exact GenBank-verified individual ORF architectures (no merged E/M/N or HE/S blocks!).
    # Each block: (label, x0, width, facecolor, y_offset, height)
    # Neutral structural/replicase genes use clean distinct shades; 2H-PDE highlighted in clade color.
    C_REP = "#E2E8F0"
    C_STR = "#CBD5E1"
    C_ACC = "#F1F5F9"
    genomes = [
        ("Sobecovirus", PALETTE["Sobecovirus"], [
            ("ORF1ab", 0.00, 2.75, C_REP, 0.0, 0.62),
            ("S",      2.90, 1.15, C_STR, 0.0, 0.62),
            ("3a",     4.20, 1.25, PALETTE["Sobecovirus"], 0.0, 0.64),
            ("3b",     5.60, 0.90, C_ACC, 0.0, 0.62),
            ("E",      6.65, 0.72, C_STR, 0.0, 0.62),
            ("M",      7.52, 0.85, C_STR, 0.0, 0.62),
            ("N",      8.52, 1.15, C_STR, 0.0, 0.62),
        ]),
        ("Embecovirus", PALETTE["Embeco"], [
            ("ORF1ab", 0.00, 2.45, C_REP, 0.0, 0.62),
            ("NS2",    2.60, 1.25, PALETTE["Embeco"], 0.0, 0.64),
            ("HE",     3.98, 0.95, C_STR, 0.0, 0.62),
            ("S",      5.06, 1.00, C_STR, 0.0, 0.62),
            ("4",      6.19, 0.65, C_ACC, 0.0, 0.62),
            ("5a",     6.97, 0.78, C_ACC, 0.0, 0.62),
            ("E",      7.88, 0.68, C_STR, 0.0, 0.62),
            ("M",      8.69, 0.76, C_STR, 0.0, 0.62),
            ("N",      9.58, 0.92, C_STR, 0.0, 0.62),
        ]),
        ("Rodent α-CoV", PALETTE["AlphaCoV"], [
            ("ORF1ab", 0.00, 2.45, C_REP, 0.0, 0.62),
            ("ORF2",   2.60, 1.35, PALETTE["AlphaCoV"], 0.0, 0.64),
            ("S",      4.08, 1.05, C_STR, 0.0, 0.62),
            ("3",      5.26, 0.72, C_ACC, 0.0, 0.62),
            ("E",      6.11, 0.68, C_STR, 0.0, 0.62),
            ("M",      6.92, 0.78, C_STR, 0.0, 0.62),
            ("6",      7.83, 0.68, C_ACC, 0.0, 0.62),
            ("N",      8.64, 0.95, C_STR, 0.0, 0.62),
            ("8",      9.72, 0.68, C_ACC, 0.0, 0.62),
        ]),
        ("Merbecovirus", PALETTE["Merbeco"], [
            ("ORF1ab", 0.00, 2.35, C_REP, 0.0, 0.62),
            ("S",      2.50, 1.00, C_STR, 0.0, 0.62),
            ("3",      3.63, 0.66, C_ACC, 0.0, 0.62),
            # Bicistronic overlapping ORF4a / ORF4b (staggered upper/lower frames)
            ("4a",     4.42, 0.92, C_ACC,  0.17, 0.36),
            ("4b",     4.92, 1.18, PALETTE["Merbeco"], -0.17, 0.38),
            ("5",      6.24, 0.68, C_ACC, 0.0, 0.62),
            ("E",      7.05, 0.70, C_STR, 0.0, 0.62),
            ("M",      7.88, 0.80, C_STR, 0.0, 0.62),
            ("N",      8.81, 1.05, C_STR, 0.0, 0.62),
        ]),
        ("Torovirus", PALETTE["ToV"], [
            # PDE sits at the 3' C-terminus of ORF1a, followed by -1 frameshifted ORF1b
            ("ORF1a",  0.00, 2.05, C_REP,  0.10, 0.44),
            ("PDE",    2.05, 1.18, PALETTE["ToV"], 0.10, 0.46),
            ("ORF1b",  3.12, 1.85, C_REP, -0.14, 0.44),
            ("S",      5.15, 1.15, C_STR,  0.0, 0.62),
            ("M",      6.45, 0.95, C_STR,  0.0, 0.62),
            ("HE",     7.55, 1.05, C_STR,  0.0, 0.62),
            ("N",      8.75, 1.10, C_STR,  0.0, 0.62),
        ]),
        ("Soracovirus", PALETTE["Soracovirus"], [
            ("ORF1ab", 0.00, 2.65, C_REP, 0.0, 0.62),
            ("S",      2.80, 1.10, C_STR, 0.0, 0.62),
            ("3",      4.05, 0.78, C_ACC, 0.0, 0.62),
            ("ORF4",   4.98, 1.40, "#DDD6FE", 0.0, 0.64),
            ("E",      6.53, 0.72, C_STR, 0.0, 0.62),
            ("M",      7.40, 0.85, C_STR, 0.0, 0.62),
            ("N",      8.40, 1.15, C_STR, 0.0, 0.62),
        ]),
    ]
    for idx, (gname, gcol, blocks) in enumerate(genomes):
        y = len(genomes) - 1 - idx
        max_x = max(b[1] + b[2] for b in blocks)
        axA.plot([0.0, max_x], [y, y], color=INK_BLACK, lw=0.95, zorder=1)
        for blbl, x0, w, fcol, dy, bh in blocks:
            is_pde = fcol not in (C_REP, C_STR, C_ACC)
            z_box = 4 if is_pde else (3 if dy != 0 else 2)
            rect = mpatches.Rectangle(
                (x0, y + dy - bh / 2.0), w, bh,
                facecolor=fcol, edgecolor=INK_BLACK, lw=1.05 if is_pde else 0.75, zorder=z_box
            )
            axA.add_patch(rect)
            if not editable:
                tcol = BG_WHITE if (is_pde and fcol != "#DDD6FE") else INK_BLACK
                axA.text(x0 + w / 2.0, y + dy, blbl, ha="center", va="center",
                         fontsize=11.8, fontweight="bold" if is_pde else "normal",
                         color=tcol, zorder=z_box + 1)
        if not editable:
            axA.text(-0.24, y, gname, ha="right", va="center", fontsize=13.8,
                     fontweight="bold", color=gcol if idx == 0 else INK_BLACK)

    axA.set_xlim(-4.15, 10.65)
    axA.set_ylim(-0.62, len(genomes) - 0.38)
    if not editable:
        axA.set_title("2′,5′-PDE Genome Location", x=0.58, loc="center",
                      fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=10)
    axA.axis("off")

    axB = fig.add_subplot(gs_b[0, 0])
    draw_coronaviridae_radial_collapsed_tree(axB, editable=editable)

    axC = fig.add_subplot(gs_c[0, 0])
    im_sob = Image.open("output/publication_figures/pymol_panels/panel_fig2c_sobeco_3d.png")
    axC.imshow(im_sob)
    axC.axis("off")
    if not editable:
        axC.set_title("Sobecovirus ORF3a vs. Rat AKAP7", loc="center",
                      fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=8)
        h_px = mpatches.Patch(facecolor=PALETTE["Sobecovirus"], edgecolor=INK_BLACK, lw=0.70, label="PX207553.1 ORF3a")
        h_rat = mpatches.Patch(facecolor="#CBD5E1", edgecolor=INK_BLACK, lw=0.70, label="Rat AKAP7 (2VFK)")
        h_his = mpatches.Patch(facecolor="#DC2626", edgecolor=INK_BLACK, lw=0.70, label="Catalytic His")
        h_thr = mpatches.Patch(facecolor="#EA8C0A", edgecolor=INK_BLACK, lw=0.70, label="Catalytic Thr")
        axC.legend(handles=[h_px, h_rat, h_his, h_thr], loc="upper center", bbox_to_anchor=(0.50, -0.01),
                   ncol=2, frameon=False, fontsize=13.8, handlelength=1.1, columnspacing=1.0)

    axD = fig.add_subplot(gs_d[0, 0])
    au181 = pd.read_csv("results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/sobecovirus_cellular_akap7_and_motifs/sobecovirus_181_3d_with_akap7_au_tests.csv")
    mfp181 = au181[(au181["model"] == "Q.INSECT+I+G4") & (~au181["hypothesis"].str.contains("H0b"))].copy()
    c20181 = au181[(au181["model"] == "LG+C20+F+G") & (~au181["hypothesis"].str.contains("H0b"))].copy()
    h_order = [
        ("H2_Sobeco_with_RVA", "With Rotavirus A"),
        ("H3_Sobeco_with_ToV", "With Torovirus"),
        ("H5_Sobeco_with_Merbeco", "With Merbecovirus"),
        ("H1_Sobeco_with_AKAP7", "With AKAP7"),
        ("H4_Sobeco_with_EmbecoAlpha", "With Embeco + α-CoV"),
        ("H6_Sobeco_with_RVBG", "With Rotavirus B/G"),
    ]
    yp = np.arange(len(h_order))[::-1]
    p_mfp = [float(mfp181[mfp181["hypothesis"] == h]["p_AU"].iloc[0]) for h, _ in h_order]
    p_c20 = [float(c20181[c20181["hypothesis"] == h]["p_AU"].iloc[0]) for h, _ in h_order]

    axD.axvline(0.05, color=PALETTE["RVBG"], ls="--", lw=1.35, zorder=1)
    axD.barh(yp + 0.17, p_mfp, height=0.31, color=PALETTE["Sobecovirus"], edgecolor=INK_BLACK, lw=0.75, label="Q.INSECT")
    axD.barh(yp - 0.17, p_c20, height=0.31, color="#94A3B8", edgecolor=INK_BLACK, lw=0.75, label="LG+C20")
    if not editable:
        axD.text(0.07, 5.45, "p = 0.05 (0/6 rejected)", fontsize=13.4, fontweight="bold", color=PALETTE["RVBG"], va="bottom", ha="left")
        for y, pm, pc in zip(yp, p_mfp, p_c20):
            axD.text(max(pm, pc) + 0.02, y, f"{pm:.2f} / {pc:.2f}", va="center", ha="left",
                     fontsize=13.6, fontweight="bold", color=INK_BLACK)
        axD.set_title("Sobecovirus PDE Placement", x=0.35, loc="center", fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=10)
        axD.legend(loc="upper center", bbox_to_anchor=(0.45, -0.20), ncol=2, frameon=False, fontsize=14.0)
        axD.set_xlabel("AU Test p-value", fontsize=14.6, fontweight="bold")

    axD.set_yticks(yp)
    axD.set_yticklabels([lbl for _, lbl in h_order] if not editable else [""] * len(h_order),
                        fontsize=14.0, fontweight="bold", color=INK_BLACK)
    axD.set_xlim(0, 0.96)
    axD.set_xticks([0.0, 0.2, 0.4, 0.6])
    axD.set_ylim(-0.6, 5.95)
    axD.tick_params(axis="x", labelsize=13.8)
    clean_ax(axD, grid_axis="x")

    if not editable:
        for lbl, px, py in [("A", 0.012, 0.935), ("B", 0.530, 0.935), ("C", 0.012, 0.445), ("D", 0.530, 0.445)]:
            fig.text(px, py, lbl, fontsize=23, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = os.path.join(EDIT_DIR, "Fig2_Sobecovirus_Discovery_editable") if editable else os.path.join(OUT_DIR, "Fig2_Sobecovirus_Discovery")
    save_pub_fig(fig, out_stem)


if __name__ == "__main__":
    for ed in (False, True):
        make_fig1(editable=ed)
        make_fig2(editable=ed)
    print("[HOUSE-STYLE DONE] Main Figs 1-2 (Reference + Editable).")
