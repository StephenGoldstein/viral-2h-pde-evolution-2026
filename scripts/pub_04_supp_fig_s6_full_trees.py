#!/usr/bin/env python3
"""
Render Publication Supplemental Figure S6 (300 DPI PNG + Vector SVG):
Full Uncollapsed 173-Tip Pan-Viral 2H-PDE Phylogenies (360° circular fan layout)
for both:
  A: All Viral PDEs (2024 MSA, JTT+F+I+G4)
  B: All Viral PDEs (3D Core, Q.INSECT+I+R4)

Every single one of the 173 tips is displayed individually with clade-colored
branches and radially oriented accession labels, complementing the collapsed
main-text radial trees in Figure 1A–B.
"""

import json
import os
import sys

import dendropy
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pub_style import BG_WHITE, INK_BLACK, PALETTE, apply_pub_style, save_pub_fig

OUT_DIR = "output/publication_figures"
os.makedirs(OUT_DIR, exist_ok=True)


def draw_circular_full_173_tree(ax, tree_path, clade_defs, title):
    t = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    all_taxa = {lf.taxon.label for lf in t.leaf_node_iter()}

    # Root centrally on {ToV, Embeco, AlphaCoV} vs {Merbeco, RVA, RVBG} for clean unrooted symmetry
    right_set = (set(clade_defs["ToV"]) | set(clade_defs["Embeco"]) | set(clade_defs["AlphaCoV"])) & all_taxa
    for e in t.postorder_edge_iter():
        if e.head_node is t.seed_node:
            continue
        lvs = {lf.taxon.label for lf in e.head_node.leaf_nodes()}
        if lvs == right_set or (all_taxa - lvs) == right_set:
            bl = e.length or 0.1
            t.reroot_at_edge(e, length1=bl * 0.5, length2=bl * 0.5, update_bipartitions=False)
            break
    t.ladderize(ascending=True)

    taxon_to_clade = {}
    for cn, members in clade_defs.items():
        for m in members:
            taxon_to_clade[m] = cn

    leaves = list(t.leaf_node_iter())
    n_l = len(leaves)
    # Assign angular positions uniformly around 360°
    angles = {lf: 2.0 * np.pi * i / n_l for i, lf in enumerate(leaves)}
    radii = {t.seed_node: 0.0}

    def calc_r(nd):
        for ch in nd.child_nodes():
            radii[ch] = radii[nd] + (ch.edge.length or 0.0)
            calc_r(ch)
    calc_r(t.seed_node)

    def calc_a(nd):
        if nd in angles:
            return angles[nd]
        a_kids = [calc_a(ch) for ch in nd.child_nodes()]
        angles[nd] = 0.5 * (min(a_kids) + max(a_kids))
        return angles[nd]
    calc_a(t.seed_node)

    def node_color(nd):
        clades = {taxon_to_clade.get(lf.taxon.label, "Other") for lf in nd.leaf_nodes()}
        if len(clades) == 1:
            cn = next(iter(clades))
            return PALETTE.get(cn, INK_BLACK)
        return INK_BLACK

    def draw_circ(nd):
        r0 = radii[nd]
        chs = nd.child_nodes()
        if len(chs) >= 2:
            a_min = min(angles[c] for c in chs)
            a_max = max(angles[c] for c in chs)
            arc_a = np.linspace(a_min, a_max, max(8, int(abs(a_max - a_min) * 45)))
            col_arc = node_color(nd)
            ax.plot(r0 * np.cos(arc_a), r0 * np.sin(arc_a), color=col_arc, lw=0.75, zorder=2)
        for ch in chs:
            r1 = radii[ch]
            a1 = angles[ch]
            col_br = node_color(ch)
            ax.plot([r0 * np.cos(a1), r1 * np.cos(a1)], [r0 * np.sin(a1), r1 * np.sin(a1)],
                    color=col_br, lw=0.80, solid_capstyle="round", zorder=2)
            draw_circ(ch)
    draw_circ(t.seed_node)

    max_r = max(radii[lf] for lf in leaves)
    r_ring = max_r * 1.035
    for lf in leaves:
        a = angles[lf]
        r = radii[lf]
        cn = taxon_to_clade.get(lf.taxon.label, "Other")
        col = PALETTE.get(cn, INK_BLACK)
        # Subtle dotted radial leader to aligned outer ring eliminates all inner-tip collisions
        if r < r_ring - 0.02 * max_r:
            ax.plot([r * np.cos(a), (r_ring - 0.01 * max_r) * np.cos(a)],
                    [r * np.sin(a), (r_ring - 0.01 * max_r) * np.sin(a)],
                    color="#CBD5E1", lw=0.45, ls=":", zorder=1)
        deg = np.rad2deg(a) % 360.0
        flip = 90.0 < deg < 270.0
        rot = deg - 180.0 if flip else deg
        ha = "right" if flip else "left"
        short_lbl = lf.taxon.label.replace("_-_", " ").replace("_", " ")
        if len(short_lbl) > 24:
            short_lbl = short_lbl[:22] + ".."
        lx = r_ring * np.cos(a)
        ly = r_ring * np.sin(a)
        ax.text(lx, ly, short_lbl, rotation=rot, rotation_mode="anchor",
                ha=ha, va="center", fontsize=4.5, color=col, fontweight="bold")

    lim = max_r * 1.48
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(title, loc="center", fontsize=14.0, fontweight="bold", color=INK_BLACK, pad=8)
    ax.axis("off")

    # Aligned scale bar at bottom-left
    sb_x = -lim * 0.92
    sb_y = -lim * 0.90
    ax.plot([sb_x, sb_x + 1.0], [sb_y, sb_y], color=INK_BLACK, lw=1.4)
    ax.text(sb_x + 0.5, sb_y - 0.03 * lim, "1.0 subs/site", fontsize=11.0, fontweight="bold",
            color=INK_BLACK, ha="center", va="top")


def make_fig_s6():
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

    fig = plt.figure(figsize=(16.0, 9.2))
    gs = gridspec.GridSpec(1, 2, top=0.92, bottom=0.10, left=0.02, right=0.98, wspace=0.06)

    axA = fig.add_subplot(gs[0, 0])
    draw_circular_full_173_tree(
        axA,
        "results/ws1_phylogenetics/01_reinferred_trees/ViralPDEs/ViralPDEs_mfp.treefile",
        clade_defs,
        "All 173 Viral PDEs (2024 MSA, JTT+F+I+G4)",
    )

    axB = fig.add_subplot(gs[0, 1])
    draw_circular_full_173_tree(
        axB,
        "results/ws1_phylogenetics/05_phase3_followups/ws1_f2c_3d_anchored_core/iqtree3_matched_core/3D_matched_ge2clades_mfp/3D_matched_ge2clades_mfp.treefile",
        clade_defs,
        "All 173 Viral PDEs (3D Core, Q.INSECT+I+R4)",
    )

    # Single unified borderless clade legend centered across bottom (dynamic counts from clade_defs)
    handles = [
        mpatches.Patch(facecolor=PALETTE["Embeco"], edgecolor=INK_BLACK, lw=0.7, label=f"Embecovirus (n={len(clade_defs['Embeco'])})"),
        mpatches.Patch(facecolor=PALETTE["AlphaCoV"], edgecolor=INK_BLACK, lw=0.7, label=f"Rodent α-CoV (n={len(clade_defs['AlphaCoV'])})"),
        mpatches.Patch(facecolor=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.7, label=f"Merbecovirus (n={len(clade_defs['Merbeco'])})"),
        mpatches.Patch(facecolor=PALETTE["ToV"], edgecolor=INK_BLACK, lw=0.7, label=f"Torovirus (n={len(clade_defs['ToV'])})"),
        mpatches.Patch(facecolor=PALETTE["RVA"], edgecolor=INK_BLACK, lw=0.7, label=f"Rotavirus A (n={len(clade_defs['RVA'])})"),
        mpatches.Patch(facecolor=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.7, label=f"Rotavirus B/G (n={len(clade_defs['RVBG'])})"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.50, 0.015),
               ncol=6, frameon=False, fontsize=11.2, handlelength=1.2, columnspacing=1.3)

    save_pub_fig(fig, os.path.join(OUT_DIR, "FigS6_FullUncollapsed_ViralPDE_Trees"))


if __name__ == "__main__":
    make_fig_s6()
    print("[DONE] Supplemental Fig S6 (Full 173-Tip Uncollapsed Trees).")
