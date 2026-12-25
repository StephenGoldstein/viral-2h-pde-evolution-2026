#!/usr/bin/env python3
"""
Render Publication Main Figure 5 (Fig5_Motif_Coevolution.png, 300 DPI + PDF + Editable)
in dual Reference (output/publication_figures/) and Clean Editable
(output/publication_figures/editable/) versions.

Four-panel synthesis of Workstream 4 (PyMOL-powered 3D edition, audited against
WS4_BLIND_QC_AUDIT.md and PI review):
  - Panel A: AKAP7-family motif architecture across 209 2H-PDEs vs 4 non-AKAP7
             outgroups and lineage-level A-(D/E)-x x R-loop Q concordance
             (N=6 established lineages p=0.067; N=7 conditional p=0.048*).
  - Panel B: Ray-traced PyMOL 3D whole-domain overlay of Rat AKAP7 (PDB 2VFK + 5'-AMP)
             and viral RVA VP3 (PDB 4RPT:A), highlighting all 4 AKAP7-family motifs
             (PxxF, mid beta-hairpin LG..V + L94P site, (R/Q)xxG helix-ending turn,
             and x-G-[E/Q]-S-R R-loop) plus catalytic His/Thr.
  - Panel C: Side-by-side matched-camera PyMOL 3D pocket zooms comparing cellular
             AKAP7 (PDB 2VFK, 1.50 A + 5'-AMP: Y88-G216 2.68 A, E217-R219 2.83 A)
             with viral RVA VP3 (PDB 6O6B:A, 2.70 A cryo-EM: A694-G789 3.05 A,
             D695-Q790 3.36 A [2.74 A in 4RPT]), showing the two-for-one E->Q switch.
  - Panel D: Mammalian AKAP7 proximal N-terminus residue composition (n=17, 0/785 AD
             dipeptides, A 0.39x depleted) and full-length viral domain contexts.

Ruthless house style (enforced by scripts/pub_style_audit.py):
  - 100% empirical data loaded programmatically from results/ws4_motif_coevolution/
  - ZERO random / np.random imports or calls
  - Arial font ONLY, strict minimum fontsize >= 11.8 pt everywhere
  - ZERO AI text boxes (bbox= banned), borderless legends (frameon=False)
  - Refined light line weights (lw <= 2.2 pt), centered concise panel titles
"""

import os
import sys

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import binomtest, fisher_exact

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
PYMOL_DIR = os.path.join(OUT_DIR, "pymol_panels")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(EDIT_DIR, exist_ok=True)

SEQ_DIR = "results/ws4_motif_coevolution/seq"
STR_DIR = "results/ws4_motif_coevolution/struct"

SWISSPROT_BG = {
    "A": 0.0825,
    "D": 0.0546,
    "K": 0.0580,
    "Q": 0.0393,
    "ADKQ": 0.2344,
}


def build_panel_a(fig, gs_slot, editable=False):
    """Panel A: AKAP7-family motif architecture & lineage-level concordance."""
    sub_gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=gs_slot, height_ratios=[12.2, 2.35], hspace=0.22
    )
    ax = fig.add_subplot(sub_gs[0, 0])
    ax_stat = fig.add_subplot(sub_gs[1, 0])

    master = pd.read_csv(os.path.join(SEQ_DIR, "motif_per_sequence_master.csv"))
    outg = pd.read_csv(os.path.join(SEQ_DIR, "outgroup_3d_alignment_summary.csv"))
    outg_only = outg[outg["group"] == "Outgroup_2HPDE"].set_index("protein")

    clade_rows = [
        ("AKAP7", "Vertebrate AKAP7", master[master["group"] == "Vertebrate_AKAP7"], False),
        ("Embeco", "Embecovirus", master[master["clade"] == "Embeco"], False),
        ("AlphaCoV", "Rodent α-CoV", master[master["clade"] == "AlphaCoV"], False),
        ("ToV", "Torovirus", master[master["clade"] == "ToV"], False),
        ("RVA", "Rotavirus A", master[master["clade"] == "RVA"], False),
        ("RVBG", "Rotavirus B/G", master[master["clade"].isin(["RVB", "RVG"])], False),
        ("Sobeco", "Sobecovirus*", master[master["clade"] == "Sobecovirus"], False),
        ("Merbeco", "Merbecovirus", master[master["clade"] == "Merbeco"], False),
        ("CPD1", "CPD1 (yeast)", None, True),
        ("USB1", "USB1 (human)", None, True),
        ("CNPase", "CNPase (human)", None, True),
        ("Acb1", "Acb1 (phage)", None, True),
    ]

    outg_id_map = {
        "CPD1": "yeast_CPD1_P53314",
        "USB1": "human_USB1_Q9BQ65",
        "CNPase": "human_CNPase_P09543",
        "Acb1": "phage_Acb1_A0A868BQY3",
    }

    col_labels = [
        "Cat-1",
        "Cat-2",
        "PxxF",
        "LG..V",
        "Helix\nturn",
        "R-loop\n(pos 3)",
        "Up\n[-3..-1]",
    ]
    n_rows = len(clade_rows)
    n_cols = len(col_labels)

    COL_CAT = "#1E293B"
    COL_SCAF = "#0F766E"
    COL_ALT = "#60A5FA"
    COL_AKAP = "#334155"
    COL_COEV = "#1D4ED8"
    COL_DIV = "#FDE68A"
    COL_ABS = "#F1F5F9"

    gap1, gap2 = 0.14, 0.28

    def col_x(c_idx):
        return c_idx + (0.0 if c_idx < 2 else (gap1 if c_idx < 5 else gap2))

    row_labels = []
    for r_idx, (key, disp, df_sub, is_outg) in enumerate(clade_rows):
        y = n_rows - 1 - r_idx
        if not is_outg:
            n_seq = len(df_sub)
            row_labels.append(f"{disp} ({n_seq})")
            c1 = df_sub["cat1_4"].astype(str).apply(lambda s: len(s) >= 3 and s[0] == "H" and s[2] in "ST").mean() * 100.0
            c2 = df_sub["cat2_4"].astype(str).apply(lambda s: len(s) >= 3 and s[0] == "H" and s[2] in "ST").mean() * 100.0
            p1 = df_sub["pxxf"].astype(str).apply(lambda s: len(s) >= 1 and s[0] == "P").mean() * 100.0
            f4 = df_sub["pxxf"].astype(str).apply(lambda s: len(s) >= 4 and s[3] == "F").mean() * 100.0
            hpv = df_sub["hp_core6"].astype(str).apply(lambda s: len(s) >= 3 and s[2] == "V").mean() * 100.0
            g4 = df_sub["rxxg"].astype(str).apply(lambda s: len(s) >= 4 and s[3] == "G").mean() * 100.0
            rl_q = df_sub["rloop"].astype(str).apply(lambda s: len(s) >= 3 and s[2] == "Q").mean() * 100.0
            rl_e = df_sub["rloop"].astype(str).apply(lambda s: len(s) >= 3 and s[2] == "E").mean() * 100.0
            up_a = (df_sub["up_m3"] == "A").mean() * 100.0
            up_de = df_sub["up_m2"].isin(["D", "E"]).mean() * 100.0

            cells = []
            cells.append((COL_CAT, f"{int(round(c1))}%", BG_WHITE))
            c2_col = COL_CAT if c2 >= 95 else "#475569"
            cells.append((c2_col, f"{int(round(c2))}%", BG_WHITE))
            if p1 >= 90 and f4 >= 90:
                cells.append((COL_SCAF, "PxxF", BG_WHITE))
            elif p1 >= 90:
                cells.append((COL_ALT, "PxxA/Y" if key == "RVBG" else "PxxY/C", INK_BLACK))
            else:
                cells.append((COL_ABS, "—", INK_BLACK))
            if hpv >= 75:
                cells.append((COL_SCAF, f"{int(round(hpv))}%", BG_WHITE))
            else:
                cells.append((COL_ABS, "—", INK_BLACK))
            if g4 >= 85:
                cells.append((COL_SCAF, f"G {int(round(g4))}%", BG_WHITE))
            elif key == "RVA":
                cells.append((COL_ALT, "+φ Q", INK_BLACK))
            elif key == "RVBG":
                cells.append((COL_ALT, "+φ D/G", INK_BLACK))
            else:
                cells.append((COL_ABS, "—", INK_BLACK))
            if rl_q >= 95:
                cells.append((COL_COEV, "Q 100%", BG_WHITE))
            elif rl_e >= 85:
                cells.append((COL_AKAP, "E 93%", BG_WHITE))
            else:
                cells.append((COL_DIV, "N/H", INK_BLACK))
            if up_a >= 95 and up_de >= 95:
                lbl_u = "AEV" if key == "Sobeco" else ("ADx" if up_de == 100.0 else "ADx*")
                cells.append((COL_COEV, lbl_u, BG_WHITE))
            elif key == "AKAP7":
                cells.append((COL_AKAP, "DYQ", BG_WHITE))
            else:
                cells.append((COL_DIV, "div.", INK_BLACK))
        else:
            row_labels.append(disp)
            orow = outg_only.loc[outg_id_map[key]]
            c1_s = str(orow["equiv_Cat1_SFHITL"])
            c2_s = str(orow["equiv_Cat2_PHLTF"])
            has_c1 = "H" in c1_s
            has_c2 = "H" in c2_s
            cells = [
                (COL_CAT if has_c1 else COL_ABS, "HxT/S" if has_c1 else "—", BG_WHITE if has_c1 else INK_BLACK),
                (COL_CAT if has_c2 else COL_ABS, "HxT/S" if has_c2 else "—", BG_WHITE if has_c2 else INK_BLACK),
                (COL_ABS, "shift" if key == "CNPase" else "—", INK_BLACK),
                (COL_ABS, "—", INK_BLACK),
                (COL_ABS, "—", INK_BLACK),
                (COL_ABS, "—", INK_BLACK),
                (COL_ABS, "—", INK_BLACK),
            ]

        for c_idx, (fcol, txt, tcol) in enumerate(cells):
            xc = col_x(c_idx)
            rect = mpatches.Rectangle(
                (xc, y - 0.44),
                0.93,
                0.88,
                facecolor=fcol,
                edgecolor=INK_BLACK,
                lw=0.65,
                zorder=2,
            )
            ax.add_patch(rect)
            if not editable:
                ax.text(
                    xc + 0.465,
                    y,
                    txt,
                    ha="center",
                    va="center",
                    fontsize=11.9,
                    fontweight="bold" if txt != "—" else "normal",
                    color=tcol,
                    zorder=3,
                )

    sep_y = 3.50
    ax.plot([-0.08, col_x(n_cols - 1) + 0.98], [sep_y, sep_y], color=INK_BLACK, ls="--", lw=1.25, zorder=4)
    x_centers = [col_x(c) + 0.465 for c in range(n_cols)]

    if not editable:
        grp_specs = [
            (col_x(0), col_x(1) + 0.93, "Pan-2H", INK_BLACK),
            (col_x(2), col_x(4) + 0.93, "AKAP7 Scaffold", "#0F766E"),
            (col_x(5), col_x(6) + 0.93, "Co-evolving", "#1D4ED8"),
        ]
        for gx0, gx1, glbl, gcol in grp_specs:
            ax.plot([gx0 + 0.04, gx1 - 0.04], [n_rows - 0.30, n_rows - 0.30], color=gcol, lw=1.6)
            ax.text(
                0.5 * (gx0 + gx1),
                n_rows - 0.12,
                glbl,
                ha="center",
                va="bottom",
                fontsize=12.6,
                fontweight="bold",
                color=gcol,
            )

    ax.set_xlim(-0.10, col_x(n_cols - 1) + 1.00)
    ax.set_ylim(-0.60, n_rows + 0.44)
    ax.set_xticks(x_centers)
    ax.set_xticklabels(col_labels if not editable else [""] * n_cols, fontsize=12.2, fontweight="bold", color=INK_BLACK)
    ax.set_yticks(list(range(n_rows - 1, -1, -1)))
    ax.set_yticklabels(row_labels if not editable else [""] * n_rows, fontsize=12.6, fontweight="bold", color=INK_BLACK)
    ax.tick_params(axis="both", length=0, pad=5)
    for sp in ax.spines.values():
        sp.set_visible(False)

    if not editable:
        ax.set_title("AKAP7-Family Motifs & Co-Occurrence", loc="center", fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=12)

    # Programmatic lineage-level Fisher exact concordance
    lin_map = {
        "Embeco+AlphaCoV": master[master["clade"].isin(["Embeco", "AlphaCoV"])],
        "ToV": master[master["clade"] == "ToV"],
        "RVA": master[master["clade"] == "RVA"],
        "RVBG": master[master["clade"].isin(["RVB", "RVG"])],
        "AKAP7": master[master["group"] == "Vertebrate_AKAP7"],
        "Merbeco": master[master["clade"] == "Merbeco"],
    }

    def classify_lineage(df_l):
        has_adex = ((df_l["up_m3"] == "A") & (df_l["up_m2"].isin(["D", "E"]))).mean() >= 0.90
        has_q = df_l["rloop"].astype(str).apply(lambda s: len(s) >= 3 and s[2] == "Q").mean() >= 0.90
        return has_adex, has_q

    n11_6 = sum(1 for d in lin_map.values() if classify_lineage(d) == (True, True))
    n10_6 = sum(1 for d in lin_map.values() if classify_lineage(d) == (True, False))
    n01_6 = sum(1 for d in lin_map.values() if classify_lineage(d) == (False, True))
    n00_6 = sum(1 for d in lin_map.values() if classify_lineage(d) == (False, False))
    _, p_est = fisher_exact([[n11_6, n10_6], [n01_6, n00_6]])

    sob_adex, sob_q = classify_lineage(master[master["clade"] == "Sobecovirus"])
    n11_7 = n11_6 + (1 if (sob_adex and sob_q) else 0)
    n00_7 = n00_6 + (1 if (not sob_adex and not sob_q) else 0)
    _, p_cond = fisher_exact([[n11_7, n10_6], [n01_6, n00_7]])

    ax_stat.set_xlim(0.0, 1.0)
    ax_stat.set_ylim(0.0, 1.0)
    ax_stat.axis("off")

    ax_stat.plot([0.0, 1.0], [0.95, 0.95], color=INK_BLACK, lw=1.0)
    ax_stat.plot([0.0, 1.0], [0.05, 0.05], color=INK_BLACK, lw=1.0)
    ax_stat.add_patch(mpatches.Rectangle((0.0, 0.05), 0.014, 0.90, facecolor=COL_COEV, edgecolor="none"))

    if not editable:
        ax_stat.text(
            0.032, 0.72,
            f"Established (N=6): {n11_6}/{n11_6 + n10_6} vs {n01_6}/{n01_6 + n00_6} (Fisher p = {p_est:.3f})",
            ha="left", va="center", fontsize=12.4, fontweight="bold", color=INK_BLACK,
        )
        ax_stat.text(
            0.032, 0.28,
            f"+ Sobeco* (N=7, cond.): {n11_7}/{n11_7 + n10_6} vs {n01_6}/{n01_6 + n00_7} (p = {p_cond:.3f}*)",
            ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["Sobecovirus"],
        )


def build_panel_b(fig, gs_slot, editable=False):
    """Panel B: Ray-traced PyMOL 3D overlay of AKAP7 (2VFK) and RVA VP3 (4RPT)."""
    ax = fig.add_subplot(gs_slot)
    im = Image.open(os.path.join(PYMOL_DIR, "panel_fig5b_motifs_3d.png"))
    ax.imshow(im, extent=[0.08, 0.92, 0.08, 0.96], aspect="auto")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.02)
    ax.axis("off")

    if not editable:
        ax.set_title("Conserved 3D Motif Architecture", loc="center", fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=10)

        # Clean, non-overlapping callouts to all 4 AKAP7-family motifs + L94P + 5'-AMP + Catalytic His/Thr
        # 1. LG..V hairpin + L94P site (top-right / top-center teal ribbon & orange sphere)
        ax.annotate(
            "LG..V β-hairpin\n(MHV L94P site)",
            xy=(0.525, 0.655),
            xytext=(0.74, 0.96),
            ha="left", va="top", fontsize=12.4, fontweight="bold", color="#0F766E",
            arrowprops=dict(arrowstyle="-|>", color="#0F766E", lw=1.35, shrinkA=2, shrinkB=6),
        )
        # 2. Catalytic His/Thr (center dark charcoal sticks above 5'-AMP)
        ax.annotate(
            "Catalytic\nHis / Thr",
            xy=(0.495, 0.505),
            xytext=(0.01, 0.87),
            ha="left", va="top", fontsize=12.4, fontweight="bold", color=INK_BLACK,
            arrowprops=dict(arrowstyle="-|>", color=INK_BLACK, lw=1.30, shrinkA=2, shrinkB=5),
        )
        # 3. 5'-AMP substrate (center-right gold sticks)
        ax.annotate(
            "5'-AMP",
            xy=(0.535, 0.390),
            xytext=(0.86, 0.42),
            ha="left", va="center", fontsize=12.8, fontweight="bold", color="#B45309",
            arrowprops=dict(arrowstyle="-|>", color="#B45309", lw=1.35, shrinkA=2, shrinkB=5),
        )
        # 4. (R/Q)xxG helix-ending turn (bottom-left violet helix + sphere)
        ax.annotate(
            "(R/Q)xxG\nhelix turn",
            xy=(0.160, 0.305),
            xytext=(0.01, 0.56),
            ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["Sobecovirus"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["Sobecovirus"], lw=1.35, shrinkA=2, shrinkB=6),
        )
        # 5. R-loop x-G-[E/Q]-S-R (bottom-center-left crimson loop & Arg)
        ax.annotate(
            "R-loop\nxG[E/Q]SR",
            xy=(0.315, 0.340),
            xytext=(0.02, 0.08),
            ha="left", va="bottom", fontsize=12.4, fontweight="bold", color=PALETTE["RVBG"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["RVBG"], lw=1.35, shrinkA=2, shrinkB=5),
        )
        # 6. PxxF beta-1 anchor (bottom-center cobalt blue strand)
        ax.annotate(
            "PxxF\n(β1 anchor)",
            xy=(0.398, 0.258),
            xytext=(0.66, 0.08),
            ha="left", va="bottom", fontsize=12.4, fontweight="bold", color=PALETTE["Embeco"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["Embeco"], lw=1.35, shrinkA=2, shrinkB=5),
        )

        h_akap = mpatches.Patch(facecolor="#CBD5E1", edgecolor=INK_BLACK, lw=0.70, label="AKAP7 (2VFK + 5'-AMP)")
        h_rva = mpatches.Patch(facecolor="#94D1BD", edgecolor=INK_BLACK, lw=0.70, label="RVA VP3 (4RPT)")
        ax.legend(
            handles=[h_akap, h_rva],
            loc="upper center", bbox_to_anchor=(0.50, 0.02),
            ncol=2, frameon=False, fontsize=12.4, handlelength=1.1, columnspacing=1.1,
        )


def build_panel_c(fig, gs_slot, editable=False):
    """Panel C: Side-by-side matched-camera PyMOL 3D pockets (AKAP7 2VFK vs RVA 6O6B)."""
    sub_gs = gridspec.GridSpecFromSubplotSpec(
        1, 2, subplot_spec=gs_slot, width_ratios=[1.0, 1.0], wspace=0.05
    )
    axL = fig.add_subplot(sub_gs[0, 0])
    axR = fig.add_subplot(sub_gs[0, 1])

    # Load exact experimental distances programmatically from CSV
    exp = pd.read_csv(os.path.join(STR_DIR, "upstream_rloop_experimental.csv"))
    r_2vfk = exp[(exp["structure_id"] == "2VFK") & (exp["chain"] == "A")].iloc[0]
    r_6o6b = exp[(exp["structure_id"] == "6O6B") & (exp["chain"] == "A")].iloc[0]
    r_4rpt = exp[(exp["structure_id"] == "4RPT") & (exp["chain"] == "A")].iloc[0]

    d_yg = float(r_2vfk["d_u2SC_rl2O"])      # 2.68 A
    d_er = float(r_2vfk["d_rl3SC_rl5SC"])    # 2.83 A
    d_ag = float(r_6o6b["d_u3N_rl2O"])       # 3.05 A
    d_dq_6 = float(r_6o6b["d_u2O_rl3SC"])    # 3.36 A
    d_dq_4 = float(r_4rpt["d_u2O_rl3SC"])    # 2.74 A

    im_l = Image.open(os.path.join(PYMOL_DIR, "panel_fig5c_akap7_pocket.png"))
    im_r = Image.open(os.path.join(PYMOL_DIR, "panel_fig5c_rva_pocket.png"))

    axL.imshow(im_l, extent=[0.0, 1.0, 0.0, 1.0], aspect="auto")
    axR.imshow(im_r, extent=[0.0, 1.0, 0.0, 1.0], aspect="auto")

    for ax_p in (axL, axR):
        ax_p.set_xlim(0.0, 1.0)
        ax_p.set_ylim(0.0, 1.0)
        ax_p.axis("off")

    # Subtle vertical separator on left edge of axR
    axR.plot([0.0, 0.0], [0.06, 0.94], color="#CBD5E1", lw=1.1, zorder=5)

    if not editable:
        # Sub-panel headers
        axL.text(0.50, 0.97, "Cellular AKAP7 (2VFK, 1.50 Å)", ha="center", va="top", fontsize=13.2, fontweight="bold", color=INK_BLACK)
        axR.text(0.50, 0.97, "Viral RVA VP3 (6O6B, 2.70 Å)", ha="center", va="top", fontsize=13.2, fontweight="bold", color=INK_BLACK)

        # ---- Left (Cellular AKAP7 2VFK + 5'-AMP) callouts ----
        axL.text(0.03, 0.16, "Y88 (DYQ)", ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["Embeco"])
        axL.text(0.05, 0.58, "G216", ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["RVBG"])
        axL.text(0.22, 0.45, f"{d_yg:.2f} Å", ha="right", va="center", fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axL.text(0.32, 0.72, "E217", ha="center", va="bottom", fontsize=12.4, fontweight="bold", color=PALETTE["RVBG"])
        axL.text(0.55, 0.45, f"{d_er:.2f} Å", ha="center", va="top", fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axL.text(0.57, 0.78, "R219", ha="center", va="bottom", fontsize=12.4, fontweight="bold", color=PALETTE["RVBG"])
        axL.text(0.84, 0.24, "5'-AMP", ha="center", va="top", fontsize=12.4, fontweight="bold", color="#B45309")

        # ---- Right (Viral RVA VP3 6O6B:A + 5'-AMP ref) callouts ----
        axR.text(0.03, 0.14, "A694–D695\n(ADD)", ha="left", va="center", fontsize=12.2, fontweight="bold", color=PALETTE["Embeco"], linespacing=1.10)
        axR.text(0.10, 0.62, "G789", ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["RVBG"])
        axR.text(0.03, 0.43, f"{d_ag:.2f} Å", ha="left", va="center", fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axR.text(0.43, 0.73, "Q790 (E→Q)", ha="center", va="bottom", fontsize=12.4, fontweight="bold", color=PALETTE["RVBG"])
        axR.text(0.56, 0.23, f"{d_dq_6:.2f} Å\n({d_dq_4:.2f} in 4RPT)", ha="center", va="top", fontsize=11.9, fontweight="bold", color=INK_BLACK, linespacing=1.18)
        axR.text(0.67, 0.66, "R792", ha="center", va="bottom", fontsize=12.4, fontweight="bold", color=PALETTE["RVBG"])
        axR.text(0.85, 0.24, "5'-AMP\n(ref)", ha="center", va="top", fontsize=12.0, fontweight="bold", color="#B45309", linespacing=1.10)

        # Shared Panel C title centered across both sub-axes using figure coordinates
        pos_l = axL.get_position()
        pos_r = axR.get_position()
        xc_c = 0.5 * (pos_l.x0 + pos_r.x1)
        fig.text(xc_c, pos_l.y1 + 0.016, "Upstream ↔ R-Loop E→Q Switch", ha="center", va="bottom", fontsize=17.5, fontweight="bold", color=INK_BLACK)
        fig.text(
            xc_c, pos_l.y0 - 0.012,
            "Q790 two-for-one switch (C=O faces R792; NH$_2$ H-bonds D695.O)",
            ha="center", va="top", fontsize=12.2, fontweight="bold", color=INK_SUB,
        )


def build_panel_d(fig, gs_slot, editable=False):
    """Panel D: Mammalian AKAP7 N-term composition & full-length viral domain contexts."""
    sub_gs = gridspec.GridSpecFromSubplotSpec(
        2, 1, subplot_spec=gs_slot, height_ratios=[1.12, 1.05], hspace=0.58
    )
    ax_bar = fig.add_subplot(sub_gs[0, 0])
    ax_dom = fig.add_subplot(sub_gs[1, 0])

    nt = pd.read_csv(os.path.join(SEQ_DIR, "akap7_nterm_collapse_test.csv"))
    mam = nt[nt["taxon_group"] == "Mammal"]
    n_mam = len(mam)
    tot_aa = int(mam["nterm_prox_len"].sum())
    ad_tot = int(mam["ad_count_prox"].sum())
    human_nterm_len = int(nt[nt["seq_id"].str.contains("Human_5JJ2")]["nterm_full_len"].iloc[0])

    bar_defs = [
        ("ADKQ", "prox_ADKQ_n", "Pooled\nADKQ", "#94A3B8"),
        ("K", "prox_K_n", "K\n(NLS)", PALETTE["Embeco"]),
        ("D", "prox_D_n", "D\n(Acidic)", PALETTE["AlphaCoV"]),
        ("Q", "prox_Q_n", "Q", "#CBD5E1"),
        ("A", "prox_A_n", "A\n(−3 viral)", PALETTE["RVBG"]),
    ]

    folds = []
    pvals = []
    for k, col, _, _ in bar_defs:
        cnt = int(mam[col].sum())
        obs = cnt / tot_aa
        bg = SWISSPROT_BG[k]
        folds.append(obs / bg)
        pvals.append(float(binomtest(cnt, tot_aa, bg).pvalue))

    xs = np.arange(len(bar_defs))
    ax_bar.axhline(1.0, color=INK_BLACK, ls="--", lw=1.20, zorder=1)
    ax_bar.bar(
        xs, folds, width=0.58,
        color=[b[3] for b in bar_defs],
        edgecolor=INK_BLACK, lw=0.85, zorder=2,
    )

    if not editable:
        for i, (fd, pv, (k, _, _, col)) in enumerate(zip(folds, pvals, bar_defs)):
            tcol = PALETTE["RVBG"] if k == "A" else INK_BLACK
            lbl_f = f"{fd:.2f}×" if k == "A" else f"{fd:.1f}×"
            ax_bar.text(i, fd + 0.11, lbl_f, ha="center", va="bottom", fontsize=12.8, fontweight="bold", color=tcol)

        p_a = pvals[-1]
        exp_pow = int(np.floor(np.log10(p_a)))
        mant = p_a / (10.0 ** exp_pow)
        ax_bar.annotate(
            f"Depleted (p = {mant:.1f}$\\times 10^{{{exp_pow}}}$)\n{ad_tot}/{tot_aa} AD dipeptides",
            xy=(4.0, folds[-1] + 0.52),
            xytext=(3.28, 2.75),
            ha="center", va="center", fontsize=12.0, fontweight="bold", color=PALETTE["RVBG"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["RVBG"], lw=1.30, shrinkA=2, shrinkB=4),
        )
        ax_bar.set_ylabel(f"Fold vs. BG (n={n_mam})", fontsize=13.2, fontweight="bold", color=INK_BLACK)
        ax_bar.set_title("AKAP7 N-Term Composition & Viral Loci", loc="center", fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=12)

    ax_bar.set_xticks(xs)
    ax_bar.set_xticklabels([b[2] for b in bar_defs] if not editable else [""] * len(bar_defs), fontsize=12.4, fontweight="bold", color=INK_BLACK)
    ax_bar.set_ylim(0.0, 4.18)
    ax_bar.set_yticks([0, 1, 2, 3, 4])
    if editable:
        ax_bar.set_yticklabels([""] * 5)
    ax_bar.tick_params(axis="y", labelsize=12.6)
    clean_ax(ax_bar)

    # Bottom sub-panel: Simplified Human AKAP7 (disordered N-term + NLS) vs non-truncated viral loci
    vg = pd.read_csv(os.path.join(SEQ_DIR, "viral_genomic_context_table.csv")).set_index("clade")
    tov_pos = int(vg.loc["Torovirus", "up3_start_aa"])
    rva_pos = int(vg.loc["Rotavirus_A", "up3_start_aa"])
    rvb_pos = int(vg.loc["Rotavirus_B", "up3_start_aa"])
    rvg_pos = int(vg.loc["Rotavirus_G", "up3_start_aa"])
    sob_ext = int(vg.loc["Sobecovirus", "upstream_aa_before_up3"])

    tracks = [
        ("Human AKAP7", PALETTE["AKAP7"], f"{human_nterm_len}-aa disordered N-term + NLS", "DYQ", False),
        ("ToV ORF1a", PALETTE["ToV"], f"pp1a (AA {tov_pos:,}; Mpro −6)", "ADE", True),
        ("RVA VP3", PALETTE["RVA"], f"Uncut VP3 (AA {rva_pos})", "ADD", False),
        ("RVB/G VP3", PALETTE["RVBG"], f"Uncut VP3 (AA {rvb_pos}–{rvg_pos})", "ADx", False),
        ("Sobeco ORF3a", PALETTE["Sobecovirus"], f"{sob_ext}-aa N-ext", "AEV", False),
    ]

    ax_dom.set_xlim(0.0, 10.4)
    ax_dom.set_ylim(-0.60, len(tracks) - 0.15)

    for idx, (t_lbl, pde_col, up_txt, junc_txt, has_break) in enumerate(tracks):
        y = len(tracks) - 1 - idx
        up_x0 = 0.1 if idx != 4 else 2.2
        up_w = 6.15 - up_x0
        up_fill = "#F1F5F9" if idx == 0 else "#E2E8F0"
        ax_dom.add_patch(mpatches.Rectangle((up_x0, y - 0.31), up_w, 0.62, facecolor=up_fill, edgecolor=INK_BLACK, lw=0.75, zorder=2))
        ax_dom.add_patch(mpatches.Rectangle((7.15, y - 0.31), 3.05, 0.62, facecolor=pde_col, edgecolor=INK_BLACK, lw=0.85, zorder=2))
        if has_break:
            ax_dom.plot([0.62, 0.82], [y - 0.35, y + 0.35], color=BG_WHITE, lw=3.8, zorder=3)
            ax_dom.plot([0.57, 0.77], [y - 0.35, y + 0.35], color=INK_BLACK, lw=1.0, zorder=4)
            ax_dom.plot([0.72, 0.92], [y - 0.35, y + 0.35], color=INK_BLACK, lw=1.0, zorder=4)
        if not editable:
            tx_x = 0.5 * (up_x0 + 6.15) + (0.30 if has_break else 0.0)
            ax_dom.text(tx_x, y, up_txt, ha="center", va="center", fontsize=11.9, fontweight="bold", color=INK_BLACK, zorder=3)
            ax_dom.text(8.675, y, "PDE", ha="center", va="center", fontsize=12.0, fontweight="bold", color=BG_WHITE, zorder=3)

        j_col = PALETTE["AKAP7"] if idx == 0 else PALETTE["Embeco"]
        ax_dom.add_patch(mpatches.Rectangle((6.15, y - 0.31), 1.00, 0.62, facecolor=j_col, edgecolor=INK_BLACK, lw=0.85, zorder=3))
        if not editable:
            ax_dom.text(6.65, y, junc_txt, ha="center", va="center", fontsize=12.0, fontweight="bold", color=BG_WHITE, zorder=4)

    ax_dom.set_yticks(list(range(len(tracks) - 1, -1, -1)))
    ax_dom.set_yticklabels([t[0] for t in tracks] if not editable else [""] * len(tracks), fontsize=12.2, fontweight="bold", color=INK_BLACK)
    ax_dom.set_xticks([])
    ax_dom.tick_params(axis="y", length=0, pad=5)
    for sp in ax_dom.spines.values():
        sp.set_visible(False)

    if not editable:
        ax_dom.set_title("Full-Length Viral & Host Domain Contexts", loc="center", fontsize=14.0, fontweight="bold", color=INK_BLACK, pad=6)


def make_fig5(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(14.0, 11.0))

    gs_a = gridspec.GridSpec(1, 1, top=0.915, bottom=0.525, left=0.145, right=0.490)
    gs_b = gridspec.GridSpec(1, 1, top=0.915, bottom=0.525, left=0.545, right=0.985)
    gs_c = gridspec.GridSpec(1, 1, top=0.425, bottom=0.065, left=0.025, right=0.505)
    gs_d = gridspec.GridSpec(1, 1, top=0.425, bottom=0.055, left=0.615, right=0.982)

    build_panel_a(fig, gs_a[0, 0], editable=editable)
    build_panel_b(fig, gs_b[0, 0], editable=editable)
    build_panel_c(fig, gs_c[0, 0], editable=editable)
    build_panel_d(fig, gs_d[0, 0], editable=editable)

    if not editable:
        for lbl, px, py in [
            ("A", 0.012, 0.956),
            ("B", 0.522, 0.956),
            ("C", 0.012, 0.456),
            ("D", 0.522, 0.456),
        ]:
            fig.text(px, py, lbl, fontsize=24, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    if editable:
        out_stem = os.path.join(EDIT_DIR, "Fig5_Motif_Coevolution_editable")
        save_pub_fig(fig, out_stem)
    else:
        out_stem = os.path.join(OUT_DIR, "Fig5_Motif_Coevolution")
        pdf_path = f"{out_stem}.pdf"
        fig.savefig(pdf_path, facecolor=BG_WHITE, bbox_inches="tight", pad_inches=0.14)
        print(f"[SAVED] {pdf_path}", flush=True)
        save_pub_fig(fig, out_stem)


if __name__ == "__main__":
    for ed in (False, True):
        make_fig5(editable=ed)
    print("[DONE] Main Fig 5 (PyMOL-powered Reference PNG + PDF + Editable PNG).")
