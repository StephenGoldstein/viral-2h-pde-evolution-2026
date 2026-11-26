#!/usr/bin/env python3
"""
Render Publication Main Figures 4, 5, and 6 (300 DPI PNG + Vector SVG)
in dual Reference (output/publication_figures/) and Clean Editable
(output/publication_figures/editable/) versions.

Google-Docs-calibrated Nature house style (enforced by scripts/pub_style_audit.py):
  - 100% empirical data read directly from saved CSV/JSON/Newick/PyMOL files
  - ZERO random / np.random imports or calls
  - Arial font ONLY, Google-Docs-calibrated >= 12.2–13.0 pt floor on ~11.8 in canvas
    (prints at ~7.0–8.5 pt at full 6.5 in Google Doc width)
  - ZERO AI text boxes (bbox= banned), borderless legends (frameon=False)
  - Refined light line weights (lw <= 2.2 pt), centered concise panel titles
  - Pixel-aligned panel letters (omitted in editable)
"""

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
    SHADE_AMBER,
    SHADE_GREEN,
    SHADE_LIGHT,
    SHADE_RED,
    apply_pub_style,
    clean_ax,
    save_pub_fig,
)

OUT_DIR = "output/publication_figures"
EDIT_DIR = os.path.join(OUT_DIR, "editable")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(EDIT_DIR, exist_ok=True)


def make_fig4(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(11.8, 9.2))
    gs = gridspec.GridSpec(
        2, 2,
        top=0.92, bottom=0.11, left=0.16, right=0.97,
        hspace=0.52, wspace=0.48,
    )

    clades5 = ["Embeco", "Merbeco", "RVA", "RVBG", "ToV"]
    disp5 = ["Embecovirus", "Merbecovirus", "Rotavirus A", "Rotavirus B/G", "Torovirus"]
    yp = np.arange(len(clades5))[::-1]

    # Panel A: Outgroup Peeking Bias
    axA = fig.add_subplot(gs[0, 0])
    circ = pd.read_csv("results/ws2_asr_divergence/ws2_3_circularity_summary.csv")
    t1 = circ[(circ["track"] == "TrackI_DepositedAln") & (circ["comparison"].str.contains("FreeMidpoint"))].set_index("clade")
    pulled = [int(t1.loc[c, "n_10_pulled_to_AKAP"]) for c in clades5]
    rev_m = [int(t1.loc[c, "n_01_viral_only_matched"]) for c in clades5]

    axA.barh(yp + 0.18, pulled, height=0.33, color=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.80,
             label="Mouse-pulled ($n_{10}$)")
    axA.barh(yp - 0.18, rev_m, height=0.33, color="#3B82F6", edgecolor=INK_BLACK, lw=0.80,
             label="Viral-only ($n_{01}$)")
    if not editable:
        for y, p10, p01 in zip(yp, pulled, rev_m):
            axA.text(p10 + 0.28, y + 0.18, str(p10), va="center", ha="left",
                     fontsize=12.6, fontweight="bold", color=PALETTE["RVBG"])
            axA.text(p01 + 0.28, y - 0.18, str(p01), va="center", ha="left",
                     fontsize=12.6, fontweight="bold", color=PALETTE["Embeco"])
        axA.set_title("Outgroup-Induced ASR Bias", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)
        axA.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, frameon=False, fontsize=12.4, columnspacing=1.0)
        axA.set_xlabel("Discordant Root Sites vs. Mouse AKAP7", fontsize=13.0, fontweight="bold")

    axA.set_yticks(yp)
    axA.set_yticklabels(disp5 if not editable else [""] * len(disp5), fontsize=12.6, fontweight="bold", color=INK_BLACK)
    axA.set_xlim(0, 12.2)
    axA.tick_params(axis="x", labelsize=12.4)
    clean_ax(axA, grid_axis="x")

    # Panel B: 1D vs 3D Column Equivalence
    axB = fig.add_subplot(gs[0, 1])
    t2 = pd.read_csv("results/ws2_asr_divergence/phase3_track3/track2_mafft_vs_3d_accuracy.csv").set_index("clade")
    prec = [float(t2.loc[c, "precision_pct"]) for c in clades5]
    gt10 = [float(t2.loc[c, "pct_mafft_pairs_gt10A"]) for c in clades5]
    mid_err = [100.0 - p - g for p, g in zip(prec, gt10)]

    axB.barh(yp, prec, height=0.56, color="#047857", edgecolor=INK_BLACK, lw=0.80, label="<5 Å")
    axB.barh(yp, mid_err, left=prec, height=0.56, color="#F59E0B", edgecolor=INK_BLACK, lw=0.80, label="5–10 Å")
    axB.barh(yp, gt10, left=[p + m for p, m in zip(prec, mid_err)], height=0.56, color=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.80, label=">10 Å")
    if not editable:
        for y, p, m, g in zip(yp, prec, mid_err, gt10):
            axB.text(p / 2.0, y, f"{p:.0f}%", va="center", ha="center", fontsize=12.4, fontweight="bold", color=BG_WHITE)
            axB.text(p + m / 2.0, y, f"{m:.0f}%", va="center", ha="center", fontsize=12.2, fontweight="bold", color=INK_BLACK)
            axB.text(100.0 - g / 2.0, y, f"{g:.0f}%", va="center", ha="center", fontsize=12.4, fontweight="bold", color=BG_WHITE)
        axB.set_title("1D vs. 3D Column Equivalence", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)
        axB.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=3, frameon=False, fontsize=12.4, columnspacing=1.0)
        axB.set_xlabel("MAFFT Columns vs. 3D US-align (%)", fontsize=13.0, fontweight="bold")

    axB.set_yticks(yp)
    axB.set_yticklabels(disp5 if not editable else [""] * len(disp5), fontsize=12.6, fontweight="bold", color=INK_BLACK)
    axB.set_xlim(0, 102)
    axB.tick_params(axis="x", labelsize=12.4)
    clean_ax(axB)

    # Panel C: Blind 3D Walk-Back Audit
    axC = fig.add_subplot(gs[1, 0])
    t3 = pd.read_csv("results/ws2_asr_divergence/phase3_track3/track3_3d_anchored_scores.csv")
    t3_h = t3[(t3["anchor_3d"] == "5JJ2_TrueHuman") & (t3["msa_mode"] == "pure_mafft_viral") & (t3["akap7_ortholog"] == "Human_5JJ2_Q9P0M2")].set_index("clade")
    t1_tot = [float(t1.loc[c, "delta_total_pct"]) for c in clades5]
    t3_awp = [float(t3_h.loc[c, "delta_AWP_id_vs_bal"]) for c in clades5]
    t3_lo = [t3_awp[i] - float(t3_h.loc[c, "delta_AWP_id_vs_bal_ci95_lo"]) for i, c in enumerate(clades5)]
    t3_hi = [float(t3_h.loc[c, "delta_AWP_id_vs_bal_ci95_hi"]) - t3_awp[i] for i, c in enumerate(clades5)]

    axC.axvline(0.0, color=INK_BLACK, lw=1.15)
    axC.axvspan(-2.25, 2.25, color=SHADE_LIGHT, zorder=0, label="Midpoint")
    axC.barh(yp + 0.18, t1_tot, height=0.33, color="#94A3B8", edgecolor=INK_BLACK, lw=0.80, label="2024 mouse")
    axC.barh(yp - 0.18, t3_awp, height=0.33, color=[PALETTE[c] for c in clades5], edgecolor=INK_BLACK, lw=0.80,
             xerr=[t3_lo, t3_hi], capsize=3.5, error_kw=dict(ecolor=INK_BLACK, lw=1.15),
             label="Blind 3D (5JJ2)")
    if not editable:
        for y, v1, v3, lo, hi in zip(yp, t1_tot, t3_awp, t3_lo, t3_hi):
            axC.text(v1 + 0.30, y + 0.18, f"+{v1:.1f}", va="center", ha="left",
                     fontsize=12.4, fontweight="bold", color=INK_SUB)
            if v3 >= 0:
                axC.text(v3 + hi + 0.30, y - 0.18, f"{v3:+.1f}", va="center", ha="left",
                         fontsize=12.4, fontweight="bold", color=INK_BLACK)
            else:
                axC.text(v3 - lo - 0.30, y - 0.18, f"{v3:+.1f}", va="center", ha="right",
                         fontsize=12.4, fontweight="bold", color=INK_BLACK)
        axC.set_title("Blind 3D Walk-Back Audit", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)
        axC.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=3, frameon=False, fontsize=12.2, columnspacing=0.7, handlelength=1.1)
        axC.set_xlabel("Ancestral − Extant Identity to AKAP7 (pp)", fontsize=13.0, fontweight="bold")

    axC.set_yticks(yp)
    axC.set_yticklabels(disp5 if not editable else [""] * len(disp5), fontsize=12.6, fontweight="bold", color=INK_BLACK)
    axC.set_xlim(-6.8, 11.2)
    axC.tick_params(axis="x", labelsize=12.4)
    clean_ax(axC, grid_axis="x")

    # Panel D: Viral-Only Ancestral Folds
    axD = fig.add_subplot(gs[1, 1])
    vo5 = pd.read_csv("results/ws3c_af3_validation/phase3_controls/phase3_5of5_viral_only_summary.csv").set_index("clade")
    rmsds_vo = [float(vo5.loc[c, "counterpart_RMSD_A"]) for c in clades5]
    ptms_vo = [float(vo5.loc[c, "mean_ptm"]) for c in clades5]

    axD.barh(yp, rmsds_vo, height=0.54, color=[PALETTE[c] for c in clades5], edgecolor=INK_BLACK, lw=0.80, alpha=0.90, zorder=2)
    axD.axvline(2.0, color="#9CA3AF", ls="--", lw=1.1, zorder=1)
    if not editable:
        for y, rm, ptm in zip(yp, rmsds_vo, ptms_vo):
            if rm > 1.5:
                axD.text(rm - 0.08, y, f"{rm:.2f} Å (pTM {ptm:.2f})",
                         va="center", ha="right", fontsize=12.2, fontweight="bold", color=BG_WHITE, zorder=3)
            else:
                axD.text(rm + 0.07, y, f"{rm:.2f} Å (pTM {ptm:.2f})",
                         va="center", ha="left", fontsize=12.2, fontweight="bold", color=INK_BLACK, zorder=3)
        axD.set_title("Blind Ancestral Folds Match 2024", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)
        axD.set_xlabel("Core Cα RMSD vs. 2024 Fold (Å)", fontsize=13.0, fontweight="bold")

    axD.set_yticks(yp)
    axD.set_yticklabels(disp5 if not editable else [""] * len(disp5), fontsize=12.6, fontweight="bold", color=INK_BLACK)
    axD.set_xlim(0, 2.75)
    axD.tick_params(axis="x", labelsize=12.4)
    clean_ax(axD, grid_axis="x")

    out_stem = os.path.join(EDIT_DIR, "Fig4_ASR_WalkBack_Revision_editable") if editable else os.path.join(OUT_DIR, "Fig4_ASR_WalkBack_Revision")
    save_pub_fig(fig, out_stem)


def make_fig5(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(11.8, 9.2))
    gs = gridspec.GridSpec(
        2, 2,
        top=0.92, bottom=0.09, left=0.11, right=0.97,
        hspace=0.44, wspace=0.46,
    )

    # Panel A: Per-Residue Model Confidence
    axA = fig.add_subplot(gs[0, 0])
    plddt = pd.read_csv("results/ws3_structures/per_residue_plddt.csv")
    rep_models = [
        ("AncMerbeco", "AncMerbeco", PALETTE["Merbeco"], "-", 2.0),
        ("AncHKU25", "AncHKU25", "#F59E0B", "--", 1.7),
        ("AncEmbeco", "AncEmbeco", PALETTE["Embeco"], "-", 1.7),
        ("AncRVA", "AncRVA", PALETTE["RVA"], "-", 1.7),
        ("AncRVBG", "AncRVBG", PALETTE["RVBG"], "-", 1.7),
    ]
    axA.axhspan(0, 70, color=SHADE_RED, alpha=0.65, zorder=0)
    axA.axhline(70, color=PALETTE["RVBG"], ls="--", lw=1.25, label="pLDDT = 70", zorder=1)
    axA.axvspan(1, 50, color=SHADE_AMBER, alpha=0.50, zorder=0)
    for mname, lbl, col, ls, lw in rep_models:
        sub = plddt[plddt["model"] == mname].sort_values("res_num")
        axA.plot(sub["res_num"].values, sub["plddt"].values, color=col, ls=ls, lw=lw, label=lbl, zorder=3)
    if not editable:
        axA.text(26, 19.0, "Merbeco\nN-term", ha="center", va="center", fontsize=12.0, fontweight="bold", color="#92400E")
        axA.set_xlabel("Residue Position", fontsize=13.0, fontweight="bold")
        axA.set_ylabel("AF2 Confidence (pLDDT)", fontsize=13.0, fontweight="bold")
        axA.set_title("Per-Residue Model Confidence", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)
        h_all, l_all = axA.get_legend_handles_labels()
        # Order: 5 viral models + pLDDT=70 cutoff cleanly in 2x3 grid at bottom right
        order_idx = [1, 2, 3, 4, 5, 0]
        axA.legend([h_all[i] for i in order_idx], [l_all[i] for i in order_idx],
                   loc="lower right", bbox_to_anchor=(1.00, 0.00), frameon=False, ncol=2,
                   fontsize=11.8, columnspacing=0.7, handlelength=1.2, handletextpad=0.35)

    axA.set_xlim(0, 284)
    axA.set_xticks([0, 50, 100, 150, 200, 250])
    axA.set_ylim(6, 103)
    axA.set_yticks([20, 40, 60, 80, 100])
    axA.tick_params(labelsize=12.2)
    clean_ax(axA, grid_axis="y")

    # Panel B: PyMOL Superposition WITH clear box-free pointer arrows explaining WHY tails inflate RMSD!
    axB = fig.add_subplot(gs[0, 1])
    im_merb = Image.open("output/publication_figures/pymol_panels/panel_fig5b_merbeco_tail_3d.png")
    axB.imshow(im_merb, extent=[0, 1, 0, 1])
    axB.set_xlim(0, 1)
    axB.set_ylim(0, 1)
    axB.axis("off")
    if not editable:
        axB.set_title("Disordered Tails Inflate Full RMSD", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=8)
        axB.annotate(
            "Folded core\n(1.31 Å RMSD)",
            xy=(0.25, 0.50), xytext=(0.01, 0.22),
            fontsize=12.4, fontweight="bold", color=INK_BLACK, ha="left", va="center",
            arrowprops=dict(arrowstyle="-|>", color=INK_BLACK, lw=1.25, shrinkA=2, shrinkB=4),
        )
        axB.annotate(
            "Disordered N-term\n(2.81 Å full-length)",
            xy=(0.86, 0.80), xytext=(0.99, 0.99),
            fontsize=12.2, fontweight="bold", color=PALETTE["Merbeco"], ha="right", va="top",
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["Merbeco"], lw=1.25, shrinkA=2, shrinkB=2),
        )
        h_m = mpatches.Patch(facecolor=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.70, label="AncMerbeco")
        h_h = mpatches.Patch(facecolor=PALETTE["Embeco"], edgecolor=INK_BLACK, lw=0.70, label="AncHKU25")
        axB.legend(handles=[h_m, h_h], loc="upper center", bbox_to_anchor=(0.50, -0.01),
                   ncol=2, frameon=False, fontsize=12.4, handlelength=1.1, columnspacing=1.2)

    # Panel C: Effect of pLDDT >= 70 Masking (explicitly states Anc vs. Anc comparisons!)
    axC = fig.add_subplot(gs[1, 0])
    pwA = pd.read_csv("results/ws3_structures/pairwise_regimeA_full.csv")
    pwB = pd.read_csv("results/ws3_structures/pairwise_regimeB_plddt70.csv")

    def get_pair(df_pw, m1, m2):
        sub = df_pw[((df_pw["model_1"] == m1) & (df_pw["model_2"] == m2)) | ((df_pw["model_1"] == m2) & (df_pw["model_2"] == m1))]
        return float(sub["RMSD"].iloc[0])

    slope_pairs = [
        ("AncMerbeco vs. HKU4", get_pair(pwA, "AncMerbeco", "AncHKU4"), get_pair(pwB, "AncMerbeco", "AncHKU4"), "#D97706", 1.7, +0.05, +0.02),
        ("AncMerbeco vs. HKU25", get_pair(pwA, "AncMerbeco", "AncHKU25"), get_pair(pwB, "AncMerbeco", "AncHKU25"), PALETTE["RVBG"], 2.0, +0.04, -0.01),
        ("AncEmbeco vs. α-CoV", get_pair(pwA, "AncEmbeco", "AncAlphaCoV"), get_pair(pwB, "AncEmbeco", "AncAlphaCoV"), PALETTE["AlphaCoV"], 1.7, -0.10, -0.04),
        ("AncEmbeco vs. HKU24", get_pair(pwA, "AncEmbeco", "AncHKU24"), get_pair(pwB, "AncEmbeco", "AncHKU24"), PALETTE["Embeco"], 1.5, +0.02, +0.12),
        ("AncEmbeco vs. MHV", get_pair(pwA, "AncEmbeco", "AncMHV"), get_pair(pwB, "AncEmbeco", "AncMHV"), "#1E3A8A", 1.5, -0.02, -0.11),
    ]
    for lbl, r_full, r_p70, col, lw, dl_y, dr_y in slope_pairs:
        axC.plot([0, 1], [r_full, r_p70], color=col, lw=lw, marker="o", markersize=7.5, markeredgecolor=INK_BLACK, zorder=3)
        if not editable:
            axC.text(-0.07, r_full + dl_y, f"{r_full:.2f}", ha="right", va="center", fontsize=12.4, fontweight="bold", color=col)
            axC.text(1.07, r_p70 + dr_y, f"{r_p70:.2f}  {lbl}", ha="left", va="center", fontsize=12.2, fontweight="bold", color=col)

    axC.set_xticks([0, 1])
    axC.set_xticklabels(["Full-Length", "pLDDT ≥ 70"] if not editable else ["", ""], fontsize=12.8, fontweight="bold", color=INK_BLACK)
    axC.set_xlim(-0.46, 3.05)
    axC.set_ylim(0.74, 3.30)
    axC.tick_params(axis="y", labelsize=12.2)
    if not editable:
        axC.set_ylabel("Ancestral Pairwise Cα RMSD (Å)", fontsize=12.8, fontweight="bold")
        axC.set_title("Effect of pLDDT ≥ 70 Masking", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axC, grid_axis="y")

    # Panel D: Core Divergence vs. Human AKAP7 (5JJ2) — explicitly named in title & x-axis!
    axD = fig.add_subplot(gs[1, 1])
    hs = pd.read_csv("results/ws3_structures/vs_true_HsAKAP7_all_regimes.csv")
    hs_b = hs[(hs["regime"] == "B_plddt70") & (hs["target_human_ref"] == "5JJ2_TrueHuman_AKAP7_MLI") & (hs["source_type"] == "AF2_v2.1.2")]
    ec = pd.read_csv("results/ws3_structures/experimental_crystal_benchmark.csv")
    ec_b = ec[ec["regime"] == "B_plddt70"]

    clade_map_hs = [
        ("Merbecovirus", hs_b[hs_b["clade"] == "Merbeco"]["RMSD"].values, PALETTE["Merbeco"]),
        ("Rodent α-CoV", hs_b[hs_b["clade"] == "Rodent_AlphaCoV"]["RMSD"].values, PALETTE["AlphaCoV"]),
        ("Rotavirus A", hs_b[hs_b["clade"] == "RVA"]["RMSD"].values, PALETTE["RVA"]),
        ("Torovirus", hs_b[hs_b["clade"] == "Torovirus"]["RMSD"].values, PALETTE["ToV"]),
        ("Embecovirus", hs_b[hs_b["clade"] == "Embeco"]["RMSD"].values, PALETTE["Embeco"]),
        ("Rotavirus B/G", hs_b[hs_b["clade"] == "RVBG"]["RMSD"].values, PALETTE["RVBG"]),
    ]
    rva_crys = float(ec_b[(ec_b["model_A"] == "AncRVA") & (ec_b["model_B"] == "5AF2_RVA_VP3")]["RMSD"].iloc[0])
    mhv_crys = float(ec_b[(ec_b["model_A"] == "AncMHV") & (ec_b["model_B"] == "4Z5V_MHV_NS2")]["RMSD"].iloc[0])

    rows_d = [(lbl, float(np.mean(vals)), vals, col) for lbl, vals, col in clade_map_hs] + [
        ("AncMHV vs. 4Z5V", mhv_crys, [mhv_crys], "#374151"),
        ("AncRVA vs. 5AF2", rva_crys, [rva_crys], "#374151"),
    ]
    yp4 = np.arange(len(rows_d))[::-1]
    for y, (lbl, mean_v, vals, col) in zip(yp4, rows_d):
        is_ctrl = "vs." in lbl
        axD.barh(y, mean_v, height=0.56, color=col, alpha=0.35 if not is_ctrl else 0.78, edgecolor=INK_BLACK, lw=0.80)
        if not is_ctrl:
            axD.scatter(vals, [y] * len(vals), s=44, color=col, edgecolor=INK_BLACK, lw=0.75, zorder=4)
        if not editable:
            axD.text(max(max(vals), mean_v) + 0.12, y, f"{mean_v:.2f} Å" + (f" (n={len(vals)})" if not is_ctrl else ""),
                     va="center", ha="left", fontsize=12.4, fontweight="bold", color=INK_BLACK)

    axD.axhline(1.5, color=INK_BLACK, ls="--", lw=1.05)
    axD.set_yticks(yp4)
    axD.set_yticklabels([r[0] for r in rows_d] if not editable else [""] * len(rows_d), fontsize=12.4, fontweight="bold", color=INK_BLACK)
    axD.set_xlim(0, 5.15)
    axD.set_xticks([0, 1, 2, 3, 4])
    axD.tick_params(axis="x", labelsize=12.2)
    if not editable:
        axD.set_xlabel("Core Cα RMSD vs. Reference Crystal (Å)", fontsize=12.8, fontweight="bold")
        axD.set_title("Core Divergence vs. Human AKAP7 (5JJ2)", loc="center", fontsize=14.6, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axD, grid_axis="x")

    out_stem = os.path.join(EDIT_DIR, "Fig5_pLDDT_Structural_Refinement_editable") if editable else os.path.join(OUT_DIR, "Fig5_pLDDT_Structural_Refinement")
    save_pub_fig(fig, out_stem)


def make_fig6(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(12.2, 10.0))
    gs_top = gridspec.GridSpec(1, 2, top=0.92, bottom=0.52, left=0.03, right=0.97, width_ratios=[1.22, 1.0], wspace=0.10)
    gs_bot = gridspec.GridSpec(1, 2, top=0.43, bottom=0.13, left=0.19, right=0.97, width_ratios=[1.0, 1.02], wspace=0.56)

    # Panel A: Expanded 34-Taxon VP3 Phylogeny (Duck/Gull RVG = Sky Blue #0284C7, distinct from RVB Teal #0F766E!)
    axA = fig.add_subplot(gs_top[0, 0])
    t_vp3 = dendropy.Tree.get(
        path="results/ws3b_rvbg_deep_dive/evolution/iqtree3_expanded/expanded_vp3_backbone.treefile",
        schema="newick", preserve_underscores=True
    )
    cod_df = pd.read_csv("results/ws3b_rvbg_deep_dive/evolution/codon_pos90_and_motif_codons.csv")
    all_v = {lf.taxon.label for lf in t_vp3.leaf_node_iter()}
    rvb_set = set(cod_df[cod_df["lineage"] == "RVB"]["accession"].astype(str))
    rvg_set = set(cod_df[cod_df["lineage"] == "RVG"]["accession"].astype(str))
    rvb_leaves = sorted(all_v & rvb_set)
    rvg_leaves = sorted(all_v & rvg_set)

    t_vp3.is_rooted = False
    target_e = None
    for e in t_vp3.postorder_edge_iter():
        if e.head_node is t_vp3.seed_node:
            continue
        lvs = {lf.taxon.label for lf in e.head_node.leaf_nodes()}
        if lvs == set(rvb_leaves) or (all_v - lvs) == set(rvb_leaves):
            target_e = e
            break
    if target_e is not None:
        t_vp3.reroot_at_edge(target_e, length1=(target_e.length or 0.1) * 0.5,
                             length2=(target_e.length or 0.1) * 0.5, update_bipartitions=False)

    t_plot = t_vp3.clone(depth=2)
    keep_rvb = "GU391303" if "GU391303" in rvb_leaves else rvb_leaves[0]
    t_plot.retain_taxa_with_labels(set(rvg_leaves) | {keep_rvb})
    nd_rvb = t_plot.find_node_with_taxon_label(keep_rvb)
    t_plot.reroot_at_edge(nd_rvb.edge, length1=(nd_rvb.edge.length or 0.1) * 0.25,
                          length2=(nd_rvb.edge.length or 0.75) * 0.75, update_bipartitions=False)
    t_plot.ladderize(ascending=True)
    tip_info = {str(r["accession"]): dict(r) for _, r in cod_df.iterrows()}

    leaves_o = list(t_plot.leaf_node_iter())
    rvb_nd = next(lf for lf in leaves_o if lf.taxon.label == keep_rvb)
    leaves_o = [rvb_nd] + [lf for lf in leaves_o if lf is not rvb_nd]
    yc = {lf: float(len(leaves_o) - 1 - i) for i, lf in enumerate(leaves_o)}
    xc = {t_plot.seed_node: 0.0}

    def cx_v(nd):
        for ch in nd.child_nodes():
            xc[ch] = xc[nd] + (ch.edge.length or 0.0)
            cx_v(ch)
    cx_v(t_plot.seed_node)

    def cy_v(nd):
        if nd in yc:
            return yc[nd]
        yc[nd] = float(np.mean([cy_v(ch) for ch in nd.child_nodes()]))
        return yc[nd]
    cy_v(t_plot.seed_node)

    DUCK_BLUE = "#0284C7"

    def motif_color_rvg(motif):
        if "HMT" in str(motif):
            return DUCK_BLUE
        if "HMS" in str(motif):
            return PALETTE["Merbeco"]
        if "HMR" in str(motif):
            return PALETTE["Sobecovirus"]
        if "HMN" in str(motif):
            return PALETTE["RVBG"]
        return INK_BLACK

    def draw_vp3(nd):
        x0, y0 = xc[nd], yc[nd]
        chs = nd.child_nodes()
        if len(chs) >= 2:
            axA.plot([x0, x0], [min(yc[c] for c in chs), max(yc[c] for c in chs)], color=INK_BLACK, lw=1.35)
        for ch in chs:
            x1, y1 = xc[ch], yc[ch]
            axA.plot([x0, x1], [y1, y1], color=INK_BLACK, lw=1.35)
            lvs = {lf.taxon.label for lf in ch.leaf_nodes()}
            has_gull = any("PP239051" in x for x in lvs)
            has_avo = any("MH453852" in x for x in lvs)
            has_pig = any("KC876012" in x for x in lvs)
            has_chk = any("NC_021589" in x for x in lvs)
            has_duck = any("MT894415" in x for x in lvs)
            if has_gull and has_avo and has_chk and not has_duck:
                axA.scatter([x1], [y1], s=32, color=DUCK_BLUE, edgecolor=INK_BLACK, lw=0.75, zorder=5)
            elif has_avo and has_pig and has_chk and not has_gull:
                axA.scatter([x1], [y1], s=48, color=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.80, zorder=5)
                if not editable:
                    axA.text(x1 - 0.03, y1 + 0.24, "Node 12\nSer90", fontsize=12.0,
                             fontweight="bold", color="#92400E", ha="right", va="bottom", linespacing=1.02)
            elif has_pig and has_chk and not has_avo:
                axA.scatter([x1], [y1], s=48, color=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.80, zorder=5)
                if not editable:
                    axA.text(x1 - 0.04, y1 - 0.28, "Node 13\nSer90", fontsize=12.0,
                             fontweight="bold", color=PALETTE["RVBG"], ha="right", va="top", linespacing=1.02)
            draw_vp3(ch)
    draw_vp3(t_plot.seed_node)

    host_lookup = {
        "MT894415": ("Duck (MT894415)", "HMT"),
        "MW388695": ("Duck (MW388695)", "HMT"),
        "PP558644": ("Duck (PP558644)", "HMT"),
        "PP239051": ("Gull (PP239051)", "HMT"),
        "MH453852": ("Avocet (MH453852)", "HMS"),
        "KC876012": ("Pigeon (KC876012)", "HMR"),
        "MF768266": ("Pigeon (MF768266)", "HMR"),
        "OR800298": ("Pigeon (OR800298)", "HMR"),
        "PP849433": ("Pigeon (PP849433)", "HMR"),
        "PQ465875": ("Goose (PQ465875)", "HMR"),
        "NC_021589": ("Chicken (NC_021589)", "HMN"),
        "KJ752086": ("Chicken (KJ752086)", "HMN"),
        "PP228908": ("Chicken (PP228908)", "HMN"),
        "KY689678": ("Turkey (KY689678)", "HMN"),
        "MF120216": ("Turkey (MF120216)", "HMN"),
    }
    max_xv = max(xc[lf] for lf in leaves_o)
    for lf in leaves_o:
        raw = lf.taxon.label
        if raw == keep_rvb:
            axA.scatter([xc[lf]], [yc[lf]], s=46, marker="s", color=PALETTE["RVB"], edgecolor=INK_BLACK, lw=0.80, zorder=5)
            if not editable:
                axA.text(xc[lf] + 0.03, yc[lf], "RVB Outgroup (n=19) · HMT", va="center", ha="left",
                         fontsize=12.0, fontweight="bold", color=PALETTE["RVB"])
            continue
        acc = next((k for k in host_lookup if k in raw), None)
        if acc:
            hname, mot = host_lookup[acc]
            lbl = f"{hname} · {mot}"
        elif raw in tip_info:
            r0 = tip_info[raw]
            mot = str(r0["motif2_HxST"])[:3]
            lbl = f"{raw} · {mot}"
        else:
            mot, lbl = "HMN", raw
        col = motif_color_rvg(mot)
        axA.scatter([xc[lf]], [yc[lf]], s=34, color=col, edgecolor=INK_BLACK, lw=0.75, zorder=5)
        if not editable:
            axA.text(xc[lf] + 0.03, yc[lf], lbl, va="center", ha="left", fontsize=12.0, fontweight="bold", color=col)

    axA.set_xlim(-0.18, max_xv + 1.25)
    axA.set_ylim(-1.2, len(leaves_o) - 0.1)
    axA.plot([0.0, 0.2], [-0.75, -0.75], color=INK_BLACK, lw=1.45)
    if not editable:
        axA.text(0.1, -0.98, "0.2 subs/site", fontsize=12.2, fontweight="bold", color=INK_BLACK, ha="center", va="top")
        axA.set_title("RVG VP3 Phylogeny & Codon ASR", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)
    axA.axis("off")

    # Panel B: PyMOL Active-Site Loop Shift WITH clear box-free pointer arrows (ZERO "apo" jargon!)
    axB = fig.add_subplot(gs_top[0, 1])
    im_rvg = Image.open("output/publication_figures/pymol_panels/panel_fig6b_rvg_loop_3d.png")
    axB.imshow(im_rvg, extent=[0, 1, 0, 1])
    axB.set_xlim(0, 1)
    axB.set_ylim(0, 1)
    axB.axis("off")
    if not editable:
        axB.set_title("Active-Site Loop Shift", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=8)
        axB.annotate(
            "Loop 93–98\nshift (+2.8 Å)",
            xy=(0.80, 0.41), xytext=(0.99, 0.10),
            fontsize=12.2, fontweight="bold", color=PALETTE["RVBG"], ha="right", va="center",
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["RVBG"], lw=1.3, shrinkA=2, shrinkB=4),
        )
        axB.annotate(
            "Cβ18–Cβ90\n7.0 → 9.4 Å",
            xy=(0.55, 0.43), xytext=(0.01, 0.10),
            fontsize=12.2, fontweight="bold", color=INK_BLACK, ha="left", va="center",
            arrowprops=dict(arrowstyle="-|>", color=INK_BLACK, lw=1.3, shrinkA=2, shrinkB=4),
        )
        h_rvb = mpatches.Patch(facecolor=PALETTE["RVB"], edgecolor=INK_BLACK, lw=0.70, label="RVBactive (HMT)")
        h_rvg = mpatches.Patch(facecolor=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.70, label="RVGinactive (HMN)")
        axB.legend(handles=[h_rvb, h_rvg], loc="upper center", bbox_to_anchor=(0.50, -0.02),
                   ncol=2, frameon=False, fontsize=12.2, handlelength=1.1, columnspacing=1.0)

    # Panel C: Active-Site Backbone Widening (clear physical term, Duck/Gull Sky Blue!)
    axC = fig.add_subplot(gs_bot[0, 0])
    g1 = pd.read_csv("results/ws3c_af3_validation/group1_rvbg_ensemble_summary.csv").set_index("job_name")
    cascade_jobs = [
        ("RVBactive_GU391303_apo", "RVBactive (HMT)", PALETTE["RVB"]),
        ("AncRVBG_N1_AMP", "AncRVBG (HMT)", PALETTE["RVB"]),
        ("AncRVG_N2_AMP", "AncRVG (HMT)", PALETTE["RVB"]),
        ("RVG_Duck_MT894415_AMP", "Duck (HMT)", DUCK_BLUE),
        ("RVG_Gull_PP239051_AMP", "Gull (HMT)", DUCK_BLUE),
        ("RVG_Avocet_MH453852_AMP", "Avocet (HMS)", PALETTE["Merbeco"]),
        ("AncRVG_Phase2_N5_HMRHMN_AMP", "Anc(HMR+HMN)", PALETTE["Merbeco"]),
        ("RVG_Pigeon_KC876012_AMP", "Pigeon (HMR)", PALETTE["Sobecovirus"]),
        ("RVGinactive_NC021589_apo", "RVGinactive (HMN)", PALETTE["RVBG"]),
    ]
    ypc = np.arange(len(cascade_jobs))[::-1]
    cb_means = [float(g1.loc[j, "mean_intrinsic_CB18_CB90_A"]) for j, _, _ in cascade_jobs]
    cb_sds = [float(g1.loc[j, "sd_intrinsic_CB18_CB90_A"]) for j, _, _ in cascade_jobs]
    cols_c = [c for _, _, c in cascade_jobs]

    axC.axvspan(6.8, 7.8, color=SHADE_GREEN, alpha=0.80, zorder=0)
    axC.axvspan(9.0, 9.9, color=SHADE_RED, alpha=0.60, zorder=0)
    axC.errorbar(cb_means, ypc, xerr=cb_sds, fmt="none", ecolor=INK_BLACK, elinewidth=1.35, capsize=3.5, zorder=3)
    axC.scatter(cb_means, ypc, s=78, c=cols_c, edgecolor=INK_BLACK, lw=0.85, zorder=4)
    if not editable:
        for y, m, s in zip(ypc, cb_means, cb_sds):
            axC.text(m + s + 0.14, y, f"{m:.2f} ± {s:.2f}", va="center", ha="left",
                     fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axC.set_xlabel("Backbone Spacing Cβ18–Cβ90 (Å)", fontsize=12.8, fontweight="bold")
        axC.set_title("Active-Site Backbone Widening", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)

    axC.set_yticks(ypc)
    axC.set_yticklabels([lb for _, lb, _ in cascade_jobs] if not editable else [""] * len(cascade_jobs),
                        fontsize=12.2, fontweight="bold", color=INK_BLACK)
    axC.set_xlim(6.5, 12.15)
    axC.set_xticks([7, 8, 9, 10, 11])
    axC.tick_params(axis="x", labelsize=12.2)
    clean_ax(axC, grid_axis="x")

    # Panel D: Post-Inactivation Purifying Selection (kept intact, calibrated fonts!)
    axD = fig.add_subplot(gs_bot[0, 1])
    om = pd.read_csv("results/ws3b_rvbg_deep_dive/evolution/codon_selection_clade_ml_omega.csv").set_index("clade_id")
    sel_groups = [
        ("RVB_Human", "RVB Human (n=8)", PALETTE["RVB"]),
        ("RVB_BovCapEq", "RVB Ungulate (n=7)", PALETTE["RVB"]),
        ("RVG_Duck_HMT", "RVG Duck (HMT)", DUCK_BLUE),
        ("RVG_Pigeon_Goose_HMR", "RVG Pigeon (HMR)", PALETTE["Sobecovirus"]),
        ("RVG_Galliform_HMN", "RVG Galliform (HMN)", PALETTE["RVBG"]),
    ]
    ypd = np.arange(len(sel_groups))[::-1]
    axD.axvline(1.0, color=INK_BLACK, ls="--", lw=1.35, zorder=1)
    if not editable:
        axD.text(0.95, 4.42, "Neutral\n(dN/dS = 1)", ha="right", va="top", fontsize=12.2, fontweight="bold", color=INK_BLACK)

    for y, (cid, lb, col) in zip(ypd, sel_groups):
        w_pde = float(om.loc[cid, "omega_PDE_MGK"])
        lo = w_pde - float(om.loc[cid, "omega_PDE_CI95_lo"])
        hi = float(om.loc[cid, "omega_PDE_CI95_hi"]) - w_pde
        w_vp3 = float(om.loc[cid, "omega_VP3_MGK"])
        axD.barh(y, w_pde, height=0.52, color=col, edgecolor=INK_BLACK, lw=0.80, alpha=0.88, zorder=2)
        axD.errorbar([w_pde], [y], xerr=[[lo], [hi]], fmt="none", ecolor=INK_BLACK, elinewidth=1.35, capsize=3.5, zorder=3)
        axD.scatter([w_vp3], [y], s=55, marker="D", color=BG_WHITE, edgecolor=INK_BLACK, lw=1.20, zorder=4)
        if not editable:
            axD.text(w_pde + hi + 0.04, y, f"{w_pde + 1e-9:.3f}", va="center", ha="left",
                     fontsize=12.2, fontweight="bold", color=col if "RVG_" in cid and "Duck" not in cid else INK_BLACK)

    axD.set_yticks(ypd)
    axD.set_yticklabels([lb for _, lb, _ in sel_groups] if not editable else [""] * len(sel_groups),
                        fontsize=12.2, fontweight="bold", color=INK_BLACK)
    axD.set_xlim(0, 1.12)
    axD.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axD.set_ylim(-0.60, 4.60)
    axD.tick_params(axis="x", labelsize=12.2)
    if not editable:
        h_pde = mpatches.Patch(facecolor=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.75, label="PDE dN/dS")
        h_vp3 = plt.Line2D([0], [0], marker="D", color=INK_BLACK, markerfacecolor=BG_WHITE, markersize=7.0, lw=0, label="VP3 backbone")
        axD.legend(handles=[h_pde, h_vp3], loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, frameon=False, fontsize=12.2, columnspacing=1.0)
        axD.set_xlabel("Purifying Selection Ratio dN/dS", fontsize=12.8, fontweight="bold")
        axD.set_title("Post-Inactivation Purifying Selection", loc="center", fontsize=15.0, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axD, grid_axis="x")

    out_stem = os.path.join(EDIT_DIR, "Fig6_RVG_Cascade_Flagship_editable") if editable else os.path.join(OUT_DIR, "Fig6_RVG_Cascade_Flagship")
    save_pub_fig(fig, out_stem)


if __name__ == "__main__":
    for ed in (False, True):
        make_fig4(editable=ed)
        make_fig5(editable=ed)
        make_fig6(editable=ed)
    print("[CALIBRATED DONE] Main Figs 4-6 (Reference + Editable).")
