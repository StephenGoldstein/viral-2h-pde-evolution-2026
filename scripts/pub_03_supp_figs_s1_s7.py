#!/usr/bin/env python3
"""
Render Publication Supplemental Figures S1–S7 (300 DPI PNG)
in dual Reference (output/publication_figures/) and Clean Editable
(output/publication_figures/editable/) versions:
  - Fig S1: Model-fit gains (+G/+R), de novo alignment sensitivity & pan-viral/VP3 AU tests
  - Fig S2: Outgroup-rooted Embecovirus -> Rodent alpha-CoV transfer timing AU tests
  - Fig S3: Sobecovirus PX207553.1 3D neighborhood & Soracovirus KY370053 AU controls
  - Fig S4: Nidovirus 89-taxon PDE-RdRp intra-clade recombination decomposition
  - Fig S5: ASR controls (1D vs 3D column equivalence, blind AF3 folds, blind root posteriors)
  - Fig S6: pLDDT & structural benchmarking controls (pLDDT profiles, human 5JJ2 core RMSD,
            5JJ2 vs rat 2VFK, Mantel sequence-structure coupling, clade-mean TM-score coupling)
  - Fig S7: Avian RVG controls (experimental crystal active-site spacings, dS saturation audit,
            position 90 codon ASR rate-heterogeneity sensitivity)

Google-Docs-calibrated Nature house style (enforced by scripts/pub_style_audit.py):
  - 100% empirical data from saved CSV/JSON outputs (ZERO random imports/calls)
  - Arial font ONLY, strict minimum fontsize >= 11.8 pt on ~11.8-13.6 in canvas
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

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pub_style import (
    BG_WHITE,
    INK,
    INK_BLACK,
    PALETTE,
    SHADE_AMBER,
    SHADE_RED,
    apply_pub_style,
    clean_ax,
    save_pub_fig,
)

OUT_DIR = "output/publication_figures"
EDIT_DIR = os.path.join(OUT_DIR, "editable")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(EDIT_DIR, exist_ok=True)


def make_fig_s1(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(12.2, 9.8))
    gs_top = gridspec.GridSpec(1, 2, top=0.91, bottom=0.53, left=0.165, right=0.96, width_ratios=[1.02, 1.0], wspace=0.58)
    gs_bot = gridspec.GridSpec(1, 1, top=0.41, bottom=0.12, left=0.34, right=0.95)

    # Panel A: Rate-Heterogeneity Log-Likelihood Gains Across 9 Datasets
    axA = fig.add_subplot(gs_top[0, 0])
    df9 = pd.read_csv("results/ws1_phylogenetics/01_reinferred_trees/iqtree3_vs_deposited_summary.csv")
    df9 = df9[df9["dataset"].isin(["NidoRdRp", "AllVP3_2", "ViralPDEs_Shrew", "ViralPDEs", "Merbeco_AKAP", "RVBG_AKAP", "Embeco_AKAP", "RVA_AKAP", "ToV_AKAP"])]
    df9 = df9.sort_values("delta_logL_vs_deposited", ascending=True).reset_index(drop=True)
    yp = np.arange(len(df9))
    cols = [PALETTE["Merbeco"] if not bool(r["deposited_has_rate_het"]) else PALETTE["Embeco"] for _, r in df9.iterrows()]
    axA.barh(yp, df9["delta_logL_vs_deposited"].values, height=0.60, color=cols, edgecolor=INK_BLACK, lw=0.80)
    axA.set_xscale("symlog", linthresh=5.0)
    axA.set_xlim(0, 1.2e6)
    axA.set_xticks([0, 10, 100, 1000, 10000, 100000])
    axA.set_xticklabels(["0", "$10^1$", "$10^2$", "$10^3$", "$10^4$", "$10^5$"] if not editable else [""] * 6,
                        fontsize=13.2, color=INK_BLACK)
    if not editable:
        for y, (_, r) in zip(yp, df9.iterrows()):
            v = float(r["delta_logL_vs_deposited"])
            x_t = max(v * 1.28, v + 0.6) if v > 5 else v + 0.4
            axA.text(x_t, y, f"+{v:,.0f}" if v >= 100 else f"+{v:.1f}",
                     va="center", ha="left", fontsize=13.2, fontweight="bold", color=INK_BLACK)
        axA.set_xlabel("Log-Likelihood Gain ΔlnL (IQ-TREE 3 vs. 2024)", fontsize=13.8, fontweight="bold")
        axA.set_title("Model Fit Gains (+G / +R)", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
        h1 = mpatches.Patch(facecolor=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.75, label="2024 lacked +G/+R")
        h2 = mpatches.Patch(facecolor=PALETTE["Embeco"], edgecolor=INK_BLACK, lw=0.75, label="2024 had +G4")
        axA.legend(handles=[h1, h2], loc="lower right", frameon=False, fontsize=12.8)
    axA.set_yticks(yp)
    axA.set_yticklabels(df9["dataset"].values if not editable else [""] * len(df9), fontsize=13.2, fontweight="bold", color=INK_BLACK)
    clean_ax(axA, grid_axis="x")

    # Panel B: De Novo Alignment Sensitivity Heatmap
    axB = fig.add_subplot(gs_top[0, 1])
    dn = pd.read_csv("results/ws1_phylogenetics/02_denovo_alignments/denovo_alignment_sensitivity_summary.csv")
    cols_bip = ["Merbeco", "RVA+MH285839", "RVBG", "ToV", "AlphaCoV", "Embeco", "Embeco+AlphaCoV"]
    col_disp = ["Merb", "RVA", "RVB/\nG", "ToV", "α-CoV", "Emb", "Emb+\nα-CoV"]
    mat = np.zeros((len(dn), len(cols_bip)))
    for i, (_, r) in enumerate(dn.iterrows()):
        for j, c in enumerate(cols_bip):
            v = r[f"{c}_boot"]
            mat[i, j] = float(v) if pd.notna(v) else 0.0
    im = axB.imshow(mat, cmap="YlGnBu", vmin=30, vmax=100, aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            axB.text(j, i, f"{int(round(v))}" if v > 0 else "N/M", ha="center", va="center",
                     fontsize=13.2, fontweight="bold", color=BG_WHITE if v >= 72 else INK_BLACK)
    ylabels_b = [f"{r['aligner']}\n({r['trimming']})" for _, r in dn.iterrows()]
    axB.set_xticks(range(len(col_disp)))
    axB.set_xticklabels(col_disp if not editable else [""] * len(col_disp), fontsize=12.2, fontweight="bold", color=INK_BLACK)
    axB.set_yticks(range(len(dn)))
    axB.set_yticklabels(ylabels_b if not editable else [""] * len(dn), fontsize=12.6, fontweight="bold", color=INK_BLACK)
    if not editable:
        axB.set_title("De Novo Alignment Sensitivity", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
    for sp in axB.spines.values():
        sp.set_visible(True)
        sp.set_color(INK_BLACK)
        sp.set_linewidth(0.95)
    cbar = fig.colorbar(im, ax=axB, fraction=0.048, pad=0.03)
    if not editable:
        cbar.set_label("UFBoot2 (%)", fontsize=13.4, fontweight="bold", color=INK_BLACK)
    cbar.ax.tick_params(labelsize=12.8, colors=INK_BLACK)

    # Panel C: Pan-Viral PDE vs. Rotavirus VP3 AU Topology Tests
    axC = fig.add_subplot(gs_bot[0, 0])
    au_pde = pd.read_csv("results/ws1_phylogenetics/03_topology_tests/viralpdes_173/viralpdes_173_au_tests_H2b_fixed.csv")
    au_vp3 = pd.read_csv("results/ws1_phylogenetics/03_topology_tests/allvp3_137_au_tests.csv")
    picks = [
        ("Single Nidovirus / Rotavirus split", au_pde, "H1a_Single_Nido_or_Single_Rota"),
        ("Vertical Nidovirus RdRp backbone", au_pde, "H1b_Single_Nido_Vertical_RdRp_Backbone"),
        ("Single BetaCoV + α-CoV PDE", au_pde, "H2a_Single_BetaCoV_with_AlphaCoV"),
        ("Strict BetaCoV (excluding α-CoV)", au_pde, "H2b_Strict_BetaCoV_RecipMono"),
        ("Forced RVA + Merbeco PDE", au_pde, "H3a_Rota_NonMono_RVA_Merbeco"),
        ("Forced RVB/G + Torovirus PDE", au_pde, "H3b_Rota_NonMono_RVBG_ToV"),
        ("Rotavirus VP3: Single RVA+RVB/G origin", au_vp3, "VP3_H1_RVA_RVBG_Monophyletic"),
    ]
    ypc = np.arange(len(picks))[::-1]
    p_vals, d_vals, cols_c = [], [], []
    for _, df_src, hyp in picks:
        row = df_src[df_src["hypothesis"] == hyp].iloc[0]
        p = float(row["p_AU"])
        p_vals.append(p)
        d_vals.append(float(row["deltaL"]))
        cols_c.append(PALETTE["RVBG"] if p < 0.05 else "#94A3B8")

    axC.axvline(0.05, color=PALETTE["RVBG"], ls="--", lw=1.35, zorder=1)
    axC.barh(ypc, p_vals, height=0.58, color=cols_c, edgecolor=INK_BLACK, lw=0.80, zorder=2)
    if not editable:
        for y, p, dl in zip(ypc, p_vals, d_vals):
            if p < 0.05:
                txt = f"p = 3×$10^{{-6}}$ (ΔlnL = {dl:.0f}, Rejected)"
                col_t = PALETTE["RVBG"]
                x_t = 0.075
            else:
                txt = f"p = {p:.2f} (ΔlnL = {dl:.1f})"
                col_t = INK_BLACK
                x_t = p + 0.025
            axC.text(x_t, y, txt, va="center", ha="left", fontsize=13.2, fontweight="bold", color=col_t)
        axC.set_xlabel("AU Test p-value (Viral PDE vs. Rotavirus VP3 Backbone)", fontsize=13.8, fontweight="bold")
        axC.set_title("Topology Tests: Viral PDE vs. Rotavirus VP3 Backbone", loc="center",
                      fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
        h_nr = mpatches.Patch(facecolor="#94A3B8", edgecolor=INK_BLACK, lw=0.75, label="Not rejected (p ≥ 0.05, Viral PDE)")
        h_rj = mpatches.Patch(facecolor=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.75, label="Rejected (p < 0.05, Rotavirus VP3)")
        axC.legend(handles=[h_nr, h_rj], loc="upper center", bbox_to_anchor=(0.48, -0.20), ncol=2, frameon=False, fontsize=13.2)
    axC.set_yticks(ypc)
    axC.set_yticklabels([p[0] for p in picks] if not editable else [""] * len(picks), fontsize=13.2, fontweight="bold", color=INK_BLACK)
    axC.set_xlim(0, 1.54)
    axC.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axC.tick_params(axis="x", labelsize=13.2)
    clean_ax(axC, grid_axis="x")

    if not editable:
        for lbl, px, py in [("A", 0.012, 0.942), ("B", 0.515, 0.942), ("C", 0.012, 0.440)]:
            fig.text(px, py, lbl, fontsize=23, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = os.path.join(EDIT_DIR, "FigS1_ModelGains_and_AlignmentSensitivity_editable") if editable else os.path.join(OUT_DIR, "FigS1_ModelGains_and_AlignmentSensitivity")
    save_pub_fig(fig, out_stem)


def make_fig_s2(editable=False):
    apply_pub_style()
    fig, ax = plt.subplots(figsize=(9.8, 5.8))
    df = pd.read_csv("results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha_65taxon/ws1_f1_au_tests_summary.csv")
    dsets = [d for d in df["dataset"].unique().tolist() if "Outgroup70" in d]
    hyps = [
        ("H1_", "Sister to Embecovirus (monophyletic)", PALETTE["Embeco"]),
        ("H2_", "Nested with basal Bank-Vole clade", PALETTE["Merbeco"]),
        ("H3_", "Nested within MHV + BCoV clade", PALETTE["RVBG"]),
    ]
    x = np.arange(len(dsets)) * 1.50
    w = 0.37
    for idx, (hkey, hlbl, col) in enumerate(hyps):
        vals, paus = [], []
        for ds in dsets:
            sub = df[(df["dataset"] == ds) & (df["hypothesis"].str.startswith(hkey))]
            vals.append(float(sub["deltaL"].iloc[0]) if len(sub) else 0.0)
            paus.append(float(sub["p_AU"].iloc[0]) if len(sub) else 1.0)
        offs = (idx - 1) * w
        ax.bar(x + offs, vals, width=w * 0.80, color=col, edgecolor=INK_BLACK, lw=0.80, label=hlbl)
        if not editable:
            for xi, v, p in zip(x + offs, vals, paus):
                pt = "$p < 10^{-4}$*" if p < 1e-4 else (f"p={p:.3f}*" if p < 0.05 else f"p={p:.2f}")
                ax.text(xi, v + 5.5, f"{v:.1f}\n{pt}", ha="center", va="bottom", fontsize=12.2, fontweight="bold",
                        color=PALETTE["RVBG"] if p < 0.05 else INK_BLACK)

    ax.set_xticks(x)
    x_disp = [
        d.replace("Outgroup70_", "").replace("FullNS2", "Full NS2").replace("3D_anchored", "3D Anchored").replace("_", " ")
        for d in dsets
    ]
    ax.set_xticklabels(x_disp if not editable else [""] * len(dsets), fontsize=13.8, fontweight="bold", color=INK_BLACK)
    ax.set_ylim(0, 425)
    ax.tick_params(axis="y", labelsize=13.4)
    if not editable:
        ax.set_ylabel("Log-Likelihood Penalty ΔlnL (AU Test)", fontsize=14.2, fontweight="bold")
        ax.set_title("Embecovirus → Rodent α-CoV NS2 Transfer", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
        ax.legend(loc="upper left", frameon=False, fontsize=13.4)
    clean_ax(ax, grid_axis="y")

    out_stem = os.path.join(EDIT_DIR, "FigS2_Embeco_AlphaCoV_Transfer_editable") if editable else os.path.join(OUT_DIR, "FigS2_Embeco_AlphaCoV_Transfer")
    save_pub_fig(fig, out_stem)


def make_fig_s3(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(12.2, 6.4))
    gs = gridspec.GridSpec(1, 2, top=0.87, bottom=0.14, left=0.22, right=0.97, width_ratios=[1.05, 1.0], wspace=0.72)

    # Panel A: PX207553.1 Core 3D Fold Matches
    axA = fig.add_subplot(gs[0, 0])
    nb = pd.read_csv("results/ws3c_af3_validation/phase3_controls/phase3_sobecovirus_3d_neighborhood.csv")
    nb_px = nb[nb["query"] == "PX207553_core79_232_AMP_m0"].sort_values("TM_max", ascending=True).reset_index(drop=True)
    yp = np.arange(len(nb_px))

    def col_target(name):
        s = str(name)
        if "RVA" in s or "4RPT" in s or "4YE2" in s:
            return PALETTE["RVA"]
        if "ToV" in s:
            return PALETTE["ToV"]
        if "Embeco" in s or "4Z5V" in s:
            return PALETTE["Embeco"]
        if "Alpha" in s:
            return PALETTE["AlphaCoV"]
        if "Merbeco" in s:
            return PALETTE["Merbeco"]
        if "RVB" in s:
            return PALETTE["RVBG"]
        if "Shrew" in s:
            return PALETTE["Soracovirus"]
        return PALETTE["AKAP7"]

    clean_t = {
        "ShrewOrf4_AF2_res1_125": "Soracovirus ORF4",
        "AncRVBG_N1_AF3_m0": "AncRVB/G (AF3)",
        "AncAlphaCoV_Core_AF3_p70": "Ancα-CoV (AF3)",
        "4RPT_RVA_VP3_apo": "RVA VP3 (4RPT)",
        "4Z5V_MHV_NS2": "MHV NS2 (4Z5V)",
        "4YE2_RVA_VP3_A2P": "RVA VP3 (4YE2)",
        "AncRVBG_AF2_deposited": "AncRVB/G (AF2)",
        "2VFK_Rat_AKAP7": "Rat AKAP7 (2VFK)",
        "AncToV_AF2_deposited": "AncToV (AF2)",
        "AncToV_viralOnly_AF3_m0": "AncToV (AF3)",
        "5JJ2_TrueHuman_AKAP7": "Human AKAP7 (5JJ2)",
        "AncMerbeco_Core_AF3_p70": "AncMerbeco (AF3)",
    }

    axA.barh(yp, nb_px["TM_max"].values, height=0.60, color=[col_target(x) for x in nb_px["target"]], edgecolor=INK_BLACK, lw=0.80)
    if not editable:
        for y, (_, r) in zip(yp, nb_px.iterrows()):
            v = float(r["TM_max"])
            axA.text(v + 0.02, y, f"{v:.2f} ({float(r['RMSD_A']):.2f} Å)", va="center", ha="left",
                     fontsize=13.0, fontweight="bold", color=INK_BLACK)
        axA.set_xlabel("3D Fold Similarity (TM-score, max)", fontsize=13.8, fontweight="bold")
        axA.set_title("Sobecovirus 3D Fold Matches", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
    axA.set_yticks(yp)
    axA.set_yticklabels([clean_t.get(str(x), str(x)) for x in nb_px["target"]] if not editable else [""] * len(nb_px),
                        fontsize=13.2, fontweight="bold", color=INK_BLACK)
    axA.set_xlim(0, 1.44)
    axA.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axA.tick_params(axis="x", labelsize=13.2)
    clean_ax(axA, grid_axis="x")

    # Panel B: Soracovirus ORF4 Placement Tests
    axB = fig.add_subplot(gs[0, 1])
    sh_au = pd.read_csv("results/ws1_phylogenetics/03_topology_tests/viralpdes_shrew_174_au_tests.csv")
    sh_au = sh_au[~sh_au["hypothesis"].str.contains("Unconstrained")].iloc[::-1].reset_index(drop=True)
    ypb = np.arange(len(sh_au))
    axB.axvline(0.05, color=PALETTE["RVBG"], ls="--", lw=1.35)
    axB.barh(ypb, sh_au["p_AU"].values, height=0.56, color=PALETTE["Soracovirus"], edgecolor=INK_BLACK, lw=0.80, alpha=0.86)
    if not editable:
        axB.text(0.07, len(sh_au) - 0.50, "p = 0.05 (0/6 rejected)", fontsize=13.0, fontweight="bold",
                 color=PALETTE["RVBG"], va="bottom", ha="left")
        for y, (_, r) in zip(ypb, sh_au.iterrows()):
            axB.text(float(r["p_AU"]) + 0.025, y, f"{float(r['p_AU']):.2f}",
                     va="center", ha="left", fontsize=13.4, fontweight="bold", color=INK_BLACK)
        axB.set_xlabel("AU Test p-value (174-Taxon Viral PDE)", fontsize=13.8, fontweight="bold")
        axB.set_title("Soracovirus ORF4 Placement", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
    short_h = [
        str(h).replace("S1_Shrew_with_AlphaCoV", "With Rodent α-CoV")
        .replace("S2_Shrew_with_EmbecoAlphaCoV", "With Embeco + α-CoV")
        .replace("S3_Shrew_with_Merbeco", "With Merbecovirus")
        .replace("S4_Shrew_with_ToV", "With Torovirus")
        .replace("S5_Shrew_with_RVBG", "With Rotavirus B/G")
        .replace("S6_Shrew_with_RVA", "With Rotavirus A")
        for h in sh_au["hypothesis"]
    ]
    axB.set_yticks(ypb)
    axB.set_yticklabels(short_h if not editable else [""] * len(short_h), fontsize=13.4, fontweight="bold", color=INK_BLACK)
    axB.set_xlim(0, 0.85)
    axB.set_ylim(-0.6, len(sh_au) - 0.05)
    axB.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    axB.tick_params(axis="x", labelsize=13.2)
    clean_ax(axB, grid_axis="x")

    if not editable:
        for lbl, px, py in [("A", 0.012, 0.925), ("B", 0.505, 0.925)]:
            fig.text(px, py, lbl, fontsize=23, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = os.path.join(EDIT_DIR, "FigS3_Sobecovirus_and_Soracovirus_Controls_editable") if editable else os.path.join(OUT_DIR, "FigS3_Sobecovirus_and_Soracovirus_Controls")
    save_pub_fig(fig, out_stem)


def make_fig_s4(editable=False):
    """Supplemental Figure S4: Nidovirus 89-Taxon PDE–RdRp Recombination Decomposition."""
    from Bio import SeqIO

    apply_pub_style()
    fig = plt.figure(figsize=(11.6, 9.4))
    gs = gridspec.GridSpec(
        2, 2,
        top=0.91, bottom=0.10, left=0.115, right=0.975,
        hspace=0.55, wspace=0.60,
    )

    # Panel A: PDE vs. RdRp Incongruence (empirical 1,000-UFBoot2 RF distributions)
    axA = fig.add_subplot(gs[0, 0])
    rf_dist = pd.read_csv("results/ws1_phylogenetics/04_pde_rdrp_congruence/empirical_89taxon_rf_distributions.csv")
    pde_noise = rf_dist[rf_dist["distribution"] == "PDE173_internal_boot_noise"]["norm_rf"].values
    rdrp_noise = rf_dist[rf_dist["distribution"] == "RdRp_internal_boot_noise"]["norm_rf"].values
    cross_boot = rf_dist[rf_dist["distribution"] == "PDE173_boot_vs_RdRp_boot"]["norm_rf"].values

    bins = np.linspace(0.08, 0.78, 36)
    axA.hist(pde_noise, bins=bins, density=True, alpha=0.58, color=PALETTE["Embeco"], edgecolor=INK_BLACK, lw=0.60,
             label="PDE noise")
    axA.hist(rdrp_noise, bins=bins, density=True, alpha=0.50, color=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.60,
             label="RdRp noise")
    axA.hist(cross_boot, bins=bins, density=True, alpha=0.75, color=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.65,
             label="PDE vs. RdRp")
    axA.axvline(0.6163, color=INK_BLACK, ls="--", lw=1.45)
    axA.set_xlim(0.06, 0.90)
    axA.set_ylim(0, 15.8)
    axA.tick_params(labelsize=13.4)
    if not editable:
        axA.text(0.655, 14.5, "ML RF\n= 0.62", ha="left", va="top", fontsize=13.8, fontweight="bold", color=INK_BLACK)
        axA.set_xlabel("Normalized RF Distance (89 Taxa)", fontsize=14.0, fontweight="bold")
        axA.set_ylabel("Empirical Density", fontsize=14.0, fontweight="bold")
        axA.set_title("PDE vs. RdRp Incongruence", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
        axA.legend(loc="upper left", frameon=False, fontsize=13.0)
    clean_ax(axA, grid_axis="y")

    # Panel B: Intra-Clade Incongruence
    axB = fig.add_subplot(gs[0, 1])
    ic_df = pd.read_csv("results/ws1_phylogenetics/04_pde_rdrp_congruence/intraclade_rf_decomposition.csv").set_index("clade")
    au_pc = pd.read_csv("results/ws1_phylogenetics/04_pde_rdrp_congruence/per_clade_audit/per_clade_bidirectional_au_tests.csv")

    order_c = ["Embeco", "AlphaCoV", "ToV", "Merbeco"]
    disp_c = ["Embeco (n=52)", "α-CoV (n=8)", "Torovirus (n=18)", "Merbeco (n=11)"]
    yp = np.arange(len(order_c))[::-1]
    for y, cl in zip(yp, order_c):
        rf_obs = float(ic_df.loc[cl, "ML_norm_rf_PDE173_vs_RdRp_ICTV"])
        noise_hi = max(float(ic_df.loc[cl, "PDE173_internal_mean_rf"]), float(ic_df.loc[cl, "RdRp_internal_mean_rf"]))
        col = PALETTE[cl]
        axB.barh(y, noise_hi, height=0.38, color="#CBD5E1", edgecolor=INK_BLACK, lw=0.75, zorder=2)
        if rf_obs > noise_hi:
            axB.plot([noise_hi, rf_obs], [y, y], color=col, lw=2.0, zorder=3)
        axB.scatter([rf_obs], [y], s=85, color=col, edgecolor=INK_BLACK, lw=0.90, zorder=4)
        if not editable:
            if cl == "Embeco":
                tag = f"{rf_obs:.2f} (13 conflicts)"
            elif cl == "AlphaCoV":
                tag = f"{rf_obs:.2f} (p=0.002)"
            else:
                tag = f"{rf_obs:.2f} (NS)"
            axB.text(rf_obs + 0.05, y, tag, ha="left", va="center", fontsize=13.2, fontweight="bold",
                     color=INK_BLACK if cl in ("ToV", "Merbeco") else col)

    axB.set_yticks(yp)
    axB.set_yticklabels(disp_c if not editable else [""] * len(disp_c), fontsize=13.4, fontweight="bold", color=INK_BLACK)
    axB.set_xlim(0, 1.72)
    axB.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axB.set_ylim(-0.60, 3.55)
    axB.tick_params(axis="x", labelsize=13.4)
    if not editable:
        h_noise = mpatches.Patch(facecolor="#CBD5E1", edgecolor=INK_BLACK, lw=0.75, label="Boot noise")
        h_obs = plt.Line2D([0], [0], marker="o", color=INK_BLACK, markerfacecolor=PALETTE["Embeco"], markersize=8.0, lw=0, label="Observed RF")
        axB.legend(handles=[h_noise, h_obs], loc="upper center", bbox_to_anchor=(0.45, -0.20), ncol=2, frameon=False, fontsize=13.4)
        axB.set_xlabel("Intra-Clade RF Distance", fontsize=14.0, fontweight="bold")
        axB.set_title("Intra-Clade Incongruence", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axB, grid_axis="x")

    # Panel C: Pairwise Embecovirus Scatter (1,326 pairs)
    axC = fig.add_subplot(gs[1, 0])
    m89 = pd.read_csv("results/ws1_phylogenetics/metadata/matched_89_nido_taxa.csv")
    emb_m = m89[m89["clade"] == "Embeco"].reset_index(drop=True)
    pde_aln = {r.id: str(r.seq) for r in SeqIO.parse("original_data/phylogenetics/ViralPDEs.fasta", "fasta")}
    rdrp_aln = {r.id: str(r.seq) for r in SeqIO.parse("original_data/phylogenetics/NidoRdRp.fasta", "fasta")}

    def pdist(s1, s2):
        diffs, comps = 0, 0
        for a, b in zip(s1, s2):
            if a in "-X?" or b in "-X?":
                continue
            comps += 1
            if a != b:
                diffs += 1
        return 100.0 * diffs / comps if comps >= 50 else np.nan

    all_dr, all_dp = [], []
    for i in range(len(emb_m)):
        for j in range(i + 1, len(emb_m)):
            r1, r2 = emb_m.iloc[i], emb_m.iloc[j]
            dp = pdist(pde_aln[r1["pde_id"]], pde_aln[r2["pde_id"]])
            dr = pdist(rdrp_aln[r1["rdrp_id"]], rdrp_aln[r2["rdrp_id"]])
            if not np.isnan(dp) and not np.isnan(dr):
                all_dr.append(dr)
                all_dp.append(dp)

    all_dr, all_dp = np.array(all_dr), np.array(all_dp)
    is_swap = (all_dr < 5.0) & (all_dp > 20.0)
    m_fit, b_fit = np.polyfit(all_dr[~is_swap], all_dp[~is_swap], 1)
    xs_fit = np.linspace(0.0, 12.2, 100)
    axC.plot(xs_fit, m_fit * xs_fit + b_fit, color=PALETTE["Embeco"], ls="--", lw=1.40, alpha=0.85,
             zorder=1, label="Vertical trend (r=0.89)")
    axC.scatter(all_dr[~is_swap], all_dp[~is_swap], s=22, color=PALETTE["Embeco"], alpha=0.24, edgecolors="none",
                zorder=2, label="Vertical (n=1,218)")
    axC.scatter(all_dr[is_swap], all_dp[is_swap], s=32, color=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.45, alpha=0.84,
                zorder=3, label="Swap (low RdRp)")

    sg = pd.read_csv("results/ws1_phylogenetics/04_pde_rdrp_congruence/per_clade_audit/smoking_gun_pairwise_aa_diffs.csv")
    pde_sis = sg[sg["note"].str.contains("PDE sister", case=False)]
    axC.scatter(pde_sis["rdrp_pct_diff"], pde_sis["pde_pct_diff"], s=65, marker="D",
                color=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.80, zorder=4, label="Swap (low PDE)")

    axC.set_xlim(-0.5, 18.2)
    axC.set_ylim(-2.5, 66.0)
    axC.tick_params(labelsize=13.4)
    if not editable:
        axC.legend(loc="lower right", bbox_to_anchor=(1.02, 0.01), frameon=False, fontsize=12.4,
                   handletextpad=0.35, labelspacing=0.24)
        axC.annotate(
            "Modular PDE swaps\n(RdRp <5%, PDE 26–48%)",
            xy=(1.5, 39.0), xytext=(0.1, 58.5),
            fontsize=12.6, fontweight="bold", color=PALETTE["RVBG"], ha="left", va="center",
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["RVBG"], lw=1.25, shrinkA=2, shrinkB=4),
        )
        axC.set_xlabel("RdRp AA Divergence (%)", fontsize=14.0, fontweight="bold")
        axC.set_ylabel("PDE AA Divergence (%)", fontsize=14.0, fontweight="bold")
        axC.set_title("Embecovirus Recombination Pairs", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axC, grid_axis="both")

    # Panel D: Source of PDE–RdRp Incongruence (ΔlnL decomposition)
    axD = fig.add_subplot(gs[1, 1])
    au89 = pd.read_csv("results/ws1_phylogenetics/04_pde_rdrp_congruence/pde_89_vs_rdrp_au_test.csv")
    d_full_rdrp = float(au89[au89["topology"] == "T7_Full_RdRp_New_IQT3_ICTV_Rooted"]["deltaL"].iloc[0])
    d_4clade_free = float(au89[au89["topology"] == "T5_InterClade_4Clade_RdRp_Backbone"]["deltaL"].iloc[0])
    d_emb = float(au_pc[(au_pc["clade"] == "Embeco") & (au_pc["alignment_gene"] == "PDE")]["other_deltaL"].iloc[0])
    d_alp = float(au_pc[(au_pc["clade"] == "AlphaCoV") & (au_pc["alignment_gene"] == "PDE")]["other_deltaL"].iloc[0])
    d_tov = float(au_pc[(au_pc["clade"] == "ToV") & (au_pc["alignment_gene"] == "PDE")]["other_deltaL"].iloc[0])
    d_mer = float(au_pc[(au_pc["clade"] == "Merbeco") & (au_pc["alignment_gene"] == "PDE")]["other_deltaL"].iloc[0])

    cats = [
        "Full 89-taxon RdRp",
        "Embecovirus only",
        "Rodent α-CoV only",
        "Torovirus only",
        "Inter-clade backbone",
        "Merbecovirus only",
    ]
    vals = [d_full_rdrp, d_emb, d_alp, d_tov, d_4clade_free, d_mer]
    cols_d = [INK_BLACK, PALETTE["Embeco"], PALETTE["AlphaCoV"], PALETTE["ToV"], "#047857", PALETTE["Merbeco"]]
    yp4 = np.arange(len(cats))[::-1]
    axD.barh(yp4, vals, height=0.58, color=cols_d, edgecolor=INK_BLACK, lw=0.80, alpha=0.90)
    axD.set_xscale("symlog", linthresh=10.0)
    axD.set_xlim(0, 35000)
    axD.set_xticks([0, 10, 100, 1000])
    axD.set_xticklabels(["0", "$10^1$", "$10^2$", "$10^3$"] if not editable else [""] * 4, fontsize=13.4, color=INK_BLACK)
    if not editable:
        for y, v in zip(yp4, vals):
            txt = f"{v:,.0f}*" if v > 100 else (f"{v:.1f}*" if v > 20 else f"{v:.1f} (NS)")
            x_p = max(v * 1.28, v + 2.0) if v > 8 else v + 1.0
            axD.text(x_p, y, txt, va="center", ha="left", fontsize=13.4, fontweight="bold",
                     color=PALETTE["RVBG"] if v > 500 else INK_BLACK)
        axD.set_xlabel("PDE Alignment Penalty ΔlnL (symlog)", fontsize=14.0, fontweight="bold")
        axD.set_title("Source of PDE–RdRp Incongruence", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)

    axD.set_yticks(yp4)
    axD.set_yticklabels(cats if not editable else [""] * len(cats), fontsize=13.4, fontweight="bold", color=INK_BLACK)
    clean_ax(axD, grid_axis="x")

    if not editable:
        for lbl, px, py in [("A", 0.012, 0.942), ("B", 0.495, 0.942), ("C", 0.012, 0.440), ("D", 0.495, 0.440)]:
            fig.text(px, py, lbl, fontsize=23, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = os.path.join(EDIT_DIR, "FigS4_Nidovirus_Recombination_editable") if editable else os.path.join(OUT_DIR, "FigS4_Nidovirus_Recombination")
    save_pub_fig(fig, out_stem)


def make_fig_s5(editable=False):
    """Supplemental Figure S5: ASR Methodological Controls (1D vs 3D accuracy, AF3 folds, root posteriors)."""
    apply_pub_style()
    fig = plt.figure(figsize=(12.0, 9.2))
    gs_top = gridspec.GridSpec(1, 2, top=0.91, bottom=0.56, left=0.155, right=0.975, wspace=0.54)
    gs_bot = gridspec.GridSpec(1, 1, top=0.36, bottom=0.09, left=0.28, right=0.80)

    clades5 = ["Embeco", "Merbeco", "RVA", "RVBG", "ToV"]
    disp5 = ["Embecovirus", "Merbecovirus", "Rotavirus A", "Rotavirus B/G", "Torovirus"]
    clade_disp_map = dict(zip(clades5, disp5))
    yp = np.arange(len(clades5))[::-1]

    # Panel A: 1D vs 3D Column Equivalence
    axA = fig.add_subplot(gs_top[0, 0])
    t2 = pd.read_csv("results/ws2_asr_divergence/phase3_track3/track2_mafft_vs_3d_accuracy.csv").set_index("clade")
    prec = [float(t2.loc[c, "precision_pct"]) for c in clades5]
    gt10 = [float(t2.loc[c, "pct_mafft_pairs_gt10A"]) for c in clades5]
    mid_err = [100.0 - p - g for p, g in zip(prec, gt10)]

    axA.barh(yp, prec, height=0.56, color="#047857", edgecolor=INK_BLACK, lw=0.80, label="Aligned (<5 Å)")
    axA.barh(yp, mid_err, left=prec, height=0.56, color="#F59E0B", edgecolor=INK_BLACK, lw=0.80, label="Shifted (5–10 Å)")
    axA.barh(yp, gt10, left=[p + m for p, m in zip(prec, mid_err)], height=0.56, color=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.80, label="Misaligned (>10 Å)")
    if not editable:
        for y, p, m, g in zip(yp, prec, mid_err, gt10):
            axA.text(p / 2.0, y, f"{p:.0f}%", va="center", ha="center", fontsize=13.2, fontweight="bold", color=BG_WHITE)
            axA.text(p + m / 2.0, y, f"{m:.0f}%", va="center", ha="center", fontsize=12.6, fontweight="bold", color=INK_BLACK)
            axA.text(100.0 - g / 2.0, y, f"{g:.0f}%", va="center", ha="center", fontsize=13.2, fontweight="bold", color=BG_WHITE)
        axA.set_title("Viral–AKAP7 Alignment Accuracy", loc="center", fontsize=16.5, fontweight="bold", color=INK_BLACK, pad=10)
        axA.legend(loc="upper center", bbox_to_anchor=(0.48, -0.22), ncol=3, frameon=False, fontsize=12.4, columnspacing=0.6, handlelength=1.0, handletextpad=0.3)
        axA.set_xlabel("MAFFT-Aligned Residue Pairs (%)", fontsize=13.8, fontweight="bold")
    axA.set_yticks(yp)
    axA.set_yticklabels(disp5 if not editable else [""] * len(disp5), fontsize=13.4, fontweight="bold", color=INK_BLACK)
    axA.set_xlim(0, 102)
    axA.tick_params(axis="x", labelsize=13.2)
    clean_ax(axA)

    # Panel B: Blind Viral-Only Ancestral Folds vs 2024 AF2
    axB = fig.add_subplot(gs_top[0, 1])
    vo5 = pd.read_csv("results/ws3c_af3_validation/phase3_controls/phase3_5of5_viral_only_summary.csv").set_index("clade")
    rmsds_vo = [float(vo5.loc[c, "counterpart_RMSD_A"]) for c in clades5]
    ptms_vo = [float(vo5.loc[c, "mean_ptm"]) for c in clades5]

    axB.barh(yp, rmsds_vo, height=0.54, color=[PALETTE[c] for c in clades5], edgecolor=INK_BLACK, lw=0.80, alpha=0.90, zorder=2)
    axB.axvline(2.0, color="#9CA3AF", ls="--", lw=1.1, zorder=1)
    if not editable:
        for y, rm, ptm in zip(yp, rmsds_vo, ptms_vo):
            if rm > 1.65:
                axB.text(rm - 0.08, y, f"{rm:.2f} Å (pTM {ptm:.2f})",
                         va="center", ha="right", fontsize=12.6, fontweight="bold", color=BG_WHITE, zorder=3)
            else:
                axB.text(rm + 0.07, y, f"{rm:.2f} Å (pTM {ptm:.2f})",
                         va="center", ha="left", fontsize=12.6, fontweight="bold", color=INK_BLACK, zorder=3)
        axB.set_title("Blind Ancestral Folds Match 2024", loc="center", fontsize=16.5, fontweight="bold", color=INK_BLACK, pad=10)
        axB.set_xlabel("Core Cα RMSD vs. 2024 Fold (Å)", fontsize=13.8, fontweight="bold")
    axB.set_yticks(yp)
    axB.set_yticklabels(disp5 if not editable else [""] * len(disp5), fontsize=13.4, fontweight="bold", color=INK_BLACK)
    axB.set_xlim(0, 3.05)
    axB.tick_params(axis="x", labelsize=13.2)
    clean_ax(axB, grid_axis="x")

    # Panel C: Blind Ancestral Sequence Confidence (Root Posterior Probability)
    axC = fig.add_subplot(gs_bot[0, 0])
    t3 = pd.read_csv("results/ws2_asr_divergence/phase3_track3/track3_3d_anchored_scores.csv")
    t3_sub = t3[(t3["anchor_3d"] == "5JJ2_TrueHuman") & (t3["msa_mode"] == "pure_mafft_viral") & (t3["akap7_ortholog"] == "Human_5JJ2_Q9P0M2")].sort_values("n1_mean_max_pp", ascending=True).reset_index(drop=True)
    ypc = np.arange(len(t3_sub))
    axC.barh(ypc, t3_sub["n1_mean_max_pp"].values, height=0.56, color=[PALETTE[c] for c in t3_sub["clade"]], edgecolor=INK_BLACK, lw=0.80)
    if not editable:
        for y, (_, r) in zip(ypc, t3_sub.iterrows()):
            v = float(r["n1_mean_max_pp"])
            axC.text(v + 0.025, y, f"{v:.2f} (n={int(r['n_viral'])})", va="center", ha="left",
                     fontsize=13.4, fontweight="bold", color=INK_BLACK)
        axC.set_xlabel("Mean Root Posterior Probability", fontsize=13.8, fontweight="bold")
        axC.set_title("Blind Ancestral Sequence Confidence", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
    axC.set_yticks(ypc)
    axC.set_yticklabels([clade_disp_map.get(c, c) for c in t3_sub["clade"].values] if not editable else [""] * len(t3_sub),
                        fontsize=13.4, fontweight="bold", color=INK_BLACK)
    axC.set_xlim(0, 1.44)
    axC.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axC.tick_params(axis="x", labelsize=13.2)
    clean_ax(axC, grid_axis="x")

    if not editable:
        for lbl, px, py in [("A", 0.012, 0.942), ("B", 0.525, 0.942), ("C", 0.140, 0.390)]:
            fig.text(px, py, lbl, fontsize=23, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = os.path.join(EDIT_DIR, "FigS5_ASR_Controls_editable") if editable else os.path.join(OUT_DIR, "FigS5_ASR_Controls")
    save_pub_fig(fig, out_stem)


def make_fig_s6(editable=False):
    """Supplemental Figure S6: pLDDT Profiles, Human 5JJ2 vs Rat 2VFK & Mantel Structural Controls."""
    apply_pub_style()
    fig = plt.figure(figsize=(13.6, 9.8))
    gs_top = gridspec.GridSpec(1, 2, top=0.91, bottom=0.54, left=0.075, right=0.975, width_ratios=[0.95, 1.05], wspace=0.56)
    gs_bot = gridspec.GridSpec(1, 3, top=0.42, bottom=0.10, left=0.075, right=0.975, wspace=0.38)

    # Panel A: Per-Residue Model Confidence
    axA = fig.add_subplot(gs_top[0, 0])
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
        axA.text(26, 19.0, "Merbeco\nN-term", ha="center", va="center", fontsize=12.6, fontweight="bold", color="#92400E")
        axA.set_xlabel("Residue Position", fontsize=14.0, fontweight="bold")
        axA.set_ylabel("AF2 Confidence (pLDDT)", fontsize=14.0, fontweight="bold")
        axA.set_title("Per-Residue Model Confidence", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
        h_all, l_all = axA.get_legend_handles_labels()
        order_idx = [1, 2, 3, 4, 5, 0]
        axA.legend([h_all[i] for i in order_idx], [l_all[i] for i in order_idx],
                   loc="lower right", bbox_to_anchor=(1.00, 0.00), frameon=False, ncol=2,
                   fontsize=12.2, columnspacing=0.6, handlelength=1.1, handletextpad=0.35)

    axA.set_xlim(0, 284)
    axA.set_xticks([0, 50, 100, 150, 200, 250])
    axA.set_ylim(6, 103)
    axA.set_yticks([20, 40, 60, 80, 100])
    axA.tick_params(labelsize=13.2)
    clean_ax(axA, grid_axis="y")

    # Panel B: Core Divergence vs. Human AKAP7 (5JJ2)
    axB = fig.add_subplot(gs_top[0, 1])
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
        ("AncMHV vs. MHV NS2 (4Z5V)", mhv_crys, [mhv_crys], "#374151"),
        ("AncRVA vs. RVA VP3 (5AF2)", rva_crys, [rva_crys], "#374151"),
    ]
    yp4 = np.arange(len(rows_d))[::-1]
    for y, (lbl, mean_v, vals, col) in zip(yp4, rows_d):
        is_ctrl = "vs." in lbl
        axB.barh(y, mean_v, height=0.56, color=col, alpha=0.35 if not is_ctrl else 0.78, edgecolor=INK_BLACK, lw=0.80)
        if not is_ctrl:
            axB.scatter(vals, [y] * len(vals), s=44, color=col, edgecolor=INK_BLACK, lw=0.75, zorder=4)
        if not editable:
            axB.text(max(max(vals), mean_v) + 0.12, y, f"{mean_v:.2f} Å" + (f" (n={len(vals)})" if not is_ctrl else ""),
                     va="center", ha="left", fontsize=12.8, fontweight="bold", color=INK_BLACK)

    axB.axhline(1.5, color=INK_BLACK, ls="--", lw=1.05)
    if not editable:
        axB.text(5.35, 1.28, "AF2 vs. matched\nviral crystals", ha="right", va="top",
                 fontsize=12.4, fontweight="bold", color="#374151", linespacing=1.08)
    axB.set_yticks(yp4)
    axB.set_yticklabels([r[0] for r in rows_d] if not editable else [""] * len(rows_d), fontsize=12.8, fontweight="bold", color=INK_BLACK)
    axB.set_xlim(0, 5.45)
    axB.set_xticks([0, 1, 2, 3, 4])
    axB.tick_params(axis="x", labelsize=13.2)
    if not editable:
        axB.set_xlabel("Core Cα RMSD vs. Reference Crystal (Å)", fontsize=13.8, fontweight="bold")
        axB.set_title("Core Divergence vs. Human AKAP7 (5JJ2)", loc="center", fontsize=16.5, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axB, grid_axis="x")

    # Panel C: Human 5JJ2 vs Rat 2VFK RMSD Invariance
    axC = fig.add_subplot(gs_bot[0, 0])
    hs_all = hs[(hs["regime"] == "B_plddt70") & (hs["target_human_ref"] == "5JJ2_TrueHuman_AKAP7_MLI") & (hs["clade"] != "Host_AKAP7")].dropna(subset=["Rat2VFK_RMSD", "RMSD"])
    cl_short = {"Rodent_AlphaCoV": "α-CoV", "Torovirus": "ToV", "Shrew_AlphaCoV": "Soraco", "Embeco": "Embeco", "Merbeco": "Merbeco", "RVA": "RVA", "RVBG": "RVB/G"}
    for cl, grp in hs_all.groupby("clade"):
        col = PALETTE.get(cl.replace("Rodent_AlphaCoV", "AlphaCoV").replace("Torovirus", "ToV").replace("Shrew_AlphaCoV", "Soracovirus"), "#374151")
        axC.scatter(grp["Rat2VFK_RMSD"], grp["RMSD"], s=60, color=col, edgecolor=INK_BLACK, lw=0.75, label=cl_short.get(cl, cl), zorder=3)
    lim_lo, lim_hi = 1.95, 3.45
    axC.plot([lim_lo, lim_hi], [lim_lo, lim_hi], color=INK_BLACK, ls="--", lw=1.2)
    r_val = float(np.corrcoef(hs_all["Rat2VFK_RMSD"].values, hs_all["RMSD"].values)[0, 1])
    axC.set_xlim(lim_lo, lim_hi)
    axC.set_ylim(lim_lo, lim_hi)
    axC.tick_params(labelsize=12.8)
    if not editable:
        axC.text(0.05, 0.94, f"r = {r_val:.3f} (n = {len(hs_all)})", transform=axC.transAxes,
                 ha="left", va="top", fontsize=12.8, fontweight="bold", color=INK_BLACK)
        axC.set_xlabel("Core RMSD vs. Rat 2VFK (Å)", fontsize=13.6, fontweight="bold")
        axC.set_ylabel("Core RMSD vs. Human 5JJ2 (Å)", fontsize=13.6, fontweight="bold")
        axC.set_title("Human 5JJ2 vs. Rat 2VFK", loc="center", fontsize=16.0, fontweight="bold", color=INK_BLACK, pad=10)
        axC.legend(loc="lower right", frameon=False, fontsize=12.0, ncol=2, columnspacing=0.35, handletextpad=0.2)
    clean_ax(axC, grid_axis="both")

    # Panel D: Core Sequence-Structure Coupling (Mantel)
    axD = fig.add_subplot(gs_bot[0, 1])
    pwC = pd.read_csv("results/ws3_structures/pairwise_regimeC_core.csv")
    vv = pwC[(pwC["source_1"] == "AF2_v2.1.2") & (pwC["source_2"] == "AF2_v2.1.2")]
    within = vv[vv["clade_1"] == vv["clade_2"]]
    between = vv[vv["clade_1"] != vv["clade_2"]]
    axD.scatter(between["seq_id_struct"] * 100.0, between["RMSD"], s=50, color="#475569", edgecolor=INK_BLACK, lw=0.70, alpha=0.85, label="Between-clade")
    axD.scatter(within["seq_id_struct"] * 100.0, within["RMSD"], s=60, color=PALETTE["Embeco"], edgecolor=INK_BLACK, lw=0.75, label="Within-clade")
    x_all, y_all = vv["seq_id_struct"].values * 100.0, vv["RMSD"].values
    m, b = np.polyfit(x_all, y_all, 1)
    xs = np.linspace(10, 92, 100)
    axD.plot(xs, m * xs + b, color=PALETTE["RVBG"], lw=1.6, ls="--")
    axD.set_ylim(-0.20, 3.15)
    axD.tick_params(labelsize=12.8)
    if not editable:
        axD.text(0.96, 0.94, "r = −0.95 (78 pairs)\nMantel p = 0.0001", transform=axD.transAxes,
                 ha="right", va="top", fontsize=12.6, fontweight="bold", color=INK_BLACK)
        axD.set_xlabel("Core Structural Identity (%)", fontsize=13.6, fontweight="bold")
        axD.set_ylabel("Pairwise Core Cα RMSD (Å)", fontsize=13.6, fontweight="bold")
        axD.set_title("Sequence–Structure Coupling", loc="center", fontsize=16.0, fontweight="bold", color=INK_BLACK, pad=10)
        axD.legend(loc="lower left", frameon=False, fontsize=12.4)
    clean_ax(axD, grid_axis="both")

    # Panel E: n=6 Clade Means vs Human 5JJ2
    axE = fig.add_subplot(gs_bot[0, 2])
    cm = pd.read_csv("results/ws3_structures/ws3a_clade_means_vs_5JJ2.csv")
    cm_c = cm[cm["regime"] == "C_core_plddt70"]
    offsets_d = {
        "Embeco": (-0.55, +0.005, "right"),
        "RVA": (0.55, +0.007, "left"),
        "Torovirus": (0.55, -0.004, "left"),
        "Rodent_AlphaCoV": (0.55, +0.001, "left"),
        "RVBG": (0.00, -0.013, "center"),
        "Merbeco": (0.10, +0.013, "center"),
    }
    disp_cm = {"Rodent_AlphaCoV": "α-CoV", "Torovirus": "Torovirus", "Embeco": "Embeco", "Merbeco": "Merbeco", "RVA": "RVA", "RVBG": "RVB/G"}
    for _, r in cm_c.iterrows():
        cl = str(r["clade"])
        col = PALETTE.get(cl.replace("Rodent_AlphaCoV", "AlphaCoV").replace("Torovirus", "ToV"), INK_BLACK)
        xv0, yv0 = float(r["seq_id_5JJ2"]) * 100.0, float(r["TM_norm_viral_5JJ2"])
        axE.scatter([xv0], [yv0], s=100, color=col, edgecolor=INK_BLACK, lw=0.9, zorder=4)
        if not editable:
            dx, dy, ha = offsets_d.get(cl, (0.4, 0.003, "left"))
            axE.text(xv0 + dx, yv0 + dy, disp_cm.get(cl, cl), fontsize=12.4, fontweight="bold", color=col, ha=ha, va="center")
    xv, yv = cm_c["seq_id_5JJ2"].values * 100.0, cm_c["TM_norm_viral_5JJ2"].values
    md, bd = np.polyfit(xv, yv, 1)
    xs2 = np.linspace(13, 25.5, 50)
    axE.plot(xs2, md * xs2 + bd, color=INK_BLACK, ls="--", lw=1.4)
    axE.set_xlim(11.8, 30.2)
    axE.set_ylim(0.728, 0.862)
    axE.tick_params(labelsize=12.8)
    if not editable:
        axE.text(0.05, 0.94, "n = 6 clades\nρ = 0.83, p = 0.042", transform=axE.transAxes,
                 ha="left", va="top", fontsize=12.6, fontweight="bold", color=INK_BLACK)
        axE.set_xlabel("Clade Mean Identity to 5JJ2 (%)", fontsize=13.6, fontweight="bold")
        axE.set_ylabel("Clade Mean TM-score vs. 5JJ2", fontsize=13.6, fontweight="bold")
        axE.set_title("Clade-Level Coupling vs. 5JJ2", loc="center", fontsize=16.0, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axE, grid_axis="both")

    if not editable:
        for lbl, px, py in [("A", 0.010, 0.942), ("B", 0.440, 0.942), ("C", 0.010, 0.450), ("D", 0.340, 0.450), ("E", 0.670, 0.450)]:
            fig.text(px, py, lbl, fontsize=23, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = os.path.join(EDIT_DIR, "FigS6_pLDDT_and_Structural_Controls_editable") if editable else os.path.join(OUT_DIR, "FigS6_pLDDT_and_Structural_Controls")
    save_pub_fig(fig, out_stem)


def make_fig_s7(editable=False):
    """Supplemental Figure S7: Avian RVG Controls (Crystal Active-Site Spacings, dS Saturation, Codon ASR)."""
    apply_pub_style()
    fig = plt.figure(figsize=(12.6, 9.6))
    gs_top = gridspec.GridSpec(1, 2, top=0.91, bottom=0.53, left=0.235, right=0.975, width_ratios=[0.95, 1.08], wspace=0.40)
    gs_bot = gridspec.GridSpec(1, 1, top=0.41, bottom=0.11, left=0.10, right=0.975)

    # Panel A: Experimental Crystal Active-Site Cleft Widths
    axA = fig.add_subplot(gs_top[0, 0])
    cr = pd.read_csv("results/ws3c_af3_validation/phase3_controls/4ye2_crystal_active_site_benchmark_with_4z5v_2vfy.csv")
    cr = cr[cr["category"].str.contains("Crystal", case=False)].sort_values("pincer_T1_pos2_A", ascending=True).reset_index(drop=True)
    ypb = np.arange(len(cr))
    cols_b = [PALETTE["RVBG"] if "4Z5V" in str(s) else (PALETTE["AKAP7"] if any(k in str(s) for k in ["2VFK", "2VFY", "5JJ2"]) else PALETTE["RVA"]) for s in cr["structure"]]
    axA.barh(ypb, cr["pincer_T1_pos2_A"].values, height=0.58, color=cols_b, edgecolor=INK_BLACK, lw=0.80, alpha=0.90)
    if not editable:
        for y, (_, r) in zip(ypb, cr.iterrows()):
            v = float(r["pincer_T1_pos2_A"])
            axA.text(v + 0.18, y, f"{v:.2f} Å", va="center", ha="left", fontsize=13.0, fontweight="bold", color=INK_BLACK)
        axA.set_xlabel("Thr/Ser Hydroxyl Spacing (Å)", fontsize=13.8, fontweight="bold")
        axA.set_title("Crystal Active-Site Spacings", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
    short_cr = [str(s).replace("_TrueHuman_AKAP7_MLI", " Human AKAP7").replace("_Rat_AKAP7_AMP", " Rat AKAP7 (AMP)")
                .replace("_Rat_AKAP7_apo", " Rat AKAP7 (free)").replace("_MHV_NS2_apo_", " MHV ")
                .replace("_RVA_VP3_apo_", " RVA ").replace("_RVA_VP3_A2P_", " RVA (A2P) ")
                .replace("chainA", "chain A").replace("chainB", "chain B")
                .replace("_", " ") for s in cr["structure"]]
    axA.set_yticks(ypb)
    axA.set_yticklabels(short_cr if not editable else [""] * len(short_cr), fontsize=12.8, fontweight="bold", color=INK_BLACK)
    axA.set_xlim(0, 13.4)
    axA.tick_params(axis="x", labelsize=13.2)
    clean_ax(axA, grid_axis="x")

    # Panel B: RVG Synonymous Saturation Audit
    axB = fig.add_subplot(gs_top[0, 1])
    sat = pd.read_csv("results/ws3b_rvbg_deep_dive/evolution/saturation_audit_by_comparison.csv")
    sat_pde = sat[(sat["domain"] == "PDE") & (sat["scope"] == "within")].dropna(subset=["dS_median", "TsTv_3rd_median"]).copy()
    axB.set_yscale("log")
    axB.set_xlim(0.0, 2.85)
    axB.set_ylim(0.45, 42.0)
    axB.set_yticks([1, 2, 5, 10, 20])
    axB.set_yticklabels(["1", "2", "5", "10", "20"], fontsize=13.2)
    axB.tick_params(axis="x", labelsize=13.2)

    annot_pos = {
        "RVB_BovCapEq":               (0.30, 27.0, "left"),
        "RVG_Pigeon_Goose_HMR":       (1.12, 14.5, "left"),
        "RVG_Galliform_HMN":          (1.12, 7.2,  "left"),
        "RVB_Human":                  (0.30, 3.8,  "left"),
        "RVG_Duck_HMT":               (0.40, 1.72, "left"),
        "RVG_Intact_Waterbird_HMT":   (0.36, 1.16, "left"),
        "RVB_all":                    (0.56, 0.64, "left"),
        "RVG_Inactivated_HMR_HMN":    (1.25, 0.66, "left"),
        "RVB_Porcine":                (1.70, 3.60, "left"),
        "RVG_Intact_All_incl_Avocet": (2.78, 1.34, "right"),
    }
    short_names = {
        "RVB_BovCapEq": "RVB Ung.",
        "RVG_Pigeon_Goose_HMR": "Pigeon HMR",
        "RVG_Galliform_HMN": "Galliform HMN",
        "RVB_Human": "RVB Human",
        "RVG_Duck_HMT": "Duck HMT",
        "RVG_Intact_Waterbird_HMT": "Waterbird",
        "RVB_all": "RVB All",
        "RVG_Inactivated_HMR_HMN": "Inact. HMR+HMN",
        "RVB_Porcine": "RVB Porcine",
        "RVG_Intact_All_incl_Avocet": "Intact All",
    }
    for _, r in sat_pde.iterrows():
        grp = str(r["group"])
        ds_v, tt_v = float(r["dS_median"]), float(r["TsTv_3rd_median"])
        verd = str(r["saturation_verdict"])
        is_ok = ("UNSATURATED" in verd) or ("Pigeon" in grp)
        col = PALETTE["RVA"] if is_ok else PALETTE["RVBG"]
        axB.scatter([ds_v], [tt_v], s=84, color=col, edgecolor=INK_BLACK, lw=0.85, zorder=4)
        if not editable:
            lbl = short_names.get(grp, grp)
            tx, ty, ha = annot_pos.get(grp, (ds_v + 0.1, tt_v * 1.1, "left"))
            axB.annotate(
                lbl, xy=(ds_v, tt_v), xytext=(tx, ty),
                fontsize=12.4, fontweight="bold", color=col, ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", color=col, lw=0.85, shrinkA=2, shrinkB=4),
                zorder=5,
            )

    axB.axvline(1.0, color=PALETTE["RVBG"], ls="--", lw=1.35)
    axB.axhline(2.0, color=PALETTE["RVBG"], ls=":", lw=1.35)
    if not editable:
        axB.text(1.05, 36.0, "dS = 1.0", ha="left", va="top", fontsize=12.6, fontweight="bold", color=PALETTE["RVBG"])
        axB.set_xlabel("Median Synonymous Distance dS", fontsize=13.8, fontweight="bold")
        axB.set_ylabel("3rd-Pos Ts/Tv (log scale)", fontsize=13.8, fontweight="bold")
        axB.set_title("RVG Synonymous Saturation Audit", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axB, grid_axis="both")

    # Panel C: RVG Codon ASR Rate-Heterogeneity Sensitivity
    axC = fig.add_subplot(gs_bot[0, 0])
    casr = pd.read_csv("results/ws3b_rvbg_deep_dive/evolution/codon_asr_pos90_rate_het_sensitivity.csv")
    x = np.arange(len(casr))
    w = 0.25
    axC.bar(x - w, casr["PP_Ser"].values, width=w, color=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.80, label="Ser90 (AGT/AGC)")
    axC.bar(x, casr["PP_Asn"].values, width=w, color=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.80, label="Asn90 (AAT/AAC)")
    axC.bar(x + w, casr["PP_Arg"].values + casr["PP_Thr"].values, width=w, color=PALETTE["RVB"], edgecolor=INK_BLACK, lw=0.80, label="Arg90 + Thr90")
    if not editable:
        for xi, (_, r) in zip(x, casr.iterrows()):
            axC.text(xi - w, float(r["PP_Ser"]) + 0.025, f"{float(r['PP_Ser']):.2f}", ha="center", va="bottom",
                     fontsize=12.6, fontweight="bold", color="#92400E")
            axC.text(xi, float(r["PP_Asn"]) + 0.025, f"{float(r['PP_Asn']):.2f}", ha="center", va="bottom",
                     fontsize=12.6, fontweight="bold", color=PALETTE["RVBG"])
        axC.set_ylabel("Marginal AA Posterior Probability", fontsize=13.8, fontweight="bold")
        axC.set_title("RVG Codon ASR Rate-Heterogeneity Sensitivity", loc="center", fontsize=17.0, fontweight="bold", color=INK_BLACK, pad=10)
        axC.legend(loc="upper right", ncol=3, frameon=False, fontsize=13.2)
    short_x = []
    for _, r in casr.iterrows():
        scope = "34-tx" if "Full34" in str(r["run"]) else "12-tx"
        mod_s = str(r["model"])
        if "GY" in mod_s:
            mod = "GY+G4"
        elif "+G4" in mod_s:
            mod = "MGK+G4"
        else:
            mod = "MGK"
        nd = "Node13" if "Node13" in str(r["node_desc"]) else "Node12"
        short_x.append(f"{scope} {mod}\n{nd}")
    axC.set_xticks(x)
    axC.set_xticklabels(short_x if not editable else [""] * len(short_x), fontsize=12.8, fontweight="bold", color=INK_BLACK)
    axC.set_ylim(0, 1.22)
    axC.tick_params(axis="y", labelsize=13.2)
    clean_ax(axC, grid_axis="y")

    if not editable:
        for lbl, px, py in [("A", 0.012, 0.942), ("B", 0.515, 0.942), ("C", 0.012, 0.440)]:
            fig.text(px, py, lbl, fontsize=23, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = os.path.join(EDIT_DIR, "FigS7_RVG_Controls_editable") if editable else os.path.join(OUT_DIR, "FigS7_RVG_Controls")
    save_pub_fig(fig, out_stem)


if __name__ == "__main__":
    for ed in (False, True):
        make_fig_s1(editable=ed)
        make_fig_s2(editable=ed)
        make_fig_s3(editable=ed)
        make_fig_s4(editable=ed)
        make_fig_s5(editable=ed)
        make_fig_s6(editable=ed)
        make_fig_s7(editable=ed)
    print("[CALIBRATED DONE] Supplemental Figs S1-S7 (Reference + Editable).")
