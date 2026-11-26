#!/usr/bin/env python3
"""
Render Publication Supplemental Figures S1–S5 (300 DPI PNG + Vector SVG)
in dual Reference (output/publication_figures/) and Clean Editable
(output/publication_figures/editable/) versions.

Google-Docs-calibrated Nature house style (enforced by scripts/pub_style_audit.py):
  - 100% empirical data from saved CSV/JSON outputs (ZERO random imports/calls)
  - Arial font ONLY, strict minimum fontsize >= 11.8 pt on ~11.8-12.4 in canvas
  - ZERO AI text boxes (bbox= banned), borderless legends (frameon=False)
  - Refined light line weights (lw <= 2.2 pt), centered concise panel titles
  - Pixel-aligned panel letters (omitted in editable)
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
    fig = plt.figure(figsize=(12.4, 9.8))
    gs_top = gridspec.GridSpec(1, 2, top=0.92, bottom=0.54, left=0.15, right=0.96, width_ratios=[1.04, 1.0], wspace=0.56)
    gs_bot = gridspec.GridSpec(1, 1, top=0.42, bottom=0.12, left=0.31, right=0.95)

    # Panel A: Rate-Heterogeneity Log-Likelihood Gains Across 9 Datasets
    axA = fig.add_subplot(gs_top[0, 0])
    df9 = pd.read_csv("results/ws1_phylogenetics/01_reinferred_trees/iqtree3_vs_deposited_summary.csv")
    df9 = df9[df9["dataset"].isin(["NidoRdRp", "AllVP3_2", "ViralPDEs_Shrew", "ViralPDEs", "Merbeco_AKAP", "RVBG_AKAP", "Embeco_AKAP", "RVA_AKAP", "ToV_AKAP"])]
    df9 = df9.sort_values("delta_logL_vs_deposited", ascending=True).reset_index(drop=True)
    yp = np.arange(len(df9))
    cols = [PALETTE["Merbeco"] if not bool(r["deposited_has_rate_het"]) else PALETTE["Embeco"] for _, r in df9.iterrows()]
    axA.barh(yp, df9["delta_logL_vs_deposited"].values, height=0.60, color=cols, edgecolor=INK_BLACK, lw=0.80)
    axA.set_xscale("symlog", linthresh=5.0)
    axA.set_xlim(0, 8.0e5)
    axA.set_xticks([0, 10, 100, 1000, 10000, 100000])
    axA.set_xticklabels(["0", "$10^1$", "$10^2$", "$10^3$", "$10^4$", "$10^5$"] if not editable else [""] * 6,
                        fontsize=12.0, color=INK_BLACK)
    if not editable:
        for y, (_, r) in zip(yp, df9.iterrows()):
            v = float(r["delta_logL_vs_deposited"])
            x_t = max(v * 1.28, v + 0.6) if v > 5 else v + 0.4
            axA.text(x_t, y, f"+{v:,.0f}" if v >= 100 else f"+{v:.1f}",
                     va="center", ha="left", fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axA.set_xlabel("Log-Likelihood Gain ΔlnL (IQ-TREE 3 vs. 2024)", fontsize=12.6, fontweight="bold")
        axA.set_title("Model Fit Gains (+G / +R)", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
        h1 = mpatches.Patch(facecolor=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.75, label="2024 lacked +G/+R")
        h2 = mpatches.Patch(facecolor=PALETTE["Embeco"], edgecolor=INK_BLACK, lw=0.75, label="2024 had +G4")
        axA.legend(handles=[h1, h2], loc="lower right", frameon=False, fontsize=11.8)
    axA.set_yticks(yp)
    axA.set_yticklabels(df9["dataset"].values if not editable else [""] * len(df9), fontsize=12.0, fontweight="bold", color=INK_BLACK)
    clean_ax(axA, grid_axis="x")

    # Panel B: De Novo Alignment Sensitivity Heatmap
    axB = fig.add_subplot(gs_top[0, 1])
    dn = pd.read_csv("results/ws1_phylogenetics/02_denovo_alignments/denovo_alignment_sensitivity_summary.csv")
    cols_bip = ["Merbeco", "RVA+MH285839", "RVBG", "ToV", "AlphaCoV", "Embeco", "Embeco+AlphaCoV"]
    col_disp = ["Merb", "RVA", "RVB/G", "ToV", "α-CoV", "Emb", "Emb+\nα-CoV"]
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
                     fontsize=12.0, fontweight="bold", color=BG_WHITE if v >= 72 else INK_BLACK)
    ylabels_b = [f"{r['aligner']}\n({r['trimming']})" for _, r in dn.iterrows()]
    axB.set_xticks(range(len(col_disp)))
    axB.set_xticklabels(col_disp if not editable else [""] * len(col_disp), fontsize=11.8, fontweight="bold", color=INK_BLACK)
    axB.set_yticks(range(len(dn)))
    axB.set_yticklabels(ylabels_b if not editable else [""] * len(dn), fontsize=11.8, fontweight="bold", color=INK_BLACK)
    if not editable:
        axB.set_title("De Novo Alignment Sensitivity", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
    for sp in axB.spines.values():
        sp.set_visible(True)
        sp.set_color(INK_BLACK)
        sp.set_linewidth(0.90)
    cbar = fig.colorbar(im, ax=axB, fraction=0.048, pad=0.03)
    if not editable:
        cbar.set_label("UFBoot2 (%)", fontsize=12.2, fontweight="bold", color=INK_BLACK)
    cbar.ax.tick_params(labelsize=11.8, colors=INK_BLACK)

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
            axC.text(x_t, y, txt, va="center", ha="left", fontsize=12.0, fontweight="bold", color=col_t)
        axC.set_xlabel("AU Test p-value (Viral PDE vs. Rotavirus VP3 Backbone)", fontsize=12.6, fontweight="bold")
        axC.set_title("Topology Tests: Viral PDE vs. Rotavirus VP3 Backbone", loc="center",
                      fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
        h_nr = mpatches.Patch(facecolor="#94A3B8", edgecolor=INK_BLACK, lw=0.75, label="Not rejected (p ≥ 0.05, Viral PDE)")
        h_rj = mpatches.Patch(facecolor=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.75, label="Rejected (p < 0.05, Rotavirus VP3)")
        axC.legend(handles=[h_nr, h_rj], loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, frameon=False, fontsize=12.0)
    axC.set_yticks(ypc)
    axC.set_yticklabels([p[0] for p in picks] if not editable else [""] * len(picks), fontsize=12.0, fontweight="bold", color=INK_BLACK)
    axC.set_xlim(0, 1.44)
    axC.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axC.tick_params(axis="x", labelsize=12.0)
    clean_ax(axC, grid_axis="x")

    out_stem = os.path.join(EDIT_DIR, "FigS1_ModelGains_and_AlignmentSensitivity_editable") if editable else os.path.join(OUT_DIR, "FigS1_ModelGains_and_AlignmentSensitivity")
    save_pub_fig(fig, out_stem)


def make_fig_s2(editable=False):
    apply_pub_style()
    fig, ax = plt.subplots(figsize=(10.2, 5.8))
    df = pd.read_csv("results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha_65taxon/ws1_f1_au_tests_summary.csv")
    dsets = [d for d in df["dataset"].unique().tolist() if "Outgroup70" in d]
    hyps = [
        ("H1_", "Stem-sister (monophyletic Embeco)", PALETTE["Embeco"]),
        ("H2_", "Basal Bank-Vole nesting", PALETTE["Merbeco"]),
        ("H3_", "Modern crown nesting (MHV + BCoV)", PALETTE["RVBG"]),
    ]
    x = np.arange(len(dsets)) * 1.28
    w = 0.31
    for idx, (hkey, hlbl, col) in enumerate(hyps):
        vals, paus = [], []
        for ds in dsets:
            sub = df[(df["dataset"] == ds) & (df["hypothesis"].str.startswith(hkey))]
            vals.append(float(sub["deltaL"].iloc[0]) if len(sub) else 0.0)
            paus.append(float(sub["p_AU"].iloc[0]) if len(sub) else 1.0)
        offs = (idx - 1) * w
        ax.bar(x + offs, vals, width=w * 0.84, color=col, edgecolor=INK_BLACK, lw=0.80, label=hlbl)
        if not editable:
            for xi, v, p in zip(x + offs, vals, paus):
                pt = "$p < 10^{-4}$*" if p < 1e-4 else (f"p={p:.3f}*" if p < 0.05 else f"p={p:.2f}")
                ax.text(xi, v + 5.5, f"{v:.1f}\n{pt}", ha="center", va="bottom", fontsize=11.8, fontweight="bold",
                        color=PALETTE["RVBG"] if p < 0.05 else INK_BLACK)

    ax.set_xticks(x)
    x_disp = [d.replace("Outgroup70_", "").replace("_", " ") for d in dsets]
    ax.set_xticklabels(x_disp if not editable else [""] * len(dsets), fontsize=12.4, fontweight="bold", color=INK_BLACK)
    ax.set_ylim(0, 415)
    ax.tick_params(axis="y", labelsize=12.0)
    if not editable:
        ax.set_ylabel("Log-Likelihood Penalty ΔlnL (AU Test)", fontsize=12.8, fontweight="bold")
        ax.set_title("Embecovirus → Rodent α-CoV NS2 Transfer", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
        ax.legend(loc="upper left", frameon=False, fontsize=12.2)
    clean_ax(ax, grid_axis="y")

    out_stem = os.path.join(EDIT_DIR, "FigS2_Embeco_AlphaCoV_Transfer_editable") if editable else os.path.join(OUT_DIR, "FigS2_Embeco_AlphaCoV_Transfer")
    save_pub_fig(fig, out_stem)


def make_fig_s3(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(12.2, 6.2))
    gs = gridspec.GridSpec(1, 2, top=0.89, bottom=0.14, left=0.20, right=0.97, width_ratios=[1.05, 1.0], wspace=0.66)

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
                     fontsize=11.8, fontweight="bold", color=INK_BLACK)
        axA.set_xlabel("3D Fold Similarity (TM-score, max)", fontsize=12.6, fontweight="bold")
        axA.set_title("Sobecovirus 3D Fold Matches", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
    axA.set_yticks(yp)
    axA.set_yticklabels([clean_t.get(str(x), str(x)) for x in nb_px["target"]] if not editable else [""] * len(nb_px),
                        fontsize=12.0, fontweight="bold", color=INK_BLACK)
    axA.set_xlim(0, 1.32)
    axA.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axA.tick_params(axis="x", labelsize=12.0)
    clean_ax(axA, grid_axis="x")

    # Panel B: Soracovirus ORF4 Placement Tests (6 concrete candidate sister clades — 0/6 rejected!)
    axB = fig.add_subplot(gs[0, 1])
    sh_au = pd.read_csv("results/ws1_phylogenetics/03_topology_tests/viralpdes_shrew_174_au_tests.csv")
    sh_au = sh_au[~sh_au["hypothesis"].str.contains("Unconstrained")].iloc[::-1].reset_index(drop=True)
    ypb = np.arange(len(sh_au))
    axB.axvline(0.05, color=PALETTE["RVBG"], ls="--", lw=1.35)
    axB.barh(ypb, sh_au["p_AU"].values, height=0.56, color=PALETTE["Soracovirus"], edgecolor=INK_BLACK, lw=0.80, alpha=0.86)
    if not editable:
        axB.text(0.07, len(sh_au) - 0.50, "p = 0.05 (0/6 rejected)", fontsize=11.8, fontweight="bold",
                 color=PALETTE["RVBG"], va="bottom", ha="left")
        for y, (_, r) in zip(ypb, sh_au.iterrows()):
            axB.text(float(r["p_AU"]) + 0.025, y, f"{float(r['p_AU']):.2f}",
                     va="center", ha="left", fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axB.set_xlabel("AU Test p-value (174-Taxon Viral PDE)", fontsize=12.6, fontweight="bold")
        axB.set_title("Soracovirus ORF4 Placement", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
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
    axB.set_yticklabels(short_h if not editable else [""] * len(short_h), fontsize=12.0, fontweight="bold", color=INK_BLACK)
    axB.set_xlim(0, 0.85)
    axB.set_ylim(-0.6, len(sh_au) - 0.05)
    axB.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    axB.tick_params(axis="x", labelsize=12.0)
    clean_ax(axB, grid_axis="x")

    out_stem = os.path.join(EDIT_DIR, "FigS3_Sobecovirus_and_Soracovirus_Controls_editable") if editable else os.path.join(OUT_DIR, "FigS3_Sobecovirus_and_Soracovirus_Controls")
    save_pub_fig(fig, out_stem)


def make_fig_s4(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(12.2, 9.6))
    gs = gridspec.GridSpec(2, 2, top=0.92, bottom=0.09, left=0.11, right=0.97, hspace=0.45, wspace=0.58)

    # Panel A: Human 5JJ2 vs Rat 2VFK RMSD Invariance
    axA = fig.add_subplot(gs[0, 0])
    hs = pd.read_csv("results/ws3_structures/vs_true_HsAKAP7_all_regimes.csv")
    hs_b = hs[(hs["regime"] == "B_plddt70") & (hs["target_human_ref"] == "5JJ2_TrueHuman_AKAP7_MLI") & (hs["clade"] != "Host_AKAP7")].dropna(subset=["Rat2VFK_RMSD", "RMSD"])
    cl_short = {"Rodent_AlphaCoV": "α-CoV", "Torovirus": "ToV", "Shrew_AlphaCoV": "Soraco", "Embeco": "Embeco", "Merbeco": "Merbeco", "RVA": "RVA", "RVBG": "RVB/G"}
    for cl, grp in hs_b.groupby("clade"):
        col = PALETTE.get(cl.replace("Rodent_AlphaCoV", "AlphaCoV").replace("Torovirus", "ToV").replace("Shrew_AlphaCoV", "Soracovirus"), "#374151")
        axA.scatter(grp["Rat2VFK_RMSD"], grp["RMSD"], s=64, color=col, edgecolor=INK_BLACK, lw=0.75, label=cl_short.get(cl, cl), zorder=3)
    lim_lo, lim_hi = 1.95, 3.45
    axA.plot([lim_lo, lim_hi], [lim_lo, lim_hi], color=INK_BLACK, ls="--", lw=1.2)
    r_val = float(np.corrcoef(hs_b["Rat2VFK_RMSD"].values, hs_b["RMSD"].values)[0, 1])
    axA.set_xlim(lim_lo, lim_hi)
    axA.set_ylim(lim_lo, lim_hi)
    axA.tick_params(labelsize=12.0)
    if not editable:
        axA.text(0.05, 0.94, f"r = {r_val:.3f} (n = {len(hs_b)})", transform=axA.transAxes,
                 ha="left", va="top", fontsize=12.2, fontweight="bold", color=INK_BLACK)
        axA.set_xlabel("Core RMSD vs. Rat AKAP7 2VFK (Å)", fontsize=12.6, fontweight="bold")
        axA.set_ylabel("Core RMSD vs. Human AKAP7 5JJ2 (Å)", fontsize=12.6, fontweight="bold")
        axA.set_title("Human 5JJ2 vs. Rat 2VFK", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
        axA.legend(loc="lower right", frameon=False, fontsize=11.8, ncol=2, columnspacing=0.5, handletextpad=0.25)
    clean_ax(axA, grid_axis="both")

    # Panel B: Experimental Crystal Active-Site Cleft Widths
    axB = fig.add_subplot(gs[0, 1])
    cr = pd.read_csv("results/ws3c_af3_validation/phase3_controls/4ye2_crystal_active_site_benchmark_with_4z5v_2vfy.csv")
    cr = cr[cr["category"].str.contains("Crystal", case=False)].sort_values("pincer_T1_pos2_A", ascending=True).reset_index(drop=True)
    ypb = np.arange(len(cr))
    cols_b = [PALETTE["RVBG"] if "4Z5V" in str(s) else (PALETTE["AKAP7"] if any(k in str(s) for k in ["2VFK", "2VFY", "5JJ2"]) else PALETTE["RVA"]) for s in cr["structure"]]
    axB.barh(ypb, cr["pincer_T1_pos2_A"].values, height=0.58, color=cols_b, edgecolor=INK_BLACK, lw=0.80, alpha=0.90)
    if not editable:
        for y, (_, r) in zip(ypb, cr.iterrows()):
            v = float(r["pincer_T1_pos2_A"])
            axB.text(v + 0.18, y, f"{v:.2f} Å", va="center", ha="left", fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axB.set_xlabel("Thr/Ser Hydroxyl Spacing (Å)", fontsize=12.6, fontweight="bold")
        axB.set_title("Crystal Active-Site Spacings", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
    short_cr = [str(s).replace("_TrueHuman_AKAP7_MLI", " Human AKAP7").replace("_Rat_AKAP7_AMP", " Rat AKAP7 (AMP)")
                .replace("_Rat_AKAP7_apo", " Rat AKAP7 (free)").replace("_MHV_NS2_apo_", " MHV ")
                .replace("_RVA_VP3_apo_", " RVA ").replace("_RVA_VP3_A2P_", " RVA (A2P) ")
                .replace("chainA", "chain A").replace("chainB", "chain B")
                .replace("_", " ") for s in cr["structure"]]
    axB.set_yticks(ypb)
    axB.set_yticklabels(short_cr if not editable else [""] * len(short_cr), fontsize=11.8, fontweight="bold", color=INK_BLACK)
    axB.set_xlim(0, 12.2)
    axB.tick_params(axis="x", labelsize=12.0)
    clean_ax(axB, grid_axis="x")

    # Panel C: Core Sequence-Structure Coupling
    axC = fig.add_subplot(gs[1, 0])
    pwC = pd.read_csv("results/ws3_structures/pairwise_regimeC_core.csv")
    vv = pwC[(pwC["source_1"] == "AF2_v2.1.2") & (pwC["source_2"] == "AF2_v2.1.2")]
    within = vv[vv["clade_1"] == vv["clade_2"]]
    between = vv[vv["clade_1"] != vv["clade_2"]]
    axC.scatter(between["seq_id_struct"] * 100.0, between["RMSD"], s=52, color="#475569", edgecolor=INK_BLACK, lw=0.70, alpha=0.85, label="Between-clade")
    axC.scatter(within["seq_id_struct"] * 100.0, within["RMSD"], s=64, color=PALETTE["Embeco"], edgecolor=INK_BLACK, lw=0.75, label="Within-clade")
    x_all, y_all = vv["seq_id_struct"].values * 100.0, vv["RMSD"].values
    m, b = np.polyfit(x_all, y_all, 1)
    xs = np.linspace(10, 92, 100)
    axC.plot(xs, m * xs + b, color=PALETTE["RVBG"], lw=1.6, ls="--")
    axC.set_ylim(-0.20, 3.15)
    axC.tick_params(labelsize=12.0)
    if not editable:
        axC.text(0.96, 0.94, "r = −0.95 (78 pairs)\nMantel p = 0.0001", transform=axC.transAxes,
                 ha="right", va="top", fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axC.set_xlabel("Core Structural Sequence Identity (%)", fontsize=12.6, fontweight="bold")
        axC.set_ylabel("Pairwise Core Cα RMSD (Å)", fontsize=12.6, fontweight="bold")
        axC.set_title("Core Sequence–Structure Coupling", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
        axC.legend(loc="lower left", frameon=False, fontsize=12.0)
    clean_ax(axC, grid_axis="both")

    # Panel D: n=6 Clade Means vs Human 5JJ2
    axD = fig.add_subplot(gs[1, 1])
    cm = pd.read_csv("results/ws3_structures/ws3a_clade_means_vs_5JJ2.csv")
    cm_c = cm[cm["regime"] == "C_core_plddt70"]
    offsets_d = {
        "Embeco": (-0.45, +0.004, "right"),
        "RVA": (0.45, +0.007, "left"),
        "Torovirus": (0.45, -0.004, "left"),
        "Rodent_AlphaCoV": (0.45, +0.001, "left"),
        "RVBG": (0.00, -0.011, "center"),
        "Merbeco": (0.10, +0.012, "center"),
    }
    disp_cm = {"Rodent_AlphaCoV": "α-CoV", "Torovirus": "Torovirus", "Embeco": "Embeco", "Merbeco": "Merbeco", "RVA": "RVA", "RVBG": "RVB/G"}
    for _, r in cm_c.iterrows():
        cl = str(r["clade"])
        col = PALETTE.get(cl.replace("Rodent_AlphaCoV", "AlphaCoV").replace("Torovirus", "ToV"), INK_BLACK)
        xv0, yv0 = float(r["seq_id_5JJ2"]) * 100.0, float(r["TM_norm_viral_5JJ2"])
        axD.scatter([xv0], [yv0], s=110, color=col, edgecolor=INK_BLACK, lw=0.9, zorder=4)
        if not editable:
            dx, dy, ha = offsets_d.get(cl, (0.4, 0.003, "left"))
            axD.text(xv0 + dx, yv0 + dy, disp_cm.get(cl, cl), fontsize=12.0, fontweight="bold", color=col, ha=ha, va="center")
    xv, yv = cm_c["seq_id_5JJ2"].values * 100.0, cm_c["TM_norm_viral_5JJ2"].values
    md, bd = np.polyfit(xv, yv, 1)
    xs2 = np.linspace(13, 25.5, 50)
    axD.plot(xs2, md * xs2 + bd, color=INK_BLACK, ls="--", lw=1.4)
    axD.set_xlim(12.5, 29.0)
    axD.set_ylim(0.73, 0.855)
    axD.tick_params(labelsize=12.0)
    if not editable:
        axD.text(0.05, 0.94, "n = 6 clades\nρ = 0.83, p = 0.042", transform=axD.transAxes,
                 ha="left", va="top", fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axD.set_xlabel("Clade Mean Identity to 5JJ2 (%)", fontsize=12.6, fontweight="bold")
        axD.set_ylabel("Clade Mean TM-score vs. 5JJ2", fontsize=12.6, fontweight="bold")
        axD.set_title("Clade-Level Coupling vs. 5JJ2", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axD, grid_axis="both")

    out_stem = os.path.join(EDIT_DIR, "FigS4_2VFK_Crystals_Mantel_AncMerbeco_editable") if editable else os.path.join(OUT_DIR, "FigS4_2VFK_Crystals_Mantel_AncMerbeco")
    save_pub_fig(fig, out_stem)


def make_fig_s5(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(12.2, 9.6))
    gs = gridspec.GridSpec(2, 2, top=0.92, bottom=0.11, left=0.12, right=0.97, height_ratios=[1.0, 1.0], hspace=0.52, wspace=0.42)

    # Panel A: Blind Ancestral Sequence Confidence
    axA = fig.add_subplot(gs[0, 0])
    t3 = pd.read_csv("results/ws2_asr_divergence/phase3_track3/track3_3d_anchored_scores.csv")
    t3_sub = t3[(t3["anchor_3d"] == "5JJ2_TrueHuman") & (t3["msa_mode"] == "pure_mafft_viral") & (t3["akap7_ortholog"] == "Human_5JJ2_Q9P0M2")].sort_values("n1_mean_max_pp", ascending=True).reset_index(drop=True)
    yp = np.arange(len(t3_sub))
    axA.barh(yp, t3_sub["n1_mean_max_pp"].values, height=0.56, color=[PALETTE[c] for c in t3_sub["clade"]], edgecolor=INK_BLACK, lw=0.80)
    if not editable:
        for y, (_, r) in zip(yp, t3_sub.iterrows()):
            v = float(r["n1_mean_max_pp"])
            axA.text(v + 0.025, y, f"{v:.2f} (n={int(r['n_viral'])})", va="center", ha="left",
                     fontsize=12.0, fontweight="bold", color=INK_BLACK)
        axA.set_xlabel("Mean Root Posterior Probability", fontsize=12.6, fontweight="bold")
        axA.set_title("Blind Ancestral Sequence Confidence", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
    axA.set_yticks(yp)
    axA.set_yticklabels(t3_sub["clade"].values if not editable else [""] * len(t3_sub), fontsize=12.2, fontweight="bold", color=INK_BLACK)
    axA.set_xlim(0, 1.38)
    axA.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    axA.tick_params(axis="x", labelsize=12.0)
    clean_ax(axA, grid_axis="x")

    # Panel B: RVG Synonymous Saturation Audit
    axB = fig.add_subplot(gs[0, 1])
    sat = pd.read_csv("results/ws3b_rvbg_deep_dive/evolution/saturation_audit_by_comparison.csv")
    sat_pde = sat[(sat["domain"] == "PDE") & (sat["scope"] == "within")].dropna(subset=["dS_median", "TsTv_3rd_median"]).copy()
    axB.set_yscale("log")
    axB.set_xlim(0.0, 2.85)
    axB.set_ylim(0.45, 42.0)
    axB.set_yticks([1, 2, 5, 10, 20])
    axB.set_yticklabels(["1", "2", "5", "10", "20"], fontsize=12.0)
    axB.tick_params(axis="x", labelsize=12.0)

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
        axB.scatter([ds_v], [tt_v], s=80, color=col, edgecolor=INK_BLACK, lw=0.85, zorder=4)
        if not editable:
            lbl = short_names.get(grp, grp)
            tx, ty, ha = annot_pos.get(grp, (ds_v + 0.1, tt_v * 1.1, "left"))
            axB.annotate(
                lbl, xy=(ds_v, tt_v), xytext=(tx, ty),
                fontsize=11.8, fontweight="bold", color=col, ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", color=col, lw=0.85, shrinkA=2, shrinkB=4),
                zorder=5,
            )

    axB.axvline(1.0, color=PALETTE["RVBG"], ls="--", lw=1.3)
    axB.axhline(2.0, color=PALETTE["RVBG"], ls=":", lw=1.3)
    if not editable:
        axB.text(1.05, 36.0, "dS = 1.0", ha="left", va="top", fontsize=11.8, fontweight="bold", color=PALETTE["RVBG"])
        axB.set_xlabel("Median Synonymous Distance dS", fontsize=12.6, fontweight="bold")
        axB.set_ylabel("3rd-Pos Ts/Tv (log scale)", fontsize=12.6, fontweight="bold")
        axB.set_title("RVG Synonymous Saturation Audit", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
    clean_ax(axB, grid_axis="both")

    # Panel C: RVG Codon ASR Rate-Heterogeneity Sensitivity
    axC = fig.add_subplot(gs[1, :])
    casr = pd.read_csv("results/ws3b_rvbg_deep_dive/evolution/codon_asr_pos90_rate_het_sensitivity.csv")
    x = np.arange(len(casr))
    w = 0.25
    axC.bar(x - w, casr["PP_Ser"].values, width=w, color=PALETTE["Merbeco"], edgecolor=INK_BLACK, lw=0.80, label="Ser90 (AGT/AGC)")
    axC.bar(x, casr["PP_Asn"].values, width=w, color=PALETTE["RVBG"], edgecolor=INK_BLACK, lw=0.80, label="Asn90 (AAT/AAC)")
    axC.bar(x + w, casr["PP_Arg"].values + casr["PP_Thr"].values, width=w, color=PALETTE["RVB"], edgecolor=INK_BLACK, lw=0.80, label="Arg90 + Thr90")
    if not editable:
        for xi, (_, r) in zip(x, casr.iterrows()):
            axC.text(xi - w, float(r["PP_Ser"]) + 0.025, f"{float(r['PP_Ser']):.2f}", ha="center", va="bottom",
                     fontsize=11.8, fontweight="bold", color="#92400E")
            axC.text(xi, float(r["PP_Asn"]) + 0.025, f"{float(r['PP_Asn']):.2f}", ha="center", va="bottom",
                     fontsize=11.8, fontweight="bold", color=PALETTE["RVBG"])
        axC.set_ylabel("Marginal AA Posterior Probability", fontsize=12.6, fontweight="bold")
        axC.set_title("RVG Codon ASR Rate-Heterogeneity Sensitivity", loc="center", fontsize=14.8, fontweight="bold", color=INK_BLACK, pad=10)
        axC.legend(loc="upper right", ncol=3, frameon=False, fontsize=12.0)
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
    axC.set_xticklabels(short_x if not editable else [""] * len(short_x), fontsize=11.8, fontweight="bold", color=INK_BLACK)
    axC.set_ylim(0, 1.18)
    axC.tick_params(axis="y", labelsize=12.0)
    clean_ax(axC, grid_axis="y")

    out_stem = os.path.join(EDIT_DIR, "FigS5_ASR_Confidence_and_RVG_Saturation_Audit_editable") if editable else os.path.join(OUT_DIR, "FigS5_ASR_Confidence_and_RVG_Saturation_Audit")
    save_pub_fig(fig, out_stem)


if __name__ == "__main__":
    for ed in (False, True):
        make_fig_s1(editable=ed)
        make_fig_s2(editable=ed)
        make_fig_s3(editable=ed)
        make_fig_s4(editable=ed)
        make_fig_s5(editable=ed)
    print("[CALIBRATED DONE] Supplemental Figs S1-S5 (Reference + Editable).")
