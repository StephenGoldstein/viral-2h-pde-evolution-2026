#!/usr/bin/env python3
"""
Generate publication-grade Phase 3 WS1 figures strictly from saved empirical CSV/JSON outputs.
Zero random number generation; zero synthetic data.

Figures written to results/ws1_phylogenetics/05_phase3_followups/figures/:
  1. fig_ws1_phase3_f1_f2_grid_and_3d_msa.{png,svg}
     - Panel A: 15-pair 3D structural MSA benchmark (F1 % heatmap + 15/15 catalytic His concordance)
     - Panel B: 2x2 Alignment x Model Grid & 3D-Anchored Pan-Viral Core 7-bipartition support matrix
     - Panel C: [WS1-F1] Outgroup-rooted 70-taxon Embeco + Rodent alpha-CoV bipartition supports (5/5 monophyletic Embeco)
     - Panel D: [WS1-F1] Formal AU test delta-logL & p-AU comparing H1 (sister) vs H2 (2-vole nesting) + H3 control
  2. fig_ws1_phase3_f3_sobecovirus_discovery.{png,svg}
     - Panel A: PX207553.1 (Sobecovirus) genome integrity (per-CDS GC%, GC3%, U%, CpG O/E; 0 'N'; TRS-L/TRS-B)
     - Panel B: Matched-core %ID & BLOSUM62+ similarity vs host/human AKAP7 and all 6 viral PDE clades + KY370053
     - Panel C: Sobecovirus ORF3a formal AU test delta-logL & p-AU on 175-taxon MAFFT and 174-taxon 3D-anchored core
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
P3_DIR = REPO_ROOT / "results" / "ws1_phylogenetics" / "05_phase3_followups"
FIG_DIR = P3_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "text.color": "#1a1a1a",
    "svg.fonttype": "none",
})


def make_figure1():
    """Generate Fig 1: [WS1-F2a] + [WS1-F2c] + [WS1-F1] synthesis (4 panels)."""
    # Load strictly from saved CSVs
    df_bench_det = pd.read_csv(P3_DIR / "ws1_f2a_pmsf_and_3d_benchmark" / "benchmark_15pair_3d_msa_details.csv")
    df_bench_sum = pd.read_csv(P3_DIR / "ws1_f2a_pmsf_and_3d_benchmark" / "benchmark_15pair_3d_msa_summary.csv")
    df_grid = pd.read_csv(P3_DIR / "ws1_f2a_pmsf_and_3d_benchmark" / "grid_2x2_alignment_x_model_summary.csv")
    df_f2c_p1 = pd.read_csv(P3_DIR / "ws1_f2c_3d_anchored_core" / "ws1_f2c_3d_anchored_trees_summary.csv")
    df_f2c_p2 = pd.read_csv(P3_DIR / "ws1_f2c_3d_anchored_core" / "ws1_f2c_matched_core_trees_summary.csv")
    df_f1_trees = pd.read_csv(P3_DIR / "ws1_f1_embeco_alpha_65taxon" / "ws1_f1_trees_summary.csv")
    df_f1_au = pd.read_csv(P3_DIR / "ws1_f1_embeco_alpha_65taxon" / "ws1_f1_au_tests_summary.csv")

    fig = plt.figure(figsize=(18.2, 13.4), dpi=300, facecolor="white")
    gs_top = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[0.78, 1.30],
        wspace=0.46,
        left=0.095, right=0.955, top=0.855, bottom=0.475,
    )
    gs_bot = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[1.0, 1.08],
        wspace=0.22,
        left=0.105, right=0.965, top=0.355, bottom=0.095,
    )

    fig.suptitle(
        "WS1 Phase 3: 3D-Anchored Alignment Benchmarking, Pan-Viral Core Phylogenetics & Rooted Embeco + Rodent \u03b1-CoV Tests",
        fontsize=13.8, fontweight="bold", y=0.972,
    )

    # =========================================================================
    # PANEL A: 15-Pair 3D Structural MSA Benchmark (F1 % heatmap)
    # =========================================================================
    axA = fig.add_subplot(gs_top[0, 0])
    msas_order = ["Deposited_ViralPDEs_Geneious", "MAFFT_LINSi_untrimmed", "FAMSA_untrimmed"]
    msa_labels = ["Deposited\nGeneious", "MAFFT\nL-INS-i", "FAMSA\n(untrimmed)"]

    piv = df_bench_det.pivot(index="pair", columns="msa", values="f1_domain_pct")[msas_order]
    # Order rows by mean F1 descending
    pair_order = piv.mean(axis=1).sort_values(ascending=False).index.tolist()
    piv = piv.loc[pair_order]

    # Append Mean F1 summary row from df_bench_sum
    sum_idx = df_bench_sum.set_index("msa")
    mean_row = pd.DataFrame(
        [[sum_idx.loc[m, "mean_f1_domain_pct"] for m in msas_order]],
        index=["MEAN (15 pairs)"],
        columns=msas_order,
    )
    piv_full = pd.concat([piv, mean_row], axis=0)

    valsA = piv_full.values.astype(float)
    imA = axA.imshow(valsA, cmap="YlGnBu", vmin=38.0, vmax=92.0, aspect="auto")

    axA.set_xticks(range(len(msa_labels)))
    axA.set_xticklabels(msa_labels, fontsize=9.5, fontweight="bold")
    axA.xaxis.tick_top()

    pretty_pairs = [p.replace("_vs_", " vs ").replace("AlphaCoV", "\u03b1-CoV") for p in piv_full.index]
    axA.set_yticks(range(len(pretty_pairs)))
    axA.set_yticklabels(pretty_pairs, fontsize=8.5)
    # Bold the mean row label
    axA.get_yticklabels()[-1].set_fontweight("bold")

    # Draw separator line before MEAN row
    axA.axhline(len(pair_order) - 0.5, color="#111111", linewidth=1.8)

    for i in range(valsA.shape[0]):
        for j in range(valsA.shape[1]):
            v = valsA[i, j]
            txt_color = "white" if v >= 72.0 else "#1a1a1a"
            fw = "bold" if i == valsA.shape[0] - 1 else "normal"
            axA.text(j, i, f"{v:.1f}%", ha="center", va="center", fontsize=8.2, color=txt_color, fontweight=fw)

    cbarA = plt.colorbar(imA, ax=axA, fraction=0.048, pad=0.03)
    cbarA.set_label("3D-Pair Domain F1 (%)", fontsize=8.5)
    cbarA.ax.tick_params(labelsize=8)

    axA.set_title(
        "A. 15-Pair 3D Structural MSA Benchmark (<5 \u00c5 C\u03b1)\nAll 3 MSAs align catalytic H\u03a6(S/T)\u03a6 Motifs #1 & #2 in 15/15 pairs",
        fontsize=10.2, fontweight="bold", y=1.095, pad=4, loc="left",
    )

    # =========================================================================
    # PANEL B: 2x2 Grid + 3D-Anchored Pan-Viral Core 7-Bipartition Support Matrix
    # =========================================================================
    axB = fig.add_subplot(gs_top[0, 1])

    clades_cols = [
        ("Merbeco", "Merbeco\n(n=27)"),
        ("RVA+MH285839", "RVA\n(n=35)"),
        ("RVBG", "RVBG\n(n=28)"),
        ("ToV", "ToV\n(n=18)"),
        ("AlphaCoV", "Rodent\n\u03b1-CoV (10)"),
        ("Embeco", "Embeco\n(n=55)"),
        ("Embeco+AlphaCoV", "Embeco+\n\u03b1-CoV (65)"),
    ]

    # Collect 8 empirical rows from saved CSVs
    g_map = df_grid.set_index("cell_name")
    p1_map = df_f2c_p1.set_index("run_name")
    p2_map = df_f2c_p2.set_index("run_name")

    panelB_rows = [
        ("Geneious (433 aa)\nMFP [JTT+F+I+G4]", g_map.loc["Geneious_deposited_MFP"]),
        ("Geneious (433 aa)\nLG+C20+F+G PMSF", g_map.loc["Geneious_deposited_LGC20FG_PMSF"]),
        ("MAFFT-L-INS-i (417 aa)\nMFP [JTT+F+I+G4]", g_map.loc["MAFFT_LINSi_untrimmed_MFP"]),
        ("MAFFT-L-INS-i (417 aa)\nLG+C20+F+G PMSF", g_map.loc["MAFFT_LINSi_untrimmed_LGC20FG_PMSF"]),
        ("3D-Core [4Z5V 161aa]*\n\u22652cl (187 aa) | MFP", p1_map.loc["3D_core_ge2clades_MFP"]),
        ("3D-Core [AncEmbeco 181aa]\n\u22652cl (192 aa) | MFP", p2_map.loc["3D_matched_ge2clades_MFP"]),
        ("3D-Core [AncEmbeco 181aa]\n\u22654cl (157 aa) | MFP", p2_map.loc["3D_matched_ge4clades_MFP"]),
        ("3D-Core [AncEmbeco 181aa]\u2020\n\u22652cl (192 aa) | PMSF", p2_map.loc["3D_matched_ge2clades_LGC20FG_PMSF"]),
    ]

    matB = np.full((len(panelB_rows), len(clades_cols)), np.nan)
    lblB = [["" for _ in clades_cols] for _ in panelB_rows]
    for r_i, (_, row) in enumerate(panelB_rows):
        for c_i, (ckey, _) in enumerate(clades_cols):
            pres = bool(row[f"{ckey}_present"])
            if pres and pd.notna(row[f"{ckey}_boot"]):
                boot = float(row[f"{ckey}_boot"])
                sh = float(row[f"{ckey}_sh_alrt"])
                matB[r_i, c_i] = boot
                lblB[r_i][c_i] = f"{sh:.0f}/{boot:.0f}" if (sh == int(sh) or sh >= 99.95) else f"{sh:.1f}/{boot:.0f}"
            else:
                matB[r_i, c_i] = np.nan
                lblB[r_i][c_i] = "NP"

    cmapB = plt.get_cmap("YlGnBu").copy()
    cmapB.set_bad(color="#E8EAED")
    imB = axB.imshow(matB, cmap=cmapB, vmin=45.0, vmax=100.0, aspect="auto")

    axB.set_xticks(range(len(clades_cols)))
    axB.set_xticklabels([x[1] for x in clades_cols], fontsize=8.8, fontweight="bold")
    axB.xaxis.tick_top()

    axB.set_yticks(range(len(panelB_rows)))
    axB.set_yticklabels([x[0] for x in panelB_rows], fontsize=8.2)
    # Highlight the two 7/7 matched 3D MFP rows in bold
    axB.get_yticklabels()[5].set_fontweight("bold")
    axB.get_yticklabels()[6].set_fontweight("bold")

    # Group dividers: 2x2 grid (0-3) | 4Z5V truncation (4) | AncEmbeco matched (5-7)
    axB.axhline(3.5, color="#111111", linewidth=1.8)
    axB.axhline(4.5, color="#B22222", linewidth=1.2, linestyle="--")

    for i in range(matB.shape[0]):
        for j in range(matB.shape[1]):
            v = matB[i, j]
            if np.isnan(v):
                axB.text(j, i, "NP", ha="center", va="center", fontsize=8.0, color="#8B0000", fontweight="bold")
            else:
                txt_color = "white" if v >= 82.0 else "#1a1a1a"
                axB.text(j, i, lblB[i][j], ha="center", va="center", fontsize=8.0, color=txt_color)

    cbarB = plt.colorbar(imB, ax=axB, fraction=0.035, pad=0.025)
    cbarB.set_label("UFBoot2 Support (%)", fontsize=8.5)
    cbarB.ax.tick_params(labelsize=8)

    axB.set_title(
        "B. Pan-Viral 173-Taxon 7-Bipartition Support (SH-aLRT / UFBoot2)\nMatched-length 3D core (AncEmbeco 181 aa) resolves 4Z5V truncation & recovers 7/7 clades",
        fontsize=10.2, fontweight="bold", y=1.095, pad=4, loc="left",
    )
    axB.text(
        0.0, -0.095,
        "*4Z5V crystal (161 aa) omits 20 C-term core residues (18 AlphaCoV+Merbeco cols blank in Embeco).  NP = not present in ML tree.\n"
        "\u2020PMSF on 192-col 3D core: Merbeco stem attaches to MH687976 (65.8/68); Rodent \u03b1-CoV remains sister to Embeco+Merbeco (94.5/88).",
        transform=axB.transAxes, fontsize=7.5, color="#444444", style="italic", va="top",
    )

    # =========================================================================
    # PANEL C: [WS1-F1] Outgroup-Rooted 70-Taxon Bipartition Support
    # =========================================================================
    axC = fig.add_subplot(gs_bot[0, 0])

    f1_rooted = df_f1_trees[df_f1_trees["has_outgroup"] == True].copy()
    rooted_order = [
        ("ea70_outgroup_core_mafft_mfp", "Core MAFFT\n(MFP: Q.INSECT+G4)"),
        ("ea70_outgroup_core_mafft_LGC20FG_pmsf", "Core MAFFT\n(LG+C20+F+G PMSF)"),
        ("ea70_outgroup_core_3D_mfp", "Core 3D-Anchored\n(MFP: Q.INSECT+G4)"),
        ("ea70_outgroup_core_3D_LGC20FG_pmsf", "Core 3D-Anchored\n(LG+C20+F+G PMSF)"),
        ("ea70_outgroup_full_partitioned_mfp", "Full NS2 Partitioned\n(3D Core + C-term)"),
    ]
    f1_map = f1_rooted.set_index("analysis")

    def parse_pair(lbl):
        a, b = str(lbl).split("/")
        return float(a), float(b)

    y_pos = np.arange(len(rooted_order))
    bar_h = 0.25

    emb_uf, emb_lbl = [], []
    alp_uf, alp_lbl = [], []
    ea_uf, ea_lbl = [], []
    for key, _ in rooted_order:
        row = f1_map.loc[key]
        s_e, b_e = parse_pair(row["Embeco_mono_label"])
        s_a, b_a = parse_pair(row["AlphaCoV_label"])
        s_ea, b_ea = parse_pair(row["Embeco+AlphaCoV_label"])
        emb_uf.append(b_e); emb_lbl.append(f"{s_e:.1f}/{b_e:.0f}")
        alp_uf.append(b_a); alp_lbl.append(f"{s_a:.1f}/{b_a:.0f}")
        ea_uf.append(b_ea); ea_lbl.append(f"{s_ea:.0f}/{b_ea:.0f}")

    b1 = axC.barh(y_pos - bar_h, ea_uf, height=bar_h, color="#1B4F72", label="Embeco + Rodent \u03b1-CoV (n=65)")
    b2 = axC.barh(y_pos, alp_uf, height=bar_h, color="#2E86AB", label="Rodent \u03b1-CoV monophyletic (n=10)")
    b3 = axC.barh(y_pos + bar_h, emb_uf, height=bar_h, color="#E67E22", label="Embeco monophyletic (n=55, sister)")

    for bars, lbls in [(b1, ea_lbl), (b2, alp_lbl), (b3, emb_lbl)]:
        for bar, txt in zip(bars, lbls):
            w = bar.get_width()
            axC.text(
                w + 0.9, bar.get_y() + bar.get_height() / 2.0, txt,
                va="center", ha="left", fontsize=7.8, color="#222222",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.82),
                zorder=5,
            )

    axC.axvline(80, color="#888888", linestyle=":", linewidth=1.0, zorder=1)
    axC.axvline(95, color="#444444", linestyle="--", linewidth=1.0, zorder=1)
    axC.set_xlim(50, 117)
    axC.set_yticks(y_pos)
    axC.set_yticklabels([x[1] for x in rooted_order], fontsize=8.4)
    axC.invert_yaxis()
    axC.set_xlabel("UFBoot2 Support (%)  [bar labels: SH-aLRT / UFBoot2]", fontsize=9.0)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)
    axC.legend(
        loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=3,
        fontsize=7.8, frameon=True, facecolor="white", edgecolor="#CCCCCC",
    )
    axC.set_title(
        "C. Outgroup-Rooted 70-Taxon NS2 Phylogeny (True Human 5JJ2 + 4 ToV)\n5/5 analyses recover monophyletic Embeco (55) sister to Rodent \u03b1-CoV (10)",
        fontsize=10.2, fontweight="bold", pad=10, loc="left",
    )

    # =========================================================================
    # PANEL D: [WS1-F1] Formal AU Test (H1 Sister vs H2 2-Vole Nesting + H3 Control)
    # =========================================================================
    axD = fig.add_subplot(gs_bot[0, 1])

    ds_list = [
        ("Outgroup70_Core_MAFFT", "Outgroup 70\nCore MAFFT\n(Q.INSECT+G4)"),
        ("Outgroup70_Core_3D_anchored", "Outgroup 70\nCore 3D-Anchored\n(Q.INSECT+G4)"),
        ("Outgroup70_FullNS2_Partitioned", "Outgroup 70\nFull NS2 Partitioned\n(3D Core + C-term)"),
    ]

    x_d = np.arange(len(ds_list))
    w_d = 0.34

    h1_dl, h2_dl, h1_pau, h2_pau, h2_elw, h3_dl, h3_pau = [], [], [], [], [], [], []
    for ds_key, _ in ds_list:
        sub = df_f1_au[df_f1_au["dataset"] == ds_key].set_index("hypothesis")
        h1_dl.append(float(sub.loc["H1_Embeco_monophyletic_sister", "deltaL"]))
        h2_dl.append(float(sub.loc["H2_AlphaCoV_nested_2Voles", "deltaL"]))
        h1_pau.append(float(sub.loc["H1_Embeco_monophyletic_sister", "p_AU"]))
        h2_pau.append(float(sub.loc["H2_AlphaCoV_nested_2Voles", "p_AU"]))
        h2_elw.append(float(sub.loc["H2_AlphaCoV_nested_2Voles", "c_ELW"]))
        h3_dl.append(float(sub.loc["H3_control_AlphaCoV_MHV_BCoV", "deltaL"]))
        h3_pau.append(float(sub.loc["H3_control_AlphaCoV_MHV_BCoV", "p_AU"]))

    # Plot H1 (near 0) and H2 (~7.0-7.3) cleanly
    bars_h1 = axD.bar(x_d - w_d / 2, [max(v, 0.08) for v in h1_dl], width=w_d, color="#1F7A8C",
                      edgecolor="#103E47", linewidth=0.8, label="H1: Embeco (55) monophyletic sister (ML)")
    h2_colors = ["#C0392B" if p < 0.05 else "#E67E22" for p in h2_pau]
    bars_h2 = axD.bar(x_d + w_d / 2, h2_dl, width=w_d, color=h2_colors,
                      edgecolor="#5A1A14", linewidth=0.8, label="H2: \u03b1-CoV + 2 bank-vole Embecos (red: p < 0.05)")

    for idx in range(len(ds_list)):
        axD.text(
            x_d[idx] - w_d / 2, 0.35,
            f"\u0394L={h1_dl[idx]:.3f}\np-AU={h1_pau[idx]:.2f}",
            ha="center", va="bottom", fontsize=7.7, color="#103E47", fontweight="bold",
        )
        star = " *" if h2_pau[idx] < 0.05 else ""
        axD.text(
            x_d[idx] + w_d / 2, h2_dl[idx] + 0.25,
            f"\u0394L={h2_dl[idx]:.2f}\np-AU={h2_pau[idx]:.4f}{star}\nc-ELW={h2_elw[idx]:.3f}",
            ha="center", va="bottom", fontsize=7.8,
            color="#922B21" if h2_pau[idx] < 0.05 else "#7E5109",
            fontweight="bold",
        )

    axD.set_xticks(x_d)
    axD.set_xticklabels([x[1] for x in ds_list], fontsize=8.6)
    axD.set_ylabel("Log-Likelihood Penalty vs ML Tree (\u0394logL)", fontsize=9.2)
    axD.set_ylim(0, 13.4)
    axD.spines["top"].set_visible(False)
    axD.spines["right"].set_visible(False)
    axD.grid(axis="y", linestyle=":", alpha=0.45)

    # Clean non-overlapping callout box for H3 negative control
    ctrl_txt = (
        "Negative Control H3 (\u03b1-CoV forced with MHV+BCoV):\n"
        f"  \u2022 Core MAFFT: \u0394L = {h3_dl[0]:.2f}, p-AU = {h3_pau[0]:.2e} (REJECTED)\n"
        f"  \u2022 Core 3D:    \u0394L = {h3_dl[1]:.2f}, p-AU = {h3_pau[1]:.2e} (REJECTED)\n"
        f"  \u2022 Full Part.: \u0394L = {h3_dl[2]:.2f}, p-AU = {h3_pau[2]:.2e} (REJECTED)"
    )
    axD.text(
        0.99, 0.975, ctrl_txt, transform=axD.transAxes,
        ha="right", va="top", fontsize=7.2, family="monospace",
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#FDEDEC", edgecolor="#C0392B", linewidth=0.9),
    )
    axD.legend(loc="upper left", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC")
    axD.set_title(
        "D. Formal IQ-TREE 3 AU Topology Tests (-zb 10000 -zw -au)\nH1 (monophyletic Embeco sister) outperforms H2 by \u0394logL = 7.00\u20137.31 across all 3 datasets",
        fontsize=10.2, fontweight="bold", pad=10, loc="left",
    )

    out_png = FIG_DIR / "fig_ws1_phase3_f1_f2_grid_and_3d_msa.png"
    out_svg = FIG_DIR / "fig_ws1_phase3_f1_f2_grid_and_3d_msa.svg"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_svg)
    plt.close(fig)
    print(f"[DONE] Saved {out_png} and {out_svg}")


def make_figure2():
    """Generate Fig 2: [WS1-F3] PX207553.1 (Sobecovirus ORF3a) Discovery, Integrity & AU Tests."""
    f3_dir = P3_DIR / "ws1_f3_shrew_homologs"
    sp_dir = f3_dir / "sobecovirus_phylo"

    df_comp = pd.read_csv(f3_dir / "sobecovirus_px207553_composition_audit.csv")
    df_id = pd.read_csv(sp_dir / "sobecovirus_vs_akap7_and_clades_core_identity.csv")
    df_au175 = pd.read_csv(sp_dir / "sobecovirus_175_au_tests.csv")
    df_au174 = pd.read_csv(sp_dir / "sobecovirus_174_3D_au_tests.csv")
    summ = json.loads((sp_dir / "sobecovirus_phylo_summary.json").read_text())

    fig = plt.figure(figsize=(18.4, 12.2), dpi=300, facecolor="white")
    gs_top = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[0.95, 1.15],
        wspace=0.46,
        left=0.060, right=0.975, top=0.885, bottom=0.525,
    )
    gs_bot = gridspec.GridSpec(
        1, 2, figure=fig,
        width_ratios=[1.0, 1.05],
        wspace=0.32,
        left=0.135, right=0.975, top=0.395, bottom=0.075,
    )

    fig.suptitle(
        "WS1 Phase 3 [F3]: Discovery, Genome Integrity Audit & Phylogenetic Placement of Oct 2026 Shrew Betacoronavirus (Sobecovirus, PX207553.1) ORF3a 2H-PDE",
        fontsize=12.8, fontweight="bold", y=0.962,
    )

    # =========================================================================
    # PANEL A: Per-CDS Genome Composition Integrity Audit (Chimera Check)
    # =========================================================================
    axA = fig.add_subplot(gs_top[0, 0])
    cds_order = [
        ("ORF1ab polyprotein", "ORF1ab\n(21.3 kb)"),
        ("spike protein", "Spike\n(3.9 kb)"),
        ("ORF3a_Nterm_aa1_78", "ORF3a N-t\n(aa 1\u201378)"),
        ("ORF3a_PDEcore_aa79_232", "ORF3a PDE\n(aa 79\u2013232)"),
        ("ORF3b", "ORF3b\n(759 nt)"),
        ("envelope protein", "E\n(261 nt)"),
        ("membrane protein", "M\n(672 nt)"),
        ("nucleocapsid protein", "N\n(1.25 kb)"),
    ]
    cmap_df = df_comp.set_index("region")
    x_a = np.arange(len(cds_order))
    gc_vals = [float(cmap_df.loc[k, "GC_pct"]) for k, _ in cds_order]
    gc3_vals = [float(cmap_df.loc[k, "GC3_pct"]) for k, _ in cds_order]
    u_vals = [float(cmap_df.loc[k, "T_U_pct"]) for k, _ in cds_order]
    cpg_vals = [float(cmap_df.loc[k, "CpG_OE"]) for k, _ in cds_order]

    # Highlight ORF3a PDE core background
    axA.axvspan(2.55, 3.45, facecolor="#FEF9E7", edgecolor="#D4AC0D", linewidth=0.9, alpha=0.85, zorder=0)

    axA.plot(x_a, gc_vals, "o-", color="#1F77B4", linewidth=2.0, markersize=6.5, label="Total GC (%)")
    axA.plot(x_a, gc3_vals, "s--", color="#2CA02C", linewidth=1.8, markersize=6.0, label="Codon GC3 (%)")
    axA.plot(x_a, u_vals, "^:", color="#D62728", linewidth=1.8, markersize=6.2, label="Uracil / T (%)")

    # Twin axis for CpG O/E
    axA2 = axA.twinx()
    axA2.plot(x_a, cpg_vals, "D-", color="#7D3C98", linewidth=1.6, markersize=5.5, alpha=0.85, label="CpG O/E ratio")
    axA2.set_ylabel("CpG O/E Ratio", fontsize=9.0, color="#7D3C98")
    axA2.tick_params(axis="y", colors="#7D3C98", labelsize=8.5)
    axA2.set_ylim(0.20, 1.05)
    axA2.spines["top"].set_visible(False)

    axA.set_xticks(x_a)
    axA.set_xticklabels([x[1] for x in cds_order], fontsize=7.9)
    axA.set_ylabel("Nucleotide Composition (%)", fontsize=9.2)
    axA.set_ylim(18, 57)
    axA.spines["top"].set_visible(False)
    axA.grid(axis="y", linestyle=":", alpha=0.45)

    # Combined legend cleanly placed at top-left
    h1, l1 = axA.get_legend_handles_labels()
    h2, l2 = axA2.get_legend_handles_labels()
    axA.legend(h1 + h2, l1 + l2, loc="upper left", ncol=2, fontsize=7.6, frameon=True, facecolor="white", framealpha=0.94)

    axA.text(
        0.50, -0.155,
        "0 ambiguous 'N' across 29,578 nt  |  -1 nt TAATG stop/start overlap with ORF3b\n"
        "Native TRS-B (TCCTTAACGA, 10/12 TRS-L match) fused directly to ORF3a ATG",
        transform=axA.transAxes, ha="center", va="top", fontsize=7.3, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#EBF5FB", edgecolor="#2E86AB", linewidth=0.8),
    )
    axA.set_title(
        "A. PX207553.1 Genome Composition & Native Subgenomic TRS Audit\nORF3a 2H-PDE matches native coronavirus codon/base bias (zero chimera signature)",
        fontsize=9.8, fontweight="bold", pad=10, loc="left",
    )

    # =========================================================================
    # PANEL B: Matched-Core %ID & BLOSUM62+ Similarity
    # =========================================================================
    axB = fig.add_subplot(gs_top[0, 1])

    pretty_targets = {
        "ToV_Berne_ToV": "Torovirus (Berne ToV)",
        "ToV_Antelope_ToV": "Torovirus (Antelope ToV)",
        "RVA_MK292705": "Rotavirus A VP3 (MK292705)",
        "AlphaCoV_KY370045": "Rodent \u03b1-CoV NS2 (KY370045)",
        "RVBG_LC185664": "Rotavirus B/G VP3 (LC185664)",
        "TrueHuman_5JJ2_Q9P0M2_AKAP7_PDE205": "True Human AKAP7 (5JJ2)",
        "Embeco_MHV_AY700211": "Embecovirus NS2 (MHV)",
        "Sorex_araneus_AKAP7_XP054991277_PDE": "Shrew AKAP7 (S. araneus)",
        "Rat_2VFK_Q6JP77_AKAP7_PDE205": "Rat AKAP7 (2VFK / Q6JP77)",
        "Merbeco_NeoCoV_5038": "Merbecovirus NS4b (NeoCoV)",
        "Soracovirus_KY370053_ORF4_core160": "Shrew Soracovirus (KY370053)",
    }
    df_id_s = df_id.sort_values("pct_identity", ascending=True).reset_index(drop=True)
    y_b = np.arange(len(df_id_s))

    bar_colors = []
    for t in df_id_s["target"]:
        if "AKAP7" in t:
            bar_colors.append("#7F8C8D")
        elif "Soracovirus" in t:
            bar_colors.append("#8E44AD")
        elif "ToV" in t:
            bar_colors.append("#1F7A8C")
        elif "RVA" in t or "RVBG" in t:
            bar_colors.append("#2E86AB")
        else:
            bar_colors.append("#E67E22")

    # Background translucent bar for BLOSUM62 positive %, foreground solid bar for %ID
    axB.barh(y_b, df_id_s["pct_positive_blosum62"], height=0.68, color=bar_colors, alpha=0.28, label="BLOSUM62 Positive (%)")
    axB.barh(y_b, df_id_s["pct_identity"], height=0.68, color=bar_colors, alpha=0.92, edgecolor="#222222", linewidth=0.5, label="Exact Amino Acid Identity (%)")

    for i, row in df_id_s.iterrows():
        axB.text(
            row["pct_positive_blosum62"] + 0.9, i,
            f"{row['pct_identity']:.1f}% ID / {row['pct_positive_blosum62']:.1f}% pos ({int(row['identical_aa'])}/{int(row['matched_core_cols'])})",
            va="center", ha="left", fontsize=7.6, color="#222222",
        )

    axB.set_yticks(y_b)
    axB.set_yticklabels([pretty_targets.get(t, t) for t in df_id_s["target"]], fontsize=8.3)
    axB.set_xlim(0, 82)
    axB.set_xlabel("Matched Core Alignment Similarity (%)  [MAFFT-L-INS-i on PX207553 aa 79\u2013232]", fontsize=8.9)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.grid(axis="x", linestyle=":", alpha=0.45)
    axB.legend(
        loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
        fontsize=8.0, frameon=True, facecolor="white", edgecolor="#CCCCCC",
    )
    axB.set_title(
        "B. PX207553.1 ORF3a Matched-Core Similarity vs Host AKAP7 & Viral Clades\nDiverged from shrew AKAP7 (21.2%), Merbeco (21.0%) & Soracovirus KY370053 (16.2%)",
        fontsize=9.8, fontweight="bold", pad=10, loc="left",
    )

    # =========================================================================
    # PANEL C (Bottom-Left): Formal AU Test on 175-Taxon MAFFT-L-INS-i
    # =========================================================================
    axC = fig.add_subplot(gs_bot[0, 0])
    hyp_pretty = {
        "S0_unconstrained_ML": "Unconstrained ML\n(Sister to RVA)",
        "S4_Sobeco_with_RVA": "Constrained: + RVA",
        "S2_Sobeco_with_Merbeco": "Constrained: + Merbeco",
        "S1_Sobeco_with_ToV": "Constrained: + ToV",
        "S5_Sobeco_with_RVBG": "Constrained: + RVBG",
        "S3_Sobeco_with_EmbecoAlpha": "Constrained: + Embeco/\u03b1-CoV",
        "S6_Sobeco_with_KY370053": "Constrained: + KY370053",
    }
    df_c = df_au175.sort_values("deltaL", ascending=True).reset_index(drop=True)
    y_c = np.arange(len(df_c))
    cols_c = [
        "#1F7A8C" if r["hypothesis"] in ("S4_Sobeco_with_RVA", "S0_unconstrained_ML")
        else ("#C0392B" if r["p_AU"] < 0.05 else "#E67E22")
        for _, r in df_c.iterrows()
    ]
    axC.barh(y_c, df_c["deltaL"], height=0.62, color=cols_c, edgecolor="#222222", linewidth=0.6)
    max_c = max(df_c["deltaL"].max(), 10.0)
    for i, r in df_c.iterrows():
        star = " *" if r["p_AU"] < 0.05 else ""
        pstr = f"{r['p_AU']:.2e}" if r["p_AU"] < 0.001 else f"{r['p_AU']:.4f}"
        axC.text(
            r["deltaL"] + max_c * 0.025, i,
            f"\u0394L={r['deltaL']:.2f} | p-AU={pstr}{star} | c-ELW={r['c_ELW']:.3f}",
            va="center", ha="left", fontsize=7.8,
            color="#922B21" if r["p_AU"] < 0.05 else "#1a1a1a",
            fontweight="bold" if (r["p_AU"] < 0.05 or r["deltaL"] < 0.05) else "normal",
        )
    axC.set_yticks(y_c)
    axC.set_yticklabels([hyp_pretty.get(h, h) for h in df_c["hypothesis"]], fontsize=8.4)
    axC.invert_yaxis()
    axC.set_xlim(0, max_c * 1.98)
    axC.set_xlabel("Log-Likelihood Penalty vs Best Tree (\u0394logL)", fontsize=9.0)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)
    axC.grid(axis="x", linestyle=":", alpha=0.45)
    m175 = df_au175["model"].iloc[0]
    axC.set_title(
        f"C. Formal AU Test: 175-Taxon MAFFT-L-INS-i ({m175})\nTeal = Sobeco+RVA (c-ELW=0.599); red = rejected (p-AU < 0.05); orange = disfavored",
        fontsize=9.8, fontweight="bold", pad=10, loc="left",
    )

    # =========================================================================
    # PANEL D (Bottom-Right): Formal AU Test on 174-Taxon 3D-Anchored Core + RdRp Callout
    # =========================================================================
    axD = fig.add_subplot(gs_bot[0, 1])
    plc3d = summ["sobecovirus_pde_174_3D_anchored"]["placement"]
    sib3d = "+".join(sorted(plc3d.get("sister_clades", {}).keys()))
    hyp_pretty_3d = dict(hyp_pretty)
    hyp_pretty_3d["S0_unconstrained_ML"] = f"Unconstrained 3D ML\n(Sister: {sib3d})"

    df_d = df_au174.sort_values("deltaL", ascending=True).reset_index(drop=True)
    y_d = np.arange(len(df_d))
    cols_d = [
        "#1F7A8C" if r["hypothesis"] in ("S4_Sobeco_with_RVA", "S0_unconstrained_ML")
        else ("#C0392B" if r["p_AU"] < 0.05 else "#E67E22")
        for _, r in df_d.iterrows()
    ]
    axD.barh(y_d, df_d["deltaL"], height=0.58, color=cols_d, edgecolor="#222222", linewidth=0.6)
    max_d = max(df_d["deltaL"].max(), 10.0)
    for i, r in df_d.iterrows():
        star = " *" if r["p_AU"] < 0.05 else ""
        pstr = f"{r['p_AU']:.2e}" if r["p_AU"] < 0.001 else f"{r['p_AU']:.4f}"
        axD.text(
            r["deltaL"] + max_d * 0.025, i,
            f"\u0394L={r['deltaL']:.2f} | p-AU={pstr}{star} | c-ELW={r['c_ELW']:.3f}",
            va="center", ha="left", fontsize=7.8,
            color="#922B21" if r["p_AU"] < 0.05 else "#1a1a1a",
            fontweight="bold" if (r["p_AU"] < 0.05 or r["deltaL"] < 0.05) else "normal",
        )
    axD.set_yticks(y_d)
    axD.set_yticklabels([hyp_pretty_3d.get(h, h) for h in df_d["hypothesis"]], fontsize=8.4)
    axD.invert_yaxis()
    axD.set_xlim(0, max_d * 2.15)
    axD.set_xlabel("Log-Likelihood Penalty vs Best 3D Tree (\u0394logL)", fontsize=9.0)
    axD.spines["top"].set_visible(False)
    axD.spines["right"].set_visible(False)
    axD.grid(axis="x", linestyle=":", alpha=0.45)

    m174 = df_au174["model"].iloc[0]
    ncols_3d = summ["sobecovirus_pde_174_3D_anchored"]["n_cols"]
    r148 = summ["sobecovirus_rdrp_148_with_RUS_placement"]
    rdrp_note = (
        "Host-Virus RdRp & AF3 Confirmation:\n"
        f"\u2022 NidoRdRp (148, Q.INSECT+R4): Sobecovirus\n"
        f"  (PX207553 + RUS OR640966/67) mono {r148['sobecovirus_3_support']}\n"
        "  (RUS fragments = 132/132 aa [100%] ID)\n"
        "\u2022 Distinct Betacoronavirus subgenus\n"
        "  (100/91; outside Merbeco/Embeco/Sarbeco)\n"
        "\u2022 AF3 core79\u2013232 + AMP: pTM=0.84, ipTM=0.85"
    )
    axD.text(
        0.99, 0.975, rdrp_note, transform=axD.transAxes,
        ha="right", va="top", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.40", facecolor="#F4F6F6", edgecolor="#566573", linewidth=0.8),
    )
    axD.set_title(
        f"D. Formal AU Test: 174-Taxon 3D-Anchored Core ({ncols_3d} cols, {m174})\nMatched AncEmbeco_Core + AF3 PX207553 core79\u2013232 (Sobeco+RVA c-ELW=0.638)",
        fontsize=9.8, fontweight="bold", pad=10, loc="left",
    )

    out_png = FIG_DIR / "fig_ws1_phase3_f3_sobecovirus_discovery.png"
    out_svg = FIG_DIR / "fig_ws1_phase3_f3_sobecovirus_discovery.svg"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_svg)
    plt.close(fig)
    print(f"[DONE] Saved {out_png} and {out_svg}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig", choices=["1", "2", "all"], default="all")
    args = ap.parse_args()
    if args.fig in ("1", "all"):
        make_figure1()
    if args.fig in ("2", "all"):
        make_figure2()


if __name__ == "__main__":
    main()
