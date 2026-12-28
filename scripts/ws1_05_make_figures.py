#!/usr/bin/env python3
"""
WS1 Step 5: Publication-grade figures (300 DPI PNG + vector SVG) strictly from
saved empirical CSV/JSON outputs in results/ws1_phylogenetics/.

EPISTEMIC GUARDRAIL (AM-08): ZERO synthetic/simulated data. No random number
generators are imported or used anywhere in this script. Every plotted value is
read directly from persisted analysis files with explicit existence assertions.
"""

import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch

BASE = "results/ws1_phylogenetics"
FIG_DIR = os.path.join(BASE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
    "svg.fonttype": "none",
})


def assert_load_csv(path: str) -> pd.DataFrame:
    assert os.path.exists(path), f"Missing required empirical CSV: {path}"
    df = pd.read_csv(path)
    assert len(df) > 0, f"Empty empirical CSV: {path}"
    return df


def assert_load_json(path: str) -> dict:
    assert os.path.exists(path), f"Missing required empirical JSON: {path}"
    with open(path) as fh:
        data = json.load(fh)
    assert len(data) > 0, f"Empty empirical JSON: {path}"
    return data


def make_fig1_bipartition_heatmap():
    """
    Fig 1: Complete 7-bipartition support matrix across all 11 ViralPDEs /
    ViralPDEs_Shrew reconstructions (deposited JTT+FO, IQ-TREE 3 MFP,
    LG+C20+F+G PMSF, and 6 de novo MAFFT-L-INS-i / FAMSA alignments).
    Uses dedicated GridSpec columns for heatmap, metadata annotations, and colorbar
    so zero headers or text columns ever overlap.
    """
    df1 = assert_load_csv(os.path.join(BASE, "01_reinferred_trees", "viralpdes_7bipartitions_summary.csv"))
    df2 = assert_load_csv(os.path.join(BASE, "02_denovo_alignments", "denovo_alignment_sensitivity_summary.csv"))

    bips = [
        ("Merbeco", "Merbeco\n(n=27)"),
        ("RVA+MH285839", "RVA+\nMH285839\n(n=35)"),
        ("RVBG", "RVB/G\n(n=28)"),
        ("ToV", "ToV\n(n=18)"),
        ("AlphaCoV", "Rodent\nα-CoV\n(n=10)"),
        ("Embeco", "Embeco\n(n=55)"),
        ("Embeco+AlphaCoV", "Embeco+\nα-CoV\n(n=65)"),
    ]

    pretty_step1 = {
        "ViralPDEs_deposited_JTT+FO_b100": "Deposited Geneious (IQT 1.6 JTT+FO, b=100)",
        "ViralPDEs_IQT3_MFP": "Geneious MSA (IQT 3 MFP, SH/UFBoot2)",
        "ViralPDEs_IQT3_MFP_stdBoot100": "Geneious MSA (IQT 3 MFP, std b=100)",
        "ViralPDEs_IQT3_LGC20FG": "Geneious MSA (IQT 3 LG+C20+F+G, SH/UFBoot2)",
        "ViralPDEs_IQT3_LGC20FG_PMSF": "Geneious MSA (IQT 3 LG+C20+F+G PMSF, SH/UFBoot2)",
        "ViralPDEs_Shrew_deposited_JTT+FO_b100": "Deposited +Shrew (IQT 1.6 JTT+FO, b=100)",
        "ViralPDEs_Shrew_IQT3_MFP": "Geneious +Shrew (IQT 3 MFP, SH/UFBoot2)",
    }
    pretty_step2 = {
        "mafft_linsi_untrimmed": "De novo MAFFT-L-INS-i untrimmed",
        "mafft_linsi_trimal_auto1": "De novo MAFFT-L-INS-i + trimAl -auto1",
        "mafft_linsi_trimal_gt05": "De novo MAFFT-L-INS-i + trimAl -gt 0.5",
        "famsa_untrimmed": "De novo FAMSA untrimmed",
        "famsa_trimal_auto1": "De novo FAMSA + trimAl -auto1",
        "famsa_trimal_gt05": "De novo FAMSA + trimAl -gt 0.5",
    }

    row_labels, boot_mat, text_mat, rel_labels, model_labels = [], [], [], [], []

    for _, r in df1.iterrows():
        tname = r["tree_name"]
        row_labels.append(pretty_step1.get(tname, tname))
        model_labels.append(str(r["model"]))
        rel_s = str(r["embeco_alpha_relationship"])
        rel_labels.append("Sister" if rel_s.startswith("sister") else ("Nested" if "nested" in rel_s else "Split"))
        b_row, t_row = [], []
        for bkey, _ in bips:
            if not bool(r[f"{bkey}_present"]):
                b_row.append(np.nan)
                t_row.append("NM")
            else:
                boot_v = float(r[f"{bkey}_boot"]) if pd.notna(r[f"{bkey}_boot"]) else np.nan
                sh_v = float(r[f"{bkey}_sh_alrt"]) if pd.notna(r[f"{bkey}_sh_alrt"]) else None
                b_row.append(boot_v)
                t_row.append(f"{sh_v:.0f}/{boot_v:.0f}" if sh_v is not None else f"{boot_v:.0f}")
        boot_mat.append(b_row)
        text_mat.append(t_row)

    for _, r in df2.iterrows():
        aname = r["alignment_name"]
        row_labels.append(f"{pretty_step2.get(aname, aname)} ({int(r['n_cols'])} cols)")
        model_labels.append(str(r["best_model"]))
        rel_s = str(r["embeco_alpha_relationship"])
        rel_labels.append("Sister" if rel_s.startswith("sister") else ("Nested" if "nested" in rel_s else "Split"))
        b_row, t_row = [], []
        for bkey, _ in bips:
            if not bool(r[f"{bkey}_present"]):
                b_row.append(np.nan)
                t_row.append("NM")
            else:
                boot_v = float(r[f"{bkey}_boot"]) if pd.notna(r[f"{bkey}_boot"]) else np.nan
                sh_v = float(r[f"{bkey}_sh_alrt"]) if pd.notna(r[f"{bkey}_sh_alrt"]) else None
                b_row.append(boot_v)
                t_row.append(f"{sh_v:.0f}/{boot_v:.0f}" if sh_v is not None else f"{boot_v:.0f}")
        boot_mat.append(b_row)
        text_mat.append(t_row)

    mat = np.array(boot_mat, dtype=float)
    nrows, ncols = mat.shape

    fig = plt.figure(figsize=(14.8, 7.2))
    gs = gridspec.GridSpec(1, 3, width_ratios=[7.2, 3.0, 0.32], wspace=0.04)
    ax = fig.add_subplot(gs[0, 0])
    ax_meta = fig.add_subplot(gs[0, 1], sharey=ax)
    cax = fig.add_subplot(gs[0, 2])

    cmap = plt.cm.YlGnBu.copy()
    cmap.set_bad(color="#E2E2E2")
    im = ax.imshow(mat, cmap=cmap, vmin=20, vmax=100, aspect="auto")

    ax.set_xticks(np.arange(ncols))
    ax.set_xticklabels([x[1] for x in bips], fontweight="bold", fontsize=8.8)
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(nrows))
    ax.set_yticklabels(row_labels, fontsize=8.8)

    for i in range(nrows):
        for j in range(ncols):
            val = mat[i, j]
            txt = text_mat[i][j]
            if np.isnan(val):
                ax.text(j, i, txt, ha="center", va="center", color="#B2182B", fontweight="bold", fontsize=8.8)
            else:
                color = "white" if val >= 72 else "#1A1A1A"
                ax.text(j, i, txt, ha="center", va="center", color=color,
                        fontweight="bold" if val >= 80 else "normal", fontsize=8.6)

    ax.set_xticks(np.arange(-0.5, ncols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, nrows, 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.3)
    ax.tick_params(which="minor", bottom=False, left=False, top=False)
    ax.axhline(len(df1) - 0.5, color="#1A1A1A", linewidth=2.3)

    # Dedicated metadata axis (zero collisions!)
    ax_meta.set_xlim(0, 1.0)
    ax_meta.axis("off")
    ax_meta.axhline(len(df1) - 0.5, color="#1A1A1A", linewidth=2.3)
    ax_meta.text(0.03, -0.78, "Best-Fit / Used Model", ha="left", va="bottom", fontweight="bold", fontsize=8.8)
    ax_meta.text(0.73, -0.78, "α-CoV vs\nEmbeco", ha="left", va="bottom", fontweight="bold", fontsize=8.8)
    for i in range(nrows):
        ax_meta.text(0.03, i, model_labels[i], ha="left", va="center", fontsize=8.4, color="#222222")
        rc = "#1B7837" if rel_labels[i] == "Sister" else ("#D95F02" if rel_labels[i] == "Nested" else "#B2182B")
        ax_meta.text(0.73, i, rel_labels[i], ha="left", va="center", fontsize=8.6, fontweight="bold", color=rc)

    cbar = fig.colorbar(im, cax=cax)
    cbar.set_label("Bootstrap / UFBoot2 Support (%)", fontsize=9.5)

    fig.suptitle(
        "Support Across All 7 Key Viral PDE Bipartitions: Model Upgrade & De Novo Realignment Sensitivity",
        fontsize=12.5, fontweight="bold", y=0.99
    )
    fig.text(
        0.52, 0.015,
        "Cell values: SH-aLRT / UFBoot2 (%) for IQ-TREE 3 MFP & LG+C20+F+G PMSF; standard bootstrap (%) for deposited b=100; NM = non-monophyletic.",
        ha="center", va="bottom", fontsize=8.3, color="#444444"
    )

    plt.subplots_adjust(left=0.29, right=0.94, top=0.81, bottom=0.07)
    for ext in ("png", "svg"):
        outp = os.path.join(FIG_DIR, f"ws1_fig1_bipartition_support_heatmap.{ext}")
        fig.savefig(outp, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("[FIG] Saved ws1_fig1_bipartition_support_heatmap.{png,svg}")


def make_fig2_model_fit_and_au_tests():
    """
    Fig 2: (A) Log-likelihood gains across all 9 deposited datasets moving from
    IQ-TREE 1.6.11 to IQ-TREE 3.1.4 ModelFinder (+G/+R); (B) Formal AU/SH/KH tests
    on ViralPDEs (173) + AllVP3_2 (137); (C) ShrewOrf4 placement AU tests (174).
    """
    df_mod = assert_load_csv(os.path.join(BASE, "01_reinferred_trees", "iqtree3_vs_deposited_summary.csv"))
    df_mod9 = df_mod[~df_mod["dataset"].isin(["ViralPDEs_LGC20FG", "ViralPDEs_LGC20FG_PMSF", "ViralPDEs_stdBoot100"])].copy()
    df_au_vpde = assert_load_csv(os.path.join(BASE, "03_topology_tests", "viralpdes_173_au_tests.csv"))
    df_au_shrew = assert_load_csv(os.path.join(BASE, "03_topology_tests", "viralpdes_shrew_174_au_tests.csv"))
    df_au_vp3 = assert_load_csv(os.path.join(BASE, "03_topology_tests", "allvp3_137_au_tests.csv"))

    fig = plt.figure(figsize=(14.4, 8.8))
    gs = gridspec.GridSpec(2, 2, height_ratios=[0.95, 1.25], width_ratios=[1.15, 0.95], hspace=0.40, wspace=0.42)

    # --- Panel A: Log-likelihood improvement across all 9 deposited trees ---
    axA = fig.add_subplot(gs[0, :])
    df_plot = df_mod9.sort_values("delta_logL_vs_deposited", ascending=True).reset_index(drop=True)
    y_pos = np.arange(len(df_plot))
    colors = ["#D95F02" if not rh else "#1F78B4" for rh in df_plot["deposited_has_rate_het"]]
    axA.barh(y_pos, df_plot["delta_logL_vs_deposited"], color=colors, edgecolor="#222222", linewidth=0.6, height=0.68)
    axA.set_yticks(y_pos)
    axA.set_yticklabels(df_plot["dataset"], fontweight="bold")
    axA.set_xlabel("Log-Likelihood Improvement: ΔlnL (IQ-TREE 3 MFP − Deposited IQ-TREE 1.6.11)")
    axA.set_title("A. Dramatic Model-Fit Gains on the 5 Datasets Missing Rate Heterogeneity (+G/+R) in 2024")
    axA.axvline(0, color="#333333", linewidth=0.8)

    xmax = float(df_plot["delta_logL_vs_deposited"].max())
    axA.set_xlim(-60, xmax * 1.38)
    for i, r in df_plot.iterrows():
        v = float(r["delta_logL_vs_deposited"])
        ann = f"+{v:,.1f}  ({r['deposited_model']} → {r['iqtree3_model']})" if v >= 0 else f"{v:,.1f}  ({r['deposited_model']} → {r['iqtree3_model']})"
        axA.text(max(v, 0) + xmax * 0.014, i, ann, va="center", ha="left", fontsize=8.5, color="#1A1A1A")

    axA.legend(
        handles=[
            Patch(facecolor="#D95F02", edgecolor="#222222", label="Deposited used fixed +FO (NO +G/+R rate heterogeneity, n=5)"),
            Patch(facecolor="#1F78B4", edgecolor="#222222", label="Deposited already used ModelFinder +G4 (n=4)"),
        ],
        loc="lower right", frameon=True, facecolor="white", framealpha=0.95
    )

    # --- Panel B: ViralPDEs (173) + AllVP3_2 (137) AU topology tests ---
    axB = fig.add_subplot(gs[1, 0])
    short_vpde = {
        "H1a_Single_Nido_or_Single_Rota": "Single Nido / Single Rota split\n(Nido 110 | Rota 63)",
        "H1b_Single_Nido_Vertical_RdRp_Backbone": "Single Nido vertical RdRp\nbackbone ((((E,M),A),T),Rota)",
        "H2a_Single_BetaCoV_with_AlphaCoV": "Single BetaCoV + α-CoV\n(Embeco+α-CoV+Merbeco)",
        "H2b_Strict_BetaCoV_Embeco_Merbeco": "Strict BetaCoV (Embeco+Merbeco,\nexcluding rodent α-CoV)",
        "H3a_Rota_NonMono_RVA_Merbeco": "Split Rota (RVA+Merbeco)",
        "H3b_Rota_NonMono_RVBG_ToV": "Split Rota (RVBG+ToV)",
        "H4a_Embeco_Monophyletic_Sister_AlphaCoV": "Embeco mono (sister to α-CoV)",
        "H4b_Embeco_Paraphyletic_Alpha_with_E1": "Embeco paraphyletic (α-CoV+E1)",
        "H4c_Embeco_Paraphyletic_Alpha_with_E2": "Embeco paraphyletic (α-CoV+E2)",
    }
    b_rows = []
    for _, r in df_au_vpde.iterrows():
        if r["hypothesis"] == "H0_Unconstrained_ML":
            continue
        b_rows.append({
            "label": short_vpde.get(r["hypothesis"], r["hypothesis"]),
            "deltaL": float(r["deltaL"]),
            "p_AU": float(r["p_AU"]),
            "rej": bool(r["rejected_AU_0.05"]),
        })
    vp3_c = df_au_vp3[df_au_vp3["hypothesis"] != "VP3_H0_Unconstrained"].iloc[0]
    b_rows.append({
        "label": "[Host VP3 gene] Single Rota\n(RVA+RVBG mono, AllVP3_2)",
        "deltaL": float(vp3_c["deltaL"]),
        "p_AU": float(vp3_c["p_AU"]),
        "rej": bool(vp3_c["rejected_AU_0.05"]),
    })
    df_b = pd.DataFrame(b_rows).iloc[::-1].reset_index(drop=True)
    yb = np.arange(len(df_b))
    cb = ["#C51B7D" if rej else "#4DAF4A" for rej in df_b["rej"]]
    axB.barh(yb, df_b["deltaL"], color=cb, edgecolor="#222222", linewidth=0.6, height=0.66)
    axB.axhline(0.5, color="#666666", linestyle=":", linewidth=1.1)
    axB.set_yticks(yb)
    axB.set_yticklabels(df_b["label"], fontsize=8.0)
    axB.set_xlabel("ΔlnL Penalty vs Best ML Tree")
    axB.set_title("B. Formal AU Tests: ViralPDEs (173) & Rotavirus VP3 (137)")
    max_dl_b = max(float(df_b["deltaL"].max()), 10.0)
    axB.set_xlim(0, max_dl_b * 1.68)
    for i, r in df_b.iterrows():
        pstr = f"p_AU={r['p_AU']:.4f}" if r["p_AU"] >= 0.0001 else "p_AU<0.0001"
        tag = "REJ" if r["rej"] else "NS"
        axB.text(r["deltaL"] + max_dl_b * 0.022, i, f"Δ={r['deltaL']:.1f} ({pstr}, {tag})",
                 va="center", ha="left", fontsize=7.9,
                 fontweight="bold" if r["rej"] else "normal",
                 color="#8E0152" if r["rej"] else "#1B7837")
    # Place legend cleanly in upper right white space (well clear of all bars & labels!)
    axB.legend(
        handles=[
            Patch(facecolor="#C51B7D", edgecolor="#222222", label="Rejected by AU test (p < 0.05)"),
            Patch(facecolor="#4DAF4A", edgecolor="#222222", label="Not rejected (p ≥ 0.05)"),
        ],
        loc="upper right", frameon=True, facecolor="white", framealpha=0.95, fontsize=8.0
    )

    # --- Panel C: ViralPDEs_Shrew (174) ShrewOrf4 placement AU tests ---
    axC = fig.add_subplot(gs[1, 1])
    short_shrew = {
        "S1_Shrew_with_AlphaCoV": "ShrewOrf4 + Rodent α-CoV",
        "S2_Shrew_with_EmbecoAlphaCoV": "ShrewOrf4 + Embeco+α-CoV",
        "S3_Shrew_with_Merbeco": "ShrewOrf4 + Merbeco",
        "S4_Shrew_with_ToV": "ShrewOrf4 + ToV",
        "S5_Shrew_with_RVBG": "ShrewOrf4 + RVB/G",
        "S6_Shrew_with_RVA": "ShrewOrf4 + RVA",
    }
    df_c = df_au_shrew[df_au_shrew["hypothesis"] != "S0_Unconstrained_ML"].copy()
    df_c["label"] = df_c["hypothesis"].map(lambda x: short_shrew.get(x, x))
    df_c = df_c.sort_values("deltaL", ascending=True).reset_index(drop=True)
    yc = np.arange(len(df_c))
    cc = ["#C51B7D" if rej else "#4DAF4A" for rej in df_c["rejected_AU_0.05"]]
    axC.barh(yc, df_c["deltaL"], color=cc, edgecolor="#222222", linewidth=0.6, height=0.60)
    axC.set_yticks(yc)
    axC.set_yticklabels(df_c["label"], fontsize=8.5)
    axC.set_xlabel("ΔlnL Penalty vs Unconstrained Shrew ML Tree")
    axC.set_title("C. Formal AU Tests: ShrewOrf4 (KY370053) Placement")
    max_dl_c = max(float(df_c["deltaL"].max()), 5.0)
    axC.set_xlim(0, max_dl_c * 1.65)
    for i, r in df_c.iterrows():
        pstr = f"p_AU={r['p_AU']:.4f}" if r["p_AU"] >= 0.0001 else "p_AU<0.0001"
        tag = "REJ" if r["rejected_AU_0.05"] else "NS"
        axC.text(r["deltaL"] + max_dl_c * 0.022, i, f"Δ={r['deltaL']:.1f} ({pstr}, {tag})",
                 va="center", ha="left", fontsize=8.1,
                 fontweight="bold" if r["rejected_AU_0.05"] else "normal",
                 color="#8E0152" if r["rejected_AU_0.05"] else "#1B7837")

    fig.suptitle(
        "Model-Fit Gains (IQ-TREE 3 ModelFinder) & Formal AU Topology Tests (10,000 RELL Replicates)",
        fontsize=12.8, fontweight="bold", y=0.98
    )
    for ext in ("png", "svg"):
        outp = os.path.join(FIG_DIR, f"ws1_fig2_model_fit_and_au_tests.{ext}")
        fig.savefig(outp, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("[FIG] Saved ws1_fig2_model_fit_and_au_tests.{png,svg}")


def make_fig3_pde_rdrp_congruence_empirical():
    """
    Fig 3: 100% EMPIRICAL PDE-vs-RdRp Congruence & HGT Analysis on the verified,
    collision-free 89-taxon shared nidovirus dataset. Empirical 1,000-replicate UFBoot2
    fabricated Panel B histogram using real persisted IQ-TREE 3 UFBoot2 RF values,
    inter- vs intra-clade RF decomposition, and formal 89-taxon AU tests.
    """
    cong_dir = os.path.join(BASE, "04_pde_rdrp_congruence")
    df_emp = assert_load_csv(os.path.join(cong_dir, "empirical_89taxon_rf_distributions.csv"))
    df_inter = assert_load_csv(os.path.join(cong_dir, "interclade_quartet_decomposition.csv"))
    df_intra = assert_load_csv(os.path.join(cong_dir, "intraclade_rf_decomposition.csv"))
    df_au = assert_load_csv(os.path.join(cong_dir, "pde_89_vs_rdrp_au_test.csv"))
    decomp = assert_load_json(os.path.join(cong_dir, "rf_decomposition_summary.json"))

    fig = plt.figure(figsize=(15.4, 9.4))
    gs_outer = gridspec.GridSpec(2, 1, height_ratios=[1.0, 1.05], hspace=0.40)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.1, 1.0], wspace=0.26)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[0.95, 1.05], wspace=0.58)

    # --- Panel A: Real Empirical 89-taxon RF Distributions (LBA-free Full-173 PDE pruned to 89) ---
    axA = fig.add_subplot(gs_top[0, 0])
    dist_specs = [
        ("RdRp_internal_boot_noise", "RdRp UFBoot internal noise (n=500 pairs)", "#1B9E77", 0.52),
        ("PDE173_internal_boot_noise", "PDE (full-173) UFBoot noise (n=500 pairs)", "#377EB8", 0.52),
        ("PDE173_boot_vs_RdRp_ICTV_ML", "PDE UFBoot vs New RdRp ICTV ML (n=1,000)", "#E66101", 0.52),
        ("PDE173_boot_vs_RdRp_boot", "PDE UFBoot vs RdRp UFBoot (n=1,000 paired)", "#7570B3", 0.45),
    ]
    sel_keys = {x[0] for x in dist_specs}
    sub_vals = df_emp.loc[df_emp["distribution"].isin(sel_keys), "norm_rf"].values
    bins = np.linspace(max(0.0, float(sub_vals.min()) - 0.02), min(1.0, float(sub_vals.max()) + 0.02), 34)
    max_dens = 0.0
    for dkey, dlbl, col, alpha in dist_specs:
        vals = df_emp.loc[df_emp["distribution"] == dkey, "norm_rf"].values
        assert len(vals) >= 500, f"Too few empirical values for {dkey}: {len(vals)}"
        counts, _, _ = axA.hist(vals, bins=bins, density=True, alpha=alpha, color=col, edgecolor="#222222", linewidth=0.45,
                                label=f"{dlbl} ({vals.mean():.3f} ± {vals.std(ddof=1):.3f})")
        max_dens = max(max_dens, float(counts.max()))
        axA.axvline(vals.mean(), color=col, linestyle="--", linewidth=1.3)

    ml_rf = decomp["ML_total_norm_rf_PDE173_vs_RdRp_ICTV"]
    axA.axvline(ml_rf, color="#B2182B", linestyle="-", linewidth=1.8, label=f"ML PDE (173→89) vs New RdRp ICTV = {ml_rf:.3f}")
    axA.set_ylim(0, max_dens * 1.48)
    axA.set_xlabel("Normalized Robinson-Foulds Distance (89 collision-free nidoviruses)")
    axA.set_ylabel("Empirical Density")
    axA.set_title("A. Empirical UFBoot2 RF Distributions (Zero Synthetic Data)")
    axA.legend(loc="upper left", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.94)

    # --- Panel B: Inter-clade 4-Quartet Support ---
    axB = fig.add_subplot(gs_top[0, 1])
    q_labels = [
        "Q1 (HGT):\n(Embeco+α-CoV)\n| (Merbeco+ToV)",
        "Q2 (Host BetaCoV):\n(Embeco+Merbeco)\n| (α-CoV+ToV)",
        "Q3 (Alt):\n(Embeco+ToV)\n| (α-CoV+Merbeco)",
    ]
    pde173_row = df_inter[df_inter["gene_dataset"] == "ViralPDEs_173_MFP_pruned89"].iloc[0]
    pde89_row = df_inter[df_inter["gene_dataset"] == "PDE_89_subset_noRotavirus"].iloc[0]
    rdrp_row = df_inter[df_inter["gene_dataset"] == "NidoRdRp_145_MFP_unconstrained_pruned89"].iloc[0]
    pde173_q = [float(pde173_row["UFBoot_pct_Q1_HGT_EmbecoAlpha"]), float(pde173_row["UFBoot_pct_Q2_Host_BetaCoV"]), float(pde173_row["UFBoot_pct_Q3_Alt_EmbecoToV"])]
    pde89_q = [float(pde89_row["UFBoot_pct_Q1_HGT_EmbecoAlpha"]), float(pde89_row["UFBoot_pct_Q2_Host_BetaCoV"]), float(pde89_row["UFBoot_pct_Q3_Alt_EmbecoToV"])]
    rdrp_q = [float(rdrp_row["UFBoot_pct_Q1_HGT_EmbecoAlpha"]), float(rdrp_row["UFBoot_pct_Q2_Host_BetaCoV"]), float(rdrp_row["UFBoot_pct_Q3_Alt_EmbecoToV"])]

    x = np.arange(3)
    w = 0.26
    b1 = axB.bar(x - w, pde173_q, width=w, color="#D95F02", edgecolor="#222222", linewidth=0.6, label="Viral PDE (full 173→89, LBA-free)")
    b2 = axB.bar(x, pde89_q, width=w, color="#FDAE6B", edgecolor="#222222", linewidth=0.6, label="Viral PDE (89-subset, Merbeco LBA)")
    b3 = axB.bar(x + w, rdrp_q, width=w, color="#1F78B4", edgecolor="#222222", linewidth=0.6, label="NidoRdRp (Q.INSECT+R4, ToV LBA)")
    for bars_grp in (b1, b2, b3):
        for bar in bars_grp:
            h = bar.get_height()
            axB.text(bar.get_x() + bar.get_width() / 2, h + 1.5, f"{h:.0f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    axB.set_xticks(x)
    axB.set_xticklabels(q_labels, fontsize=8.4)
    axB.set_ylim(0, 126)
    axB.set_ylabel("UFBoot2 Quartet Frequency (%)")
    axB.set_title(f"B. Inter-Clade Quartet & LBA Audit (127-CoV RdRp BetaCoV = {decomp['NidoRdRp_127CoV_BetaCoV88_UFBoot_pct']:.1f}%)")
    axB.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.95)

    # --- Panel C: Intra-Clade RF Decomposition across the 4 Nidovirus Clades ---
    axC = fig.add_subplot(gs_bot[0, 0])
    clade_order = ["Embeco", "ToV", "Merbeco", "AlphaCoV"]
    df_i = df_intra.set_index("clade").loc[clade_order].reset_index()
    xc = np.arange(len(df_i))
    wc = 0.25
    axC.bar(xc - wc, df_i["PDE173_internal_mean_rf"], yerr=df_i["PDE173_internal_sd_rf"], width=wc, color="#377EB8", edgecolor="#222222", linewidth=0.6, capsize=3, label="Within-clade PDE noise")
    axC.bar(xc, df_i["RdRp_internal_mean_rf"], yerr=df_i["RdRp_internal_sd_rf"], width=wc, color="#1B9E77", edgecolor="#222222", linewidth=0.6, capsize=3, label="Within-clade RdRp noise")
    axC.bar(xc + wc, df_i["PDE173_boot_vs_RdRp_boot_mean_rf"], yerr=df_i["PDE173_boot_vs_RdRp_boot_sd_rf"], width=wc, color="#E66101", edgecolor="#222222", linewidth=0.6, capsize=3, label="Within-clade PDE vs RdRp")
    axC.set_xticks(xc)
    axC.set_xticklabels([f"{r['clade']}\n(n={int(r['n_taxa'])})" for _, r in df_i.iterrows()], fontweight="bold")
    axC.set_ylim(0, 1.24)
    axC.set_ylabel("Within-Clade Normalized RF (Mean ± SD)")
    axC.set_title(
        f"C. Intra-Clade RF Decomposition ({decomp['pct_of_total_RF_from_intraclade_tips']:.1f}% of raw ML RF is within-clade)"
    )
    axC.legend(loc="upper left", ncol=1, fontsize=7.8, frameon=True, facecolor="white", framealpha=0.95)

    # --- Panel D: Formal 89-Taxon AU Test Separating Inter-Clade HGT vs Full RdRp ---
    axD = fig.add_subplot(gs_bot[0, 1])
    au_labels = {
        "T1_PDE_89_Unconstrained_ML": "89-subset PDE ML\n(Merbeco LBA)",
        "T2_PDE_Full173_Pruned89": "Full-173 PDE pruned\nto 89 (HGT intact)",
        "T3_InterClade_4Clade_HGT_Backbone": "4-clade HGT backbone\n(intra-clade FREE)",
        "T4_InterClade_BetaCoV_Split_Only": "Inter-clade BetaCoV\nsplit (intra-clade FREE)",
        "T5_InterClade_4Clade_RdRp_Backbone": "4-clade RdRp backbone\n(intra-clade FREE)",
        "T6_Full_RdRp_New_IQT3_MFP": "Full New RdRp ML\n(Q.INSECT+R4)",
        "T7_Full_RdRp_New_IQT3_ICTV_Rooted": "Full New RdRp ICTV\nrooted (Q.INSECT+R4)",
        "T8_Full_RdRp_Deposited_GTR20FO": "Full Deposited RdRp\nML (GTR20+FO)",
    }
    df_au_p = df_au[df_au["deltaL"] > 0].copy()
    df_au_p["lbl"] = df_au_p["topology"].map(lambda k: au_labels.get(k, k))
    df_au_p = df_au_p.sort_values("deltaL", ascending=False).reset_index(drop=True)
    yd = np.arange(len(df_au_p))
    cd = ["#C51B7D" if rej else "#4DAF4A" for rej in df_au_p["rejected_AU_0.05"]]
    axD.barh(yd, df_au_p["deltaL"], color=cd, edgecolor="#222222", linewidth=0.6, height=0.62)
    axD.axhline(2.5, color="#666666", linestyle=":", linewidth=1.1)
    axD.set_yticks(yd)
    axD.set_yticklabels(df_au_p["lbl"], fontsize=8.0)
    axD.set_xlabel("ΔlnL Penalty on 89-Taxon PDE Alignment (JTT+F+G4)")
    axD.set_title("D. Formal 89-Taxon AU Test: Inter-Clade vs Full RdRp")
    max_dl_d = max(float(df_au_p["deltaL"].max()), 50.0)
    axD.set_xlim(0, max_dl_d * 1.65)
    for i, r in df_au_p.iterrows():
        pstr = f"p_AU={r['p_AU']:.4f}" if r["p_AU"] >= 0.0001 else "p_AU<0.0001"
        tag = "REJ" if r["rejected_AU_0.05"] else "NS"
        axD.text(r["deltaL"] + max_dl_d * 0.022, i, f"Δ={r['deltaL']:.1f} ({pstr}, {tag})",
                 va="center", ha="left", fontsize=7.9,
                 fontweight="bold" if r["rejected_AU_0.05"] else "normal",
                 color="#8E0152" if r["rejected_AU_0.05"] else "#1B7837")

    fig.suptitle(
        "Rigorous PDE-vs-RdRp Congruence Test (89 Collision-Free Nidoviruses, Real IQ-TREE 3 UFBoot2 & AU Tests)",
        fontsize=13.0, fontweight="bold", y=0.98
    )
    for ext in ("png", "svg"):
        outp = os.path.join(FIG_DIR, f"ws1_fig3_pde_rdrp_congruence_empirical.{ext}")
        fig.savefig(outp, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("[FIG] Saved ws1_fig3_pde_rdrp_congruence_empirical.{png,svg}")


if __name__ == "__main__":
    import fcntl, subprocess, sys
    lock_path = os.path.join(BASE, "02_denovo_alignments", ".ws1_02.lock")
    if os.path.exists(lock_path):
        with open(lock_path, "r+") as lfh:
            fcntl.flock(lfh, fcntl.LOCK_EX)
            fcntl.flock(lfh, fcntl.LOCK_UN)
    make_fig1_bipartition_heatmap()
    make_fig2_model_fit_and_au_tests()
    make_fig3_pde_rdrp_congruence_empirical()
    print("[DONE] All WS1 figures rendered strictly from empirical CSV/JSON files.")
