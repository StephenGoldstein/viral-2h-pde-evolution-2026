#!/usr/bin/env python3
"""
Workstream 3c (AlphaFold 3 Validation) - Step 4:
Generate publication-grade PNG (300 dpi) and SVG figures strictly from saved
empirical CSVs in results/ws3c_af3_validation/.
ZERO simulated or stochastic data (asserts non-empty inputs; zero random imports/calls).
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = REPO_ROOT / "results" / "ws3c_af3_validation"
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.titlesize": 10.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.3,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",
})


def load_csv(name: str) -> pd.DataFrame:
    p = OUT_DIR / name
    assert p.exists(), f"Missing {p}"
    df = pd.read_csv(p)
    assert len(df) > 0, f"Empty {p}"
    return df


PHASE_COLOR = {
    "Baseline_Active": "#009E73",
    "Ancestral_Intact": "#0072B2",
    "Ancestral_ViralOnly": "#56B4E9",
    "Waterbird_HMT": "#009999",
    "SteppingStone_HMT": "#4DAF4A",
    "Phase1_HMS": "#E69F00",
    "Phase2_HMS_6hits": "#D95F02",
    "Phase3a_HMR": "#CC3311",
    "Phase3b4_HMN": "#A50F15",
    "Rescue_mut1": "#984EA3",
    "Rescue_mut2": "#756BB1",
    "Rescue_mut3": "#6A51A3",
    "Rescue_mut4": "#1B9E77",
}

G1_SHORT = {
    "RVBactive_GU391303_apo": "RVBact (apo)",
    "RVBactive_GU391303_AMP": "RVBact (+AMP)",
    "AncRVBG_N1_AMP": "AncRVBG (N1)",
    "AncRVBG_viralOnly_AMP": "AncRVBG (vOnly)",
    "AncRVG_N2_AMP": "AncRVG (N2)",
    "RVG_Duck_MT894415_AMP": "Duck (HMT)",
    "RVG_Gull_PP239051_AMP": "Gull 2025 (HMT)",
    "RVG_Avocet_MH453852_AMP": "Ph1 Avocet (HMS)",
    "AncRVG_Phase2_N5_HMRHMN_AMP": "Ph2 AncN5 (HMS)",
    "RVG_Pigeon_KC876012_AMP": "Ph3a Pigeon (HMR)",
    "RVGinactive_NC021589_apo": "RVGinact (apo)",
    "RVGinactive_NC021589_AMP": "RVGinact (+AMP)",
    "RVGinact_mut1_N90T_AMP": "mut1: N90T",
    "RVGinact_mut2_N90T_K98P_AMP": "mut2: +K98P",
    "RVGinact_mut3_N90T_LoopDDGDIP_AMP": "mut3: +Loop",
    "RVGinact_mut4_N90T_Loop_Clamps_AMP": "mut4: +Loop+Clamps",
}


def make_figure1():
    g1_all = load_csv("group1_rvbg_all_models.csv")
    g1_ens = load_csv("group1_rvbg_ensemble_summary.csv")
    h2h = load_csv("af3_vs_af2_head_to_head.csv")

    fig, axes = plt.subplots(2, 2, figsize=(17.2, 12.0))
    fig.subplots_adjust(left=0.075, right=0.975, top=0.918, bottom=0.115, hspace=0.46, wspace=0.26)
    fig.suptitle(
        "AlphaFold 3 Five-Model Co-Folding Validation: RVB/RVG 4-Phase Catalytic Collapse & 4-Step Rescue Ladder",
        fontsize=12.6, fontweight="bold", y=0.972,
    )

    # ------------------------------------------------------------------
    # Panel A: Direct In-Complex pos90 -> AMP O_P Distance (14 Holo Jobs, All 5 Models)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    holo_ens = g1_ens[g1_ens["has_amp"]].reset_index(drop=True)
    x = np.arange(len(holo_ens))
    ax.axhspan(1.8, 3.2, color="#E8F5E9", alpha=0.80, zorder=0, label="Direct catalytic H-bond window (≤ 3.2 Å)")
    ax.axhline(3.2, color="#2E7D32", linestyle="--", linewidth=0.95, zorder=1)

    for i, row in holo_ens.iterrows():
        jn = row["job_name"]
        col = PHASE_COLOR[row["phase"]]
        sub = g1_all[g1_all["job_name"] == jn].sort_values("model_idx")
        vals = sub["pos90_polar_to_AMP_OP_A"].values
        # Deterministic micro-offset for 5 diffusion models (zero random jitter!)
        offsets = np.linspace(-0.18, 0.18, len(vals))
        ax.bar(i, row["mean_pos90_polar_to_AMP_OP_A"], width=0.62, color=col, alpha=0.35, edgecolor=col, linewidth=0.9, zorder=2)
        ax.errorbar(i, row["mean_pos90_polar_to_AMP_OP_A"], yerr=row["sd_pos90_polar_to_AMP_OP_A"],
                    fmt="none", ecolor="#222222", elinewidth=1.0, capsize=2.8, zorder=4)
        ax.scatter(i + offsets, vals, s=26, color=col, edgecolors="black", linewidths=0.5, zorder=5)
        ax.scatter([i + offsets[0]], [vals[0]], s=46, marker="D", color=col, edgecolors="black", linewidths=0.8, zorder=6)

    ax.axvline(5.5, color="#888888", linestyle=":", linewidth=1.0)
    ax.axvline(9.5, color="#888888", linestyle="--", linewidth=1.1)
    ax.text(2.5, 9.62, "Intact HMT\n(active & wild-bird)", ha="center", va="top", fontsize=7.8, fontweight="bold", color="#1B5E20")
    ax.text(7.5, 9.62, "4-Phase Collapse\n(breaks at Ph1 Avocet!)", ha="center", va="top", fontsize=7.8, fontweight="bold", color="#A50F15")
    ax.text(11.5, 9.62, "Rescue Ladder\n(mut1 fails 5/5!)", ha="center", va="top", fontsize=7.8, fontweight="bold", color="#4A148C")

    ax.annotate(
        "Ogden et al. N90T:\n4.56 ± 0.28 Å\n(fails 5/5 models)",
        xy=(10, 4.82), xytext=(9.75, 6.95),
        fontsize=7.6, fontweight="bold", color="#5B1975",
        bbox=dict(boxstyle="round,pad=0.25", fc="#F5EEF8", ec="#756BB1", lw=0.85),
        arrowprops=dict(arrowstyle="->", color="#756BB1", lw=1.15),
    )
    ax.annotate(
        "mut4 m2/m4:\n2.26–2.38 Å!",
        xy=(13, 2.32), xytext=(11.20, 1.40),
        fontsize=7.6, fontweight="bold", color="#0B6E4F",
        bbox=dict(boxstyle="round,pad=0.22", fc="#E8F8F5", ec="#1B9E77", lw=0.85),
        arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=1.15),
    )

    ax.set_xticks(x)
    ax.set_xticklabels([G1_SHORT[n] for n in holo_ens["job_name"]], rotation=36, ha="right", fontsize=7.7)
    ax.set_ylabel("In-complex Pos 90 polar atom → AMP O_P (Å)")
    ax.set_ylim(1.0, 9.85)
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.87), frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)
    ax.set_title("A. Direct Catalytic Pos 90 → Co-Folded 5'-AMP O_P (5 Models; ◆ = model_0)")

    # ------------------------------------------------------------------
    # Panel B: Superposition-Free Intrinsic Catalytic Pincer (T18.OG1 - pos90) Across All 16 Jobs
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    x16 = np.arange(len(g1_ens))
    ax.axhline(5.145, color="#8C564B", linestyle=":", linewidth=1.0, label="4RPT RVA closed (5.15 Å)")
    ax.axhline(6.675, color="#CC79A7", linestyle="--", linewidth=1.0, label="2VFK Rat AKAP7+AMP (6.68 Å)")
    ax.axhline(7.352, color="#BCBD22", linestyle="-.", linewidth=1.0, label="5AF2 RVA open apo (7.35 Å)")

    for i, row in g1_ens.iterrows():
        jn = row["job_name"]
        col = PHASE_COLOR[row["phase"]]
        sub = g1_all[g1_all["job_name"] == jn].sort_values("model_idx")
        vals = sub["intrinsic_T18OG1_pos90polar_A"].values
        offsets = np.linspace(-0.18, 0.18, len(vals))
        ax.bar(i, row["mean_intrinsic_T18OG1_pos90polar_A"], width=0.62, color=col, alpha=0.35, edgecolor=col, linewidth=0.9, zorder=2)
        ax.errorbar(i, row["mean_intrinsic_T18OG1_pos90polar_A"], yerr=row["sd_intrinsic_T18OG1_pos90polar_A"],
                    fmt="none", ecolor="#222222", elinewidth=1.0, capsize=2.6, zorder=4)
        ax.scatter(i + offsets, vals, s=24, color=col, edgecolors="black", linewidths=0.5, zorder=5)
        ax.scatter([i + offsets[0]], [vals[0]], s=42, marker="D", color=col, edgecolors="black", linewidths=0.8, zorder=6)

    ax.axvline(11.5, color="#888888", linestyle="--", linewidth=1.1)
    ax.annotate(
        "mut4 (+Loop+Clamps)\nsnaps pincer SHUT!\n8.48 → 4.99 Å (5/5)",
        xy=(15, 5.15), xytext=(11.8, 3.25),
        fontsize=7.8, fontweight="bold", color="#0B6E4F",
        bbox=dict(boxstyle="round,pad=0.28", fc="#E8F8F5", ec="#1B9E77", lw=0.95),
        arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=1.35, connectionstyle="arc3,rad=0.18"),
    )
    ax.annotate(
        "RVGinact apo m0–m2:\ntrans N90 (−177.8°)\n9.8–10.0 Å!",
        xy=(10, 9.95), xytext=(4.8, 11.15),
        fontsize=7.6, fontweight="bold", color="#A50F15",
        bbox=dict(boxstyle="round,pad=0.24", fc="#FFF3F0", ec="#A50F15", lw=0.85),
        arrowprops=dict(arrowstyle="->", color="#A50F15", lw=1.15),
    )

    ax.set_xticks(x16)
    ax.set_xticklabels([G1_SHORT[n] for n in g1_ens["job_name"]], rotation=38, ha="right", fontsize=7.5)
    ax.set_ylabel("Intrinsic T18.OG1 – Pos 90 polar atom (Å)")
    ax.set_ylim(2.7, 13.0)
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.93, fontsize=7.4)
    ax.set_title("B. Frame-Independent Catalytic Hydroxyl Pincer Across Apo, Holo & Rescue")

    # ------------------------------------------------------------------
    # Panel C: AMP Interface Confidence (ipTM) vs Local 15-Atom AMP P Displacement
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    for i, row in holo_ens.iterrows():
        jn = row["job_name"]
        col = PHASE_COLOR[row["phase"]]
        ax.errorbar(
            row["mean_AF3_AMP_P_disp_2VFK_loc15_A"], row["mean_iptm"],
            xerr=row["sd_AF3_AMP_P_disp_2VFK_loc15_A"], yerr=row["sd_iptm"],
            fmt="o", markersize=8.5, color=col, markeredgecolor="black", markeredgewidth=0.75,
            ecolor=col, elinewidth=1.0, capsize=2.5, zorder=4,
        )

    # Spread all labels cleanly into the open right-hand column (x = 3.75..7.55, clear of AncRVBG_viralOnly error bar at x=3.55!)
    p_labels = {
        "RVG_Pigeon_KC876012_AMP": (3.75, 0.903, "left", "Ph3a Pigeon HMR (0.63 Å, ipTM 0.87)"),
        "RVG_Avocet_MH453852_AMP": (3.75, 0.884, "left", "Ph1 Avocet HMS (0.96 Å, ipTM 0.85)"),
        "AncRVBG_N1_AMP": (3.75, 0.865, "left", "AncRVBG N1 (0.55 Å, ipTM 0.85)"),
        "AncRVG_Phase2_N5_HMRHMN_AMP": (3.75, 0.846, "left", "Ph2 AncN5 HMS (0.47 Å, ipTM 0.85)"),
        "RVGinact_mut2_N90T_K98P_AMP": (3.75, 0.827, "left", "mut2 N90T+K98P (0.63 Å, ipTM 0.85)"),
        "RVGinact_mut1_N90T_AMP": (3.75, 0.808, "left", "mut1 N90T (0.84 Å, ipTM 0.83)"),
        "RVG_Duck_MT894415_AMP": (3.75, 0.789, "left", "Duck HMT (1.54 Å, ipTM 0.83)"),
        "RVGinactive_NC021589_AMP": (3.75, 0.770, "left", "RVGinactive HMN (0.91 Å, ipTM 0.82)"),
        "AncRVG_N2_AMP": (3.75, 0.751, "left", "AncRVG N2 (0.55 Å, ipTM 0.80)"),
        "RVG_Gull_PP239051_AMP": (3.75, 0.732, "left", "Gull 2025 HMT (1.81 Å, ipTM 0.74)"),
        "RVBactive_GU391303_AMP": (3.75, 0.713, "left", "RVBactive HMT (1.58 Å, ipTM 0.74)"),
        "RVGinact_mut4_N90T_Loop_Clamps_AMP": (3.75, 0.648, "left", "mut4 (m2/m4: 0.81–0.96 Å;\nm0/1/3 H88 flip → mean 3.75 Å)"),
    }
    holo_idx = holo_ens.set_index("job_name")
    for jn, (tx, ty, ha, txt) in p_labels.items():
        r = holo_idx.loc[jn]
        ax.annotate(
            txt, xy=(r["mean_AF3_AMP_P_disp_2VFK_loc15_A"], r["mean_iptm"]),
            xytext=(tx, ty), ha=ha, va="center", fontsize=7.1, zorder=7,
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.94),
            fontweight="bold" if jn in ("RVGinact_mut1_N90T_AMP", "RVGinact_mut4_N90T_Loop_Clamps_AMP", "RVBactive_GU391303_AMP") else "normal",
            arrowprops=dict(arrowstyle="-", color="#888888", lw=0.60, zorder=3),
        )

    ax.axvspan(0.0, 2.0, color="#E8F5E9", alpha=0.55, zorder=0, label="Exact 2VFK phosphate pocket (≤ 2.0 Å)")
    ax.set_xlim(0.0, 7.65)
    ax.set_ylim(0.62, 0.925)
    ax.set_xlabel("AF3 5'-AMP Phosphorus displacement vs. 2VFK AMP (Å, local 15-atom frame)")
    ax.set_ylabel("AF3 protein–AMP interface ipTM (5-model mean ± SD)")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)
    ax.set_title("C. AMP Still Enters Pocket in RVGinact/mut1 — Failure Is Motif #2 Geometry")

    # ------------------------------------------------------------------
    # Panel D: Direct AF3 vs AF2 v2.1.2 Head-to-Head Verification
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    h2h_order = [
        "RVBactive_GU391303_apo",
        "RVBactive_GU391303_AMP",
        "AncRVBG_N1_AMP",
        "AncRVG_N2_AMP",
        "RVGinactive_NC021589_apo",
        "RVGinactive_NC021589_AMP",
    ]
    hs = h2h.groupby("job_name").agg(
        core_m=("core100_CA_RMSD_AF3_vs_AF2_A", "mean"),
        core_sd=("core100_CA_RMSD_AF3_vs_AF2_A", "std"),
        loop_m=("loop93_98_CA_RMSD_AF3_vs_AF2_A", "mean"),
        loop_sd=("loop93_98_CA_RMSD_AF3_vs_AF2_A", "std"),
        c94_m=("col94_CA_diff_AF3_vs_AF2_A", "mean"),
        c94_sd=("col94_CA_diff_AF3_vs_AF2_A", "std"),
    ).loc[h2h_order]

    xh = np.arange(len(h2h_order))
    wh = 0.25
    b1 = ax.bar(xh - wh, hs["core_m"], yerr=hs["core_sd"], width=wh, color="#4C78A8", edgecolor="black", linewidth=0.6, capsize=2.5, label="Core-100 Cα RMSD (AF3 vs AF2)")
    b2 = ax.bar(xh, hs["loop_m"], yerr=hs["loop_sd"], width=wh, color="#E45756", edgecolor="black", linewidth=0.6, capsize=2.5, label="Loop 93–98 Cα RMSD (AF3 vs AF2)")
    b3 = ax.bar(xh + wh, hs["c94_m"], yerr=hs["c94_sd"], width=wh, color="#F58518", edgecolor="black", linewidth=0.6, capsize=2.5, label="Col 94 Cα diff (AF3 vs AF2)")

    for bars, sds in ((b1, hs["core_sd"].values), (b2, hs["loop_sd"].values), (b3, hs["c94_sd"].values)):
        for bar, sd in zip(bars, sds):
            hv = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2.0, hv + (sd if np.isfinite(sd) else 0.0) + 0.05, f"{hv:.2f}", ha="center", va="bottom", fontsize=7.0)

    ax.annotate(
        "RVGinact apo AF3 vs AF2:\nLoop 93–98 RMSD = 0.52 Å!\nN90 χ1 = −177.8° vs −178.0°",
        xy=(4.0, 0.88), xytext=(3.18, 2.38),
        fontsize=7.8, fontweight="bold", color="#9E1F1F",
        bbox=dict(boxstyle="round,pad=0.28", fc="#FFF3F0", ec="#D55E00", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.25),
    )

    ax.set_xticks(xh)
    ax.set_xticklabels([G1_SHORT[n] for n in h2h_order], rotation=22, ha="right", fontsize=8.0)
    ax.set_ylabel("AF3 vs. AF2 v2.1.2 Cα distance (Å, 5-model mean ± SD)")
    ax.set_ylim(0, 3.05)
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.5)
    ax.set_title("D. AF3 vs. AF2 v2.1.2 Head-to-Head: Loop Remodeling & Apo N90 Flip Replicate")

    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"fig1_af3_rvbg_cascade_and_rescue.{ext}", dpi=300)
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'fig1_af3_rvbg_cascade_and_rescue.{png,svg}'}")


def make_figure2():
    ens = load_csv("af3_ensemble_summary.csv")
    g234_amp = load_csv("groups234_amp_docking_all_models.csv")
    g234_bench = load_csv("groups234_structural_benchmarks.csv")
    pairs = load_csv("groups234_pairwise_cross_checks.csv")

    fig, axes = plt.subplots(2, 2, figsize=(17.2, 12.2))
    fig.subplots_adjust(left=0.145, right=0.975, top=0.918, bottom=0.075, hspace=0.42, wspace=0.33)
    fig.suptitle(
        "AlphaFold 3 Complete 24-Job (+1 Replicate) Validation: Merbeco Core Solved, Zero-AKAP7 Tautology Broken & ShrewOrf4 Collapse",
        fontsize=12.2, fontweight="bold", y=0.972,
    )

    # ------------------------------------------------------------------
    # Panel A: Complete 25-Folder Confidence Landscape (pTM, ipTM, Protein pLDDT/100, AMP pLDDT/100)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    y = np.arange(len(ens))
    ax.errorbar(ens["mean_ptm"], y - 0.16, xerr=ens["sd_ptm"], fmt="o", markersize=4.8, color="#3B7EA1", label="pTM (5-model mean ± SD)", capsize=1.8, lw=0.9)
    holo_mask = ens["has_amp"].values
    ax.errorbar(ens.loc[holo_mask, "mean_iptm"], y[holo_mask] + 0.16, xerr=ens.loc[holo_mask, "sd_iptm"],
                fmt="s", markersize=4.8, color="#D55E00", label="ipTM protein–AMP (mean ± SD)", capsize=1.8, lw=0.9)
    ax.scatter(ens["mean_prot_ca_plddt_mean"] / 100.0, y, marker="^", s=26, color="#009E73", alpha=0.85, label="Protein Cα pLDDT / 100")
    ax.scatter(ens.loc[holo_mask, "mean_amp_plddt_mean"] / 100.0, y[holo_mask], marker="D", s=24, color="#CC79A7", alpha=0.85, label="AMP ligand pLDDT / 100")

    # Group separators
    for sep in (14.5, 18.5, 21.5):
        ax.axhline(sep, color="#AAAAAA", linestyle="--", linewidth=0.8)
    ax.axhspan(21.6, 22.4, color="#FDECEA", alpha=0.85, zorder=0)

    short_all = {
        "RVBactive_GU391303_apo": "G1: RVBactive (apo)",
        "RVBactive_GU391303_AMP": "G1: RVBactive (+AMP)",
        "AncRVBG_N1_AMP": "G1: AncRVBG (N1)",
        "AncRVG_N2_AMP": "G1: AncRVG (N2)",
        "RVG_Duck_MT894415_AMP": "G1: Duck MT894415",
        "RVG_Gull_PP239051_AMP": "G1: Gull PP239051",
        "RVG_Avocet_MH453852_AMP": "G1: Avocet MH453852",
        "AncRVG_Phase2_N5_HMRHMN_AMP": "G1: Phase2 AncN5",
        "RVG_Pigeon_KC876012_AMP": "G1: Pigeon KC876012",
        "RVGinactive_NC021589_apo": "G1: RVGinactive (apo)",
        "RVGinactive_NC021589_AMP": "G1: RVGinactive (+AMP)",
        "RVGinact_mut1_N90T_AMP": "G1: mut1 N90T",
        "RVGinact_mut2_N90T_K98P_AMP": "G1: mut2 +K98P",
        "RVGinact_mut3_N90T_LoopDDGDIP_AMP": "G1: mut3 +Loop",
        "RVGinact_mut4_N90T_Loop_Clamps_AMP": "G1: mut4 +Loop+Clamps",
        "AncMerbeco_Core_AMP": "G2: AncMerbeco Core*",
        "AncMerbeco_FL_AMP": "G2: AncMerbeco FL",
        "AncHKU25_FL_AMP": "G2: AncHKU25 FL",
        "AncHKU4_Core_AMP": "G2: AncHKU4 Core",
        "AncEmbeco_viralOnly_AMP": "G3: AncEmbeco vOnly",
        "AncMerbeco_viralOnly_AMP": "G3: AncMerbeco vOnly",
        "AncRVBG_viralOnly_AMP": "G3: AncRVBG vOnly",
        "ShrewOrf4_KY370053_AMP": "G4: ShrewOrf4 (degr.)",
        "AncAlphaCoV_Core_AMP": "G4: Rodent AlphaCoV",
        "AncAlphaCoV_Core_AMP_rep2": "G4: Rodent α-CoV (rep2)",
    }
    ax.set_yticks(y)
    ax.set_yticklabels([short_all[n] for n in ens["job_name"]], fontsize=7.1)
    ax.invert_yaxis()
    ax.set_xlim(0.12, 1.03)
    ax.set_xlabel("AF3 Score / Normalized pLDDT (0–1 scale)")
    ax.grid(axis="x", linestyle=":", alpha=0.45)
    ax.legend(loc="center left", bbox_to_anchor=(0.015, 0.52), frameon=True, facecolor="white", framealpha=0.94, fontsize=7.1)
    ax.text(0.37, 22.0, "← ShrewOrf4: 0% res ≥70 pLDDT\n    (unfolded; AMP 18.5 Å off-target)",
            ha="left", va="center", fontsize=7.1, fontweight="bold", color="#A50F15")
    ax.set_title("A. All 24 Unique Jobs (+1 Seed Replicate): Confidence Landscape")

    # ------------------------------------------------------------------
    # Panel B: Group 2 — Closing the 2024 Merbecovirus Gap & Fig 6E Check
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    g2_jobs = ["AncMerbeco_Core_AMP", "AncMerbeco_FL_AMP", "AncHKU25_FL_AMP", "AncHKU4_Core_AMP"]
    g2_lbls = ["AncMerbeco\nCore (201 aa)\n[SOLVED!]", "AncMerbeco\nFL (246 aa)", "AncHKU25\nFL (251 aa)", "AncHKU4\nCore (200 aa)"]
    b_5j = g234_bench[(g234_bench["job_name"].isin(g2_jobs)) & (g234_bench["target"] == "5JJ2_TrueHuman_AKAP7")]
    g2_full = b_5j[b_5j["regime"] == "full"].groupby("job_name").agg(tm_m=("TM_norm_query", "mean"), tm_sd=("TM_norm_query", "std"), r_m=("RMSD", "mean")).loc[g2_jobs]
    g2_p70 = b_5j[b_5j["regime"] == "plddt70"].groupby("job_name").agg(tm_m=("TM_norm_query", "mean"), tm_sd=("TM_norm_query", "std"), r_m=("RMSD", "mean")).loc[g2_jobs]
    g2_tmt = b_5j[b_5j["regime"] == "plddt70"].groupby("job_name").agg(tm_m=("TM_norm_target", "mean"), tm_sd=("TM_norm_target", "std")).loc[g2_jobs]

    xg2 = np.arange(len(g2_jobs))
    w2 = 0.25
    bars1 = ax.bar(xg2 - w2, g2_full["tm_m"], yerr=g2_full["tm_sd"], width=w2, color="#9EB9F3", edgecolor="black", lw=0.6, capsize=2.5, label="Full-len TM_norm_query vs 5JJ2")
    bars2 = ax.bar(xg2, g2_p70["tm_m"], yerr=g2_p70["tm_sd"], width=w2, color="#0072B2", edgecolor="black", lw=0.6, capsize=2.5, label="pLDDT≥70 TM_norm_query vs 5JJ2")
    bars3 = ax.bar(xg2 + w2, g2_tmt["tm_m"], yerr=g2_tmt["tm_sd"], width=w2, color="#E69F00", edgecolor="black", lw=0.6, capsize=2.5, label="pLDDT≥70 TM_norm_target (5JJ2)")

    for bars, sds in ((bars1, g2_full["tm_sd"].values), (bars2, g2_p70["tm_sd"].values), (bars3, g2_tmt["tm_sd"].values)):
        for bar, sd in zip(bars, sds):
            hv = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2.0, hv + (sd if np.isfinite(sd) else 0.0) + 0.014, f"{hv:.2f}", ha="center", va="bottom", fontsize=7.1)

    # Annotate exact Fig 6E intra-clade pairwise RMSD from pairs CSV
    p_idx = pairs.set_index(["query", "target"])
    r_m_h4 = p_idx.loc[("AF3_AncMerbeco_Core_m0_p70", "AF3_AncHKU4_Core_m0_p70"), "RMSD"]
    r_m_25 = p_idx.loc[("AF3_AncMerbeco_FL_m0_p70", "AF3_AncHKU25_FL_m0_p70"), "RMSD"]
    r_core_fl = p_idx.loc[("AF3_AncMerbeco_Core_m0", "AF3_AncMerbeco_FL_m0_p70"), "RMSD"]
    ax.text(
        0.50, 0.96,
        f"Fig. 6E AF3 Core Cross-Checks (pLDDT≥70):\n"
        f"• AncMerbeco_Core vs FL: RMSD = {r_core_fl:.2f} Å (TM 0.994)\n"
        f"• AncMerbeco_Core vs HKU4_Core: RMSD = {r_m_h4:.2f} Å (TM 0.911)\n"
        f"• AncMerbeco_FL vs HKU25_FL: RMSD = {r_m_25:.2f} Å (TM 0.921)",
        transform=ax.transAxes, ha="center", va="top", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.30", fc="#F0F6FC", ec="#0072B2", lw=0.85),
    )

    ax.set_xticks(xg2)
    ax.set_xticklabels(g2_lbls, fontsize=8.0)
    ax.set_ylim(0, 1.15)
    ax.set_ylabel("US-align TM-score vs. True Human AKAP7 (5JJ2)")
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.3)
    ax.set_title("B. Group 2: AncMerbeco_Core Solved & Fig. 6E Core Check")

    # ------------------------------------------------------------------
    # Panel C: Group 3 — Breaking ASR Structural Tautology (Outgroup-Free Viral-Only Ancestors)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    g3_jobs = ["AncEmbeco_viralOnly_AMP", "AncMerbeco_viralOnly_AMP", "AncRVBG_viralOnly_AMP"]
    g3_lbls = ["AncEmbeco\nviralOnly (264 aa)\n[ZERO AKAP7]", "AncMerbeco\nviralOnly (249 aa)\n[ZERO AKAP7]", "AncRVBG\nviralOnly (115 aa)\n[ZERO AKAP7]"]
    g3_amp_s = g234_amp[g234_amp["job_name"].isin(g3_jobs)].groupby("job_name").agg(
        iptm_m=("iptm", "mean"), iptm_sd=("iptm", "std"),
        ampP_m=("AMP_P_disp_2VFK_p70_A", "mean"), ampR_m=("AMP_sym_RMSD_2VFK_p70_A", "mean"),
    ).loc[g3_jobs]
    # TM vs outgroup-rooted counterparts from pairs CSV
    tm_rooted = [
        float(p_idx.loc[("AF3_AncEmbeco_viralOnly_m0_p70", "AF2_AncEmbeco_Core"), "TM_norm_target"]),
        float(p_idx.loc[("AF3_AncMerbeco_viralOnly_m0_p70", "AF3_AncMerbeco_Core_m0"), "TM_norm_query"]),
        float(p_idx.loc[("AF3_AncRVBG_viralOnly_m0", "AF3_AncRVBG_N1_AMP_m0"), "TM_norm_query"]),
    ]
    rmsd_rooted = [
        float(p_idx.loc[("AF3_AncEmbeco_viralOnly_m0_p70", "AF2_AncEmbeco_Core"), "RMSD"]),
        float(p_idx.loc[("AF3_AncMerbeco_viralOnly_m0_p70", "AF3_AncMerbeco_Core_m0"), "RMSD"]),
        float(p_idx.loc[("AF3_AncRVBG_viralOnly_m0", "AF3_AncRVBG_N1_AMP_m0"), "RMSD"]),
    ]
    # TM vs True Human 5JJ2 (best of query/target on pLDDT>=70 — report exact TM_max_5JJ2)
    b3_5j = g234_bench[(g234_bench["job_name"].isin(g3_jobs)) & (g234_bench["target"] == "5JJ2_TrueHuman_AKAP7") & (g234_bench["regime"] == "plddt70")]
    tm_5jj2 = [
        float(b3_5j[b3_5j["job_name"] == "AncEmbeco_viralOnly_AMP"]["TM_norm_target"].mean()),
        float(b3_5j[b3_5j["job_name"] == "AncMerbeco_viralOnly_AMP"]["TM_norm_query"].mean()),
        float(b3_5j[b3_5j["job_name"] == "AncRVBG_viralOnly_AMP"]["TM_norm_query"].mean()),
    ]

    xg3 = np.arange(3)
    w3 = 0.25
    c1 = ax.bar(xg3 - w3, tm_rooted, width=w3, color="#009E73", edgecolor="black", lw=0.6, label="TM vs. outgroup-rooted counterpart")
    c2 = ax.bar(xg3, tm_5jj2, width=w3, color="#0072B2", edgecolor="black", lw=0.6, label="TM_max vs. True Human AKAP7 5JJ2 (pLDDT≥70)")
    c3 = ax.bar(xg3 + w3, g3_amp_s["iptm_m"], yerr=g3_amp_s["iptm_sd"], width=w3, color="#E69F00", edgecolor="black", lw=0.6, capsize=2.5, label="AF3 AMP docking ipTM (5-model mean ± SD)")

    for i in range(3):
        ax.text(i - w3, tm_rooted[i] + 0.018, f"{tm_rooted[i]:.2f}\n({rmsd_rooted[i]:.2f}Å)", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
        ax.text(i, tm_5jj2[i] + 0.018, f"{tm_5jj2[i]:.2f}", ha="center", va="bottom", fontsize=7.2)
        sd_ip = float(g3_amp_s["iptm_sd"].iloc[i])
        ax.text(i + w3, g3_amp_s["iptm_m"].iloc[i] + sd_ip + 0.018, f"{g3_amp_s['iptm_m'].iloc[i]:.2f}\n(p70 P:{g3_amp_s['ampP_m'].iloc[i]:.1f}Å)", ha="center", va="bottom", fontsize=6.9, fontweight="bold")

    ax.axhline(0.50, color="#666666", linestyle="--", linewidth=0.9, label="Same-fold TM threshold (0.50)")
    ax.set_xticks(xg3)
    ax.set_xticklabels(g3_lbls, fontsize=8.1)
    ax.set_ylim(0, 1.18)
    ax.set_ylabel("TM-score / AF3 ipTM")
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.3)
    ax.set_title("C. Group 3: Outgroup-Free Ancestors Still Adopt AKAP7 Fold & Dock 5'-AMP")

    # ------------------------------------------------------------------
    # Panel D: Group 4 — Strict Separation of ShrewOrf4 vs Rodent AncAlphaCoV_Core (+rep2)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    g4_jobs = ["ShrewOrf4_KY370053_AMP", "AncAlphaCoV_Core_AMP", "AncAlphaCoV_Core_AMP_rep2"]
    g4_cols = ["#D55E00", "#0072B2", "#56B4E9"]
    g4_names = ["Shrew α-CoV\nShrewOrf4\n(degraded ORF4)", "Rodent α-CoV\nAncAlphaCoV_Core\n(seed 450897102)", "Rodent α-CoV\nAncAlphaCoV rep2\n(seed 1549822053)"]

    g4_e = ens.set_index("job_name").loc[g4_jobs]
    b4_4z = g234_bench[(g234_bench["job_name"].isin(g4_jobs)) & (g234_bench["target"] == "4Z5V_MHV_NS2") & (g234_bench["regime"] == "full")].groupby("job_name")["TM_norm_target"].mean().loc[g4_jobs]
    b4_5j = g234_bench[(g234_bench["job_name"].isin(g4_jobs)) & (g234_bench["target"] == "5JJ2_TrueHuman_AKAP7") & (g234_bench["regime"] == "full")].groupby("job_name")["TM_norm_query"].mean().loc[g4_jobs]
    tm_af2_g4 = [
        float(p_idx.loc[("AF3_ShrewOrf4_m0", "AF2_ShrewOrf4"), "TM_norm_query"]),
        float(p_idx.loc[("AF3_AncAlphaCoV_Core_m0", "AF2_AncAlphaCoV_Core"), "TM_norm_query"]),
        float(p_idx.loc[("AF3_AncAlphaCoV_Core_m0", "AF3_AncAlphaCoV_Core_rep2_m0"), "TM_norm_query"]),
    ]

    metrics_lbl = ["pTM", "ipTM\n(AMP)", "Protein\npLDDT/100", "AMP\npLDDT/100", "TM_t vs.\n4Z5V NS2\n(full-len)", "TM_q vs.\n5JJ2 AKAP7\n(full-len)"]
    mat_vals = np.array([
        [g4_e.loc[j, "mean_ptm"], g4_e.loc[j, "mean_iptm"], g4_e.loc[j, "mean_prot_ca_plddt_mean"] / 100.0,
         g4_e.loc[j, "mean_amp_plddt_mean"] / 100.0, b4_4z.loc[j], b4_5j.loc[j]]
        for j in g4_jobs
    ])

    xm = np.arange(len(metrics_lbl))
    wm = 0.25
    for k in range(3):
        bs = ax.bar(xm + (k - 1) * wm, mat_vals[k], width=wm, color=g4_cols[k], edgecolor="black", lw=0.6, label=g4_names[k].replace("\n", " "))
        for bar in bs:
            hv = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2.0, hv + 0.015, f"{hv:.2f}", ha="center", va="bottom", fontsize=6.9, fontweight="bold" if k == 0 else "normal")

    ax.axhline(0.50, color="#666666", linestyle="--", linewidth=0.9)
    ax.text(
        0.02, 0.96,
        f"• ShrewOrf4 AF3 vs AF2: TM = {tm_af2_g4[0]:.2f} (0% res ≥70 pLDDT; AMP 18.5 Å off-target)\n"
        f"• Rodent α-CoV AF3 vs AF2: TM = {tm_af2_g4[1]:.2f} (1.48 Å) | Seed rep1 vs rep2: TM = {tm_af2_g4[2]:.3f} (0.60 Å)",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.26", fc="#FFF8F0", ec="#D55E00", lw=0.85),
    )

    ax.set_xticks(xm)
    ax.set_xticklabels(metrics_lbl, fontsize=7.9)
    ax.set_ylim(0, 1.15)
    ax.set_ylabel("Score (0–1 scale)")
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.0)
    ax.set_title("D. Group 4 (AM-05): ShrewOrf4 Complete Collapse vs. Rodent α-CoV Fold")

    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"fig2_af3_merbeco_viralonly_shrew.{ext}", dpi=300)
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'fig2_af3_merbeco_viralonly_shrew.{png,svg}'}")


if __name__ == "__main__":
    make_figure1()
    make_figure2()
