#!/usr/bin/env python3
"""
Workstream 3c Phase 3 Control [WS3c-F1a] Figure (Option A locked #103):
Publication-grade 3-panel benchmark anchoring natural viral PDE lineages,
Ogden et al.'s (2015) experimental N90T mutant (mut1), and outgroup-free viral-only
ancestors to experimental X-ray crystal 4YE2 (RVA VP3 + 2',5'-ADP [A2P], 3.10 A).

Reads strictly from saved CSVs (zero np.random, zero simulated data, canonical #99 nomenclature).
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
PHASE3_DIR = REPO_ROOT / "results" / "ws3c_af3_validation" / "phase3_controls"
FIG_DIR = PHASE3_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)


def main() -> None:
    bench = pd.read_csv(PHASE3_DIR / "4ye2_crystal_active_site_benchmark.csv").set_index("structure")
    all_m = pd.read_csv(PHASE3_DIR / "4ye2_af3_all_models_overlay.csv")

    fig = plt.figure(figsize=(15.2, 9.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0], width_ratios=[1.08, 1.0])
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])

    # ------------------------------------------------------------------
    # Panel A: Experimental Crystal Active-Site Cleft Width Ladder vs. Natural RVB/RVG + Ogden N90T
    # ------------------------------------------------------------------
    order_A = [
        ("4RPT_RVA_VP3_apo_closed", "4RPT\nRVA closed\n(1.35 Å)", "#1F2937", True),
        ("4YE2_RVA_VP3_A2P_chainA", "4YE2-A\nRVA+A2P\n(3.10 Å)", "#0072B2", True),
        ("2VFK_Rat_AKAP7_AMP", "2VFK\nRat+AMP\n(1.50 Å)", "#0284C7", True),
        ("5JJ2_TrueHuman_AKAP7_MLI", "5JJ2\nHum+MLI\n(1.25 Å)", "#0369A1", True),
        ("5AF2_RVA_VP3_apo_open", "5AF2\nRVA open\n(1.39 Å)", "#64748B", True),
        ("4YE2_RVA_VP3_apo_chainB", "4YE2-B\nRVA apo\n(3.10 Å)", "#475569", True),
        ("RVBactive_GU391303_AMP", "AF3\nRVBact\n(+AMP)", "#009E73", False),
        ("AncRVBG_N1_AMP", "AF3\nAncRVBG\n(N1)", "#009E73", False),
        ("AncRVG_N2_AMP", "AF3\nAncRVG\n(N2)", "#009E73", False),
        ("RVG_Duck_MT894415_AMP", "AF3\nDuck\n(HMT)", "#10B981", False),
        ("RVG_Gull_PP239051_AMP", "AF3\nGull 2025\n(HMT)", "#2A9D8F", False),
        ("RVG_Avocet_MH453852_AMP", "AF3\nAvocet\n(Ph1 HMS)", "#E69F00", False),
        ("AncRVG_Phase2_N5_HMRHMN_AMP", "AF3\nAncN5\n(Ph2 HMS)", "#D97706", False),
        ("RVG_Pigeon_KC876012_AMP", "AF3\nPigeon\n(Ph3a HMR)", "#D55E00", False),
        ("RVGinactive_NC021589_apo", "AF3\nRVGinact\n(apo)", "#B2182B", False),
        ("RVGinactive_NC021589_AMP", "AF3\nRVGinact\n(+AMP)", "#991B1B", False),
        ("RVGinact_mut1_N90T_AMP", "AF3\nOgden N90T\n(+AMP)", "#9333EA", False),
    ]

    xs = np.arange(len(order_A))
    det_off = np.array([-0.18, -0.09, 0.0, 0.09, 0.18])

    axA.axhspan(5.146, 6.856, color="#DBEAFE", alpha=0.45, zorder=0, label="Experimental closed/holo crystal window (4RPT 5.15 Å – 5JJ2 6.86 Å)")
    axA.axhline(6.277, color="#0072B2", linestyle="--", lw=1.3, zorder=1, label="4YE2 Chain A (RVA + 2',5'-ADP): 6.28 Å")
    axA.axhline(7.373, color="#64748B", linestyle=":", lw=1.4, zorder=1, label="Widest experimental apo crystal (5AF2 7.37 Å / 4YE2-B 7.37 Å)")
    axA.axvline(5.5, color="#334155", linestyle="-", lw=1.0, alpha=0.55)
    axA.axvline(15.5, color="#7E22CE", linestyle="--", lw=0.9, alpha=0.55)

    for i, (key, lbl, col, is_crys) in enumerate(order_A):
        row = bench.loc[key]
        val = float(row["pincer_T1_pos2_A"])
        sd = float(row["pincer_sd_A"]) if pd.notna(row["pincer_sd_A"]) else 0.0
        hatch = "//" if is_crys else None
        axA.bar(i, val, width=0.66, color=col, alpha=0.38 if not is_crys else 0.72, edgecolor=col, lw=1.4, hatch=hatch, zorder=2)
        if not is_crys:
            axA.errorbar(i, val, yerr=sd, fmt="none", ecolor="#0F172A", elinewidth=1.1, capsize=2.5, zorder=4)
            pts = all_m[all_m["job_name"] == key].sort_values("model_idx")
            for pi, (_, pr) in enumerate(pts.iterrows()):
                mk = "D" if int(pr["model_idx"]) == 0 else "o"
                ms = 5.0 if int(pr["model_idx"]) == 0 else 4.0
                axA.plot(i + det_off[pi], pr["pincer_T1_pos2_A"], marker=mk, markersize=ms, color=col, markeredgecolor="#0F172A", markeredgewidth=0.65, zorder=5)
            top_y = max(val + sd, float(pts["pincer_T1_pos2_A"].max())) + 0.24
        else:
            top_y = val + 0.22
        axA.text(i, top_y, f"{val:.2f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#0F172A")

    axA.text(2.5, 13.65, "Experimental X-Ray Crystals (n = 6 chains)", ha="center", va="top", fontsize=8.8, fontweight="bold", color="#1E3A8A")
    axA.text(10.5, 13.65, "Natural RVB/RVG 4-Phase Cascade (AF3, 5 models; ◆ = model_0)", ha="center", va="top", fontsize=8.8, fontweight="bold", color="#065F46")
    axA.text(16.0, 13.65, "Ogden 2015", ha="center", va="top", fontsize=8.4, fontweight="bold", color="#581C87")

    axA.annotate(
        "4YE2 B→A A2P binding:\n−1.10 Å closure (7.37→6.28 Å)",
        xy=(1.05, 7.02), xytext=(2.65, 10.15), ha="center", va="center", fontsize=7.6, fontweight="bold", color="#0072B2",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EFF6FF", ec="#0072B2", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.1, connectionstyle="arc3,rad=0.14"),
    )
    axA.annotate(
        "Primary wet-lab prediction:\nAvocet cleft widens past 7.37 Å\nBEFORE S90N/S90R!",
        xy=(11.0, 8.45), xytext=(9.3, 11.45), ha="center", va="center", fontsize=7.5, fontweight="bold", color="#92400E",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFFBEB", ec="#D97706", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#D97706", lw=1.1, connectionstyle="arc3,rad=-0.12"),
    )
    axA.annotate(
        "Ogden N90T stays\nsplayed at 8.34 Å (5/5)!",
        xy=(16.0, 8.92), xytext=(15.2, 11.45), ha="center", va="center", fontsize=7.4, fontweight="bold", color="#581C87",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FAF5FF", ec="#9333EA", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#9333EA", lw=1.1, connectionstyle="arc3,rad=-0.10"),
    )

    axA.set_xticks(xs)
    axA.set_xticklabels([x[1] for x in order_A], fontsize=7.4)
    axA.set_ylim(3.2, 14.05)
    axA.set_ylabel("Inter-Motif Thr/Ser Hydroxyl Spacing (T1 Oγ1 – Pos 2 Polar, Å)")
    axA.grid(axis="y", linestyle=":", alpha=0.45)
    axA.legend(loc="upper left", bbox_to_anchor=(0.0, 0.91), frameon=True, facecolor="white", framealpha=0.95, fontsize=7.4)
    axA.set_title("A. Experimental Active-Site Cleft Width Ladder (4RPT / 4YE2+A2P / 2VFK / 5JJ2 / 5AF2) Anchors Natural RVG Collapse & Ogden N90T")

    # ------------------------------------------------------------------
    # Panel B: Catalytic Tetrad Distances to Ligand 5'-Phosphate Oxygens
    # ------------------------------------------------------------------
    order_B = [
        ("4YE2_RVA_VP3_A2P_chainA", "4YE2-A\n(A2P)"),
        ("2VFK_Rat_AKAP7_AMP", "2VFK\n(AMP)"),
        ("5JJ2_TrueHuman_AKAP7_MLI", "5JJ2\n(MLI)"),
        ("RVBactive_GU391303_AMP", "RVBact\n(AF3)"),
        ("AncRVG_N2_AMP", "AncRVG\n(AF3)"),
        ("RVG_Duck_MT894415_AMP", "Duck\n(AF3)"),
        ("RVG_Gull_PP239051_AMP", "Gull 2025\n(AF3)"),
        ("RVG_Avocet_MH453852_AMP", "Ph1 Avocet\n(AF3 HMS)"),
        ("AncRVG_Phase2_N5_HMRHMN_AMP", "Ph2 AncN5\n(AF3 HMS)"),
        ("RVGinact_mut1_N90T_AMP", "Ogden N90T\n(AF3 fail)"),
    ]
    tet_cols = [
        ("H1_NE2_to_ligO_A", "Motif #1 His Nε2 → PO₄ O", "#0072B2"),
        ("T1_OG1_to_ligO_A", "Motif #1 Thr Oγ1 → PO₄ O", "#56B4E9"),
        ("H2_NE2_to_ligO_A", "Motif #2 His Nε2 → PO₄ O", "#E69F00"),
        ("pos2_polar_to_ligO_A", "Motif #2 Pos 2 (T/S/N) → PO₄ O", "#D55E00"),
    ]
    xb = np.arange(len(order_B))
    wb = 0.19

    axB.axhspan(1.8, 3.35, color="#ECFDF5", alpha=0.65, zorder=0, label="Direct H-bond zone (≤ 3.35 Å)")
    axB.axhline(3.2, color="#059669", linestyle="--", lw=1.0, zorder=1)
    for k, (ck, clbl, col) in enumerate(tet_cols):
        vals = [float(bench.loc[sk, ck]) for sk, _ in order_B]
        bars = axB.bar(xb + (k - 1.5) * wb, vals, width=wb, color=col, edgecolor="#0F172A", lw=0.55, label=clbl, zorder=3)
        if k == 3:
            for bi, bar in enumerate(bars):
                hv = bar.get_height()
                if hv > 3.4 or bi == 0:
                    y_txt = max(hv + 0.12, 3.30) if bi == 0 else hv + 0.12
                    axB.text(bar.get_x() + bar.get_width() / 2.0, y_txt, f"{hv:.2f}", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#9A3412" if hv > 3.4 else "#065F46")

    axB.set_xticks(xb)
    axB.set_xticklabels([x[1] for x in order_B], fontsize=7.2)
    axB.set_ylim(0, 7.6)
    axB.set_ylabel("Min Polar Distance to Ligand Phosphate / Malonate O (Å)")
    axB.grid(axis="y", linestyle=":", alpha=0.45)
    axB.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.0, ncol=2)
    axB.set_title("B. Direct Catalytic Tetrad H-Bonding to 4YE2 5'-P vs. AF3 5'-AMP")

    # ------------------------------------------------------------------
    # Panel C: Ligand Pose Overlay onto Experimental 4YE2 A2P (5'-P, Ribose, Adenine)
    # ------------------------------------------------------------------
    order_C = [
        ("2VFK_Rat_AKAP7_AMP", "2VFK Crystal\n(Rat + AMP)"),
        ("AncEmbeco_viralOnly_AMP", "AncEmbeco\nvOnly (0 AKAP)"),
        ("AncMerbeco_viralOnly_AMP", "AncMerbeco\nvOnly (0 AKAP)"),
        ("AncMerbeco_Core_AMP", "AncMerbeco\nCore (AF3)"),
        ("AncRVG_N2_AMP", "AncRVG N2\n(AF3 HMT)"),
        ("RVG_Gull_PP239051_AMP", "Gull 2025\n(AF3 HMT)"),
        ("RVG_Avocet_MH453852_AMP", "Ph1 Avocet\n(AF3 HMS)"),
        ("RVGinact_mut1_N90T_AMP", "Ogden N90T\n(AF3 fail)"),
    ]
    xc = np.arange(len(order_C))
    wc = 0.25
    m_p5 = [float(bench.loc[sk, "loc15_AMP_P_to_4YE2_5P_A"]) for sk, _ in order_C]
    m_rib = [float(bench.loc[sk, "AMP_rib_to_4YE2_rib_A"]) for sk, _ in order_C]
    m_ade = [float(bench.loc[sk, "AMP_ade_to_4YE2_ade_A"]) for sk, _ in order_C]

    axC.bar(xc - wc, m_p5, width=wc, color="#0072B2", edgecolor="#0F172A", lw=0.6, label="5'-P vs. 4YE2 A2P 5'-P (local 15-atom frame)")
    axC.bar(xc, m_rib, width=wc, color="#E69F00", edgecolor="#0F172A", lw=0.6, label="Ribose centroid vs. 4YE2 A2P (global US-align)")
    axC.bar(xc + wc, m_ade, width=wc, color="#D55E00", edgecolor="#0F172A", lw=0.6, label="Adenine centroid vs. 4YE2 A2P (global US-align)")

    for bi in range(len(order_C)):
        axC.text(xc[bi] - wc, m_p5[bi] + 0.22, f"{m_p5[bi]:.2f}", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#0072B2")
        axC.text(xc[bi] + wc, m_ade[bi] + 0.22, f"{m_ade[bi]:.1f}", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#9A3412")

    axC.axhline(2.0, color="#0072B2", linestyle="--", lw=1.0, alpha=0.8)
    axC.annotate(
        "Exact 4YE2 pose\n(P 0.54–0.66 Å,\nAde 1.2–1.7 Å!)",
        xy=(0.5, 2.05), xytext=(0.62, 7.35), ha="center", va="center", fontsize=7.3, fontweight="bold", color="#0072B2",
        bbox=dict(boxstyle="round,pad=0.24", fc="#EFF6FF", ec="#0072B2", lw=0.85),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.0),
    )

    axC.set_xticks(xc)
    axC.set_xticklabels([x[1] for x in order_C], fontsize=7.3)
    axC.set_ylim(0, 14.5)
    axC.set_ylabel("Ligand Displacement vs. 4YE2 A2P (Å)")
    axC.grid(axis="y", linestyle=":", alpha=0.45)
    axC.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.1)
    axC.set_title("C. Ligand Overlay onto Experimental 4YE2 2',5'-ADP (A2P): 2VFK & Viral-Only Validation")

    fig.suptitle(
        "Phase 3 Control [WS3c-F1a]: Anchoring Natural Viral PDEs & Ogden N90T to Experimental 4YE2 (RVA VP3 + 2',5'-ADP, 3.10 Å)",
        fontsize=11.5,
        fontweight="bold",
    )

    for ext in ("png", "svg"):
        out = FIG_DIR / f"fig_phase3_4ye2_crystal_benchmark.{ext}"
        fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'fig_phase3_4ye2_crystal_benchmark.{png,svg}'}")


if __name__ == "__main__":
    main()
