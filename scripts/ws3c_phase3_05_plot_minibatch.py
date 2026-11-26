#!/usr/bin/env python3
"""
Workstream 3c Phase 3 Mini-Batch Figure:
4-panel publication figure summarizing all 35 Phase 3 AlphaFold 3 models:
  A. Per-residue pLDDT profiles: PX207553 Sobecovirus ORF3a (FL_AMP, FL_apo) vs.
     ShrewOrf4 Soracovirus (AF3 FL_AMP/FL_apo/core160_apo vs. deposited AF2 v2.1.2).
  B. PX207553 Sobecovirus ORF3a complete 3D structural neighborhood across all viral
     PDE clades, True Human 5JJ2, Rat 2VFK, and ShrewOrf4 AF2 core 1-125.
  C. Unified 5/5 Outgroup-Free Viral-Only AF3 Symmetry (Embeco, Merbeco, RVA, RVBG, ToV).
  D. Direct Head-to-Head: Shrew Soracovirus (KY370053) vs. Shrew Sobecovirus (PX207553).

Reads strictly from saved CSVs (zero np.random, canonical #99 nomenclature, Option A locked).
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
        "font.size": 8.4,
        "axes.titlesize": 9.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)


def main() -> None:
    prof = pd.read_csv(PHASE3_DIR / "phase3_sobecovirus_and_shrew_plddt_profiles.csv")
    nb = pd.read_csv(PHASE3_DIR / "phase3_sobecovirus_3d_neighborhood.csv")
    vo5 = pd.read_csv(PHASE3_DIR / "phase3_5of5_viral_only_summary.csv")
    svs = pd.read_csv(PHASE3_DIR / "phase3_shrew_vs_sobecovirus_comparison.csv").set_index("construct")
    ov4m = pd.read_csv(PHASE3_DIR / "4ye2_af3_all_models_overlay.csv")
    rvbg_m0_4ye2_p = float(ov4m[(ov4m["job_name"] == "AncRVBG_viralOnly_AMP") & (ov4m["model_idx"] == 0)]["loc15_AMP_P_to_4YE2_5P_A"].iloc[0])

    fig, axes = plt.subplots(2, 2, figsize=(15.4, 10.0), constrained_layout=True)

    # ------------------------------------------------------------------
    # Panel A: Per-Residue pLDDT Profiles (PX207553 Sobecovirus vs ShrewOrf4)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    ax.axvspan(79, 232, color="#E0F2FE", alpha=0.55, zorder=0, label="PX207553 2H-PDE core (res 79–232)")
    ax.axhline(70.0, color="#64748B", linestyle="--", lw=1.0, zorder=1)
    ax.text(4, 71.2, "pLDDT 70", ha="left", va="bottom", fontsize=7.2, color="#475569", bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.8))

    curves = [
        ("PX207553_Sobecovirus_ORF3a_FL_AMP", "PX207553 Sobecovirus FL + AMP (AF3)", "#0072B2", "-", 2.1),
        ("PX207553_Sobecovirus_ORF3a_FL_apo", "PX207553 Sobecovirus FL apo (AF3)", "#009E73", "--", 1.7),
        ("ShrewOrf4_AF2_deposited", "ShrewOrf4 KY370053 (deposited AF2 v2.1.2)", "#64748B", ":", 1.8),
        ("ShrewOrf4_KY370053_FL_apo", "ShrewOrf4 KY370053 FL apo (AF3)", "#D55E00", "-", 1.7),
        ("ShrewOrf4_KY370053_core160_apo", "ShrewOrf4 KY370053 core160 apo (AF3)", "#E69F00", "-.", 1.7),
        ("ShrewOrf4_KY370053_FL_AMP", "ShrewOrf4 KY370053 FL + AMP (AF3)", "#CC79A7", "--", 1.4),
    ]
    for mname, lbl, col, ls, lw in curves:
        sub = prof[prof["model"] == mname].sort_values("resnum")
        ax.plot(sub["resnum"], sub["pLDDT"], color=col, linestyle=ls, linewidth=lw, label=lbl, zorder=3)

    # Pin PX207553 catalytic motifs HLTF (115) & HITL (193)
    for pos, tag, dy in [(115, "HLTF (115)", 2.2), (193, "HITL (193)", 2.2)]:
        y_val = float(prof[(prof["model"] == "PX207553_Sobecovirus_ORF3a_FL_AMP") & (prof["resnum"] == pos)]["pLDDT"].iloc[0])
        ax.plot(pos, y_val, marker="v", markersize=6.2, color="#0F172A", zorder=5)
        ax.text(pos, y_val + dy, tag, ha="center", va="bottom", fontsize=7.1, fontweight="bold", color="#0F172A")

    ax.text(39, 111.5, "PX207553 N-term\n(1–78: pLDDT 48)", ha="center", va="top", fontsize=7.1, color="#475569")
    ax.text(155, 111.5, "PX207553 PDE Core (79–232: pLDDT 86 FL / 89 core)", ha="center", va="top", fontsize=7.4, fontweight="bold", color="#0369A1")

    ax.set_xlim(1, 252)
    ax.set_ylim(12, 114)
    ax.set_xlabel("Residue Number (1-based)")
    ax.set_ylabel("Per-Residue Cα pLDDT (model_0)")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=6.8)
    ax.set_title("A. Per-Residue pLDDT: PX207553 Sobecovirus Core Folds vs. ShrewOrf4 AF3 Collapse")

    # ------------------------------------------------------------------
    # Panel B: PX207553 Sobecovirus ORF3a Complete 3D Structural Neighborhood
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    nb_fl = nb[nb["query"] == "PX207553_FL_AMP_m0_p70"].copy()
    nb_co = nb[nb["query"] == "PX207553_core79_232_AMP_m0"].copy().set_index("target")
    order_t = [
        ("AncToV_AF2_deposited", "Torovirus (AncToV AF2)", "#CC79A7"),
        ("AncToV_viralOnly_AF3_m0", "Torovirus (AncToV vOnly AF3)", "#CC79A7"),
        ("AncMerbeco_Core_AF3_p70", "Merbecovirus (AncMerbeco Core)", "#E69F00"),
        ("5JJ2_TrueHuman_AKAP7", "True Human AKAP7 (5JJ2, 1.25 Å)", "#0072B2"),
        ("2VFK_Rat_AKAP7", "Rat AKAP7 (2VFK, 1.50 Å)", "#56B4E9"),
        ("AncRVBG_AF2_deposited", "RVB/RVG (AncRVBG AF2)", "#0F766E"),
        ("4Z5V_MHV_NS2", "Embecovirus (MHV NS2 4Z5V)", "#0284C7"),
        ("4YE2_RVA_VP3_A2P", "RVA (4YE2 + 2',5'-ADP, 3.10 Å)", "#009E73"),
        ("AncAlphaCoV_Core_AF3_p70", "Rodent α-CoV (AncAlphaCoV Core)", "#38BDF8"),
        ("ShrewOrf4_AF2_res1_125", "Shrew Soracovirus (AF2 1–125)", "#D55E00"),
    ]
    nb_fl_idx = nb_fl.set_index("target")
    yb = np.arange(len(order_t))
    hb = 0.36
    fl_tm = [float(nb_fl_idx.loc[t, "TM_max"]) for t, _, _ in order_t]
    co_tm = [float(nb_co.loc[t, "TM_max"]) for t, _, _ in order_t]
    fl_rmsd = [float(nb_fl_idx.loc[t, "RMSD_A"]) for t, _, _ in order_t]
    fl_sid = [float(nb_fl_idx.loc[t, "seq_id_struct"]) * 100.0 for t, _, _ in order_t]
    cols_b = [c for _, _, c in order_t]

    ax.barh(yb - hb / 2, fl_tm, height=hb, color=cols_b, edgecolor="#0F172A", lw=0.6, alpha=0.88, label="PX207553 FL+AMP (pLDDT≥70) TM_max")
    ax.barh(yb + hb / 2, co_tm, height=hb, color=cols_b, edgecolor="#0F172A", lw=0.6, alpha=0.38, hatch="//", label="PX207553 Core (79–232) TM_max")
    for i in range(len(order_t)):
        ax.text(max(fl_tm[i], co_tm[i]) + 0.012, yb[i], f"TM {fl_tm[i]:.3f} | {fl_rmsd[i]:.2f} Å ({fl_sid[i]:.0f}% ID)", va="center", ha="left", fontsize=7.0, fontweight="bold" if i in (0, 3, 9) else "normal")

    ax.axvline(0.50, color="#64748B", linestyle="--", lw=1.0)
    ax.set_yticks(yb)
    ax.set_yticklabels([lbl for _, lbl, _ in order_t], fontsize=7.6)
    ax.set_ylim(len(order_t) + 1.05, -0.65)
    ax.set_xlim(0.0, 1.24)
    ax.set_xlabel("US-align TM_max (max of TM_norm_query, TM_norm_target)")
    ax.grid(axis="x", linestyle=":", alpha=0.45)
    ax.legend(loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.96, fontsize=6.9)
    ax.set_title("B. PX207553 Sobecovirus 3D Neighborhood (Top: ToV / Merbeco / 5JJ2)")

    # ------------------------------------------------------------------
    # Panel C: Unified 5/5 Outgroup-Free Viral-Only AF3 Symmetry
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    vo_order = ["Embeco", "Merbeco", "RVA", "RVBG", "ToV"]
    vdf = vo5.set_index("clade").loc[vo_order]
    xc = np.arange(len(vo_order))
    wc = 0.26

    tm_cp = vdf["counterpart_TM_max"].values
    rmsd_cp = vdf["counterpart_RMSD_A"].values
    tm_5j = np.maximum(vdf["TMq_5JJ2_p70"].values, vdf["TMt_5JJ2_p70"].values)
    iptm_m = vdf["mean_iptm"].values
    iptm_sd = vdf["sd_iptm"].values
    p4_disp = vdf["AMP_P_to_4YE2_5P_loc15_A"].values

    ax.bar(xc - wc, tm_cp, width=wc, color="#009E73", edgecolor="#0F172A", lw=0.6, label="TM_max vs. outgroup-rooted / deposited counterpart")
    ax.bar(xc, tm_5j, width=wc, color="#0072B2", edgecolor="#0F172A", lw=0.6, label="TM_max vs. True Human AKAP7 5JJ2 (pLDDT≥70)")
    ax.bar(xc + wc, iptm_m, yerr=iptm_sd, width=wc, color="#E69F00", edgecolor="#0F172A", lw=0.6, capsize=2.5, label="AF3 5'-AMP docking ipTM (5-model mean ± SD)")

    for i in range(len(vo_order)):
        ax.text(xc[i] - wc, tm_cp[i] + 0.018, f"{tm_cp[i]:.2f}\n({rmsd_cp[i]:.2f}Å)", ha="center", va="bottom", fontsize=6.7, fontweight="bold")
        ax.text(xc[i], tm_5j[i] + 0.018, f"{tm_5j[i]:.2f}", ha="center", va="bottom", fontsize=7.0)
        p_lbl = f"m0:{rvbg_m0_4ye2_p:.2f}Å" if vo_order[i] == "RVBG" else f"P:{p4_disp[i]:.2f}Å"
        ax.text(xc[i] + wc, iptm_m[i] + iptm_sd[i] + 0.024, f"{iptm_m[i]:.2f}\n({p_lbl})", ha="center", va="bottom", fontsize=6.6, fontweight="bold")

    ax.axhline(0.50, color="#64748B", linestyle="--", lw=1.0, label="Same-fold TM threshold (0.50)")
    ax.set_xticks(xc)
    ax.set_xticklabels([f"{c}\n({int(vdf.loc[c, 'len_aa'])} aa)\n[0 AKAP7]" for c in vo_order], fontsize=7.6)
    ax.set_ylim(0.0, 1.34)
    ax.set_ylabel("TM-score / AF3 ipTM")
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", framealpha=0.96, fontsize=6.8)
    ax.set_title("C. Unified 5/5 Viral-Only Outgroup-Free Ancestors: Fold & 4YE2 5'-P Docking")

    # ------------------------------------------------------------------
    # Panel D: Head-to-Head Shrew Soracovirus (KY370053) vs. Shrew Sobecovirus (PX207553)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    d_rows = [
        ("ShrewOrf4_KY370053_FL_AMP (AF3)", "ShrewOrf4 FL+AMP (AF3)", "#D55E00"),
        ("ShrewOrf4_KY370053_FL_apo", "ShrewOrf4 FL apo (AF3)", "#EA580C"),
        ("ShrewOrf4_KY370053_core160_apo", "ShrewOrf4 core160 apo (AF3)", "#F59E0B"),
        ("PX207553_Sobecovirus_ORF3a_FL_apo", "PX207553 Sobecovirus FL apo", "#56B4E9"),
        ("PX207553_Sobecovirus_ORF3a_FL_AMP", "PX207553 Sobecovirus FL+AMP", "#0072B2"),
        ("PX207553_Sobecovirus_ORF3a_core79_232_AMP", "PX207553 Sobecovirus Core+AMP", "#009E73"),
    ]
    d_metrics = ["pTM", "Protein\npLDDT/100", "Frac ≥70\npLDDT", "TM_max vs.\n5JJ2 AKAP7", "TM_t vs.\n4YE2 RVA"]
    xd = np.arange(len(d_metrics))
    wd = 0.135

    for k, (key, lbl, col) in enumerate(d_rows):
        r = svs.loc[key]
        tm_5j_max = max(float(r["TMq_5JJ2"]), float(r["TMt_5JJ2"]))
        vals = [
            float(r["mean_ptm"]),
            float(r["prot_plddt"]) / 100.0,
            float(r["frac_ge70_pct"]) / 100.0,
            tm_5j_max,
            float(r["TMt_4YE2"]),
        ]
        bs = ax.bar(xd + (k - 2.5) * wd, vals, width=wd, color=col, edgecolor="#0F172A", lw=0.5, label=lbl)
        if k in (1, 5):
            for bar in bs:
                hv = bar.get_height()
                ax.text(bar.get_x() + bar.get_width() / 2.0, hv + 0.015, f"{hv:.2f}", ha="center", va="bottom", fontsize=6.6, fontweight="bold")

    ax.axhline(0.50, color="#64748B", linestyle="--", lw=1.0)
    ax.text(
        0.50, 0.80,
        "KY370053 Soracovirus (HVTL/HLKI): AF3 collapse apo & holo (0% ≥70)\n"
        "PX207553 Sobecovirus (HLTF/HITL + R-loop QKRGYK): core pTM 0.83, ipTM 0.80–0.84",
        transform=ax.transAxes, ha="center", va="center", fontsize=6.7, fontweight="bold", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#0072B2", lw=0.8),
    )

    ax.set_xticks(xd)
    ax.set_xticklabels(d_metrics, fontsize=7.6)
    ax.set_ylim(0.0, 1.38)
    ax.set_ylabel("Score / Fraction (0–1 scale)")
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper center", ncol=3, frameon=True, facecolor="white", framealpha=0.96, fontsize=6.4, columnspacing=0.9, handlelength=1.4)
    ax.set_title("D. Strict Taxonomic Separation: Shrew Soracovirus vs. Shrew Sobecovirus (AF3)")

    fig.suptitle(
        "Phase 3 AlphaFold 3 Mini-Batch (7 Jobs = 35 Models): Novel 2026 Sobecovirus 2H-PDE Confirmed, 5/5 Viral-Only Symmetry & ShrewOrf4 Controls",
        fontsize=11.3,
        fontweight="bold",
    )

    for ext in ("png", "svg"):
        fig.savefig(FIG_DIR / f"fig_phase3_minibatch_af3.{ext}", dpi=300)
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'fig_phase3_minibatch_af3.{png,svg}'}")


if __name__ == "__main__":
    main()
