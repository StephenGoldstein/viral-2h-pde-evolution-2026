#!/usr/bin/env python3
"""
Phase 3 [WS2-F2] Publication-Grade Figure:
  results/ws2_asr_divergence/phase3_track3/fig_ws2_phase3_track3_and_diffs.{png,svg}

Strictly reads ONLY saved empirical CSV outputs (zero random/np.random calls,
zero hardcoded plot data, canonical structural-biology nomenclature):
  - track2_mafft_vs_3d_accuracy.csv
  - fastml_vs_viralonly_5clade_summary.csv
  - track3_3d_anchored_scores.csv
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "results" / "ws2_asr_divergence" / "phase3_track3"

CLADE_ORDER = ["Embeco", "Merbeco", "RVA", "RVBG", "ToV"]
CLADE_LABELS = {
    "Embeco": "Embeco\n(n=55)",
    "Merbeco": "Merbeco\n(n=27)",
    "RVA": "RVA\n(n=34)",
    "RVBG": "RVB/G\n(n=28)",
    "ToV": "ToV\n(n=18)",
}
AKAP_ORDER = [
    ("Human_5JJ2_Q9P0M2", "Human\n(5JJ2)", "#1f77b4"),
    ("Mouse_NM018747_NP061217", "Mouse\n(NM_018747)", "#2ca02c"),
    ("Rat_2VFK_Q6JP77", "Rat\n(2VFK)", "#17becf"),
    ("Bat_Pipistrellus_kuhlii", "Vesper Bat\n(P. kuhlii)", "#9467bd"),
    ("Avian_Gallus_gallus", "Chicken\n(G. gallus)", "#ff7f0e"),
    ("Avian_Anas_platyrhynchos", "Mallard Duck\n(A. platyrhynchos)", "#d62728"),
]


def main():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
    })

    df_acc = pd.read_csv(OUT_DIR / "track2_mafft_vs_3d_accuracy.csv").set_index("clade").loc[CLADE_ORDER]
    df_diff = pd.read_csv(OUT_DIR / "fastml_vs_viralonly_5clade_summary.csv").set_index("clade").loc[CLADE_ORDER]
    df_t3 = pd.read_csv(OUT_DIR / "track3_3d_anchored_scores.csv")
    sub_t3 = df_t3[(df_t3["anchor_3d"] == "5JJ2_TrueHuman") & (df_t3["msa_mode"] == "pure_mafft_viral")].copy()

    fig, axes = plt.subplots(2, 2, figsize=(14.2, 10.6), gridspec_kw={"height_ratios": [1.0, 1.15], "hspace": 0.36, "wspace": 0.25})
    axA, axB, axC, axD = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # --- Panel A: Sequence-Only Track II MAFFT-L-INS-i vs 3D US-align (<5 A) Accuracy ---
    x = np.arange(len(CLADE_ORDER))
    w = 0.25
    b1 = axA.bar(x - w, df_acc["precision_pct"], w, color="#2b5c8f", label="3D Precision (<5 Å exact)")
    b2 = axA.bar(x, df_acc["recall_pct"], w, color="#6baed6", label="3D Recall (<5 Å exact)")
    b3 = axA.bar(x + w, df_acc["pct_mafft_pairs_gt10A"], w, color="#d95f02", label="Grossly misaligned (>10 Å)")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            axA.text(bar.get_x() + bar.get_width() / 2, h + 1.1, f"{h:.0f}%", ha="center", va="bottom", fontsize=7.5)
    axA.axhline(50, color="#888888", ls="--", lw=0.8, alpha=0.6)
    axA.set_xticks(x)
    axA.set_xticklabels([CLADE_LABELS[c] for c in CLADE_ORDER])
    axA.set_ylim(0, 76)
    axA.set_ylabel("Percentage of Aligned Residue Pairs (%)")
    axA.set_title("A. Sequence-Only Viral-vs-AKAP7 Alignment Accuracy\n(MAFFT-L-INS-i vs. 3D US-align <5 Å Ground Truth)", fontweight="bold", loc="left", fontsize=10.5)
    axA.legend(frameon=False, fontsize=8.2, loc="upper right")

    # --- Panel B: 5-Clade Deposited FastML N1 vs Blind Viral-Only IQ-TREE 3 N1 Diff Breakdown ---
    cats = [
        ("n_manual_graft_pull", "Manual N-term graft pull", "#d62728"),
        ("n_outgroup_pulled", "Outgroup-pulled to Mouse AKAP7", "#ff7f0e"),
        ("n_low_pp_ambiguous", "Low-confidence site (PP < 0.50)", "#9467bd"),
        ("n_model_or_rooting_diff", "Model / midpoint-rooting diff", "#6c757d"),
    ]
    bottom = np.zeros(len(CLADE_ORDER))
    for col, lbl, color in cats:
        vals = df_diff[col].to_numpy(dtype=float)
        axB.bar(x, vals, width=0.56, bottom=bottom, color=color, label=lbl, edgecolor="white", linewidth=0.6)
        bottom += vals
    for idx, c in enumerate(CLADE_ORDER):
        tot_d = int(df_diff.loc[c, "n_total_diffs_vs_viralOnly_free"])
        tot_l = int(df_diff.loc[c, "fastml_N1_ungapped_len"])
        pct_id = df_diff.loc[c, "pct_identical_to_viralOnly_free"]
        axB.text(idx, bottom[idx] + 1.1, f"{tot_d}/{tot_l} diffs\n({pct_id:.1f}% id)", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    axB.set_xticks(x)
    axB.set_xticklabels([CLADE_LABELS[c] for c in CLADE_ORDER])
    axB.set_ylim(0, max(bottom) + 11)
    axB.set_ylabel("Number of Discordant Sites vs. Blind Viral-Only N1")
    axB.set_title("B. Site-by-Site Discrepancies: Deposited FastML N1 vs.\nBlind Zero-AKAP7 Viral-Only IQ-TREE 3 N1", fontweight="bold", loc="left", fontsize=10.5)
    axB.legend(frameon=False, fontsize=8.2, loc="upper right")

    # --- Panel C: Track III Posterior-Weighted AWP Expected %ID Shift Across 6 Vertebrate AKAP7s ---
    n_ak = len(AKAP_ORDER)
    offsets = np.linspace(-0.34, 0.34, n_ak)
    for ak_i, (ak_key, ak_lbl, ak_col) in enumerate(AKAP_ORDER):
        s_ak = sub_t3[sub_t3["akap7_ortholog"] == ak_key].set_index("clade").loc[CLADE_ORDER]
        y_val = s_ak["delta_AWP_id_vs_bal"].to_numpy()
        y_lo = y_val - s_ak["delta_AWP_id_vs_bal_ci95_lo"].to_numpy()
        y_hi = s_ak["delta_AWP_id_vs_bal_ci95_hi"].to_numpy() - y_val
        axC.errorbar(
            x + offsets[ak_i], y_val, yerr=[y_lo, y_hi],
            fmt="o", color=ak_col, markersize=5.2, capsize=2.2, elinewidth=1.1,
            label=ak_lbl.replace("\n", " "),
        )
    axC.axhline(0.0, color="#333333", lw=1.0, ls="--")
    for idx in range(len(CLADE_ORDER) - 1):
        axC.axvline(idx + 0.5, color="#e5e5e5", lw=0.8)
    axC.set_xticks(x)
    axC.set_xticklabels([CLADE_LABELS[c] for c in CLADE_ORDER])
    axC.set_ylim(-5.0, 6.2)
    axC.set_ylabel("Δ AWP Expected %ID (Blind N1 − Balanced Extant, pp)")
    axC.set_title("C. Track III 3D-Anchored Blind Viral-Only AWP %ID Shift\n(True Human 5JJ2 3D Map, Sister-Balanced, 10,000-Rep 95% CI)", fontweight="bold", loc="left", fontsize=10.5)
    axC.legend(frameon=False, fontsize=7.6, ncol=2, loc="upper left")

    # --- Panel D: Track III Continuous Posterior-Weighted E[BLOSUM62] Shift Across 6 Vertebrate AKAP7s ---
    for ak_i, (ak_key, ak_lbl, ak_col) in enumerate(AKAP_ORDER):
        s_ak = sub_t3[sub_t3["akap7_ortholog"] == ak_key].set_index("clade").loc[CLADE_ORDER]
        y_val = s_ak["delta_AWP_B62_vs_bal"].to_numpy()
        y_lo = y_val - s_ak["delta_AWP_B62_vs_bal_ci95_lo"].to_numpy()
        y_hi = s_ak["delta_AWP_B62_vs_bal_ci95_hi"].to_numpy() - y_val
        p_vals = s_ak["p_AWP_B62_vs_bal"].to_numpy()
        axD.errorbar(
            x + offsets[ak_i], y_val, yerr=[y_lo, y_hi],
            fmt="s", color=ak_col, markersize=5.0, capsize=2.2, elinewidth=1.1,
            label=ak_lbl.replace("\n", " "),
        )
        # Mark p < 0.05 cleanly above CI bar
        for c_i, pv in enumerate(p_vals):
            if pv < 0.05:
                top_y = y_val[c_i] + y_hi[c_i]
                axD.text(x[c_i] + offsets[ak_i], top_y + 0.015, "*", ha="center", va="bottom", color=ak_col, fontsize=11, fontweight="bold")
    axD.axhline(0.0, color="#333333", lw=1.0, ls="--")
    for idx in range(len(CLADE_ORDER) - 1):
        axD.axvline(idx + 0.5, color="#e5e5e5", lw=0.8)
    axD.set_xticks(x)
    axD.set_xticklabels([CLADE_LABELS[c] for c in CLADE_ORDER])
    axD.set_ylim(-0.28, 0.36)
    axD.set_ylabel("Δ Posterior-Weighted E[BLOSUM62] (Blind N1 − Balanced Extant)")
    axD.set_title("D. Track III Continuous Posterior-Weighted BLOSUM62 Shift\n(* p < 0.05 sister-balanced; RVB/G also p = 0.033–0.039 unweighted)", fontweight="bold", loc="left", fontsize=10.5)

    fig.suptitle(
        "Track III: 3D-Structure-Anchored Blind Zero-AKAP7 Ancestral Rewind Audit Across Six Vertebrate AKAP7 Orthologs",
        fontsize=12.5, fontweight="bold", y=0.985,
    )
    plt.savefig(OUT_DIR / "fig_ws2_phase3_track3_and_diffs.png", dpi=300, bbox_inches="tight")
    plt.savefig(OUT_DIR / "fig_ws2_phase3_track3_and_diffs.svg", bbox_inches="tight")
    plt.close(fig)
    print(f"[DONE] Rendered {OUT_DIR / 'fig_ws2_phase3_track3_and_diffs.png'} and .svg")


if __name__ == "__main__":
    main()
