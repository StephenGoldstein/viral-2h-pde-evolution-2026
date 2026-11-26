#!/usr/bin/env python3
"""
[WS2-F3] Expanded 26-Species Pan-Vertebrate Track III Figure
============================================================
Renders a clean, publication-grade 2-row figure strictly from saved CSV outputs
(zero random calls in AST):
  - Row 1 (Panel A): Blind viral-only Ancestor (N1) AWP %ID across all 26 vertebrate
    AKAP7 orthologs grouped by host class (Rodents, Primate/Bat/Shrew, Equids/Ungulates,
    Broad Birds across 6 orders, Alligator).
  - Row 2 (Panel B): Sister-balanced ancestral rewind (Δb AWP E[BLOSUM62], with 95%
    bootstrap CIs & p<0.05 stars) across all 26 vertebrate species uniformly across all
    5 viral clades — spotlighting RVBG pan-amniote significance, Embeco's 6/6 rodent
    top-ranking gradient (vs. negative archosaurs), and saturation in RVA/ToV/Merbeco.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
EXP_DIR = REPO_ROOT / "results" / "ws2_asr_divergence" / "phase3_track3" / "expanded_vertebrate_akap7"

GROUP_ORDER = [
    "Rodentia_Muridae",
    "Rodentia_Cricetidae",
    "Primate",
    "Chiroptera",
    "Eulipotyphla",
    "Perissodactyla",
    "Artiodactyla",
    "Aves_Anseriformes",
    "Aves_Galliformes",
    "Aves_Columbiformes",
    "Aves_Charadriiformes",
    "Aves_Palaeognathae",
    "Reptilia_Crocodylia",
]

GROUP_COLORS = {
    "Rodentia_Muridae": "#1D4ED8",
    "Rodentia_Cricetidae": "#2563EB",
    "Primate": "#475569",
    "Chiroptera": "#D97706",
    "Eulipotyphla": "#7C3AED",
    "Perissodactyla": "#BE185D",
    "Artiodactyla": "#DB2777",
    "Aves_Anseriformes": "#059669",
    "Aves_Galliformes": "#10B981",
    "Aves_Columbiformes": "#14B8A6",
    "Aves_Charadriiformes": "#0D9488",
    "Aves_Palaeognathae": "#0F766E",
    "Reptilia_Crocodylia": "#65A30D",
}

MACRO_LEGEND = [
    ("Rodents (Muridae & Cricetidae, n=6)", "#2563EB"),
    ("Human / Bats / Shrew (n=4)", "#7C3AED"),
    ("Equids & Ungulates (n=5)", "#DB2777"),
    ("Birds (6 Orders, n=10)", "#059669"),
    ("Alligator (Archosaur, n=1)", "#65A30D"),
]


def main():
    df = pd.read_csv(EXP_DIR / "track3_pan_vertebrate_26species_scores.csv")
    df["grp_rank"] = df["taxon_group"].map({g: i for i, g in enumerate(GROUP_ORDER)})

    # Build deterministic species order grouped by vertebrate clade
    sp_df = (
        df[["akap7_key", "common_name", "taxon_group", "grp_rank"]]
        .drop_duplicates()
        .sort_values(["grp_rank", "common_name"])
        .reset_index(drop=True)
    )
    sp_order = sp_df["akap7_key"].tolist()
    sp_labels = sp_df["common_name"].tolist()
    sp_colors = [GROUP_COLORS[g] for g in sp_df["taxon_group"]]
    n_sp = len(sp_order)

    clades = [
        ("RVBG", "RVB/G (split 20|8, L=102)\nPan-amniote rewind (p<0.05)"),
        ("Embeco", "Embeco (split 31|24, L=168)\n6/6 Rodents ranked #1–#6 (NS)"),
        ("RVA", "RVA (split 32|2, L=131)\nBirds top-ranked, flat after bal."),
        ("ToV", "ToV (split 14|4, L=134)\nHigh mammal raw ID, Δb flat"),
        ("Merbeco", "Merbeco (split 19|8, L=163)\nDeep 1D sequence saturation"),
    ]

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 5, figsize=(21, 11.2), sharey=True, gridspec_kw={"height_ratios": [1.0, 1.0], "wspace": 0.14, "hspace": 0.24})

    y_pos = np.arange(n_sp)[::-1]

    # Visual divider horizontal lines between macro vertebrate classes
    grp_list = sp_df["taxon_group"].tolist()
    macro_list = []
    for g in grp_list:
        if g.startswith("Rodentia"): macro_list.append("Rodent")
        elif g in ("Primate", "Chiroptera", "Eulipotyphla"): macro_list.append("OtherMam")
        elif g in ("Perissodactyla", "Artiodactyla"): macro_list.append("Ungulate")
        elif g.startswith("Aves"): macro_list.append("Bird")
        else: macro_list.append("Reptile")
    dividers = [y_pos[i] - 0.5 for i in range(n_sp - 1) if macro_list[i] != macro_list[i + 1]]

    for col_i, (clade, ctitle) in enumerate(clades):
        sub = df[df["clade"] == clade].set_index("akap7_key").loc[sp_order]

        # Row 0: Blind N1 AWP %ID vs Balanced Extant %ID (dumbbell!)
        ax0 = axes[0, col_i]
        for d in dividers:
            ax0.axhline(d, color="#CBD5E1", lw=0.7, ls="--", zorder=0)
        for yi, (_, r), col in zip(y_pos, sub.iterrows(), sp_colors):
            x_ext = r["Extant_bal_id_pct"]
            x_n1 = r["N1_AWP_id_pct"]
            ax0.plot([x_ext, x_n1], [yi, yi], color=col, lw=1.6, alpha=0.65, zorder=2)
            ax0.scatter(x_ext, yi, color="#94A3B8", s=24, marker="o", zorder=3, edgecolors="#475569", linewidths=0.5)
            ax0.scatter(x_n1, yi, color=col, s=34, marker="D", zorder=4, edgecolors="#0F172A", linewidths=0.5)
        ax0.set_title(ctitle, fontsize=10.5, fontweight="bold", pad=8)
        ax0.set_xlabel("3D-Matched AWP %ID (circle: Extant, diamond: Blind N1)", fontsize=8.4)
        ax0.grid(axis="x", color="#E2E8F0", lw=0.6, zorder=0)
        ax0.set_xlim(11.5, 24.0)

        # Row 1: Sister-balanced Δb AWP E[BLOSUM62] + 95% CI
        ax1 = axes[1, col_i]
        for d in dividers:
            ax1.axhline(d, color="#CBD5E1", lw=0.7, ls="--", zorder=0)
        ax1.axvline(0.0, color="#334155", lw=1.2, ls="-", zorder=1)
        for yi, (_, r), col in zip(y_pos, sub.iterrows(), sp_colors):
            val = r["delta_AWP_B62_bal"]
            lo = r["ci95_lo_AWP_B62_bal"]
            hi = r["ci95_hi_AWP_B62_bal"]
            pval = r["p_AWP_B62_bal"]
            sig = pval < 0.05
            ax1.plot([lo, hi], [yi, yi], color=col, lw=1.8 if sig else 1.1, alpha=0.9 if sig else 0.45, zorder=2)
            ax1.scatter(val, yi, color=col, s=46 if sig else 26, marker="o", zorder=4, edgecolors="#0F172A" if sig else "none", linewidths=0.9)
            if sig:
                ax1.text(hi + 0.012, yi, "*", va="center", ha="left", fontsize=11, fontweight="bold", color="#B91C1C")
        ax1.set_xlabel("Sister-Balanced Δb AWP E[BLOSUM62] (95% CI)", fontsize=8.8)
        ax1.grid(axis="x", color="#E2E8F0", lw=0.6, zorder=0)
        ax1.set_xlim(-0.24, 0.34)

    for r_i in range(2):
        axes[r_i, 0].set_yticks(y_pos)
        axes[r_i, 0].set_yticklabels(sp_labels, fontsize=8.4)
        axes[r_i, 0].set_ylim(-0.8, n_sp - 0.2)

    axes[0, 0].set_ylabel("Panel A — Absolute Similarity to Host AKAP7", fontsize=10, fontweight="bold", labelpad=8)
    axes[1, 0].set_ylabel("Panel B — Blind Ancestral Rewind (Δb = N1 − Extant)", fontsize=10, fontweight="bold", labelpad=8)

    # Legend strip at top
    handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8, label=lbl) for lbl, c in MACRO_LEGEND]
    handles.append(plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#B91C1C", markersize=11, label="Two-sided bootstrap p < 0.05"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.965), ncol=6, frameon=False, fontsize=9.2)

    fig.suptitle(
        "[WS2-F3] Expanded Pan-Vertebrate & Reservoir-Matched Track III Audit (26 Vertebrate AKAP7s × 5 Blind Viral-Only Clades, 5JJ2 <5.0 Å 3D Map)",
        fontsize=12.8, fontweight="bold", y=0.992,
    )

    out_png = EXP_DIR / "fig_ws2_pan_vertebrate_26species_track3.png"
    out_svg = EXP_DIR / "fig_ws2_pan_vertebrate_26species_track3.svg"
    fig.savefig(out_png, dpi=220, bbox_inches="tight", facecolor="white")
    fig.savefig(out_svg, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {out_png} & {out_svg}")


if __name__ == "__main__":
    main()
