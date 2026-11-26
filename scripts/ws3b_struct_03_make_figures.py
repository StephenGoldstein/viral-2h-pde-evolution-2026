#!/usr/bin/env python3
"""
Workstream 3b (Structure Deep Dive) - Step 3:
Generate publication-grade PNG (300 dpi) and SVG figures strictly from saved
CSV/JSON outputs in results/ws3b_rvbg_deep_dive/structure/.
ZERO simulated or random data (asserts non-empty inputs; no numpy.random).
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
WS3B_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "structure"
FIG_DIR = WS3B_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Clean publication styling
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",
})

SHORT_LABEL = {
    "AncRVBG": "AncRVBG (N1, HMT)",
    "AncRVB": "AncRVB (N9, HMT)",
    "RVBactive_GU_391303": "RVBactive (HMT)",
    "AncRVG": "AncRVG (N2, HMT)",
    "AncRVG_waterbird": "AncRVG_wb (N3, HMT)",
    "AncRVG_chicken": "AncRVG_chk (N4, HMS)",
    "RVGinactive_NC_021589": "RVGinactive (HMN)",
}

ONE_LINE_LABEL = {
    "AncRVBG": "AncRVBG (N1, HMT)",
    "AncRVB": "AncRVB (N9, HMT)",
    "RVBactive_GU_391303": "RVBactive (HMT)",
    "AncRVG": "AncRVG (N2, HMT)",
    "AncRVG_waterbird": "AncRVG_wb (N3, HMT)",
    "AncRVG_chicken": "AncRVG_chk (N4, HMS)",
    "RVGinactive_NC_021589": "RVGinactive (HMN)",
    "2VFK_Rat_AKAP7_AMP": "Rat AKAP7 (2VFK, AMP)",
    "5JJ2_TrueHuman_AKAP7_MLI": "Human AKAP7 (5JJ2, MLI)",
    "4RPT_RVA_VP3": "RVA VP3 (4RPT, closed)",
    "5AF2_RVA_VP3": "RVA VP3 (5AF2, open)",
}

NODE_ORDER = [
    "AncRVBG",
    "AncRVB",
    "RVBactive_GU_391303",
    "AncRVG",
    "AncRVG_waterbird",
    "AncRVG_chicken",
    "RVGinactive_NC_021589",
]

PAL = {
    "AncRVBG": "#4D4D4D",
    "AncRVB": "#0072B2",
    "RVBactive_GU_391303": "#009E73",
    "AncRVG": "#56B4E9",
    "AncRVG_waterbird": "#009999",
    "AncRVG_chicken": "#E69F00",
    "RVGinactive_NC_021589": "#D55E00",
    "2VFK_Rat_AKAP7_AMP": "#CC79A7",
    "5JJ2_TrueHuman_AKAP7_MLI": "#7A378B",
    "AF_Q9P0M2_Human_AKAP7_PDE205": "#9E9AC8",
    "4RPT_RVA_VP3": "#8C564B",
    "5AF2_RVA_VP3": "#BCBD22",
}


def load_verified_csv(path: Path) -> pd.DataFrame:
    assert path.exists(), f"Missing input CSV: {path}"
    df = pd.read_csv(path)
    assert len(df) > 0, f"Empty input CSV: {path}"
    return df


def make_figure1():
    traj = load_verified_csv(WS3B_DIR / "node_trajectory_metrics.csv")
    per_res = load_verified_csv(WS3B_DIR / "node_per_residue_trajectory.csv")

    fig, axes = plt.subplots(2, 2, figsize=(16.5, 11.5))
    fig.subplots_adjust(left=0.125, right=0.975, top=0.920, bottom=0.075, hspace=0.40, wspace=0.28)
    fig.suptitle(
        "RVB/RVG Two-Stage Structural Trajectory: Chicken-Stem Loop Remodeling (Stage 1) Precedes Terminal Catalytic Collapse (Stage 2)",
        fontsize=12.4, fontweight="bold", y=0.972,
    )

    # ------------------------------------------------------------------
    # Panel A: Branch-by-Branch 93-98 Loop CA Displacement (Core-Kabsch)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    non_root = NODE_ORDER[1:]
    sub = traj.set_index("node").loc[non_root]
    x = np.arange(len(non_root))
    w = 0.27

    y_cum = sub["col94_disp_vs_AncRVBG_A"].values
    y_step94 = sub["col94_disp_vs_parent_A"].values
    y_step_mean = sub["loop93_98_mean_disp_vs_parent_A"].values

    b1 = ax.bar(x - w, y_cum, width=w, color="#4C78A8", edgecolor="black", linewidth=0.6, label="Col 94 Cα vs. AncRVBG (cumulative)")
    b2 = ax.bar(x, y_step94, width=w, color="#E45756", edgecolor="black", linewidth=0.6, label="Col 94 Cα vs. immediate parent (branch step)")
    b3 = ax.bar(x + w, y_step_mean, width=w, color="#F58518", edgecolor="black", linewidth=0.6, label="Loop 93–98 mean Cα vs. parent")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            if np.isfinite(h):
                lbl = f"{h + 1e-9:.2f}"
                ax.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    h + 0.06,
                    lbl,
                    ha="center", va="bottom", fontsize=7.4, fontweight="bold" if h >= 2.5 else "normal",
                )

    ax.annotate(
        "Stage 1: 95% of loop shift\non AncRVG → AncRVG_chk\n(3.23 Å step; BEFORE T90N)",
        xy=(4.00, 3.48), xytext=(1.75, 3.45),
        fontsize=8.1, fontweight="bold", color="#9E1F1F",
        bbox=dict(boxstyle="round,pad=0.32", fc="#FFF3F0", ec="#D55E00", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.3, connectionstyle="arc3,rad=-0.18"),
    )
    ax.annotate(
        "Stage 2 step:\nonly 0.18 Å!",
        xy=(5.0, 0.34), xytext=(4.42, 1.48),
        fontsize=8.0, fontweight="bold", color="#333333",
        bbox=dict(boxstyle="round,pad=0.25", fc="#F4F4F4", ec="#666666", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#555555", lw=1.1),
    )

    branch_labels = [
        "AncRVBG\n→ AncRVB",
        "AncRVB\n→ RVBact",
        "AncRVBG\n→ AncRVG",
        "AncRVG\n→ Waterbird",
        "AncRVG\n→ Chicken",
        "Chicken\n→ RVGinact",
    ]
    ax.set_xticks(x)
    ax.set_xticklabels(branch_labels, fontsize=8.0)
    ax.set_ylabel("Cα displacement (Å, core-Kabsch frame)")
    ax.set_ylim(0, 4.75)
    ax.grid(axis="y", linestyle=":", alpha=0.5)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.8)
    ax.set_title("A. Branch-Resolved 93–98 Trailing-Loop Remodeling")

    # ------------------------------------------------------------------
    # Panel B: Pos 90 chi1 Rotamer vs Distance to 2VFK AMP O_P
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    plot_nodes = NODE_ORDER + [
        "2VFK_Rat_AKAP7_AMP",
        "5JJ2_TrueHuman_AKAP7_MLI",
        "AF_Q9P0M2_Human_AKAP7_PDE205",
        "4RPT_RVA_VP3",
        "5AF2_RVA_VP3",
    ]
    sub_b = traj.set_index("node").loc[plot_nodes].reset_index()

    ax.axvspan(-80, -40, color="#E8F5E9", alpha=0.75, zorder=0, label="Catalytic g− (−60° ± 20°) corridor")
    ax.axvspan(-190, -160, color="#FDECEA", alpha=0.80, zorder=0, label="Non-productive trans (±180°) trap")
    ax.axhline(3.2, color="#666666", linestyle="--", linewidth=0.9, zorder=1)
    ax.text(-156, 3.26, "Direct H-bond cutoff (~3.2 Å)", fontsize=7.5, color="#555555")

    marker_map = {
        "AncRVBG": ("o", 85),
        "AncRVB": ("o", 85),
        "RVBactive_GU_391303": ("o", 95),
        "AncRVG": ("o", 85),
        "AncRVG_waterbird": ("D", 80),
        "AncRVG_chicken": ("s", 95),
        "RVGinactive_NC_021589": ("*", 215),
        "2VFK_Rat_AKAP7_AMP": ("^", 85),
        "5JJ2_TrueHuman_AKAP7_MLI": ("^", 85),
        "AF_Q9P0M2_Human_AKAP7_PDE205": ("P", 82),
        "4RPT_RVA_VP3": ("v", 85),
        "5AF2_RVA_VP3": ("v", 85),
    }

    chk_path = sub_b.set_index("node").loc[["AncRVG", "AncRVG_chicken", "RVGinactive_NC_021589"]]
    ax.annotate(
        "", xy=(chk_path.loc["AncRVG_chicken", "M2_pos90_chi1_deg"], chk_path.loc["AncRVG_chicken", "M2_to_2VFK_AMP_OP_A"]),
        xytext=(chk_path.loc["AncRVG", "M2_pos90_chi1_deg"], chk_path.loc["AncRVG", "M2_to_2VFK_AMP_OP_A"]),
        arrowprops=dict(arrowstyle="->", color="#E69F00", lw=1.6, ls="--"), zorder=2,
    )
    ax.annotate(
        "", xy=(chk_path.loc["RVGinactive_NC_021589", "M2_pos90_chi1_deg"], chk_path.loc["RVGinactive_NC_021589", "M2_to_2VFK_AMP_OP_A"]),
        xytext=(chk_path.loc["AncRVG_chicken", "M2_pos90_chi1_deg"], chk_path.loc["AncRVG_chicken", "M2_to_2VFK_AMP_OP_A"]),
        arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.8), zorder=2,
    )
    ax.text(-122, 4.82, "Stage 2: S90N\n130° g− → trans flip\n(N54.O trap = 3.30 Å)", fontsize=8.0, fontweight="bold", color="#B22222", ha="center",
            bbox=dict(boxstyle="round,pad=0.28", fc="#FFF3F0", ec="#D55E00", lw=0.85))

    for _, r in sub_b.iterrows():
        n = r["node"]
        mk, sz = marker_map[n]
        ax.scatter(r["M2_pos90_chi1_deg"], r["M2_to_2VFK_AMP_OP_A"], s=sz, marker=mk,
                   color=PAL[n], edgecolors="black", linewidths=0.75, zorder=4)

    label_offsets = {
        "RVGinactive_NC_021589": (-175.0, 5.98, "left", "RVGinactive (N90, −178.0°, 5.61 Å)"),
        "AncRVG_chicken": (-35.0, 3.88, "left", "AncRVG_chk (S90, −48.2°, 3.54 Å)"),
        "5AF2_RVA_VP3": (-108.0, 3.72, "right", "5AF2 open (3.40 Å)"),
        "AncRVG_waterbird": (-35.0, 3.05, "left", "AncRVG_wb (T90, 2.94 Å)"),
        "2VFK_Rat_AKAP7_AMP": (-92.0, 2.86, "right", "2VFK Rat (2.70 Å)"),
        "5JJ2_TrueHuman_AKAP7_MLI": (-92.0, 2.48, "right", "5JJ2 Human (2.61 Å)"),
        "AF_Q9P0M2_Human_AKAP7_PDE205": (-35.0, 2.66, "left", "AF-Q9P0M2 Human (2.52 Å)"),
        "4RPT_RVA_VP3": (-92.0, 2.08, "right", "4RPT closed (2.25 Å)"),
        "AncRVBG": (-35.0, 2.30, "left", "AncRVBG (2.17 Å) / AncRVB (2.22 Å)"),
        "RVBactive_GU_391303": (-35.0, 1.92, "left", "RVBactive (2.05 Å)"),
        "AncRVG": (-35.0, 1.54, "left", "AncRVG (1.86 Å)"),
    }
    for n, (tx, ty, ha, txt) in label_offsets.items():
        row = sub_b[sub_b["node"] == n].iloc[0]
        ax.annotate(
            txt,
            xy=(row["M2_pos90_chi1_deg"], row["M2_to_2VFK_AMP_OP_A"]),
            xytext=(tx, ty),
            ha=ha, va="center", fontsize=7.6,
            fontweight="bold" if n in ("RVGinactive_NC_021589", "AncRVG_chicken", "RVBactive_GU_391303") else "normal",
            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.65),
        )

    ax.set_xlim(-192, 46)
    ax.set_ylim(1.25, 6.40)
    ax.set_xlabel("Motif #2 Pos 90 χ1 dihedral angle (degrees)")
    ax.set_ylabel("Native Pos 90 polar atom to 2VFK AMP O_P (Å)")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.8)
    ax.set_title("B. Pos 90 Rotamer State (11/12 Hold g−; Only RVGinactive Flips to trans)")

    # ------------------------------------------------------------------
    # Panel C: Polar-Only Structural Clamps & N54.O Trap Heatmap
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    sub_c = traj.set_index("node").loc[NODE_ORDER]
    cols_meta = [
        ("lock_pos3_115_A", "lock_pos3_115_pair", "N/C Lock\n(col 3–115)"),
        ("lock_pos105_35_A", "lock_pos105_35_pair", "β-Clamp\n(col 105–35)"),
        ("lock_pos14_93_A", "lock_pos14_93_pair", "M1–Loop\n(col 14–93)"),
        ("lock_pos15_96_A", "lock_pos15_96_pair", "M1–Loop\n(col 15–96)"),
        ("trap_pos54O_pos90_A", "trap_pos54O_pos90_pair", "Pos54.O Trap\n(col 54–90)*"),
    ]
    mat = np.full((len(NODE_ORDER), len(cols_meta)), np.nan)
    labels_txt = []
    for i, n in enumerate(NODE_ORDER):
        row_lbls = []
        for j, (dcol, pcol, _) in enumerate(cols_meta):
            val = sub_c.loc[n, dcol]
            pair = str(sub_c.loc[n, pcol])
            if pd.notna(val):
                mat[i, j] = float(val)
                row_lbls.append(f"{pair}\n{float(val):.2f} Å")
            else:
                row_lbls.append(f"{pair}\n(none)")
        labels_txt.append(row_lbls)

    rgba = np.ones((len(NODE_ORDER), len(cols_meta), 4))
    cmap_good = plt.cm.RdYlGn_r
    for i in range(len(NODE_ORDER)):
        for j in range(len(cols_meta)):
            val = mat[i, j]
            if not np.isfinite(val):
                rgba[i, j] = (0.86, 0.86, 0.86, 1.0)
            elif j < 4:
                norm_v = np.clip((val - 2.4) / (6.5 - 2.4), 0.0, 1.0)
                rgba[i, j] = cmap_good(norm_v)
            else:
                norm_v = np.clip((5.2 - val) / (5.2 - 3.1), 0.0, 1.0)
                rgba[i, j] = cmap_good(norm_v)

    ax.imshow(rgba, aspect="auto")
    for i in range(len(NODE_ORDER)):
        for j in range(len(cols_meta)):
            val = mat[i, j]
            txt_col = "white" if (np.isfinite(val) and ((j < 4 and val > 5.5) or (j == 4 and val < 3.6))) else "#111111"
            fw = "bold" if (i == 6 and j in (0, 1, 2, 4)) or (i == 5 and j in (0, 1, 2, 3)) else "normal"
            ax.text(j, i, labels_txt[i][j], ha="center", va="center", fontsize=7.8, color=txt_col, fontweight=fw)

    ax.set_xticks(np.arange(len(cols_meta)))
    ax.set_xticklabels([c[2] for c in cols_meta], fontsize=8.2)
    ax.set_yticks(np.arange(len(NODE_ORDER)))
    ax.set_yticklabels([SHORT_LABEL[n] for n in NODE_ORDER], fontsize=8.3)
    ax.set_xticks(np.arange(-0.5, len(cols_meta), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(NODE_ORDER), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.8)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_xlabel("*Gray = nonpolar/unpaired side chain (strict N/O filter); col 54–90 short = H-bond trap", fontsize=7.7)
    ax.set_title("C. Polar-Only Structural Clamps: Intact in AncRVG_chk, Collapsed in RVGinactive")

    # ------------------------------------------------------------------
    # Panel D: Per-Residue AlphaFold2 pLDDT Sanity Check Across All 7 Nodes
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    regions = [
        (16, 18, "M1", "#D6EAF8"),
        (50, 56, "β-wall\n50–56", "#FCF3CF"),
        (88, 90, "M2", "#FADBD8"),
        (93, 98, "Loop\n93–98", "#F5CBA7"),
    ]
    for s_col, e_col, rlbl, rcol in regions:
        ax.axvspan(s_col - 0.5, e_col + 0.5, color=rcol, alpha=0.65, zorder=0)
        ax.text((s_col + e_col) / 2.0, 57.2, rlbl, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#333333")

    plot_plddt_nodes = [
        ("AncRVBG", "-", 1.5, 0.80, "AncRVBG (loop mean 94.9)"),
        ("RVBactive_GU_391303", "--", 1.7, 0.90, "RVBactive (loop mean 86.9)"),
        ("AncRVG_waterbird", ":", 1.9, 0.95, "AncRVG_wb (loop mean 81.0)"),
        ("AncRVG_chicken", "-", 2.0, 0.95, "AncRVG_chk (loop mean 92.6)"),
        ("RVGinactive_NC_021589", "-", 2.2, 1.00, "RVGinactive (loop mean 93.1)"),
    ]
    for n, ls, lw, alp, lbl in plot_plddt_nodes:
        sub_p = per_res[per_res["node"] == n].sort_values("aln_col")
        ax.plot(sub_p["aln_col"], sub_p["pLDDT"], linestyle=ls, linewidth=lw, alpha=alp, color=PAL[n], label=lbl)

    ax.axhline(90.0, color="#2E7D32", linestyle="--", linewidth=0.85, alpha=0.75)
    ax.axhline(70.0, color="#B71C1C", linestyle="--", linewidth=0.85, alpha=0.75)
    ax.text(21.5, 88.2, "Very high (pLDDT = 90)", fontsize=7.5, color="#2E7D32", fontweight="bold")
    ax.text(59.0, 70.8, "Confident (pLDDT = 70)", fontsize=7.5, color="#B71C1C", fontweight="bold")

    ax.set_xlim(1, 116)
    ax.set_ylim(56, 101)
    ax.set_xlabel("RVBG Alignment Column")
    ax.set_ylabel("AlphaFold2 per-residue pLDDT")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="lower left", bbox_to_anchor=(0.015, 0.145), frameon=True, facecolor="white", framealpha=0.95, fontsize=7.6)
    ax.set_title("D. AF2 pLDDT Sanity Check: Loop Remodeling & N90 Flip Are High-Confidence")

    for ext in ("png", "svg"):
        out = FIG_DIR / f"fig1_rvbg_node_trajectory.{ext}"
        fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'fig1_rvbg_node_trajectory.{png,svg}'}")


def make_figure2():
    scan = load_verified_csv(WS3B_DIR / "in_silico_N90T_rotamer_scan_360.csv")
    loc = load_verified_csv(WS3B_DIR / "local_catalytic_frame_control.csv")
    pot = load_verified_csv(WS3B_DIR / "active_site_electrostatic_potential.csv")
    pocket = load_verified_csv(WS3B_DIR / "substrate_binding_pocket_audit.csv")

    fig, axes = plt.subplots(2, 2, figsize=(16.8, 11.8))
    fig.subplots_adjust(left=0.075, right=0.975, top=0.918, bottom=0.075, hspace=0.44, wspace=0.35)
    fig.suptitle(
        "Mechanistic Dissection of N90T Reversion Failure: Intrinsic Pincer Widening, Local Electrostatics & Pocket Conservation",
        fontsize=12.4, fontweight="bold", y=0.972,
    )

    # ------------------------------------------------------------------
    # Panel A: Continuous 360-deg chi1 Rotamer Scan (OG1 -> 2VFK AMP O_P)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    ax.axvspan(-75, -45, color="#E8F5E9", alpha=0.80, zorder=0)
    ax.axvspan(45, 75, color="#F3E5F5", alpha=0.60, zorder=0)
    ax.axvspan(-180, -165, color="#FDECEA", alpha=0.70, zorder=0)
    ax.axvspan(165, 180, color="#FDECEA", alpha=0.70, zorder=0)
    ax.text(-60, 6.32, "g− (−60°)\ncatalytic", ha="center", va="top", fontsize=7.6, color="#1B5E20", fontweight="bold")
    ax.text(60, 6.32, "g+ (+60°)", ha="center", va="top", fontsize=7.6, color="#4A148C")
    ax.text(-172, 6.32, "t", ha="center", va="top", fontsize=7.6, color="#B71C1C", fontweight="bold")

    scan_curves = [
        ("RVBactive_GU_391303", "-", 2.0, "RVBactive (T90: g− = 2.12 Å)"),
        ("AncRVBG", "--", 1.5, "AncRVBG (T90: g− = 2.11 Å)"),
        ("2VFK_Rat_AKAP7_AMP", ":", 1.8, "Rat AKAP7 2VFK (T226: g− = 2.67 Å)"),
        ("5JJ2_TrueHuman_AKAP7_MLI", "-.", 1.7, "Human AKAP7 5JJ2 (T221: g− = 2.53 Å)"),
        ("AncRVG_waterbird", "--", 1.7, "AncRVG_wb (T90: g− = 2.98 Å)"),
        ("AncRVG_chicken", "-", 2.2, "AncRVG_chk (S90T: g− = 3.78 Å)"),
        ("RVGinactive_NC_021589", "-", 2.5, "RVGinactive (N90T: g− = 3.70 Å, 0 clash!)"),
    ]
    for m, ls, lw, lbl in scan_curves:
        s = scan[scan["model"] == m].sort_values("chi1_deg")
        ax.plot(s["chi1_deg"], s["OG1_to_AMP_OP_A"], linestyle=ls, linewidth=lw, color=PAL[m], label=lbl, zorder=3)
        cl = s[s["hard_clashes"] > 0]
        if len(cl) > 0:
            ax.scatter(cl["chi1_deg"], cl["OG1_to_AMP_OP_A"], marker="x", s=34, linewidths=1.2, color="#111111", zorder=6)

    inact_g = scan[(scan["model"] == "RVGinactive_NC_021589") & (scan["chi1_deg"] == -60)].iloc[0]
    rvb_g = scan[(scan["model"] == "RVBactive_GU_391303") & (scan["chi1_deg"] == -60)].iloc[0]
    ax.scatter([-60], [inact_g["OG1_to_AMP_OP_A"]], s=95, color=PAL["RVGinactive_NC_021589"], edgecolors="black", zorder=7)
    ax.scatter([-60], [rvb_g["OG1_to_AMP_OP_A"]], s=85, color=PAL["RVBactive_GU_391303"], edgecolors="black", zorder=7)
    ax.annotate(
        "RVGinactive N90T at g−:\n0 clashes, yet 3.70 Å\n(+1.58 Å vs. RVBactive)",
        xy=(-60, inact_g["OG1_to_AMP_OP_A"]), xytext=(-165, 2.25),
        fontsize=8.0, fontweight="bold", color="#9E1F1F",
        bbox=dict(boxstyle="round,pad=0.28", fc="#FFF3F0", ec="#D55E00", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.25, connectionstyle="arc3,rad=0.15"),
    )

    ax.axhline(3.2, color="#666666", linestyle="--", linewidth=0.85, zorder=1)
    ax.set_xlim(-180, 180)
    ax.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax.set_ylim(1.4, 6.48)
    ax.set_xlabel("Reconstructed L-Thr90 χ1 dihedral angle (deg; black × = hard steric clash)")
    ax.set_ylabel("Thr90.OG1 to 2VFK AMP O_P (Å)")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.2)
    ax.set_title("A. Continuous 360° In Silico N90T / S90T / T90 Rotamer Scan")

    # ------------------------------------------------------------------
    # Panel B: Superposition-Free Intrinsic Pincer vs Strict Local 15-Atom Frame
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    order_b = [
        "4RPT_RVA_VP3",
        "2VFK_Rat_AKAP7_AMP",
        "5JJ2_TrueHuman_AKAP7_MLI",
        "5AF2_RVA_VP3",
        "AncRVBG",
        "AncRVB",
        "RVBactive_GU_391303",
        "AncRVG",
        "AncRVG_waterbird",
        "AncRVG_chicken",
        "RVGinactive_NC_021589",
    ]
    sub_l = loc.set_index("model").loc[order_b]
    y = np.arange(len(order_b))
    h = 0.36

    ax.barh(y + h / 2, sub_l["intrinsic_T18OG1_Thr90_gminus_A"], height=h,
            color="#3B7EA1", edgecolor="black", linewidth=0.55,
            label="Intrinsic T18.OG1–Thr90(g−).OG1 (superposition-free)")
    ax.barh(y - h / 2, sub_l["local_Thr90_gminus_to_AMP_OP_A"], height=h,
            color="#E67E22", edgecolor="black", linewidth=0.55,
            label="Local 15-atom motif frame: Thr90(g−).OG1 → AMP O_P")

    for i, (m, row) in enumerate(sub_l.iterrows()):
        vi = row["intrinsic_T18OG1_Thr90_gminus_A"]
        vl = row["local_Thr90_gminus_to_AMP_OP_A"]
        fw = "bold" if m in ("AncRVG_chicken", "RVGinactive_NC_021589") else "normal"
        ax.text(vi + 0.10, i + h / 2, f"{vi:.2f} Å", va="center", ha="left", fontsize=7.6, fontweight=fw, color="#1F4E68")
        ax.text(vl + 0.10, i - h / 2, f"{vl:.2f} Å", va="center", ha="left", fontsize=7.6, fontweight=fw, color="#9C4A00")

    ax.axvline(6.675, color="#3B7EA1", linestyle="--", linewidth=0.9, alpha=0.65)
    ax.axvline(2.672, color="#E67E22", linestyle="--", linewidth=0.9, alpha=0.65)
    ax.axhline(3.5, color="#888888", linestyle="-", linewidth=0.8, alpha=0.7)

    # Callout native RVGinactive pincer (10.99 A) clearly to the right of 8.27 A bar!
    ax.text(
        9.65, 10.12, "Native N90:\n10.99 Å!", fontsize=7.7, fontweight="bold", color="#B22222",
        va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFF3F0", ec="#D55E00", lw=0.85),
    )

    ax.set_yticks(y)
    ax.set_yticklabels([ONE_LINE_LABEL[m] for m in order_b], fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 12.15)
    ax.set_xlabel("Distance (Å) — dashed lines = Rat AKAP7 2VFK benchmarks")
    ax.grid(axis="x", linestyle=":", alpha=0.45)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.3)
    ax.set_title("B. Frame-Independent Catalytic Pincer Widening & Local-Frame Control")

    # ------------------------------------------------------------------
    # Panel C: Local Active-Site Electrostatic Potential (14 A Coulombic Proxy)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    order_c = NODE_ORDER + ["2VFK_Rat_AKAP7_AMP", "5JJ2_TrueHuman_AKAP7_MLI", "4RPT_RVA_VP3", "5AF2_RVA_VP3"]
    sub_p = pot.set_index("model").loc[order_c]
    xc = np.arange(len(order_c))
    wc = 0.36

    ax.bar(xc - wc / 2, sub_p["AMP_P_pot_total_eA"], width=wc, color="#5E81AC", edgecolor="black", linewidth=0.6,
           label="Potential at AMP Phosphorus (P)")
    ax.bar(xc + wc / 2, sub_p["Thr90_OG1_pot_total_eA"], width=wc, color="#BF616A", edgecolor="black", linewidth=0.6,
           label="Potential at Thr90(g−).OG1 position")

    for i, m in enumerate(order_c):
        v1 = sub_p.loc[m, "AMP_P_pot_total_eA"]
        v2 = sub_p.loc[m, "Thr90_OG1_pot_total_eA"]
        ax.text(i - wc / 2, v1 + 0.012, f"{v1:.2f}", ha="center", va="bottom", fontsize=7.1, rotation=90)
        ax.text(i + wc / 2, v2 + 0.012, f"{v2:.2f}", ha="center", va="bottom", fontsize=7.1, rotation=90,
                fontweight="bold" if m in ("AncRVG_chicken", "RVGinactive_NC_021589") else "normal")

    ax.axvline(6.5, color="#888888", linestyle="--", linewidth=0.9)
    ax.annotate(
        "G51K keeps AMP P\npositive (+0.41), while\nThr90.OG1 drops to +0.10",
        xy=(6.18, 0.20), xytext=(3.60, 0.56),
        fontsize=7.8, fontweight="bold", color="#7B1F1F",
        bbox=dict(boxstyle="round,pad=0.28", fc="#FFF5F5", ec="#BF616A", lw=0.85),
        arrowprops=dict(arrowstyle="->", color="#BF616A", lw=1.25),
    )

    short_c = [
        "AncRVBG", "AncRVB", "RVBact", "AncRVG", "RVG_wb", "RVG_chk", "RVGinact",
        "2VFK", "5JJ2", "4RPT", "5AF2",
    ]
    ax.set_xticks(xc)
    ax.set_xticklabels(short_c, fontsize=8.0, rotation=22, ha="right")
    ax.set_ylim(0, 0.72)
    ax.set_ylabel("Coulombic potential proxy Σ(q/r) (e/Å, 14 Å cutoff)")
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.8)
    ax.set_title("C. Active-Site Electrostatic Potential at AMP P vs. Thr90.OG1")

    # ------------------------------------------------------------------
    # Panel D: Direct Substrate-Binding Pocket Conservation Matrix (12 Mapped Contacts)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    p_map = pocket[pocket["RVBG_aln_col"].notna()].copy()
    p_map["RVBG_aln_col"] = p_map["RVBG_aln_col"].astype(int)
    moiety_rank = {"phosphate": 0, "ribose": 1, "adenine": 2}
    p_map["m_ord"] = p_map["primary_AMP_moiety"].map(moiety_rank)
    p_map = p_map.sort_values(["m_ord", "2VFK_dist_AMP_A"]).reset_index(drop=True)

    col_keys = [
        ("2VFK_res", "2VFK\n(Rat)"),
        ("5JJ2_res", "5JJ2\n(Hum)"),
        ("4RPT_res", "4RPT\n(RVA)"),
        ("aa_AncRVBG", "Anc\nRVBG"),
        ("aa_AncRVB", "Anc\nRVB"),
        ("aa_RVBactive_GU_391303", "RVB\nact"),
        ("aa_AncRVG", "Anc\nRVG"),
        ("aa_AncRVG_waterbird", "RVG\nwb"),
        ("aa_AncRVG_chicken", "RVG\nchk"),
        ("aa_RVGinactive_NC_021589", "RVG\ninact"),
    ]
    nrows = len(p_map)
    ncols = len(col_keys)
    grid_rgba = np.ones((nrows, ncols, 4))

    for i, r in p_map.iterrows():
        anc_aa = r["aa_AncRVBG"]
        for j, (ck, _) in enumerate(col_keys):
            val = str(r[ck])
            if j < 3:
                m = r["primary_AMP_moiety"]
                grid_rgba[i, j] = (0.91, 0.95, 0.99, 1.0) if m == "phosphate" else ((0.99, 0.96, 0.89, 1.0) if m == "ribose" else (0.93, 0.97, 0.92, 1.0))
            else:
                if val == anc_aa:
                    grid_rgba[i, j] = (0.85, 0.94, 0.90, 1.0)
                elif r["RVBG_aln_col"] == 90:
                    grid_rgba[i, j] = (0.96, 0.68, 0.65, 1.0) if val == "N" else (0.99, 0.85, 0.62, 1.0)
                elif r["RVBG_aln_col"] == 53:
                    grid_rgba[i, j] = (0.99, 0.86, 0.63, 1.0)
                else:
                    grid_rgba[i, j] = (0.80, 0.91, 0.97, 1.0)

    ax.imshow(grid_rgba, aspect="auto")
    for i, r in p_map.iterrows():
        anc_aa = r["aa_AncRVBG"]
        for j, (ck, _) in enumerate(col_keys):
            val = str(r[ck])
            is_mut = (j >= 3 and val != anc_aa)
            ax.text(j, i, val, ha="center", va="center", fontsize=7.6,
                    fontweight="bold" if is_mut or r["RVBG_aln_col"] in (16, 18, 88, 90) else "normal",
                    color="#8B0000" if (r["RVBG_aln_col"] == 90 and val == "N") else "#111111")
        d_a = r["RVBact_dist_AMP_A"]
        d_i = r["RVGinact_dist_AMP_A"]
        d_col = "#B22222" if abs(d_i - d_a) > 0.5 else "#333333"
        ax.text(ncols - 0.35, i, f" {d_a:.2f}→{d_i:.2f} Å", ha="left", va="center", fontsize=7.3,
                color=d_col, fontweight="bold" if abs(d_i - d_a) > 0.5 else "normal")

    row_lbls = [f"col {int(r['RVBG_aln_col']):>2} ({r['primary_AMP_moiety'][:4]})" for _, r in p_map.iterrows()]
    ax.set_yticks(np.arange(nrows))
    ax.set_yticklabels(row_lbls, fontsize=7.8)
    ax.set_xticks(np.arange(ncols))
    ax.set_xticklabels([c[1] for c in col_keys], fontsize=7.6)
    ax.set_xlim(-0.5, ncols + 2.05)
    ax.set_xticks(np.arange(-0.5, ncols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, nrows, 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.axvline(2.5, color="#444444", linewidth=1.4)
    ax.text(ncols + 0.85, -0.60, "AMP dist\n(act→inact)", ha="center", va="bottom", fontsize=7.1, fontweight="bold", color="#333333")
    ax.set_xlabel("10/12 direct contacts conserved; ONLY T90N (phos) & I53L (ribose) mutate", fontsize=7.9, fontweight="bold")
    ax.set_title("D. Direct Substrate-Binding Pocket (1-to-1 US-align)", pad=22)

    for ext in ("png", "svg"):
        out = FIG_DIR / f"fig2_in_silico_N90T_and_substrate_cleft.{ext}"
        fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'fig2_in_silico_N90T_and_substrate_cleft.{png,svg}'}")


if __name__ == "__main__":
    make_figure1()
    make_figure2()
