#!/usr/bin/env python3
"""
Render Publication Supplemental Figure S9 (FigS9_WS4_Motif_Geometry_Audit.png, 300 DPI)
in dual Reference (output/publication_figures/) and Clean Editable
(output/publication_figures/editable/) versions.

Two-panel quantitative structural audit supporting Main Figure 5 (Findings 5-6):
  - Panel A: Backbone (phi, psi) Ramachandran audit of the obligate positive-phi
             (R/Q)xxG helix-ending turn (pos 4) and R-loop hinge (pos 2) across
             8 experimental structures (filled, 6O6B deduplicated to n_unique=1)
             and 23 five-model AF3 ensembles (open).
  - Panel B: Experimental vs. AF3-predicted upstream-to-R-loop heavy-atom H-bond
             distances (omitting truncated RVB/G 3D confirmation; noting ligand-free
             4Z5V disorder, 4YE2:A 3.10 A / B=67 A^2, and truncation collapse).

Ruthless house style (enforced by scripts/pub_style_audit.py):
  - 100% empirical data loaded programmatically from results/ws4_motif_coevolution/
  - ZERO random / np.random imports or calls
  - Arial font ONLY, strict minimum fontsize >= 11.8 pt everywhere
  - ZERO AI text boxes (bbox= banned), borderless legends (frameon=False)
  - Refined light line weights (lw <= 2.2 pt), centered concise panel titles
"""

import os
import sys

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pub_style import (
    BG_WHITE,
    INK,
    INK_BLACK,
    INK_SUB,
    PALETTE,
    SHADE_GREEN,
    apply_pub_style,
    clean_ax,
    save_pub_fig,
)

OUT_DIR = "output/publication_figures"
EDIT_DIR = os.path.join(OUT_DIR, "editable")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(EDIT_DIR, exist_ok=True)

STR_DIR = "results/ws4_motif_coevolution/struct"


def wrap_psi(psi_val: float) -> float:
    """Wrap psi < -120 deg by +360 deg so the closed +phi mirror-beta basin stays intact."""
    return psi_val + 360.0 if psi_val < -120.0 else psi_val


def build_panel_a(ax, editable=False):
    """Panel A: Obligate positive-phi Ramachandran geometry (Experimental vs AF3)."""
    ram = pd.read_csv(os.path.join(STR_DIR, "ramachandran_audit.csv"))

    # Deduplicate D2-symmetric 6O6B to n_unique=1 (Chain A)
    exp_df = ram[ram["source_type"] == "EXPERIMENTAL"].copy()
    exp_df = exp_df[~((exp_df["structure_id"] == "6O6B") & (exp_df["chain_or_ensemble"] != "Chain_A"))]
    af3_df = ram[ram["source_type"] == "AF3_ENSEMBLE"].copy()

    def clade_col(clade_str):
        c = str(clade_str)
        if "AKAP7" in c:
            return PALETTE["AKAP7"]
        if "Embeco" in c:
            return PALETTE["Embeco"]
        if "alphaCoV" in c:
            return PALETTE["AlphaCoV"]
        if "Toro" in c:
            return PALETTE["ToV"]
        if "RVA" in c:
            return PALETTE["RVA"]
        if "RVB" in c or "RVG" in c:
            return PALETTE["RVBG"]
        if "Sobeco" in c:
            return PALETTE["Sobecovirus"]
        if "Merbeco" in c:
            return PALETTE["Merbeco"]
        return INK_BLACK

    ax.axvspan(0.0, 145.0, color=SHADE_GREEN, alpha=0.55, zorder=0)
    ax.axvline(0.0, color=INK_BLACK, ls="--", lw=1.25, zorder=1)
    ax.axhline(180.0, color="#6B7280", ls=":", lw=0.95, zorder=1)

    for _, r in af3_df.iterrows():
        col = clade_col(r["clade"])
        if pd.notna(r["ccap_phi_mean"]) and pd.notna(r["ccap_psi_mean"]):
            ax.scatter(
                [float(r["ccap_phi_mean"])],
                [wrap_psi(float(r["ccap_psi_mean"]))],
                s=68, marker="o", facecolors="none", edgecolors=col, linewidths=1.55, zorder=3,
            )
        if pd.notna(r["rhinge_phi_mean"]) and pd.notna(r["rhinge_psi_mean"]):
            ax.scatter(
                [float(r["rhinge_phi_mean"])],
                [wrap_psi(float(r["rhinge_psi_mean"]))],
                s=68, marker="D", facecolors="none", edgecolors=col, linewidths=1.55, zorder=3,
            )

    for _, r in exp_df.iterrows():
        col = clade_col(r["clade"])
        if pd.notna(r["ccap_phi_mean"]) and pd.notna(r["ccap_psi_mean"]):
            ax.scatter(
                [float(r["ccap_phi_mean"])],
                [wrap_psi(float(r["ccap_psi_mean"]))],
                s=82, marker="o", color=col, edgecolor=INK_BLACK, lw=0.95, zorder=5,
            )
        if pd.notna(r["rhinge_phi_mean"]) and pd.notna(r["rhinge_psi_mean"]):
            ax.scatter(
                [float(r["rhinge_phi_mean"])],
                [wrap_psi(float(r["rhinge_psi_mean"]))],
                s=82, marker="D", color=col, edgecolor=INK_BLACK, lw=0.95, zorder=5,
            )

    r_4ye2b = exp_df[(exp_df["structure_id"] == "4YE2") & (exp_df["chain_or_ensemble"] == "Chain_B")].iloc[0]
    r_4ye2a = exp_df[(exp_df["structure_id"] == "4YE2") & (exp_df["chain_or_ensemble"] == "Chain_A")].iloc[0]
    r_6o6b = exp_df[exp_df["structure_id"] == "6O6B"].iloc[0]
    r_4z5va = exp_df[(exp_df["structure_id"] == "4Z5V") & (exp_df["chain_or_ensemble"] == "Chain_A")].iloc[0]
    rva_exp = exp_df[exp_df["clade"] == "RVA"]
    q785_min = float(rva_exp["ccap_phi_mean"].min())
    q785_max = float(rva_exp["ccap_phi_mean"].max())

    ax.annotate(
        "",
        xy=(float(r_6o6b["rhinge_phi_mean"]) - 6.0, wrap_psi(float(r_6o6b["rhinge_psi_mean"])) - 3.0),
        xytext=(float(r_4ye2b["rhinge_phi_mean"]) + 7.0, wrap_psi(float(r_4ye2b["rhinge_psi_mean"])) + 4.0),
        arrowprops=dict(
            arrowstyle="-|>",
            color=PALETTE["RVA"],
            lw=1.75,
            connectionstyle="arc3,rad=-0.18",
        ),
        zorder=4,
    )

    if not editable:
        ax.text(
            6.0, -118.0, "Obligate +φ\nbasin",
            ha="left", va="bottom", fontsize=12.4, fontweight="bold", color="#047857", linespacing=1.02,
        )
        ax.annotate(
            "RVB/G Q80 (−φ)\n& Merbeco N/H",
            xy=(-84.0, 100.0),
            xytext=(-118.0, 38.0),
            ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["RVBG"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["RVBG"], lw=1.25, shrinkA=2, shrinkB=5),
        )
        ax.annotate(
            f"RVA Q785\n(+{q785_min:.0f}°..+{q785_max:.0f}°)",
            xy=(float(rva_exp["ccap_phi_mean"].min()) - 2.0, 38.0),
            xytext=(-118.0, -68.0),
            ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["RVA"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["RVA"], lw=1.25, shrinkA=2, shrinkB=5),
        )
        ax.annotate(
            "Helix turn G\n(+69°..+100°)",
            xy=(94.0, 7.0),
            xytext=(131.0, -56.0),
            ha="right", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["AKAP7"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["AKAP7"], lw=1.25, shrinkA=2, shrinkB=6),
        )
        ax.annotate(
            f"MHV D118 (+{float(r_4z5va['rhinge_phi_mean']):.0f}°)",
            xy=(float(r_4z5va["rhinge_phi_mean"]) - 2.0, wrap_psi(float(r_4z5va["rhinge_psi_mean"])) + 4.0),
            xytext=(-118.0, 218.0),
            ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["Embeco"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["Embeco"], lw=1.25, shrinkA=2, shrinkB=5),
        )
        ax.annotate(
            f"4YE2:B (SO4, {float(r_4ye2b['rhinge_phi_mean']):.0f}°)",
            xy=(float(r_4ye2b["rhinge_phi_mean"]), wrap_psi(float(r_4ye2b["rhinge_psi_mean"])) + 4.0),
            xytext=(-118.0, 180.0),
            ha="left", va="center", fontsize=12.4, fontweight="bold", color=PALETTE["RVA"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["RVA"], lw=1.25, shrinkA=2, shrinkB=5),
        )
        ax.annotate(
            f"6O6B / 4YE2:A\n(A2P, +{float(r_6o6b['rhinge_phi_mean']):.0f}°..+{float(r_4ye2a['rhinge_phi_mean']):.0f}°)",
            xy=(float(r_4ye2a["rhinge_phi_mean"]), wrap_psi(float(r_4ye2a["rhinge_psi_mean"])) - 5.0),
            xytext=(131.0, 96.0),
            ha="right", va="center", fontsize=12.2, fontweight="bold", color=PALETTE["RVA"],
            arrowprops=dict(arrowstyle="-|>", color=PALETTE["RVA"], lw=1.25, shrinkA=2, shrinkB=5),
        )
        ax.text(
            6.0, 132.0, "Ligand-gated\nhinge flip",
            ha="center", va="center", fontsize=12.2, fontweight="bold", color=PALETTE["RVA"], linespacing=1.02,
        )

        ax.set_xlabel("Backbone φ (°)", fontsize=14.2, fontweight="bold", color=INK_BLACK)
        ax.set_ylabel("Backbone ψ (°, wrapped)", fontsize=14.2, fontweight="bold", color=INK_BLACK)
        ax.set_title("Obligate Positive-φ Backbone Geometry", loc="center", fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=12)

        leg_handles = [
            plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=INK_BLACK, markeredgecolor=INK_BLACK, markersize=8.0, label="Exp. helix turn"),
            plt.Line2D([0], [0], marker="D", color="none", markerfacecolor=INK_BLACK, markeredgecolor=INK_BLACK, markersize=7.5, label="Exp. R-hinge"),
            plt.Line2D([0], [0], marker="o", color="none", markerfacecolor="none", markeredgecolor=INK_BLACK, markeredgewidth=1.5, markersize=8.0, label="AF3 helix turn"),
            plt.Line2D([0], [0], marker="D", color="none", markerfacecolor="none", markeredgecolor=INK_BLACK, markeredgewidth=1.5, markersize=7.5, label="AF3 R-hinge"),
        ]
        ax.legend(
            handles=leg_handles, loc="upper center", bbox_to_anchor=(0.48, -0.145),
            ncol=2, frameon=False, fontsize=12.4, columnspacing=1.2, handletextpad=0.4,
        )

    ax.set_xlim(-124, 136)
    ax.set_ylim(-126, 234)
    ax.set_xticks([-120, -60, 0, 60, 120])
    ax.set_yticks([-120, -60, 0, 60, 120, 180])
    if editable:
        ax.set_xticklabels([""] * 5)
        ax.set_yticklabels([""] * 6)
    else:
        ax.set_yticklabels(["−120", "−60", "0", "+60", "+120", "±180"])
    ax.tick_params(axis="both", labelsize=13.0)
    clean_ax(ax)


def build_panel_b(ax, editable=False):
    """Panel B: Experimental vs AF3-predicted upstream-to-R-loop H-bond distances."""
    exp = pd.read_csv(os.path.join(STR_DIR, "upstream_rloop_experimental.csv"))
    af3 = pd.read_csv(os.path.join(STR_DIR, "upstream_rloop_af3_ensembles.csv")).set_index("ensemble_id")

    def get_exp_row(sid, ch="A"):
        return exp[(exp["structure_id"] == sid) & (exp["chain"] == ch)].iloc[0]

    C_TYR = ("#1E293B", "s")
    C_U3N = ("#1D4ED8", "o")
    C_U2O = ("#047857", "^")
    C_U2S = ("#DC2626", "D")

    sob_core_occ = str(af3.loc["px207553_sobeco_core_amp", "u3N_rl2O_occ"])
    ancrva_occ = str(af3.loc["ancrva_viralonly_amp", "u2O_rl3SC_occ"])
    merb_occ = str(af3.loc["ancmerbeco_fl_amp", "u3N_rl2O_occ"])

    rows_spec = [
        ("EXP", "5JJ2", "A", "AKAP7 5JJ2 (1.25 Å)"),
        ("EXP", "2VFK", "A", "AKAP7 2VFK (1.50 Å)"),
        ("EXP", "4RPT", "A", "RVA 4RPT:A (1.35 Å)"),
        ("EXP", "6O6B", "A", "RVA 6O6B (2.70 Å EM)"),
        ("EXP", "4YE2", "A", "RVA 4YE2:A (3.10 Å)"),
        ("EXP", "4Z5V", "A", "MHV 4Z5V (3.05 Å)"),
        ("AF3", "ancembeco_viralonly_amp", None, "AncEmbeco (ext.)"),
        ("AF3", "anctov_viralonly_amp", None, "AncToV (ext.)"),
        ("AF3", "px207553_sobeco_fl_amp", None, "Sobeco FL (ext.)"),
        ("AF3", "px207553_sobeco_core_amp", None, f"Sobeco Core ({sob_core_occ})"),
        ("AF3", "ancrva_viralonly_amp", None, f"AncRVA trunc. ({ancrva_occ})"),
        ("AF3", "ancmerbeco_fl_amp", None, f"AncMerbeco ({merb_occ})"),
    ]

    y_coords = []
    for idx in range(len(rows_spec)):
        if idx < 6:
            y_coords.append(13.0 - idx * 1.0)
        else:
            y_coords.append(11.3 - idx * 1.0)
    sep_y = 6.95

    ax.axvspan(1.55, 3.5, color=SHADE_GREEN, alpha=0.80, zorder=0)
    ax.axvline(3.5, color="#047857", ls="--", lw=1.25, zorder=1)
    ax.axhline(sep_y, color=INK_BLACK, ls="--", lw=1.20, zorder=1)

    for y, (kind, key, ch, lbl) in zip(y_coords, rows_spec):
        if kind == "EXP":
            r = get_exp_row(key, ch)
            if key in ("5JJ2", "2VFK"):
                d_tyr = float(r["d_u2SC_rl2O"])
                ax.scatter([d_tyr], [y], s=84, marker=C_TYR[1], color=C_TYR[0], edgecolor=INK_BLACK, lw=0.90, zorder=5)
                if pd.notna(r["d_u3N_rl2O"]):
                    ax.scatter([float(r["d_u3N_rl2O"])], [y], s=58, marker=C_U3N[1], color=C_U3N[0], edgecolor=INK_BLACK, lw=0.80, zorder=4)
                if not editable:
                    ax.text(3.75, y, f"{d_tyr:.2f} Å (Y.OH–G.O)", va="center", ha="left", fontsize=12.2, fontweight="bold", color=C_TYR[0])
            elif key == "4RPT":
                d_u2o = float(r["d_u2O_rl3SC"])
                d_u3n = float(r["d_u3N_rl2O"])
                d_u2s = float(r["d_u2SC_rl4SC"])
                ax.scatter([d_u2o], [y], s=88, marker=C_U2O[1], color=C_U2O[0], edgecolor=INK_BLACK, lw=0.90, zorder=5)
                ax.scatter([d_u3n], [y], s=58, marker=C_U3N[1], color=C_U3N[0], edgecolor=INK_BLACK, lw=0.80, zorder=4)
                ax.scatter([d_u2s], [y], s=58, marker=C_U2S[1], color=C_U2S[0], edgecolor=INK_BLACK, lw=0.80, zorder=4)
                if not editable:
                    ax.text(3.75, y, f"{d_u2o:.2f} Å (D.O–Q)", va="center", ha="left", fontsize=12.2, fontweight="bold", color=C_U2O[0])
            elif key == "6O6B":
                d_u3n = float(r["d_u3N_rl2O"])
                d_u2o = float(r["d_u2O_rl3SC"])
                d_u2s = float(r["d_u2SC_rl4N"])
                ax.scatter([d_u3n], [y + 0.14], s=76, marker=C_U3N[1], color=C_U3N[0], edgecolor=INK_BLACK, lw=0.90, zorder=5)
                ax.scatter([d_u2o], [y - 0.14], s=80, marker=C_U2O[1], color=C_U2O[0], edgecolor=INK_BLACK, lw=0.90, zorder=5)
                ax.scatter([d_u2s], [y], s=58, marker=C_U2S[1], color=C_U2S[0], edgecolor=INK_BLACK, lw=0.80, zorder=4)
                if not editable:
                    ax.text(d_u2s + 0.36, y, f"{d_u3n:.2f} / {d_u2o:.2f} Å", va="center", ha="left", fontsize=12.2, fontweight="bold", color=INK_BLACK)
            elif key == "4YE2":
                d_u2s = float(r["d_u2SC_rl4SC"])
                d_u3n = float(r["d_u3N_rl2O"])
                ax.scatter([d_u2s], [y], s=84, marker=C_U2S[1], color=C_U2S[0], edgecolor=INK_BLACK, lw=0.90, zorder=5)
                ax.scatter([d_u3n], [y], s=58, marker=C_U3N[1], color=C_U3N[0], edgecolor=INK_BLACK, lw=0.80, zorder=4)
                if not editable:
                    b_od2 = float(r["B_u2_od2"]) if ("B_u2_od2" in r.index and pd.notna(r["B_u2_od2"])) else float(r["B_u2"])
                    ax.text(d_u3n + 0.36, y, f"{d_u2s:.2f} Å (B={b_od2:.0f} Å$^2$)", va="center", ha="left", fontsize=12.2, fontweight="bold", color=C_U2S[0])
            elif key == "4Z5V":
                if not editable:
                    ax.text(3.75, y, "A2–K6 disordered (ligand-free)", va="center", ha="left", fontsize=12.2, fontweight="bold", color=INK_SUB)
        else:
            r = af3.loc[key]
            if pd.notna(r["u3N_rl2O_mean"]):
                m1, s1 = float(r["u3N_rl2O_mean"]), float(r["u3N_rl2O_sd"])
                ax.errorbar([m1], [y + 0.14], xerr=[s1], fmt="none", ecolor=C_U3N[0], elinewidth=1.2, capsize=2.5, zorder=3)
                ax.scatter([m1], [y + 0.14], s=68, marker=C_U3N[1], facecolors=BG_WHITE, edgecolors=C_U3N[0], linewidths=1.6, zorder=4)
            if pd.notna(r["u2O_rl3SC_mean"]):
                m2, s2 = float(r["u2O_rl3SC_mean"]), float(r["u2O_rl3SC_sd"])
                ax.errorbar([m2], [y - 0.14], xerr=[s2], fmt="none", ecolor=C_U2O[0], elinewidth=1.2, capsize=2.5, zorder=3)
                ax.scatter([m2], [y - 0.14], s=72, marker=C_U2O[1], facecolors=BG_WHITE, edgecolors=C_U2O[0], linewidths=1.6, zorder=4)
            if pd.notna(r["u2SC_rl4N_mean"]):
                m3, s3 = float(r["u2SC_rl4N_mean"]), float(r["u2SC_rl4N_sd"])
                ax.errorbar([m3], [y], xerr=[s3], fmt="none", ecolor=C_U2S[0], elinewidth=1.2, capsize=2.5, zorder=3)
                ax.scatter([m3], [y], s=68, marker=C_U2S[1], facecolors=BG_WHITE, edgecolors=C_U2S[0], linewidths=1.6, zorder=4)

            if not editable:
                if key in ("ancembeco_viralonly_amp", "anctov_viralonly_amp"):
                    occ = str(r["u3N_rl2O_occ"])
                    d_o = float(r["u2O_rl3SC_mean"])
                    ax.text(d_o + 0.38, y, f"{occ} (N–O, SC–N)", va="center", ha="left", fontsize=12.2, fontweight="bold", color=C_U3N[0])
                elif key == "px207553_sobeco_fl_amp":
                    occ = str(r["u3N_rl2O_occ"])
                    d_o = float(r["u2O_rl3SC_mean"])
                    ax.text(d_o + 0.38, y, f"{occ} (all 3 legs)", va="center", ha="left", fontsize=12.2, fontweight="bold", color=PALETTE["Sobecovirus"])
                elif key == "ancmerbeco_fl_amp":
                    ax.text(3.75, y, "no H-bond contact", va="center", ha="left", fontsize=12.2, fontweight="bold", color=PALETTE["Merbeco"])

    if not editable:
        ax.text(2.52, 13.85, "≤3.5 Å", ha="center", va="center", fontsize=12.2, fontweight="bold", color="#047857")
        ax.text(13.85, 13.85, "EXPERIMENTAL (X-RAY / EM)", ha="right", va="center", fontsize=12.2, fontweight="bold", color=INK_BLACK)
        ax.text(13.85, 6.22, "AF3 PREDICTED (5-MODEL)", ha="right", va="center", fontsize=12.2, fontweight="bold", color=PALETTE["Embeco"])
        ax.set_xlabel("Heavy-Atom Distance (Å)", fontsize=14.2, fontweight="bold", color=INK_BLACK)
        ax.set_title("Upstream–R-Loop H-Bond Audit", loc="center", fontsize=17.5, fontweight="bold", color=INK_BLACK, pad=12)

        leg_c = [
            plt.Line2D([0], [0], marker=C_TYR[1], color="none", markerfacecolor=C_TYR[0], markeredgecolor=INK_BLACK, markersize=7.5, label="Y(−2).OH–G.O"),
            plt.Line2D([0], [0], marker=C_U3N[1], color="none", markerfacecolor=C_U3N[0], markeredgecolor=INK_BLACK, markersize=7.5, label="A(−3).N–R2.O"),
            plt.Line2D([0], [0], marker=C_U2O[1], color="none", markerfacecolor=C_U2O[0], markeredgecolor=INK_BLACK, markersize=7.5, label="D/E(−2).O–Q.NE2"),
            plt.Line2D([0], [0], marker=C_U2S[1], color="none", markerfacecolor=C_U2S[0], markeredgecolor=INK_BLACK, markersize=7.5, label="D/E(−2).SC–R4"),
        ]
        ax.legend(
            handles=leg_c, loc="upper center", bbox_to_anchor=(0.45, -0.145),
            ncol=2, frameon=False, fontsize=12.2, columnspacing=1.0, handletextpad=0.35,
        )

    ax.set_yticks(y_coords)
    ax.set_yticklabels([r[3] for r in rows_spec] if not editable else [""] * len(rows_spec), fontsize=12.6, fontweight="bold", color=INK_BLACK)
    ax.set_xlim(1.55, 14.1)
    ax.set_ylim(-0.45, 14.35)
    ax.set_xticks([2, 4, 6, 8, 10, 12, 14])
    if editable:
        ax.set_xticklabels([""] * 7)
    ax.tick_params(axis="x", labelsize=13.0)
    clean_ax(ax)


def make_fig_s9(editable=False):
    apply_pub_style()
    fig = plt.figure(figsize=(13.6, 6.4))
    gs_a = gridspec.GridSpec(1, 1, top=0.88, bottom=0.22, left=0.085, right=0.475)
    gs_b = gridspec.GridSpec(1, 1, top=0.88, bottom=0.22, left=0.645, right=0.980)

    axA = fig.add_subplot(gs_a[0, 0])
    axB = fig.add_subplot(gs_b[0, 0])

    build_panel_a(axA, editable=editable)
    build_panel_b(axB, editable=editable)

    if not editable:
        for lbl, px, py in [("A", 0.012, 0.945), ("B", 0.505, 0.945)]:
            fig.text(px, py, lbl, fontsize=24, fontweight="bold", color=INK_BLACK, ha="left", va="center")

    out_stem = (
        os.path.join(EDIT_DIR, "FigS9_WS4_Motif_Geometry_Audit_editable")
        if editable
        else os.path.join(OUT_DIR, "FigS9_WS4_Motif_Geometry_Audit")
    )
    save_pub_fig(fig, out_stem)


if __name__ == "__main__":
    for ed in (False, True):
        make_fig_s9(editable=ed)
    print("[DONE] Supplemental Fig S9 (Reference + Editable).")
