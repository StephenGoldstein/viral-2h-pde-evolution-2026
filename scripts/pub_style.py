#!/usr/bin/env python3
"""
Unified Publication Aesthetic System for Goldstein & Elde (2024) 2026 Reanalysis
and Extension Preprint (6 Main Figures + 5 Lean Supplemental Figures).

Hard visual rules (locked by PI):
  - Pure crisp white background (#FFFFFF)
  - Dark charcoal / pure black ink (#111827 / #000000) for ALL text
    (STRICTLY ZERO light-gray font; NEVER lighter than #374151 for text!)
  - Large Google-Docs-safe sans-serif fonts (min 10.5 pt on ~10-11 in canvas
    so every label stays >= 7.5-9 pt even when scaled to 6.5 in Google Doc width)
  - Clean open top/right spines, generous padding, zero label overlap
  - Consistent colorblind-safe Okabe-Ito-inspired clade palette across all figures
"""

import matplotlib as mpl
import matplotlib.pyplot as plt

# Pure-black / deep-charcoal ink hierarchy (ZERO light gray text!)
INK = "#111827"          # Primary text, ticks, axis titles
INK_BLACK = "#000000"    # Panel letters & crisp spines
INK_SUB = "#1F2937"      # Subtitles & secondary annotations (still very dark!)
GRID_LINE = "#D1D5DB"    # Subtle hairlines only (NEVER for text!)
REF_LINE = "#6B7280"     # Reference dashed lines only (NEVER for text!)
BG_WHITE = "#FFFFFF"
SHADE_LIGHT = "#F3F4F6"
SHADE_BLUE = "#EFF6FF"
SHADE_RED = "#FEF2F2"
SHADE_GREEN = "#ECFDF5"
SHADE_AMBER = "#FFFBEB"

# Locked colorblind-safe clade palette (identical across Figs 1-6 + Figs S1-S5)
PALETTE = {
    "Embeco": "#1D4ED8",        # Deep Cobalt Blue
    "Embecovirus": "#1D4ED8",
    "AlphaCoV": "#0284C7",      # Cerulean / Sky Blue
    "Rodent α-CoV": "#0284C7",
    "Merbeco": "#D97706",       # Warm Amber / Ochre
    "Merbecovirus": "#D97706",
    "ToV": "#9D174D",           # Rich Plum / Magenta
    "Torovirus": "#9D174D",
    "RVA": "#047857",           # Forest Emerald Teal
    "Rotavirus A": "#047857",
    "RVBG": "#DC2626",          # Brick Crimson Red
    "RVB/G": "#DC2626",
    "RVB": "#0F766E",           # Deep Teal (active RVB vs inactive RVG contrast)
    "RVG": "#DC2626",           # Crimson Red
    "Sobecovirus": "#6D28D9",   # Deep Violet (PX207553.1)
    "PX207553": "#6D28D9",
    "Soracovirus": "#7E22CE",   # Purple (KY370053)
    "ShrewOrf4": "#7E22CE",
    "AKAP7": "#1E293B",         # Dark Slate (True Human 5JJ2)
    "5JJ2": "#1E293B",
    "2VFK": "#475569",          # Slate (Rat 2VFK)
}

CLADE_LABELS = {
    "Embeco": "Embecovirus",
    "AlphaCoV": "Rodent α-CoV",
    "Merbeco": "Merbecovirus",
    "ToV": "Torovirus",
    "RVA": "Rotavirus A",
    "RVBG": "Rotavirus B/G",
    "Sobecovirus": "Sobecovirus (PX207553)",
}


def apply_pub_style():
    """Apply clean, high-contrast journal typography suitable for Google Docs."""
    mpl.rcParams.update({
        "figure.facecolor": BG_WHITE,
        "axes.facecolor": BG_WHITE,
        "savefig.facecolor": BG_WHITE,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.14,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.edgecolor": INK_BLACK,
        "axes.linewidth": 0.95,
        "xtick.major.width": 0.90,
        "ytick.major.width": 0.90,
        "xtick.major.size": 4.0,
        "ytick.major.size": 4.0,
        "font.size": 11.5,
        "axes.titlesize": 13.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 11.8,
        "axes.labelweight": "bold",
        "xtick.labelsize": 11.0,
        "ytick.labelsize": 11.0,
        "legend.fontsize": 11.0,
        "legend.title_fontsize": 11.5,
        "legend.frameon": False,
        "legend.facecolor": BG_WHITE,
        "legend.edgecolor": "#9CA3AF",
        "legend.framealpha": 0.96,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "grid.color": GRID_LINE,
        "grid.linewidth": 0.55,
        "grid.linestyle": "--",
    })


def clean_ax(ax, grid_axis=None):
    """Enforce open top/right spines, refined light strokes, and optional subtle grid."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK_BLACK)
    ax.spines["bottom"].set_color(INK_BLACK)
    ax.spines["left"].set_linewidth(0.95)
    ax.spines["bottom"].set_linewidth(0.95)
    ax.tick_params(colors=INK, which="both", width=0.90, length=4.0)
    if grid_axis in ("x", "y", "both"):
        ax.grid(True, axis=grid_axis, color=GRID_LINE, linestyle="--", linewidth=0.55, alpha=0.75)
        ax.set_axisbelow(True)


def add_panel_label(ax, letter, x=-0.12, y=1.08, fontsize=18):
    """Place crisp bold black panel letter outside top-left corner."""
    ax.text(
        x, y, letter,
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight="bold",
        color=INK_BLACK,
        va="bottom",
        ha="left",
    )


def save_pub_fig(fig, out_stem, save_svg=False):
    """Save 300 DPI PNG cleanly (and optional vector SVG only when requested)."""
    png_path = f"{out_stem}.png"
    fig.savefig(png_path, dpi=300, facecolor=BG_WHITE, bbox_inches="tight", pad_inches=0.14)
    if save_svg:
        svg_path = f"{out_stem}.svg"
        fig.savefig(svg_path, facecolor=BG_WHITE, bbox_inches="tight", pad_inches=0.14)
        print(f"[SAVED] {png_path} & {svg_path}", flush=True)
    else:
        print(f"[SAVED] {png_path}", flush=True)
    plt.close(fig)
