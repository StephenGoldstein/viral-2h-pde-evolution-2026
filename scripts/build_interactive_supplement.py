#!/usr/bin/env python3
"""Build a self-contained, zero-CDN print-editorial interactive HTML supplement
for Viral 2H-Phosphodiesterase Evolution (2026 Re-Evaluation).

Reads all empirical summary tables, live-verified references, compute telemetry,
and all 14 publication PNGs directly from disk (zero hardcoded statistics) and
writes `interactive_supplement.html` in the repository root for GitHub Pages
and local offline inspection.

Usage:
  conda run -n pnas2024_reanalysis python scripts/build_interactive_supplement.py
"""

import base64
import csv
from decimal import Decimal, ROUND_HALF_UP
import html
import io
import json
import math
import subprocess
from pathlib import Path

from PIL import Image

REPO_ROOT = Path(__file__).resolve().parent.parent
RES_DIR = REPO_ROOT / "results"
OUT_DIR = REPO_ROOT / "output"
FIG_DIR = OUT_DIR / "publication_figures"
OUT_HTML = REPO_ROOT / "interactive_supplement.html"


def get_git_short_hash() -> str:
    try:
        return subprocess.check_output(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"],
            text=True,
        ).strip()
    except Exception:
        return "local"


def read_csv_rows(rel_path: str) -> list[dict]:
    with open(REPO_ROOT / rel_path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def fnum(val, digits=None):
    if val is None:
        return None
    s = str(val).strip()
    if s in ("", "nan", "NaN", "None", "NA"):
        return None
    try:
        v = float(s)
        if math.isnan(v) or math.isinf(v):
            return None
        if digits is not None:
            q = Decimal("1") if digits == 0 else Decimal("1." + "0" * digits)
            return float(Decimal(str(v)).quantize(q, rounding=ROUND_HALF_UP))
        return v
    except ValueError:
        return None


def fmt_p(val) -> str:
    v = fnum(val)
    if v is None:
        return "NA"
    if v == 0.0:
        return "< 1e-300"
    if v < 1e-4:
        return f"{v:.2e}"
    if v < 0.01:
        return f"{v:.4f}"
    return f"{v:.3f}"


def encode_png(path: Path, max_w: int = 1550) -> str:
    im = Image.open(path)
    if im.width > max_w:
        new_h = int(round(im.height * (max_w / im.width)))
        im = im.resize((max_w, new_h), Image.Resampling.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True, compress_level=9)
    b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def build_payload() -> dict:
    # 1. IQ-TREE 3 9-dataset model gains
    iq9_raw = read_csv_rows("results/ws1_phylogenetics/01_reinferred_trees/iqtree3_vs_deposited_summary.csv")
    keep9 = {"NidoRdRp", "AllVP3_2", "ViralPDEs_Shrew", "ViralPDEs", "Merbeco_AKAP", "RVBG_AKAP", "Embeco_AKAP", "RVA_AKAP", "ToV_AKAP"}
    iq9 = []
    for r in iq9_raw:
        if r["dataset"] not in keep9:
            continue
        iq9.append({
            "dataset": r["dataset"],
            "n_taxa": int(r["n_taxa"]),
            "n_sites": int(r["n_sites"]),
            "model_2024": r["deposited_model"],
            "had_rate_het_2024": "Yes" if str(r["deposited_has_rate_het"]).lower() == "true" else "No",
            "model_2026": r["iqtree3_model"],
            "delta_lnL": fnum(r["delta_logL_vs_deposited"], 2),
            "norm_rf": fnum(r["norm_rf_vs_deposited"], 3),
        })
    iq9.sort(key=lambda x: -(x["delta_lnL"] or 0.0))

    # 2. AU Topology Tests (all 5 test batteries)
    au_rows = []
    for r in read_csv_rows("results/ws1_phylogenetics/03_topology_tests/viralpdes_173/viralpdes_173_au_tests_H2b_fixed.csv"):
        au_rows.append({
            "battery": "Pan-Viral PDE (173 taxa)",
            "hypothesis": r["hypothesis"].replace("_", " "),
            "model": "JTT+F+I+G4",
            "deltaL": fnum(r["deltaL"], 2),
            "p_AU": fmt_p(r["p_AU"]),
            "p_AU_num": fnum(r["p_AU"]),
            "status": "Rejected" if str(r["rejected_0.05"]).lower() == "true" else "Not rejected",
        })
    for r in read_csv_rows("results/ws1_phylogenetics/03_topology_tests/allvp3_137_au_tests.csv"):
        au_rows.append({
            "battery": "Rotavirus VP3 Backbone (137 taxa)",
            "hypothesis": r["hypothesis"].replace("_", " "),
            "model": r["model"],
            "deltaL": fnum(r["deltaL"], 2),
            "p_AU": fmt_p(r["p_AU"]),
            "p_AU_num": fnum(r["p_AU"]),
            "status": "Rejected" if str(r["rejected_AU_0.05"]).lower() == "true" else "Not rejected",
        })
    for r in read_csv_rows("results/ws1_phylogenetics/05_phase3_followups/ws1_f1_embeco_alpha_65taxon/ws1_f1_au_tests_summary.csv"):
        if "Outgroup70" not in r["dataset"]:
            continue
        ds_lbl = r["dataset"].replace("Outgroup70_", "").replace("_", " ")
        au_rows.append({
            "battery": f"Embeco + AlphaCoV 70-taxon ({ds_lbl})",
            "hypothesis": r["hypothesis"].replace("_", " "),
            "model": r["model"],
            "deltaL": fnum(r["deltaL"], 2),
            "p_AU": fmt_p(r["p_AU"]),
            "p_AU_num": fnum(r["p_AU"]),
            "status": "Rejected" if str(r["rejected_AU_0.05"]).lower() == "true" else "Not rejected",
        })
    for r in read_csv_rows("results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/sobecovirus_cellular_akap7_and_motifs/sobecovirus_181_3d_with_akap7_au_tests.csv"):
        if "H0b" in r["hypothesis"]:
            continue
        au_rows.append({
            "battery": f"Sobecovirus 181-3D ({r['model']})",
            "hypothesis": r["hypothesis"].replace("_", " "),
            "model": r["model"],
            "deltaL": fnum(r["deltaL"], 2),
            "p_AU": fmt_p(r["p_AU"]),
            "p_AU_num": fnum(r["p_AU"]),
            "status": "Rejected" if str(r["rejected_0.05"]).lower() == "true" else "Not rejected",
        })
    for r in read_csv_rows("results/ws1_phylogenetics/04_pde_rdrp_congruence/per_clade_audit/per_clade_bidirectional_au_tests.csv"):
        au_rows.append({
            "battery": "Nidovirus Per-Clade Recombination (89 taxa)",
            "hypothesis": f"{r['clade']} ({r['alignment_gene']} aln vs other gene tree, n={r['n_taxa']})",
            "model": r["model"],
            "deltaL": fnum(r["other_deltaL"], 2),
            "p_AU": fmt_p(r["other_p_AU"]),
            "p_AU_num": fnum(r["other_p_AU"]),
            "status": "Rejected" if str(r["other_rejected_AU_0.05"]).lower() == "true" else "Not rejected",
        })

    # 3. ASR Circularity + Blind 3D Convergence Audit (Human 5JJ2)
    circ_raw = read_csv_rows("results/ws2_asr_divergence/ws2_3_circularity_summary.csv")
    t3_raw = read_csv_rows("results/ws2_asr_divergence/phase3_track3/track3_3d_anchored_scores.csv")
    t3_map = {
        r["clade"]: r for r in t3_raw
        if r["anchor_3d"] == "5JJ2_TrueHuman"
        and r["msa_mode"] == "pure_mafft_viral"
        and r["akap7_ortholog"] == "Human_5JJ2_Q9P0M2"
    }
    asr_rows = []
    for r in circ_raw:
        if r["track"] != "TrackI_DepositedAln" or r["comparison"] != "A1_WithNM018747_vs_B1_ViralOnly_FixedTopo":
            continue
        cl = r["clade"]
        t3 = t3_map.get(cl, {})
        asr_rows.append({
            "clade": cl,
            "n_10_mouse_pull": int(r["n_10_pulled_to_AKAP"]),
            "n_01_viral_only": int(r["n_01_viral_only_matched"]),
            "delta_2024_mouse_pp": fnum(r["delta_total_pct"], 2),
            "blind_3d_sites": int(t3["n_3d_sites_lt5A"]) if t3 else None,
            "blind_root_pp": fnum(t3.get("n1_mean_max_pp"), 3) if t3 else None,
            "blind_delta_awp_pp": fnum(t3.get("delta_AWP_id_vs_bal"), 2) if t3 else None,
            "ci95": f"[{fnum(t3.get('delta_AWP_id_vs_bal_ci95_lo'), 2)}, {fnum(t3.get('delta_AWP_id_vs_bal_ci95_hi'), 2)}]" if t3 else "NA",
            "p_val": fmt_p(t3.get("p_AWP_id_vs_bal")) if t3 else "NA",
        })

    # 4. Structural Masking & Clade Means vs Human 5JJ2 / Rat 2VFK
    pwA = read_csv_rows("results/ws3_structures/pairwise_regimeA_full.csv")
    pwB = read_csv_rows("results/ws3_structures/pairwise_regimeB_plddt70.csv")

    def find_pair(rows, m1, m2):
        for x in rows:
            if (x["model_1"] == m1 and x["model_2"] == m2) or (x["model_1"] == m2 and x["model_2"] == m1):
                return x
        return None

    mask_pairs = [
        ("AncMerbeco", "AncHKU4"),
        ("AncMerbeco", "AncHKU25"),
        ("AncEmbeco", "AncAlphaCoV"),
        ("AncEmbeco", "AncHKU24"),
        ("AncEmbeco", "AncMHV"),
    ]
    struct_rows = []
    for m1, m2 in mask_pairs:
        a = find_pair(pwA, m1, m2)
        b = find_pair(pwB, m1, m2)
        if a and b:
            struct_rows.append({
                "comparison": f"{m1} vs {m2}",
                "scope": "Ancestral pair masking",
                "full_rmsd_A": fnum(a["RMSD"], 2),
                "masked_rmsd_A": fnum(b["RMSD"], 2),
                "delta_rmsd_A": round(fnum(b["RMSD"]) - fnum(a["RMSD"]), 2),
                "l_ali_masked": int(b["L_ali"]),
                "tm_score": fnum(b["TM_mean"], 3),
            })

    cm_rows = []
    for r in read_csv_rows("results/ws3_structures/ws3a_clade_means_vs_5JJ2.csv"):
        if r["regime"] != "C_core_plddt70":
            continue
        cm_rows.append({
            "clade": r["clade"].replace("_", " "),
            "n_models": int(r["n_models"]),
            "seq_id_5JJ2_pct": fnum(float(r["seq_id_5JJ2"]) * 100.0, 1),
            "rmsd_5JJ2_A": fnum(r["RMSD_5JJ2"], 2),
            "tm_viral_5JJ2": fnum(r["TM_norm_viral_5JJ2"], 3),
            "rmsd_rat_2VFK_A": fnum(r["RMSD_Rat2VFK"], 2),
        })

    # 5. Avian RVG AF3 Ensemble Trajectory (natural isolates & ancestors only; exclude cut synthetic mut2-mut4)
    g1_raw = read_csv_rows("results/ws3c_af3_validation/group1_rvbg_ensemble_summary.csv")
    keep_g1 = [
        ("RVBactive_GU391303_apo", "RVBactive GU391303 (ligand-free)"),
        ("AncRVBG_N1_AMP", "AncRVBG Node 1 (+5′-AMP, backbone)"),
        ("AncRVG_N2_AMP", "AncRVG Node 2 (+5′-AMP, backbone)"),
        ("RVG_Duck_MT894415_AMP", "Duck MT894415 (+5′-AMP, backbone)"),
        ("RVG_Gull_PP239051_AMP", "Black-headed Gull PP239051 (+5′-AMP, backbone)"),
        ("RVG_Avocet_MH453852_AMP", "Red-necked Avocet MH453852 (+5′-AMP, backbone)"),
        ("AncRVG_Phase2_N5_HMRHMN_AMP", "Anc(HMR+HMN) Node 13 (+5′-AMP, backbone)"),
        ("RVG_Pigeon_KC876012_AMP", "Pigeon KC876012 (+5′-AMP, backbone)"),
        ("RVGinactive_NC021589_apo", "RVGinactive Chicken NC_021589 (ligand-free)"),
    ]
    g1_idx = {r["job_name"]: r for r in g1_raw}
    rvg_af3 = []
    for jid, disp in keep_g1:
        r = g1_idx.get(jid)
        if not r:
            continue
        rvg_af3.append({
            "construct": disp,
            "motif2": r["motif2"],
            "loop_93_98": r["loop93_98"],
            "cb18_cb90_A": f"{fnum(r['mean_intrinsic_CB18_CB90_A'], 2):.2f} ± {fnum(r['sd_intrinsic_CB18_CB90_A'], 2):.2f}",
            "cb18_cb90_num": fnum(r["mean_intrinsic_CB18_CB90_A"], 2),
            "loop_disp_A": f"{fnum(r['mean_loop93_98_mean_vs_AF2_AncRVBG_A'], 2):.2f} ± {fnum(r['sd_loop93_98_mean_vs_AF2_AncRVBG_A'], 2):.2f}",
            "phi89_deg": fnum(r["mean_phi89_deg"], 1),
            "ptm": fnum(r["mean_ptm"], 3),
        })

    # 6. RVB/RVG Codon Selection (dN/dS) & Position 90 Codon ASR (empirically unsaturated clades only; RVG_Duck_HMT excluded per saturation audit)
    omega_raw = read_csv_rows("results/ws3b_rvbg_deep_dive/evolution/codon_selection_clade_ml_omega.csv")
    keep_om = {"RVB_Human", "RVB_BovCapEq", "RVG_Pigeon_Goose_HMR", "RVG_Galliform_HMN"}
    omega_rows = []
    for r in omega_raw:
        if r["clade_id"] not in keep_om:
            continue
        omega_rows.append({
            "clade": r["clade_id"].replace("_", " "),
            "n_taxa": int(r["n_taxa"]),
            "omega_pde": fnum(r["omega_PDE_MGK"], 3),
            "ci95_pde": f"[{fnum(r['omega_PDE_CI95_lo'], 3)}, {fnum(r['omega_PDE_CI95_hi'], 3)}]",
            "omega_vp3": fnum(r["omega_VP3_MGK"], 3),
            "p_vs_neutral": fmt_p(r["p_PDE_vs_neutral1"]),
        })

    casr_rows = []
    for r in read_csv_rows("results/ws3b_rvbg_deep_dive/evolution/codon_asr_pos90_rate_het_sensitivity.csv"):
        casr_rows.append({
            "dataset": "Full 34-taxon VP3" if "Full34" in r["run"] else "Unsaturated 12-taxon Avian",
            "model": r["model"],
            "node": "Node 13 (HMR+HMN)" if "Node13" in r["node_desc"] else "Node 12 (Avocet+HMR+HMN)",
            "map_codon": f"{r['MAP_aa']} ({r['MAP_codon']})",
            "pp_ser": fnum(r["PP_Ser"], 3),
            "pp_asn": fnum(r["PP_Asn"], 3),
            "pp_arg_thr": round((fnum(r["PP_Arg"]) or 0.0) + (fnum(r["PP_Thr"]) or 0.0), 3),
        })

    # 6b. Workstream 4 Motif Conservation & 3D Upstream-to-R-Loop H-Bond Audit
    ws4_master = read_csv_rows("results/ws4_motif_coevolution/seq/motif_per_sequence_master.csv")
    ws4_outg = {
        r["protein"]: r
        for r in read_csv_rows("results/ws4_motif_coevolution/seq/outgroup_3d_alignment_summary.csv")
        if r["group"] == "Outgroup_2HPDE"
    }

    def top_motif(rows_sub, field):
        counts = {}
        for x in rows_sub:
            val = (x.get(field) or "").strip()
            if val and val != "---":
                counts[val] = counts.get(val, 0) + 1
        if not counts:
            return "absent"
        best = max(counts.items(), key=lambda kv: kv[1])
        return f"{best[0]} ({best[1]}/{len(rows_sub)})"

    ws4_clade_specs = [
        ("Vertebrate AKAP7", [r for r in ws4_master if r["group"] == "Vertebrate_AKAP7"], "Cellular (DYQ + E)", None),
        ("Embecovirus", [r for r in ws4_master if r["clade"] == "Embeco"], "Co-evolving (Capture 1)", None),
        ("Rodent α-CoV", [r for r in ws4_master if r["clade"] == "AlphaCoV"], "Co-evolving (HGT from Capture 1)", None),
        ("Torovirus", [r for r in ws4_master if r["clade"] == "ToV"], "Co-evolving (Capture 2)", None),
        ("Rotavirus A", [r for r in ws4_master if r["clade"] == "RVA"], "Co-evolving (Capture 3; 1 N-term anomaly)", None),
        ("Rotavirus B/G", [r for r in ws4_master if r["clade"] in ("RVB", "RVG")], "Co-evolving (Capture 4)", None),
        ("Sobecovirus*", [r for r in ws4_master if r["clade"] == "Sobecovirus"], "Co-evolving (origin unresolved*)", None),
        ("Merbecovirus", [r for r in ws4_master if r["clade"] == "Merbeco"], "Divergent NLS (Capture 5)", None),
        ("CPD1 (yeast outgroup)", [], "Superfamily outgroup", "yeast_CPD1_P53314"),
        ("USB1 (human outgroup)", [], "Superfamily outgroup", "human_USB1_Q9BQ65"),
        ("CNPase (human outgroup)", [], "Superfamily outgroup", "human_CNPase_P09543"),
        ("Acb1 (phage outgroup)", [], "Superfamily outgroup", "phage_Acb1_A0A868BQY3"),
    ]
    ws4_motif_rows = []
    for disp, sub, lin_note, okey in ws4_clade_specs:
        if okey is None:
            n_s = len(sub)
            c1_pct = round(100.0 * sum(1 for x in sub if len(x["cat1_4"]) >= 3 and x["cat1_4"][0] == "H" and x["cat1_4"][2] in "ST") / n_s, 1)
            c2_pct = round(100.0 * sum(1 for x in sub if len(x["cat2_4"]) >= 3 and x["cat2_4"][0] == "H" and x["cat2_4"][2] in "ST") / n_s, 1)
            up_adex = sum(1 for x in sub if x["up_m3"] == "A" and x["up_m2"] in ("D", "E"))
            rl_q = sum(1 for x in sub if len(x["rloop"]) >= 3 and x["rloop"][2] == "Q")
            ws4_motif_rows.append({
                "clade": disp,
                "n_seqs": n_s,
                "cat1_cat2": f"{c1_pct:.0f}% / {c2_pct:.0f}%",
                "pxxf": top_motif(sub, "pxxf"),
                "hairpin": top_motif(sub, "hp_core6"),
                "ccap": top_motif(sub, "rxxg"),
                "rloop": top_motif(sub, "rloop"),
                "upstream": top_motif(sub, "up3_ungapped"),
                "adex_q_counts": f"{up_adex}/{n_s} · {rl_q}/{n_s}",
                "lineage_state": lin_note,
            })
        else:
            o = ws4_outg[okey]
            ws4_motif_rows.append({
                "clade": disp,
                "n_seqs": 1,
                "cat1_cat2": f"{o['equiv_Cat1_SFHITL']} / {o['equiv_Cat2_PHLTF']}",
                "pxxf": o["equiv_PxxF"],
                "hairpin": o["equiv_HP_core6_FGVKLA"],
                "ccap": o["equiv_RxxG_QEKG"],
                "rloop": o["equiv_Rloop_VGESR"],
                "upstream": o["equiv_up3_DYQ"],
                "adex_q_counts": "0/1 · 0/1",
                "lineage_state": lin_note,
            })

    ram_rows = read_csv_rows("results/ws4_motif_coevolution/struct/ramachandran_audit.csv")
    ram_exp_idx = {
        (r["structure_id"], r["chain_or_ensemble"]): r
        for r in ram_rows if r["source_type"] == "EXPERIMENTAL"
    }
    ram_af3_idx = {
        r["structure_id"]: r
        for r in ram_rows if r["source_type"] == "AF3_ENSEMBLE"
    }
    exp_hb_idx = {
        (r["structure_id"], r["chain"]): r
        for r in read_csv_rows("results/ws4_motif_coevolution/struct/upstream_rloop_experimental.csv")
    }
    af3_hb_idx = {
        r["ensemble_id"]: r
        for r in read_csv_rows("results/ws4_motif_coevolution/struct/upstream_rloop_af3_ensembles.csv")
    }

    def fmt_d(val):
        v = fnum(val, 2)
        return f"{v:.2f}" if v is not None else "NA"

    def fmt_msd(m, s, occ=None):
        mv, sv = fnum(m, 2), fnum(s, 2)
        if mv is None:
            return "NA"
        base = f"{mv:.2f} ± {sv:.2f}" if sv is not None else f"{mv:.2f}"
        return f"{base} ({occ})" if occ else base

    ws4_struct_rows = []
    exp_specs = [
        ("5JJ2", "A", "Human AKAP7 5JJ2 (1.25 Å)", "Y83.OH–G211.O = 2.65 Å (AKAP7 cap)"),
        ("2VFK", "A", "Rat AKAP7 2VFK (+AMP, 1.50 Å)", "Y88.OH–G216.O = 2.68 Å (AKAP7 cap)"),
        ("2VFY", "A", "Rat AKAP7 2VFY (ligand-free, 1.80 Å)", "Y88.OH–G216.O = 2.72 Å (AKAP7 cap)"),
        ("4RPT", "A", "RVA VP3 4RPT:A (1.35 Å)", "D695.O–Q790.NE2 = 2.74 Å; D695.OD1 lattice-pinned"),
        ("6O6B", "A", "RVA VP3 FL 6O6B (2.70 Å EM)", "D2-symmetric (n_unique=1, B=58.7 Å²); no D695–S791 H-bond"),
        ("4YE2", "A", "RVA VP3 4YE2:A (+A2P, 3.10 Å)", "G789 closed (+101°); D695.OD2–S791.OG=2.50 Å (B=67.2 Å²)"),
        ("4YE2", "B", "RVA VP3 4YE2:B (+SO4, 3.10 Å)", "Open R-loop state (G789 φ = −64.6°; 20.04 Å)"),
        ("4Z5V", "A", "MHV NS2 4Z5V:A (ligand-free, 3.05 Å)", "A2–K6 expressed intact in SEQRES yet disordered in ligand-free crystal"),
    ]
    for sid, ch, disp, note in exp_specs:
        er = exp_hb_idx[(sid, ch)]
        rr = ram_exp_idx[(sid, f"Chain_{ch}")]
        sc_col = fmt_d(er["d_u2SC_rl2O"]) if sid in ("5JJ2", "2VFK", "2VFY") else (
            fmt_d(er["d_u2SC_rl4SC"]) if sid == "4YE2" else fmt_d(er["d_u2SC_rl4N"])
        )
        ws4_struct_rows.append({
            "structure": disp,
            "source": "Experimental",
            "motifs": f"{er['up3_seq']} / {er['rloop_seq']}",
            "ccap_phi": f"{fnum(rr['ccap_phi_mean'], 1):+.1f}° ({rr['ccap_pos4_res']})",
            "rhinge_phi": f"{fnum(rr['rhinge_phi_mean'], 1):+.1f}° ({rr['rhinge_pos2_res']})",
            "d_u3n_rl2o": fmt_d(er["d_u3N_rl2O"]),
            "d_u2o_rl3sc": fmt_d(er["d_u2O_rl3SC"]),
            "d_sc_leg": sc_col,
            "note": note,
        })

    af3_specs = [
        ("ancembeco_viralonly_amp", "AncEmbeco (upstream-extended)", "5/5 A.N–D.O & D.SC–S.N; uses A6.O–Q121.NE2 (3.38 Å)"),
        ("anctov_viralonly_amp", "AncToV (upstream-extended)", "5/5 A.N–D.O & D.SC–S.N; D.O–Q.NE2 = 3.62 Å (0/5)"),
        ("px207553_sobeco_fl_amp", "Sobecovirus FL (78-aa N-ext)", "5/5 on all three backbone/side-chain legs"),
        ("px207553_sobeco_core_amp", "Sobecovirus Core (trunc. at −3)", "Truncation collapses interface (1/5)"),
        ("ancrva_viralonly_amp", "AncRVA (trunc. at −3)", "Truncation loses native contacts (0/5 N–O; 2/5 D.O–Q)"),
        ("ancmerbeco_fl_amp", "AncMerbeco FL (NLS + YNSGL)", "0/5 contacts (lacks A-(D/E)-x and R-loop Q)"),
    ]
    for eid, disp, note in af3_specs:
        ar = af3_hb_idx[eid]
        rr = ram_af3_idx[eid]
        ws4_struct_rows.append({
            "structure": disp,
            "source": "AF3 (5-model)",
            "motifs": f"{ar['up3_seq']} / {ar['rloop_seq']}",
            "ccap_phi": f"{fnum(rr['ccap_phi_mean'], 1):+.1f}° ({rr['ccap_pos4_res']})",
            "rhinge_phi": f"{fnum(rr['rhinge_phi_mean'], 1):+.1f}° ({rr['rhinge_pos2_res']})",
            "d_u3n_rl2o": fmt_msd(ar["u3N_rl2O_mean"], ar["u3N_rl2O_sd"], ar["u3N_rl2O_occ"]),
            "d_u2o_rl3sc": fmt_msd(ar["u2O_rl3SC_mean"], ar["u2O_rl3SC_sd"], ar["u2O_rl3SC_occ"]),
            "d_sc_leg": fmt_msd(ar["u2SC_rl4N_mean"], ar["u2SC_rl4N_sd"], ar["u2SC_rl4N_occ"]),
            "note": note,
        })

    # 7. References JSON
    refs = json.loads((OUT_DIR / "verified_references.json").read_text(encoding="utf-8"))

    # 8. Main & Supplemental Figures (embedded crisp PNGs with standalone extended legends)
    main_figs = [
        {
            "id": "Fig 1",
            "tag": "Phylogenetics",
            "title": "Pan-viral 2H-PDE phylogenetics and early embecovirus-to-alphacoronavirus transfer",
            "file": "Fig1_PanViral_Phylogeny.png",
            "script": "scripts/pub_01_main_figs_1_2.py",
            "takeaway": "Restoring among-site rate heterogeneity and anchoring columns in 3D independently recover all seven viral 2H-PDE clades and place Embecovirus → rodent α-CoV NS2 transfer early near the embecovirus root.",
            "caption": "(A) Unrooted ML tree of 173 viral PDEs from the 2024 motif-anchored alignment under BIC-optimal JTT+F+I+G4, lifting Embecovirus + rodent α-CoV branch support from 50% to 84.4/88% (SH-aLRT/UFBoot2). (B) Independent two-stage US-align + MAFFT 3D-anchored core tree (192 columns, Q.INSECT+I+R4), recovering the same seven clades across ~80% sequence divergence (Embecovirus + rodent α-CoV 95.9/90%). (C) Clade support across alignment and rate-heterogeneity regimes showing automated 1D aligners drifting out of register and fracturing embecoviruses. (D) Outgroup-rooted 70-taxon Embecovirus + rodent α-CoV NS2 phylogram (rooted on human AKAP7 5JJ2 and four toroviruses) rejecting transfer from derived MHV/BCoV lineages (AU test p ≤ 3.6 × 10⁻⁵ across all three 70-taxon alignments).",
            "img": encode_png(FIG_DIR / "Fig1_PanViral_Phylogeny.png", max_w=1600),
        },
        {
            "id": "Fig 2",
            "tag": "Discovery",
            "title": "A folded post-Spike 2H-PDE in a shrew Betacoronavirus (Sobecovirus PX207553.1)",
            "file": "Fig2_Sobecovirus_Discovery.png",
            "script": "scripts/pub_01_main_figs_1_2.py",
            "takeaway": "Wildlife genome mining uncovers an authentic, folded post-Spike 2H-PDE in a South Korean shrew betacoronavirus (Sobecovirus PX207553.1), while its deep PDE origin remains unresolved from a single sequence.",
            "caption": "(A) Non-syntenic nidovirus 2H-PDE genomic architectures contrasting PX207553.1 ORF3a (250 aa, fused to a canonical transcription-regulatory sequence upstream of E) against canonical coronavirus/torovirus PDEs and the degraded alphacoronavirus Soracovirus KY370053 ORF4 singleton. (B) 130-taxon Coronaviridae RdRp ML phylogeny placing PX207553.1 (100/100) with partial Russian shrew sobecoviruses (OR640966.1 and OR640967.1) sister to Merbecovirus. (C) AlphaFold 3 superposition of Sobecovirus ORF3a (pTM = 0.83) onto rat AKAP7 PDB 2VFK highlighting intact catalytic His and Thr residues. (D) 181-taxon 3D-anchored AU topology tests including seven cellular AKAP7 outgroups, showing 0 of 6 constrained placements are excluded (sixth capture vs ancient transfer remains open).",
            "img": encode_png(FIG_DIR / "Fig2_Sobecovirus_Discovery.png", max_w=1600),
        },
        {
            "id": "Fig 3",
            "tag": "Revisions",
            "title": "Methodological controls overturn ancestral sequence convergence and disordered-tail merbecovirus divergence",
            "file": "Fig3_Revising_ASR_and_Merbeco.png",
            "script": "scripts/pub_02_main_figs_3_4.py",
            "takeaway": "Outgroup-free 3D-anchored controls remove the 2024 ancestral sequence convergence signal, and masking disordered N-terminal tails explains apparent intra-merbecovirus structural divergence.",
            "caption": "(A) Fixed-topology McNemar audit across all five viral clades showing 18 vs 0 discordant ancestral root sites pulled toward mouse AKAP7 (p = 7.6 × 10⁻⁶) only when trimmed, manually grafted mouse NM_018747 is included inside clade trees. (B) Blind viral-only ancestors scored strictly on US-align <5.0 Å columns against true human AKAP7 (PDB 5JJ2) show no significant ancestral convergence in any clade (0 of 130 tests across 26 vertebrate AKAP7 orthologs after FDR correction). (C) Ray-traced PyMOL superposition of full-length AncMerbeco and AncHKU25 highlighting 50–70 aa low-confidence disordered N-terminal tails (pLDDT < 70, Importin-α NLS) surrounding a conserved core. (D) Masking coordinates below pLDDT 70 halves AncMerbeco–AncHKU25 Cα RMSD from 2.81 Å to 1.31 Å, matching embecoviruses.",
            "img": encode_png(FIG_DIR / "Fig3_Revising_ASR_and_Merbeco.png", max_w=1600),
        },
        {
            "id": "Fig 4",
            "tag": "Avian RVG",
            "title": "Progressive active-site degradation of avian Rotavirus G PDEs alongside strong purifying selection",
            "file": "Fig4_RVG_Cascade_Flagship.png",
            "script": "scripts/pub_02_main_figs_3_4.py",
            "takeaway": "Avian Rotavirus G PDEs underwent active-site loop remodeling and backbone widening prior to parallel Ser90 catalytic losses, yet inactive pigeon/goose and galliform PDE domains still purge >90% of amino-acid changes.",
            "caption": "(A) Expanded 34-taxon RVB/RVG VP3 phylogeny (15 complete RVG + 19 mammalian RVB) with Motif 2 states and +G4 marginal codon ASR placing an intact catalytic Ser90 at shared nodes before parallel S90R (pigeon/goose) and S90N (chicken/turkey) losses (posterior probability 0.87–0.91). (B) Ligand-free superposition of active RVB and inactive chicken RVG highlighting localized 2.6–3.2 Å trailing loop 93–98 displacement behind Motif 2. (C) Five-model AlphaFold 3 protein-backbone widening trajectory (Cβ18–Cβ90) from ligand-free RVBactive (7.04 Å) through divergent-loop duck/gull RVGs (8.86–9.19 Å) and Avocet (9.12 Å) to ligand-free chicken RVGinactive (9.37 Å); intermediate ensembles were co-folded with 5′-AMP with all ligand contacts excluded (matched endpoint ligand-free vs +5′-AMP backbone shift 0.05–0.15 Å). (D) Saturation-audited codon selection across empirically unsaturated clades showing inactive pigeon/goose (HMR, dN/dS = 0.104) and galliform (HMN, dN/dS = 0.097) PDEs match active RVB purifying selection (both p < 10⁻²⁵, 0/10 truncations).",
            "img": encode_png(FIG_DIR / "Fig4_RVG_Cascade_Flagship.png", max_w=1600),
        },
        {
            "id": "Fig 5",
            "tag": "Motif Co-Evolution",
            "title": "AKAP7-derived scaffold motifs and convergent viral A-(D/E)-x and R-loop E→Q co-evolution",
            "file": "Fig5_Motif_Coevolution.png",
            "script": "scripts/pub_05_main_fig_5_motifs.py",
            "takeaway": "Four conserved AKAP7-derived motifs build the shared 2H-PDE scaffold, while independent non-merbecovirus viral captures convergently pair an upstream A-(D/E)-x motif with a bifunctional R-loop E→Q switch.",
            "caption": "(A) Motif audit across 208 plotted 2H-PDEs (degraded Soracovirus KY370053 omitted from the 209-sequence audit) separating pan-superfamily catalytic tetrads from four AKAP7-family scaffold motifs (0/4 non-AKAP7 outgroups) and showing exact lineage-level A-(D/E)-x × R-loop E→Q concordance (4/4 vs 0/2 across six established lineages, exact Fisher p = 0.067; 5/5 vs 0/2, p = 0.048 conditionally if Sobecovirus is an independent sixth capture). (B) PyMOL superposition of rat AKAP7 (2VFK + 5′-AMP) and viral RVA VP3 (4RPT) mapping PxxF, the mid β-hairpin LG..V (site of classical MHV L94P), the (R/Q)xxG helix-terminating turn, and the adenine-stacking R-loop in 3D. (C) Zoomed experimental pockets contrasting AKAP7 2VFK Y88–G216 and E217–R219 against viral RVA VP3 cryo-EM 6O6B A694-D695 hydrogen-bonding G789 and Q790. (D) Conserved 45-aa mammalian AKAP7 proximal cassette composition (n = 17, 0/785 contiguous AD dipeptides, A 2.6× depleted, p = 8.6 × 10⁻⁹) alongside full-length N-terminal (84 aa in human AKAP7) and viral polyprotein/N-extended architectures.",
            "img": encode_png(FIG_DIR / "Fig5_Motif_Coevolution.png", max_w=1600),
        },
    ]

    supp_figs = [
        {
            "id": "Fig S1",
            "group": "phylo",
            "title": "Model-fit gains, de novo alignment sensitivity, and pan-viral AU topology tests",
            "file": "FigS1_ModelGains_and_AlignmentSensitivity.png",
            "takeaway": "Restoring among-site rate heterogeneity improves every 2024 phylogenetic model, while unrooted viral PDE trees alone remain consistent with deep rearrangements that host VP3 trees decisively reject.",
            "caption": "(A) Log-likelihood gains (+47.8 to +1,461.6 lnL across the 5/9 deposited alignments that lacked rate heterogeneity; +0.001 to +85.6 on the remaining 4/9) from ModelFinder Plus +G4/+R rate heterogeneity in IQ-TREE 3. (B) UFBoot2 clade support across six de novo MAFFT-L-INS-i and FAMSA alignment/trimming regimes showing 1D aligner drift compared to motif- and 3D-anchored alignments. (C) Approximately Unbiased (AU) test p-values comparing 10 pan-viral PDE topologies (0/10 rejected) against forcing a single rotavirus PDE origin on the 137-taxon host VP3 backbone (ΔlnL = 331.02, p = 3.2 × 10⁻⁶).",
            "img": encode_png(FIG_DIR / "FigS1_ModelGains_and_AlignmentSensitivity.png", max_w=1500),
        },
        {
            "id": "Fig S2",
            "group": "phylo",
            "title": "Outgroup-rooted AU tests for Embecovirus to Rodent α-CoV NS2 transfer timing",
            "file": "FigS2_Embeco_AlphaCoV_Transfer.png",
            "takeaway": "Outgroup-rooted topology tests across three independent 70-taxon NS2 alignments consistently reject horizontal transfer from derived MHV/BCoV clades.",
            "caption": "Log-likelihood penalties (ΔlnL) and 10,000-RELL AU test p-values for partitioned full-length NS2, MAFFT core, and 3D-anchored core alignments rooted on true human AKAP7 (5JJ2) plus four toroviruses. Stem-sister placement (H1) and basal bank-vole nesting (H2) remain plausible (p = 0.046–0.140), whereas derived MHV/BCoV nesting (H3) is rejected in every 70-taxon alignment (p ≤ 3.6 × 10⁻⁵; 65-taxon unrooted p ≤ 5.3 × 10⁻⁵).",
            "img": encode_png(FIG_DIR / "FigS2_Embeco_AlphaCoV_Transfer.png", max_w=1450),
        },
        {
            "id": "Fig S3",
            "group": "sobeco",
            "title": "Sobecovirus PX207553.1 structural neighborhood and Soracovirus KY370053 placement controls",
            "file": "FigS3_Sobecovirus_and_Soracovirus_Controls.png",
            "takeaway": "Sobecovirus PX207553.1 adopts a canonical 2H-PDE fold without resolving to a single viral clade, whereas degraded Soracovirus KY370053 ORF4 remains an unplaceable singleton.",
            "caption": "(A) US-align 3D fold similarity (TM-score and Cα RMSD) of the Sobecovirus PX207553.1 ORF3a AlphaFold 3 core against 12 viral and cellular 2H-PDE references. (B) 174-taxon AU topology tests across seven constrained placements of degraded Soracovirus KY370053 ORF4 confirming no placement can be assigned or excluded statistically.",
            "img": encode_png(FIG_DIR / "FigS3_Sobecovirus_and_Soracovirus_Controls.png", max_w=1500),
        },
        {
            "id": "Fig S4",
            "group": "sobeco",
            "title": "Nidovirus 89-taxon PDE versus RdRp intra-clade recombination decomposition",
            "file": "FigS4_Nidovirus_Recombination.png",
            "takeaway": "More than 99.7% of nidovirus PDE–RdRp phylogenetic incongruence reflects intra-clade modular recombination—concentrated in Embecovirus and rodent α-CoV—rather than inter-clade transfers.",
            "caption": "(A) Empirical 1,000-UFBoot2 normalized Robinson–Foulds distributions across 89 matched nidoviruses separating single-gene bootstrap noise from true PDE–RdRp discordance. (B) Per-clade RF distances and bidirectional AU test significance after duplicate-sequence filtering. (C) Pairwise Embecovirus RdRp versus PDE amino-acid divergence highlighting 108 modular swap pairs (<5% RdRp divergence vs 26–48% PDE divergence). (D) Symlog ΔlnL decomposition showing full RdRp topology is decisively rejected (ΔlnL = 1,045.9, p = 1.6 × 10⁻³⁶) while leaving within-clade branching unconstrained eliminates the conflict (ΔlnL = 2.50, p = 0.568).",
            "img": encode_png(FIG_DIR / "FigS4_Nidovirus_Recombination.png", max_w=1500),
        },
        {
            "id": "Fig S5",
            "group": "asr_struct",
            "title": "Ancestral sequence alignment accuracy, blind AlphaFold 3 fold preservation, and root confidence",
            "file": "FigS5_ASR_Controls.png",
            "takeaway": "Sequence-only viral-versus-AKAP7 alignments misalign roughly half of residues in 3D, whereas blind viral-only AlphaFold 3 folds confirm that removing AKAP7 does not degrade ancestral fold integrity.",
            "caption": "(A) Structural accuracy of 1D MAFFT-L-INS-i viral-versus-AKAP7 alignments benchmarked against 3D US-align Cα distances (45.4–63.1% column mismatch; 38.5–60.2% separated by >5 Å). (B) Backbone Cα RMSD (0.74–1.82 Å vs matched outgroup-included AF2/AF3 reference folds) and pTM of five-model blind viral-only AlphaFold 3 ancestral folds. (C) Mean marginal posterior probabilities at the deepest reconstructed root node across the five viral clades.",
            "img": encode_png(FIG_DIR / "FigS5_ASR_Controls.png", max_w=1500),
        },
        {
            "id": "Fig S6",
            "group": "asr_struct",
            "title": "Coordinate-confidence profiles, human 5JJ2 versus rat 2VFK provenance, and Mantel coupling",
            "file": "FigS6_pLDDT_and_Structural_Controls.png",
            "takeaway": "Coordinate-confidence profiles isolate merbecovirus N-terminal disorder, prove viral rankings are invariant between true human PDB 5JJ2 and misannotated rat PDB 2VFK, and confirm normal core sequence–structure coupling.",
            "caption": "(A) Per-residue AF2 pLDDT profiles across 23 deposited models exposing 50–70 aa disordered N-terminal extensions in full-length merbecoviruses. (B) Masked-core Cα RMSD against true human AKAP7 (PDB 5JJ2) and matched viral X-ray crystal controls (4Z5V, 4RPT, 5AF2). (C) Close agreement of viral structural rankings against true human 5JJ2 versus rat 2VFK (r = 0.853). (D) 10,000-permutation Mantel test confirming strong core sequence–structure coupling across 78 viral pairs (R² = 0.900, p = 0.0001; clade means p = 0.0056). (E) Clade-mean TM-score coupling against human 5JJ2 across six independent viral clades (ρ = 0.829, p = 0.042).",
            "img": encode_png(FIG_DIR / "FigS6_pLDDT_and_Structural_Controls.png", max_w=1550),
        },
        {
            "id": "Fig S7",
            "group": "rvg",
            "title": "Experimental 2H-PDE crystal active-site spacings, RVG synonymous saturation audit, and codon ASR",
            "file": "FigS7_RVG_Controls.png",
            "takeaway": "Experimental crystal benchmarks restrict cleft widening to within-clade RVB/RVG comparisons, synonymous saturation audits gate dN/dS to unsaturated clades, and +G4 codon ASR tests Ser90 persistence before parallel losses.",
            "caption": "(A) Inter-motif Thr/Ser hydroxyl spacing across nine experimental 2H-PDE crystal chains showing wide cross-family variation (active MHV NS2 4Z5V spans 9.01–9.35 Å), motivating strictly within-clade RVB/RVG structural comparisons. (B) Synonymous distance dS versus third-position Ts/Tv saturation audit excluding deep wild-bird and inter-clade pairs (including Duck HMT) from dN/dS estimation. (C) Marginal position-90 codon ASR sensitivity across uniform, +G4 (ΔBIC = −182.2), and unsaturated 12-taxon avian-subtree models.",
            "img": encode_png(FIG_DIR / "FigS7_RVG_Controls.png", max_w=1500),
        },
        {
            "id": "Fig S8",
            "group": "phylo",
            "title": "Full uncollapsed 173-tip circular viral 2H-PDE phylogenies",
            "file": "FigS8_FullUncollapsed_ViralPDE_Trees.png",
            "takeaway": "Complete uncollapsed 173-tip circular phylograms document individual accession placements under both the 2024 motif-anchored and independent 2026 3D-anchored alignments.",
            "caption": "Full 360-degree uncollapsed ML phylogenies colored by viral clade for (A) the re-inferred 2024 motif-anchored alignment (JTT+F+I+G4) and (B) the two-stage US-align + MAFFT 3D-anchored 192-column core alignment (Q.INSECT+I+R4), preserving every accession label and internal branch length for direct audit.",
            "img": encode_png(FIG_DIR / "FigS8_FullUncollapsed_ViralPDE_Trees.png", max_w=1650),
        },
        {
            "id": "Fig S9",
            "group": "motifs",
            "title": "Quantitative backbone dihedral and experimental versus AlphaFold 3 upstream-to-R-loop H-bond audit",
            "file": "FigS9_WS4_Motif_Geometry_Audit.png",
            "takeaway": "Quantitative backbone dihedral and heavy-atom H-bond audits confirm obligate positive-φ geometry at the (R/Q)xxG turn and strictly separate experimental RVA VP3 contacts from upstream-extended AlphaFold 3 predictions.",
            "caption": "(A) Ramachandran (φ, ψ) angles at the (R/Q)xxG helix-terminating turn position 4 and R-loop hinge position 2 across eight experimental crystal/cryo-EM structures (filled) and 23 five-model AlphaFold 3 ensembles (open), confirming conserved positive-φ turns even in RVA Q785. (B) Heavy-atom upstream-to-R-loop H-bond distances across experimental structures (capturing state-dependent contacts in 4RPT:A, 6O6B, and lower-resolution 4YE2:A [B = 67.2 Å²], with ligand-free MHV 4Z5V A2–K6 disordered) versus upstream-extended AF3 ensembles (5/5 models) and constructs truncated at position −3 (contacts lost).",
            "img": encode_png(FIG_DIR / "FigS9_WS4_Motif_Geometry_Audit.png", max_w=1600),
        },
    ]

    scorecard = [
        {
            "id": "C1",
            "category": "confirmed",
            "claim_2024": "At least five independent viral captures of cellular AKAP7-like PDEs",
            "verdict": "Confirmed and strengthened",
            "confidence": "High",
            "evidence": "Holds under BIC-optimal rate-heterogeneous IQ-TREE 3 models (JTT+F+I+G4) and an independent two-stage 3D-anchored 192-column alignment (Q.INSECT+I+R4), anchored by rotavirus VP3 AU rejection of single origin (p = 3.2e-6) and non-syntenic nidovirus loci.",
            "target_tab": "main-figs",
        },
        {
            "id": "C2",
            "category": "confirmed",
            "claim_2024": "Horizontal transfer of NS2 between beta- and alphacoronaviruses",
            "verdict": "Confirmed and refined",
            "confidence": "High",
            "evidence": "Embecovirus + rodent Alphacoronavirus monophyly jumps from 50% to 84.4/88% (2024 MSA) and 95.9/90% (3D-anchored alignment). Outgroup-rooted 70-taxon AU tests reject transfer from the derived MHV + BCoV clade (p <= 3.6e-5), placing transfer early near the embecovirus stem or basal bank-vole split.",
            "target_tab": "main-figs",
        },
        {
            "id": "C3",
            "category": "rejected",
            "claim_2024": "Ancestral viral sequences converge toward cellular AKAP7",
            "verdict": "Not supported under blind controls",
            "confidence": "High",
            "evidence": "Driven by trimmed, manually grafted mouse NM_018747 outgroup pull (18 vs 0 discordant root sites, p = 7.6e-6) and 45–63% 1D misalignment against AKAP7. Blind viral-only ASR anchored in 3D on true human PDB 5JJ2 yields 0 of 130 significant convergence tests across 26 vertebrate AKAP7 orthologs.",
            "target_tab": "main-figs",
        },
        {
            "id": "C4",
            "category": "rejected",
            "claim_2024": "Elevated intra-clade structural divergence among merbecovirus PDEs",
            "verdict": "Explained by disordered N-terminal tails",
            "confidence": "High",
            "evidence": "Inflated by unmasked 50–70 aa low-confidence N-terminal extensions (pLDDT < 70, Importin-α NLS). Masking below pLDDT 70 halves AncMerbeco–AncHKU25 Cα RMSD from 2.81 Å to 1.31 Å, matching embecoviruses (1.06–1.38 Å). Masked merbecovirus cores still remain the most diverged from human 5JJ2 (2.97 Å under B_plddt70 n = 6; 2.95 Å under C_core_plddt70 n = 2).",
            "target_tab": "main-figs",
        },
        {
            "id": "C5",
            "category": "confirmed",
            "claim_2024": "Single PDE acquisition into the rotavirus B and G common ancestor",
            "verdict": "Confirmed",
            "confidence": "High",
            "evidence": "Expanded 34-taxon VP3 phylogeny (15 complete RVG + 19 mammalian RVB) resolves a single ancestral acquisition followed by stepwise divergence from duck and gull lineages through avocet into pigeon/goose and galliform clades.",
            "target_tab": "main-figs",
        },
        {
            "id": "C6",
            "category": "confirmed",
            "claim_2024": "Loss of catalytic activity in avian RVG PDE despite conserved global fold",
            "verdict": "Confirmed and extended",
            "confidence": "High (selection) · Moderate (epistasis)",
            "evidence": "Ligand-free AF2 models, ligand-free AF3 endpoints, and intermediate AF3 protein backbones (ligand contacts excluded; matched endpoint ligand-free vs +5′-AMP shift 0.05–0.15 Å) reveal localized 2.6–3.2 Å trailing-loop remodeling widening the cleft from 7.04 Å (RVB) through divergent-loop duck/gull RVGs (8.86–9.19 Å) and Avocet (9.12 Å) to 9.37 Å (chicken RVG) before parallel S90R/S90N loss, followed by >90% purifying selection in pigeon/goose and galliform PDEs (dN/dS = 0.097–0.104, p < 1e-25, 0/10 truncations).",
            "target_tab": "main-figs",
        },
        {
            "id": "C7",
            "category": "rejected",
            "claim_2024": "Virus-specific AD(D/K/Q) motif as a remnant of AKAP7 N-terminal collapse",
            "verdict": "Revised (functional R-loop co-evolution)",
            "confidence": "High (scaffold) · Moderate (H-bond coupling)",
            "evidence": "Mammalian AKAP7 proximal tails lack contiguous AD dipeptides (0/785 across 17 mammals, A 2.6× depleted, p = 8.6e-9), and most viral A-(D/E)-x PDEs sit inside uncut viral polyproteins (VP3, ORF1a) or behind a 78-aa N-terminal extension (Sobecovirus). Across lineages, A-(D/E)-x co-evolves with an R-loop E→Q switch (4/4 vs 0/2, p = 0.067; 5/5 vs 0/2, p = 0.048 conditionally with Sobecovirus), with state-dependent experimental RVA VP3 support (4RPT:A, 6O6B, lower-resolution 4YE2:A; ligand-free 4Z5V A2–K6 disordered) and 5/5 upstream-extended AF3 predictions.",
            "target_tab": "main-figs",
        },
        {
            "id": "N1",
            "category": "new",
            "claim_2024": "New 2026 discovery of post-Spike Sobecovirus PX207553.1 ORF3a 2H-PDE",
            "verdict": "New finding",
            "confidence": "High (gene) · Low (origin)",
            "evidence": "Intact 250-aa 2H-PDE in South Korean Sorex mirabilis betacoronavirus with fused TRS-B, 100/100 RdRp grouping with Russian shrew sobecoviruses, and confident AF3 fold (pTM = 0.83). Lone ORF3a sequence cannot reject any sister clade (0/6 AU hypotheses rejected).",
            "target_tab": "main-figs",
        },
        {
            "id": "N2",
            "category": "new",
            "claim_2024": "New 2026 finding of intra-clade modular PDE recombination in rodent CoVs",
            "verdict": "New finding",
            "confidence": "High",
            "evidence": "Empirical 1,000-UFBoot2 RF decomposition and bidirectional per-clade AU tests on 89 matched nidoviruses localize >99.7% of PDE–RdRp incongruence inside clades, driven by Embecovirus (~90% of ΔlnL, 13 hard splits, 108 swap pairs) and rodent α-CoV.",
            "target_tab": "supp-figs",
        },
        {
            "id": "N3",
            "category": "new",
            "claim_2024": "New 2026 audit proving RCSB PDB 2VFK is misannotated rat AKAP7 Q6JP77",
            "verdict": "New database audit",
            "confidence": "High",
            "evidence": "PDB 2VFK, 2VFY, and 2VFL carry a 2007 HOMO SAPIENS header while matching rat Q6JP77 across all 205 residues (34 substitutions from human Q9P0M2). PDB 5JJ2 (1.25 Å) is the sole true human AKAP7 crystal; viral rankings agree closely across both (r = 0.853).",
            "target_tab": "supp-figs",
        },
    ]

    qc_log = [
        ("QC-1", "Invalid PMSF ΔBIC = −551.4 accounting", "IQ-TREE counts 19 × L site frequencies as k = 0 parameters in PMSF BIC, inflating mixture-model scores.", "Replaced primary trees with symmetric BIC-optimal homogeneous MFP models (JTT+F+I+G4 and Q.INSECT+I+R4); verified strict reciprocal-monophyly H2b AU test (p = 0.409)."),
        ("QC-2", "Cross-family 7.37 Å active-site cleft ceiling falsified", "Active MHV NS2 experimental crystal PDB 4Z5V spans 9.01–9.35 Å hydroxyl spacing, breaking a cross-family width threshold.", "Restricted RVB/RVG cleft widening strictly to homologous within-clade backbone comparison and added 4Z5V + 2VFY crystal benchmarks (Fig S7A)."),
        ("QC-3", "Static 5′-AMP mononucleotide docking pose failures", "AF3 5′-AMP flipped its adenine 5.57 Å on active AncRVA and pushed 5′-P solvent-facing on AncAlphaCoV yet scored ipTM 0.86 on inactive RVGinactive.", "Excluded 5′-AMP ligand-contact claims and cut synthetic mut2–mut4 constructs; anchored structural claims strictly on protein-backbone coordinates across ligand-free AF2 models, ligand-free AF3 endpoints, and intermediate AF3 ensembles (endpoint ligand-free vs +5′-AMP shift 0.05–0.15 Å), plus natural Avocet MH453852."),
        ("QC-4", "Pairwise distance-matrix and phylogenetic pseudoreplication", "Naive linear regression across 78 structural pairs and Fisher tests on 16 Anseriformes RNASEL tips treated non-independent points as independent.", "Replaced with 10,000-permutation Mantel tests (p = 0.0001 across 13 models; p = 0.0056 across 6 clade means), n = 6 clade means vs 5JJ2 (ρ = 0.83, p = 0.042), and cut the N = 1 avian RNASEL claim."),
        ("QC-5", "IQ-TREE uniqueseq zero-length bootstrap ties", "Identical RdRp sequences (EF446615 = LC061273 = LC061274) were reattached at bl = 0.0000 with 97–100% deterministic bootstrap support.", "Wrote dedicated per-clade congruence audit filtering 5 duplicate groups per gene, requiring bl > 1e-4, and running bidirectional per-clade AU tests."),
        ("QC-6", "Synonymous saturation on deep avian RVG branches", "67–100% of deep wild-bird and inter-clade RVG pairs exceed dS = 1.5 with third-position Ts/Tv collapsed below 2.0.", "Gated all dN/dS inference to empirically unsaturated clades (dS < 1.0, Ts/Tv >= 3.0), isolating Galliform HMN (0.097) and Pigeon/Goose HMR (0.104)."),
        ("QC-7", "Rate-heterogeneous codon ASR & transcription audit", "Initial uniform codon model lacked +G4 rate variation and Node11 Gull support was mis-transcribed as 100/100 instead of 61/69.", "Re-ran MGK+F3X4+G4 (ΔBIC = −182.2) and GY+F3X4+G4 on both full 34-taxon and unsaturated 12-taxon avian subtrees; verified every node support programmatically."),
        ("QC-8", "Terminal Geneious X-padding & PDB 2VFK provenance", "25,474 terminal X characters in deposited FASTAs biased naive identity checks; PDB 2VFK was labeled human despite being 205/205 rat Q6JP77.", "Excluded all non-canonical symbols from identity denominators and anchored all host comparisons primarily on true human crystal PDB 5JJ2."),
        ("QC-9", "WS4 motif register, conditional p-value, and crystal/AF3 boundaries", "Degraded Soracovirus KY370053 had a 1-aa shifted R-loop register (CESRD, not RCESR) and AF3 disorder (excluding N=8 p=0.018); treating Sobecovirus unconditionally (p=0.048) conflicted with Finding 2; 6O6B is D2-symmetric (n_unique=1); 4YE2:A D695.OD2 has B=67.2 Å² at 3.10 Å; ligand-free 4Z5V leaves A2–K6 disordered; RVB/G AF3 models start truncated at A1.", "Excluded Soracovirus from Fisher tests; reported established N=6 baseline (4/4 vs 0/2, p=0.067) with Sobecovirus N=7 (p=0.048) explicitly conditional; deduplicated 6O6B to n_unique=1; annotated lower-resolution 4YE2 and ligand-free 4Z5V disorder; strictly separated experimental from AF3 H-bonds and withheld RVB/G 3D confirmation."),
    ]

    return {
        "git_hash": get_git_short_hash(),
        "iq9": iq9,
        "au_rows": au_rows,
        "asr_rows": asr_rows,
        "struct_rows": struct_rows,
        "cm_rows": cm_rows,
        "rvg_af3": rvg_af3,
        "omega_rows": omega_rows,
        "casr_rows": casr_rows,
        "ws4_motif_rows": ws4_motif_rows,
        "ws4_struct_rows": ws4_struct_rows,
        "main_figs": main_figs,
        "supp_figs": supp_figs,
        "scorecard": scorecard,
        "qc_log": qc_log,
        "refs": refs,
    }


def fmt_hms(sec) -> str:
    s = int(round(float(sec or 0.0)))
    h, rem = divmod(s, 3600)
    m, sec_r = divmod(rem, 60)
    return f"{h}h {m:02d}m {sec_r:02d}s"


def render_html(payload: dict) -> str:
    git_hash = html.escape(payload["git_hash"])
    tele_pub = OUT_DIR / "project_telemetry_public.json"
    tele_path = tele_pub if tele_pub.is_file() else (OUT_DIR / "project_telemetry.json")
    t_raw = json.loads(tele_path.read_text(encoding="utf-8"))
    at = t_raw["agent_totals"]
    iq_t = t_raw["iqtree_totals"]
    fp_t = t_raw["artifact_footprint"]

    payload["telemetry_summary"] = {
        "active_work": fmt_hms(at["overall_active_work_sec"]),
        "agents": at["n_agents"],
        "turns": at["planner_turns"],
        "tool_calls": at["tool_calls_count"],
        "total_tokens": at["total_tokens_all"],
        "cache_hit_pct": at["cache_hit_rate_pct"],
        "pi_prompts": fp_t["n_pi_user_inputs"],
        "iqtree_runs": iq_t["n_completed"],
        "iqtree_cpu": fmt_hms(iq_t["completed_cpu_time_sec"]),
        "af3_models": fp_t["n_af3_total_models"],
        "scripts": fp_t["n_python_scripts"],
        "loc": fp_t["total_python_sloc"],
    }
    pi_by_phase = fp_t.get("pi_inputs_by_phase", [])
    payload["telemetry_phases"] = [
        {
            "label": p["label"],
            "active_agents": p["n_active_agents"],
            "prompts": pi_by_phase[idx] if idx < len(pi_by_phase) else None,
            "turns": p["planner_turns"],
            "tool_calls": p["tool_calls_count"],
            "total_all_tokens": p["total_tokens_all"],
            "cache_hit_pct": p["cache_hit_rate_pct"],
            "active_work_human": fmt_hms(p["active_work_sec"]),
        }
        for idx, p in enumerate(t_raw.get("phases", []))
    ]
    total_all_tok = float(at["total_tokens_all"] or 1)
    payload["telemetry_roles"] = sorted(
        [
            {
                "role_group": rg,
                "n_agents": d["n_agents"],
                "turns": d["planner_turns"],
                "tool_calls": d["tool_calls_count"],
                "total_tokens": d["total_tokens_all"],
                "share_pct": round(100.0 * d["total_tokens_all"] / total_all_tok, 1),
                "cache_hit_pct": d["cache_hit_rate_pct"],
            }
            for rg, d in t_raw.get("totals_by_role_group", {}).items()
        ],
        key=lambda x: -x["total_tokens"],
    )

    data_json = json.dumps(payload, ensure_ascii=False).replace("</", "<\\/")

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Viral 2H-PDE Evolution (2026 Re-Evaluation) · Interactive Supplement</title>
<style>
:root {{
  --paper: #ffffff;
  --paper-tint: #f7f7f5;
  --ink: #111315;
  --ink-2: #22262b;
  --ink-3: #555c65;
  --ink-faint: #767e88;
  --rule: #d8dce0;
  --rule-soft: #eaedf0;
  --rule-strong: #141619;
  --teal: #0a8a76;
  --teal-dark: #065e50;
  --vermilion: #c85228;
  --vermilion-dark: #923614;
  --indigo: #4c5b8c;
  --indigo-dark: #2f3b63;
  --ochre: #8a4b08;
  --serif: "Iowan Old Style", "Palatino Linotype", "Book Antiqua", Palatino, Georgia, "Times New Roman", serif;
  --sans: "Helvetica Neue", -apple-system, BlinkMacSystemFont, "Segoe UI", Arial, sans-serif;
  --mono: "SF Mono", ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
}}
* {{ box-sizing: border-box; }}
html, body {{
  margin: 0; padding: 0;
  background: var(--paper);
  color: var(--ink-2);
  font-family: var(--sans);
  font-size: 14.5px;
  line-height: 1.62;
  -webkit-font-smoothing: antialiased;
  text-rendering: optimizeLegibility;
}}
a {{
  color: var(--indigo-dark);
  text-decoration: underline;
  text-decoration-color: rgba(47, 59, 99, 0.35);
  text-underline-offset: 2px;
}}
a:hover {{ color: var(--ink); text-decoration-color: var(--ink); }}
code, .mono {{
  font-family: var(--mono);
  font-size: 0.89em;
  color: var(--ink);
  font-variant-numeric: tabular-nums;
}}
.container {{ max-width: 1140px; margin: 0 auto; padding: 0 36px; }}
@media (max-width: 760px) {{ .container {{ padding: 0 18px; }} }}

.masthead {{ background: var(--paper); padding-top: 30px; }}
.masthead-inner {{ padding-bottom: 18px; border-bottom: 2px solid var(--rule-strong); }}
.masthead-kicker {{
  font-size: 11px; font-weight: 600; letter-spacing: 0.12em;
  text-transform: uppercase; color: var(--ink-3); margin-bottom: 9px;
}}
.masthead-title {{
  margin: 0; font-family: var(--serif); font-size: 26px; font-weight: 600;
  line-height: 1.24; letter-spacing: -0.014em; color: var(--ink); max-width: 1020px;
}}
.masthead-meta {{
  margin-top: 12px; display: flex; flex-wrap: wrap; align-items: baseline;
  gap: 5px 14px; font-size: 13px; color: var(--ink-3); font-variant-numeric: tabular-nums;
}}
.meta-sep {{ color: #c2c8d0; user-select: none; }}

.sticky-nav {{
  position: sticky; top: 0; z-index: 40;
  background: rgba(255, 255, 255, 0.97);
  backdrop-filter: blur(4px);
  border-bottom: 1px solid var(--rule);
}}
.nav-row {{
  display: flex; align-items: center; justify-content: space-between;
  gap: 12px; overflow-x: auto;
}}
.tabs {{ display: flex; gap: 4px; }}
.tab-btn {{
  appearance: none; background: transparent; border: none;
  border-bottom: 2px solid transparent;
  padding: 13px 14px 11px 14px;
  font-family: var(--sans); font-size: 13px; font-weight: 500;
  color: var(--ink-3); cursor: pointer; white-space: nowrap;
  transition: color 0.12s ease, border-color 0.12s ease;
}}
.tab-btn:hover {{ color: var(--ink); }}
.tab-btn.active {{ color: var(--ink); font-weight: 600; border-bottom-color: var(--rule-strong); }}

main {{ padding: 28px 0 64px 0; }}
.tab-panel {{ display: none; }}
.tab-panel.active {{ display: block; }}

h2 {{
  font-family: var(--serif); font-size: 20px; font-weight: 600;
  color: var(--ink); margin: 28px 0 10px 0; padding-bottom: 6px;
  border-bottom: 1px solid var(--rule);
}}
h2:first-child {{ margin-top: 0; }}
h3 {{
  font-family: var(--serif); font-size: 16.5px; font-weight: 600;
  color: var(--ink); margin: 22px 0 8px 0;
}}
p {{ margin: 0 0 12px 0; max-width: 820px; }}
ul, ol {{ margin: 0 0 14px 0; padding-left: 20px; max-width: 860px; }}
li {{ margin-bottom: 6px; }}

.controls-bar {{
  display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between;
  gap: 10px 16px; margin: 14px 0 14px 0; padding-bottom: 10px;
  border-bottom: 1px solid var(--rule-soft);
}}
.filter-group {{ display: flex; flex-wrap: wrap; gap: 6px; }}
.filter-btn {{
  appearance: none; background: var(--paper); border: 1px solid var(--rule);
  border-radius: 2px; padding: 5px 11px; font-family: var(--sans);
  font-size: 12.5px; color: var(--ink-2); cursor: pointer;
}}
.filter-btn:hover {{ border-color: var(--ink); color: var(--ink); }}
.filter-btn.active {{ background: var(--ink); color: var(--paper); border-color: var(--ink); font-weight: 600; }}
.search-input {{
  font-family: var(--sans); font-size: 13px; padding: 6px 10px;
  border: 1px solid var(--rule); border-radius: 2px; min-width: 240px;
  color: var(--ink); background: var(--paper);
}}
.search-input:focus {{ outline: none; border-color: var(--ink); }}
.action-btn {{
  appearance: none; background: var(--paper-tint); border: 1px solid var(--rule);
  border-radius: 2px; padding: 5px 10px; font-size: 12px; font-weight: 500;
  color: var(--ink-2); cursor: pointer;
}}
.action-btn:hover {{ border-color: var(--ink); color: var(--ink); }}

/* Booktabs Editorial Tables */
.table-wrap {{ width: 100%; overflow-x: auto; margin: 10px 0 22px 0; }}
table.booktabs {{
  width: 100%; border-collapse: collapse; font-size: 13px;
  border-top: 1.5px solid var(--rule-strong);
  border-bottom: 1.5px solid var(--rule-strong);
  font-variant-numeric: tabular-nums;
}}
table.booktabs thead th {{
  text-align: left; font-weight: 600; color: var(--ink);
  padding: 9px 10px; border-bottom: 1px solid var(--rule-strong);
  white-space: nowrap; cursor: pointer; user-select: none;
}}
table.booktabs thead th.num, table.booktabs tbody td.num {{ text-align: right; }}
table.booktabs tbody td {{
  padding: 8px 10px; border-bottom: 1px solid var(--rule-soft);
  vertical-align: top; color: var(--ink-2);
}}
table.booktabs tbody tr:last-child td {{ border-bottom: none; }}
table.booktabs tbody tr:hover td {{ background: var(--paper-tint); }}

.tag-hi {{ color: var(--teal-dark); font-weight: 600; font-size: 11.5px; letter-spacing: 0.04em; text-transform: uppercase; }}
.tag-rej {{ color: var(--vermilion-dark); font-weight: 600; font-size: 11.5px; letter-spacing: 0.04em; text-transform: uppercase; }}
.tag-new {{ color: var(--indigo-dark); font-weight: 600; font-size: 11.5px; letter-spacing: 0.04em; text-transform: uppercase; }}
.tag-mod {{ color: var(--ochre); font-weight: 600; font-size: 11.5px; letter-spacing: 0.04em; text-transform: uppercase; }}

/* Figures */
.fig-block {{
  margin: 0 0 34px 0; padding-bottom: 24px;
  border-bottom: 1px solid var(--rule);
}}
.fig-block:last-child {{ border-bottom: none; }}
.fig-header {{
  display: flex; flex-wrap: wrap; align-items: baseline; justify-content: space-between;
  gap: 8px; margin-bottom: 10px;
}}
.fig-title {{
  font-family: var(--serif); font-size: 17px; font-weight: 600; color: var(--ink);
}}
.fig-meta {{ font-size: 12px; color: var(--ink-3); font-family: var(--mono); }}
.fig-frame {{
  border: 1px solid var(--rule-soft); padding: 10px; background: var(--paper);
  cursor: zoom-in; text-align: center;
}}
.fig-frame img {{ max-width: 100%; height: auto; display: block; margin: 0 auto; }}
.fig-caption {{
  margin-top: 10px; font-size: 13.5px; line-height: 1.56; color: var(--ink-2); max-width: 980px;
}}

/* Summary inline ledger (tufte hairline row, no SaaS cards) */
.ledger-row {{
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: baseline;
  gap: 12px 18px;
  padding: 12px 0; margin: 14px 0 8px 0;
  border-top: 1px solid var(--rule); border-bottom: 1px solid var(--rule);
  font-variant-numeric: tabular-nums;
}}
.ledger-item {{ flex: 0 0 auto; }}
.ledger-subnote {{
  font-size: 12.5px; color: var(--ink-3); margin: 0 0 18px 0;
}}
.ledger-item .k {{
  display: block; font-size: 10.5px; text-transform: uppercase;
  letter-spacing: 0.07em; color: var(--ink-3); white-space: nowrap;
}}
.ledger-item .v {{
  font-family: var(--mono); font-size: 14.5px; font-weight: 600; color: var(--ink); white-space: nowrap;
}}
.fig-caption strong {{ color: var(--ink); }}

/* Lightbox modal */
.lightbox {{
  display: none; position: fixed; inset: 0; z-index: 100;
  background: rgba(17, 19, 21, 0.90);
  padding: 24px; overflow: auto;
  align-items: center; justify-content: center; flex-direction: column;
}}
.lightbox.open {{ display: flex; }}
.lightbox-inner {{
  background: var(--paper); padding: 18px 20px; max-width: 96vw; max-height: 92vh;
  overflow: auto; border-radius: 2px; box-shadow: 0 16px 48px rgba(0, 0, 0, 0.45);
}}
.lightbox-top {{
  display: flex; align-items: center; justify-content: space-between;
  gap: 16px; margin-bottom: 10px; padding-bottom: 8px;
  border-bottom: 1px solid var(--rule);
}}
.lightbox-title {{ font-family: var(--serif); font-size: 16px; font-weight: 600; color: var(--ink); }}
.lightbox-inner img {{ max-width: 100%; max-height: 76vh; display: block; margin: 0 auto; }}
.lightbox-cap {{ margin-top: 10px; font-size: 13px; color: var(--ink-2); max-width: 960px; }}

.footer-note {{
  margin-top: 40px; padding-top: 14px; border-top: 1px solid var(--rule);
  font-size: 12.5px; color: var(--ink-3);
}}

@media print {{
  .sticky-nav, .controls-bar, .action-btn, .lightbox {{ display: none !important; }}
  .tab-panel {{ display: block !important; page-break-inside: avoid; }}
  body {{ font-size: 11pt; }}
}}
</style>
</head>
<body>

<header class="masthead">
  <div class="container">
    <div class="masthead-inner">
      <div class="masthead-kicker">VIRAL 2H-PDE EVOLUTION · 2026 RE-EVALUATION · RELEASE v1.0.2 · INTERACTIVE SUPPLEMENT</div>
      <h1 class="masthead-title">Horizontal acquisition of innate immune antagonists by RNA viruses</h1>
      <div class="masthead-meta">
        <span>Stephen A. Goldstein</span>
        <span class="meta-sep">·</span>
        <span>Re-evaluating <a href="https://pubmed.ncbi.nlm.nih.gov/38277437/" target="_blank" rel="noopener">Goldstein &amp; Elde, 2024</a> (PNAS 121(5), e2312691121)</span>
        <span class="meta-sep">·</span>
        <span><a href="https://github.com/StephenGoldstein/viral-2h-pde-evolution-2026" target="_blank" rel="noopener">GitHub Repository</a></span>
        <span class="meta-sep">·</span>
        <span><a href="https://doi.org/10.5281/zenodo.25621024" target="_blank" rel="noopener">Zenodo Raw Data (10.5281/zenodo.25621024)</a></span>
        <span class="meta-sep">·</span>
        <span><a href="https://doi.org/10.5281/zenodo.25620901" target="_blank" rel="noopener">Zenodo Release (10.5281/zenodo.25620901)</a></span>
        <span class="meta-sep">·</span>
        <span><a href="https://figshare.com/projects/Viral_PDE_Evolution/164854" target="_blank" rel="noopener">FigShare Project 164854</a></span>
      </div>
    </div>
  </div>
</header>

<nav class="sticky-nav" aria-label="Supplement sections">
  <div class="container">
    <div class="nav-row">
      <div class="tabs" role="tablist">
        <button class="tab-btn active" data-tab="overview">Overview &amp; Scorecard</button>
        <button class="tab-btn" data-tab="main-figs">Main Figures (1–5)</button>
        <button class="tab-btn" data-tab="supp-figs">Supplemental Figures (S1–S9)</button>
        <button class="tab-btn" data-tab="data">Interactive Data Explorer</button>
        <button class="tab-btn" data-tab="methods">Methods, QC Log &amp; Telemetry</button>
        <button class="tab-btn" data-tab="references">References ({len(payload['refs'])})</button>
      </div>
    </div>
  </div>
</nav>

<main class="container">
  <section id="tab-overview" class="tab-panel active">
    <h2>Study overview</h2>
    <p>In 2024 we showed that diverse nidoviruses and rotaviruses independently captured cellular AKAP7-like 2′,5′-phosphodiesterases (2H-PDEs) at least five times to cleave 2-5A and antagonize host OAS–RNase L signaling (<a href="https://pubmed.ncbi.nlm.nih.gov/38277437/" target="_blank" rel="noopener">Goldstein &amp; Elde, 2024</a>). This interactive supplement archives the complete 2026 re-evaluation conducted with the Gemini 4 family of models, pairing rate-heterogeneous phylogenetics, two-stage 3D structure-guided amino-acid alignments, newly sequenced wildlife genomes, AlphaFold 3 conformational ensembles, and a blind fresh-context three-reviewer audit.</p>

    <div class="ledger-row" id="overview-ledger"></div>
    <div class="ledger-subnote">1.21B tokens (94.3% cache hit) across 6 stratified phases · <a href="#telemetry-section" id="jump-telemetry-link">View full compute &amp; agent telemetry tables →</a></div>

    <h2>2024 PNAS conclusion scorecard and new 2026 findings</h2>
    <div class="controls-bar">
      <div class="filter-group" id="scorecard-filters">
        <button class="filter-btn active" data-filter="all">All (10)</button>
        <button class="filter-btn" data-filter="confirmed">Confirmed 2024 (4)</button>
        <button class="filter-btn" data-filter="rejected">Revised 2024 (3)</button>
        <button class="filter-btn" data-filter="new">New 2026 Findings (3)</button>
      </div>
    </div>
    <div class="table-wrap">
      <table class="booktabs" id="scorecard-table">
        <thead>
          <tr>
            <th>ID</th>
            <th>Conclusion or Finding</th>
            <th>2026 Verdict</th>
            <th>Confidence</th>
            <th>Primary Evidence</th>
          </tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>

    <h2>How to test the open predictions experimentally</h2>
    <ol>
      <li><strong>Waterbird and Avocet RVG enzymology, loop swaps, and distal scaffold reversions.</strong> Measure 2-5A cleavage and thermal stability of intact-motif duck (MT894415), Black-headed Gull (PP239051), and Red-necked Avocet (MH453852, HMS + 93-EDGDDK-98) RVG PDEs alongside chicken RVGinactive (N90T with or without ancestral loop 93–98 and distal scaffold reversions) to test whether loop remodeling and distal epistasis impaired catalysis or created an epistatic barrier before parallel S90R and S90N losses.</li>
      <li><strong>Avian RVG VP3 cryo-EM, C-terminal deletion, and RNA-binding assays.</strong> Compare full-length avian RVG VP3 against PDE-deleted and fold-destabilizing point mutants for VP3 tetramer assembly, ssRNA binding, and RNA 5′-triphosphatase activity to separate structural entrenchment from non-catalytic exaptation.</li>
      <li><strong>Sobecovirus PX207553.1 ORF3a catalysis and Eurasian shrew surveillance.</strong> Assay recombinant XZP31214.1 for 2-5A cleavage and RNase L inhibition, and recover complete genomes from Russian Crocidura sobecoviruses (OR640966.1 and OR640967.1) to break the lone ORF3a branch and resolve sixth capture versus ancient transfer.</li>
      <li><strong>Reciprocal upstream motif and R-loop E/Q double-mutant epistasis.</strong> Perform reciprocal DYQ ↔ ADK and R-loop E ↔ Q single and double swaps in mouse AKAP7CD, MHV NS2 (A4-D5-K6 with Q119), and RVA VP3 (A694-D695-D696 with Q790) to measure catalytic efficiency, thermal stability, and RNase L antagonism, alongside helix-turn reversion (K→G in the (R/Q)xxG turn) in chicken RVGinactive (N90T) to test whether these co-evolving poles tune R-loop kinetics or fold stability.</li>
    </ol>
  </section>

  <section id="tab-main-figs" class="tab-panel">
    <h2>Main Figures (1–5)</h2>
    <p>Click any figure to open a full-resolution zoomable view. Every panel is rendered reproducibly from archived CSV, JSON, and Newick outputs with zero hardcoded numbers or random simulation.</p>
    <div id="main-figs-list"></div>
  </section>

  <section id="tab-supp-figs" class="tab-panel">
    <h2>Supplemental Figures (S1–S9)</h2>
    <div class="controls-bar">
      <div class="filter-group" id="supp-filters">
        <button class="filter-btn active" data-group="all">All (9)</button>
        <button class="filter-btn" data-group="phylo">Phylogenetics (S1, S2, S8)</button>
        <button class="filter-btn" data-group="sobeco">Sobecovirus &amp; Recombination (S3, S4)</button>
        <button class="filter-btn" data-group="asr_struct">ASR &amp; Structure (S5, S6)</button>
        <button class="filter-btn" data-group="rvg">Avian RVG (S7)</button>
        <button class="filter-btn" data-group="motifs">Motif Geometry (S9)</button>
      </div>
    </div>
    <div id="supp-figs-list"></div>
  </section>

  <section id="tab-data" class="tab-panel">
    <h2>Interactive Data Explorer</h2>
    <p>Explore the primary numerical outputs directly from saved repository CSV tables. Click any column header to sort, filter live with the search bar, or export the active view as CSV.</p>
    <div class="controls-bar">
      <div class="filter-group" id="dataset-tabs">
        <button class="filter-btn active" data-ds="iq9">IQ-TREE 3 Model Gains</button>
        <button class="filter-btn" data-ds="au">AU Topology Tests</button>
        <button class="filter-btn" data-ds="asr">ASR &amp; Blind 3D Convergence</button>
        <button class="filter-btn" data-ds="struct">pLDDT Masking &amp; 5JJ2 Means</button>
        <button class="filter-btn" data-ds="rvg_af3">Avian RVG AF3 Ensembles</button>
        <button class="filter-btn" data-ds="rvg_sel">RVG dN/dS &amp; Codon ASR</button>
        <button class="filter-btn" data-ds="ws4">WS4 Motif &amp; 3D H-Bond Audit</button>
      </div>
      <div style="display:flex;gap:8px;align-items:center;">
        <input type="text" id="data-search" class="search-input" placeholder="Filter active table...">
        <button class="action-btn" id="export-csv-btn">Export CSV</button>
      </div>
    </div>
    <div id="data-table-container"></div>
  </section>

  <section id="tab-methods" class="tab-panel">
    <h2>Core methodological pillars</h2>
    <ul>
      <li><strong>Rate-heterogeneous maximum-likelihood phylogenetics.</strong> All nine deposited alignments from FigShare project 164854 were re-inferred in IQ-TREE v3.1.4 (<a href="https://pubmed.ncbi.nlm.nih.gov/42085559/" target="_blank" rel="noopener">Wong et al., 2026</a>) using ModelFinder Plus (<a href="https://pubmed.ncbi.nlm.nih.gov/28481363/" target="_blank" rel="noopener">Kalyaanamoorthy et al., 2017</a>) selecting models strictly by BIC with 1,000 UFBoot2 and 1,000 SH-aLRT replicates.</li>
      <li><strong>Two-stage 3D structure-guided amino-acid alignment.</strong> Six matched-length clade representatives (AncEmbeco_Core 181 aa, AncAlphaCoV_Core 182 aa, AncMERS_Core 207 aa, AncToV 141 aa, RVA crystal PDB 4RPT 144 aa, AncRVB 115 aa) were jointly superimposed in US-align multiple-structure mode (-mm 4; <a href="https://pubmed.ncbi.nlm.nih.gov/36038728/" target="_blank" rel="noopener">Zhang et al., 2022</a>) to establish inter-clade Cα column equivalence. Within-clade MAFFT L-INS-i alignments (<a href="https://pubmed.ncbi.nlm.nih.gov/23329690/" target="_blank" rel="noopener">Katoh &amp; Standley, 2013</a>) were mapped onto that 3D grid (<a href="https://pubmed.ncbi.nlm.nih.gov/18287115/" target="_blank" rel="noopener">Pei et al., 2008</a>; <a href="https://pubmed.ncbi.nlm.nih.gov/36130276/" target="_blank" rel="noopener">Baltzis et al., 2022</a>), retaining 192 columns occupied by at least two clades for standard amino-acid ML tree inference (Q.INSECT+I+R4).</li>
      <li><strong>Blind viral-only ASR and host PDB provenance.</strong> Auditing RCSB PDB, SIFTS, and UniProt confirmed PDB 2VFK matches rat AKAP7 Q6JP77 (205/205 residues) despite a 2007 HOMO SAPIENS header, leaving PDB 5JJ2 (<a href="https://pubmed.ncbi.nlm.nih.gov/27487922/" target="_blank" rel="noopener">Bjerregaard-Andersen et al., 2016</a>) as the sole true human AKAP7 crystal. Blind viral-only ancestors were scored strictly on US-align &lt;5.0 Å columns anchored on 5JJ2 with 10,000 paired site-bootstraps and Benjamini–Hochberg FDR across 26 vertebrate AKAP7 orthologs.</li>
      <li><strong>Coordinate-confidence masking and saturation-gated selection.</strong> All 23 AF2 models and 8 reference structures were evaluated under full-length and pLDDT ≥ 70 regimes paired with 10,000-permutation Mantel tests. Avian RVG codon selection (MGK+F3X4 and GY+F3X4) was gated by Nei–Gojobori JC dS and third-position Ts/Tv saturation audits, and localized loop 93–98 backbone remodeling was evaluated across ligand-free AF2 models, ligand-free AF3 endpoints, and intermediate AF3 protein backbones with ligand contacts excluded (<a href="https://pubmed.ncbi.nlm.nih.gov/38718835/" target="_blank" rel="noopener">Abramson et al., 2024</a>).</li>
      <li><strong>AKAP7-family motif conservation, 3D H-bond audit, and upstream motif testing.</strong> Structural anchoring of 209 2H-PDEs onto human AKAP7 PDB 5JJ2 separated pan-superfamily catalytic tetrads from four AKAP7-derived scaffold motifs, evaluated lineage-level A-(D/E)-x × R-loop E→Q concordance by exact Fisher tests, audited helix-terminating turn and R-loop hinge dihedrals plus heavy-atom H-bond distances across eight experimental PDB/cryo-EM structures separately from 115 AlphaFold 3 models, and tested upstream motif conservation via mammalian AKAP7 proximal composition and full-length viral domain architecture.</li>
    </ul>

    <h2>Blind three-reviewer adversarial QC audit log</h2>
    <p>Before finalizing any figure or prose, three fresh-context blind reviewers (phylogenetics, structural biology on an independent model family, and editorial statistics) audited the raw logs, trees, PDB coordinates, and CSVs. Every blocking catch and its resolution is logged below.</p>
    <div class="table-wrap">
      <table class="booktabs" id="qc-table">
        <thead>
          <tr>
            <th>ID</th>
            <th>Flaw Caught</th>
            <th>Root Cause</th>
            <th>Verified Fix</th>
          </tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>

    <h2 id="telemetry-section">Compute and agent telemetry</h2>
    <p>All analyses ran between November 21 and December 25, 2026 inside a portable Conda specification (<code>pnas2024_reanalysis</code>, <code>environment.yml</code>) under fixed random seeds across six stratified project phases (79 total Python scripts, including 67 tracked public scripts and 12 archived/local utilities). The modular raw IQ-TREE 3 replicate/state and five-model AlphaFold 3 archive (715.2 MB uncompressed across four workstream .tar.gz bundles, 2,258 files, with FILE_MANIFEST.csv and SHA256SUMS.txt) is permanently archived on Zenodo (<a href="https://doi.org/10.5281/zenodo.25621024" target="_blank" rel="noopener">10.5281/zenodo.25621024</a>, latest v1.1.0 record <a href="https://zenodo.org/records/25645000" target="_blank" rel="noopener">25645000</a>), alongside the versioned repository software release (<a href="https://doi.org/10.5281/zenodo.25620901" target="_blank" rel="noopener">10.5281/zenodo.25620901</a>, latest v1.0.2 record <a href="https://zenodo.org/records/25701471" target="_blank" rel="noopener">25701471</a>).</p>
    <div class="ledger-row" id="telemetry-ledger"></div>
    <h3>Six-phase stratified workflow telemetry</h3>
    <div class="table-wrap">
      <table class="booktabs" id="telemetry-table">
        <thead>
          <tr>
            <th>Project Phase</th>
            <th class="num">Agents</th>
            <th class="num">Prompts</th>
            <th class="num">Turns</th>
            <th class="num">Tool Calls</th>
            <th class="num">Total Tokens</th>
            <th class="num">Cache Hit</th>
            <th class="num">Active Work</th>
          </tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>
    <h3>Agent breakdown by functional role group</h3>
    <div class="table-wrap">
      <table class="booktabs" id="telemetry-roles-table">
        <thead>
          <tr>
            <th>Functional Role Group</th>
            <th class="num">Agents</th>
            <th class="num">Turns</th>
            <th class="num">Tool Calls</th>
            <th class="num">Total Tokens</th>
            <th class="num">Share</th>
            <th class="num">Cache Hit</th>
          </tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>
  </section>

  <section id="tab-references" class="tab-panel">
    <h2>Live-verified references ({len(payload['refs'])})</h2>
    <div class="controls-bar">
      <input type="text" id="ref-search" class="search-input" style="min-width:340px;" placeholder="Search author, year, journal, title, or PMID...">
      <span class="mono" id="ref-count" style="font-size:12.5px;color:var(--ink-3);"></span>
    </div>
    <div class="table-wrap">
      <table class="booktabs" id="ref-table">
        <thead>
          <tr>
            <th>Citation</th>
            <th>Title</th>
            <th>Journal</th>
            <th>Link</th>
          </tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>
  </section>

  <div class="footer-note">
    Self-contained offline supplement · Zero external CDNs · Generated reproducibly via <code>scripts/build_interactive_supplement.py</code> · Zenodo Raw Data <a href="https://doi.org/10.5281/zenodo.25621024" target="_blank" rel="noopener">10.5281/zenodo.25621024</a> · Zenodo Release <a href="https://doi.org/10.5281/zenodo.25620901" target="_blank" rel="noopener">10.5281/zenodo.25620901</a> · Code MIT · Text and figures CC BY 4.0
  </div>
</main>

<div class="lightbox" id="lightbox" role="dialog" aria-modal="true">
  <div class="lightbox-inner">
    <div class="lightbox-top">
      <div class="lightbox-title" id="lb-title"></div>
      <div style="display:flex;gap:6px;">
        <button class="action-btn" id="lb-prev">Prev</button>
        <button class="action-btn" id="lb-next">Next</button>
        <button class="action-btn" id="lb-close">Close (Esc)</button>
      </div>
    </div>
    <img id="lb-img" alt="Zoomed publication figure">
    <div class="lightbox-cap" id="lb-cap"></div>
  </div>
</div>

<script>
const DATA = {data_json};

function esc(s) {{
  if (s === null || s === undefined) return "";
  return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
}}

function fmtNum(n) {{
  if (n === null || n === undefined) return "NA";
  return Number(n).toLocaleString("en-US");
}}

// Tabs
const tabBtns = document.querySelectorAll(".tab-btn");
const tabPanels = document.querySelectorAll(".tab-panel");
function switchTab(id) {{
  tabBtns.forEach(b => b.classList.toggle("active", b.dataset.tab === id));
  tabPanels.forEach(p => p.classList.toggle("active", p.id === "tab-" + id));
  window.scrollTo({{ top: 0, behavior: "instant" }});
}}
tabBtns.forEach(b => b.addEventListener("click", () => switchTab(b.dataset.tab)));

// Overview Ledger
const ts = DATA.telemetry_summary;
document.getElementById("overview-ledger").innerHTML = [
  ["Project Span", "Nov 21–Dec 25, 2026"],
  ["Active Work", ts.active_work],
  ["Agents", fmtNum(ts.agents)],
  ["Human Prompts", fmtNum(ts.pi_prompts)],
  ["IQ-TREE 3 Runs", fmtNum(ts.iqtree_runs)],
  ["AF3 Models", fmtNum(ts.af3_models)],
  ["Figures", "5 Main · 9 Supp"],
  ["References", fmtNum(DATA.refs.length)],
].map(([k, v]) => `<div class="ledger-item"><span class="k">${{esc(k)}}</span><span class="v">${{esc(v)}}</span></div>`).join("");

document.getElementById("jump-telemetry-link").addEventListener("click", e => {{
  e.preventDefault();
  switchTab("methods");
  const el = document.getElementById("telemetry-section");
  if (el) el.scrollIntoView({{ behavior: "smooth", block: "start" }});
}});

// Scorecard
function renderScorecard(filter) {{
  const tbody = document.querySelector("#scorecard-table tbody");
  const rows = DATA.scorecard.filter(r => filter === "all" || r.category === filter);
  tbody.innerHTML = rows.map(r => {{
    const cls = r.category === "rejected" ? "tag-rej" : (r.category === "new" ? "tag-new" : "tag-hi");
    const ccls = r.confidence.includes("Low") || r.confidence.includes("Moderate") ? "tag-mod" : "tag-hi";
    return `<tr>
      <td class="mono">${{esc(r.id)}}</td>
      <td><strong>${{esc(r.claim_2024)}}</strong></td>
      <td><span class="${{cls}}">${{esc(r.verdict)}}</span></td>
      <td><span class="${{ccls}}">${{esc(r.confidence)}}</span></td>
      <td>${{esc(r.evidence)}}</td>
    </tr>`;
  }}).join("");
}}
renderScorecard("all");
document.querySelectorAll("#scorecard-filters .filter-btn").forEach(btn => {{
  btn.addEventListener("click", () => {{
    document.querySelectorAll("#scorecard-filters .filter-btn").forEach(x => x.classList.remove("active"));
    btn.classList.add("active");
    renderScorecard(btn.dataset.filter);
  }});
}});

// Lightbox across all 14 figures
const ALL_FIGS = [...DATA.main_figs, ...DATA.supp_figs];
let lbIdx = 0;
const lb = document.getElementById("lightbox");
function renderLegendHtml(f) {{
  return f.takeaway ? `<strong>${{esc(f.takeaway)}}</strong> ${{esc(f.caption)}}` : esc(f.caption);
}}
function openLightbox(idx) {{
  lbIdx = (idx + ALL_FIGS.length) % ALL_FIGS.length;
  const f = ALL_FIGS[lbIdx];
  document.getElementById("lb-title").textContent = f.id + " · " + f.title;
  document.getElementById("lb-img").src = f.img;
  document.getElementById("lb-cap").innerHTML = renderLegendHtml(f);
  lb.classList.add("open");
}}
function closeLightbox() {{ lb.classList.remove("open"); }}
document.getElementById("lb-close").addEventListener("click", closeLightbox);
document.getElementById("lb-prev").addEventListener("click", () => openLightbox(lbIdx - 1));
document.getElementById("lb-next").addEventListener("click", () => openLightbox(lbIdx + 1));
lb.addEventListener("click", e => {{ if (e.target === lb) closeLightbox(); }});
document.addEventListener("keydown", e => {{
  if (!lb.classList.contains("open")) return;
  if (e.key === "Escape") closeLightbox();
  if (e.key === "ArrowLeft") openLightbox(lbIdx - 1);
  if (e.key === "ArrowRight") openLightbox(lbIdx + 1);
}});

// Render Main Figures
document.getElementById("main-figs-list").innerHTML = DATA.main_figs.map((f, i) => `
  <article class="fig-block">
    <div class="fig-header">
      <div class="fig-title">${{esc(f.id)}} · ${{esc(f.title)}}</div>
      <div class="fig-meta">${{esc(f.file)}}</div>
    </div>
    <div class="fig-frame" onclick="openLightbox(${{i}})">
      <img src="${{f.img}}" alt="${{esc(f.id)}}">
    </div>
    <div class="fig-caption">${{renderLegendHtml(f)}}</div>
  </article>
`).join("");

// Render Supplemental Figures
function renderSuppFigs(grp) {{
  const el = document.getElementById("supp-figs-list");
  el.innerHTML = DATA.supp_figs
    .map((f, idx) => ({{ ...f, globalIdx: DATA.main_figs.length + idx }}))
    .filter(f => grp === "all" || f.group === grp)
    .map(f => `
      <article class="fig-block">
        <div class="fig-header">
          <div class="fig-title">${{esc(f.id)}} · ${{esc(f.title)}}</div>
          <div class="fig-meta">${{esc(f.file)}}</div>
        </div>
        <div class="fig-frame" onclick="openLightbox(${{f.globalIdx}})">
          <img src="${{f.img}}" alt="${{esc(f.id)}}">
        </div>
        <div class="fig-caption">${{renderLegendHtml(f)}}</div>
      </article>
    `).join("");
}}
renderSuppFigs("all");
document.querySelectorAll("#supp-filters .filter-btn").forEach(btn => {{
  btn.addEventListener("click", () => {{
    document.querySelectorAll("#supp-filters .filter-btn").forEach(x => x.classList.remove("active"));
    btn.classList.add("active");
    renderSuppFigs(btn.dataset.group);
  }});
}});

// Interactive Data Explorer
const DATASETS = {{
  iq9: {{
    name: "iqtree3_9datasets_model_gains.csv",
    cols: [
      ["dataset", "Dataset", false],
      ["n_taxa", "Taxa", true],
      ["n_sites", "Sites", true],
      ["model_2024", "2024 Model", false],
      ["had_rate_het_2024", "2024 +G/+R", false],
      ["model_2026", "IQ-TREE 3 BIC Model", false],
      ["delta_lnL", "ΔlnL Gain", true],
      ["norm_rf", "Norm RF vs 2024", true],
    ],
    rows: DATA.iq9,
  }},
  au: {{
    name: "au_topology_tests_all.csv",
    cols: [
      ["battery", "Test Battery", false],
      ["hypothesis", "Topology Hypothesis", false],
      ["model", "Model", false],
      ["deltaL", "ΔlnL", true],
      ["p_AU", "AU p-value", true],
      ["status", "Decision (α=0.05)", false],
    ],
    rows: DATA.au_rows,
  }},
  asr: {{
    name: "asr_outgroup_pull_and_blind_3d.csv",
    cols: [
      ["clade", "Clade", false],
      ["n_10_mouse_pull", "Mouse-Pulled (n10)", true],
      ["n_01_viral_only", "Viral-Only (n01)", true],
      ["delta_2024_mouse_pp", "2024 Mouse Δ (pp)", true],
      ["blind_3d_sites", "3D Sites (<5 Å)", true],
      ["blind_root_pp", "Root Mean PP", true],
      ["blind_delta_awp_pp", "Blind 3D ΔAWP (pp)", true],
      ["ci95", "95% Bootstrap CI", false],
      ["p_val", "p-value", true],
    ],
    rows: DATA.asr_rows,
  }},
  struct: {{
    name: "structural_plddt70_and_5jj2_means.csv",
    cols: [
      ["clade", "Clade (pLDDT ≥ 70 Core)", false],
      ["n_models", "Models", true],
      ["seq_id_5JJ2_pct", "Identity vs 5JJ2 (%)", true],
      ["rmsd_5JJ2_A", "RMSD vs Human 5JJ2 (Å)", true],
      ["tm_viral_5JJ2", "TM-score vs 5JJ2", true],
      ["rmsd_rat_2VFK_A", "RMSD vs Rat 2VFK (Å)", true],
    ],
    rows: DATA.cm_rows,
    extraTitle: "Pairwise Ancestral Cα RMSD Before and After pLDDT ≥ 70 Masking",
    extraCols: [
      ["comparison", "Ancestral Comparison", false],
      ["full_rmsd_A", "Full-Length RMSD (Å)", true],
      ["masked_rmsd_A", "pLDDT ≥ 70 RMSD (Å)", true],
      ["delta_rmsd_A", "Change (Å)", true],
      ["l_ali_masked", "Aligned Core (aa)", true],
      ["tm_score", "Mean TM-score", true],
    ],
    extraRows: DATA.struct_rows,
  }},
  rvg_af3: {{
    name: "avian_rvg_af3_ensemble_trajectory.csv",
    cols: [
      ["construct", "Construct (5-Model AF3)", false],
      ["motif2", "Motif 2", false],
      ["loop_93_98", "Loop 93–98", false],
      ["cb18_cb90_A", "Cβ18–Cβ90 (Å)", true],
      ["loop_disp_A", "Loop 93–98 Shift (Å)", true],
      ["phi89_deg", "M89 φ (deg)", true],
      ["ptm", "Mean pTM", true],
    ],
    rows: DATA.rvg_af3,
  }},
  rvg_sel: {{
    name: "rvg_codon_dnds_and_pos90_asr.csv",
    cols: [
      ["clade", "Unsaturated Clade", false],
      ["n_taxa", "Taxa", true],
      ["omega_pde", "PDE dN/dS", true],
      ["ci95_pde", "95% Profile CI", false],
      ["omega_vp3", "VP3 Backbone dN/dS", true],
      ["p_vs_neutral", "LRT vs Neutral", true],
    ],
    rows: DATA.omega_rows,
    extraTitle: "Position 90 Codon ASR Rate-Heterogeneity Sensitivity",
    extraCols: [
      ["dataset", "Tree Scope", false],
      ["model", "Codon Model", false],
      ["node", "Ancestral Node", false],
      ["map_codon", "MAP State", false],
      ["pp_ser", "PP(Ser90)", true],
      ["pp_asn", "PP(Asn90)", true],
      ["pp_arg_thr", "PP(Arg+Thr)", true],
    ],
    extraRows: DATA.casr_rows,
  }},
  ws4: {{
    name: "ws4_motif_conservation_and_3d_hbonds.csv",
    cols: [
      ["clade", "Clade / Outgroup", false],
      ["n_seqs", "N", true],
      ["cat1_cat2", "Cat-1 / Cat-2", false],
      ["pxxf", "PxxF", false],
      ["hairpin", "Mid β-Hairpin", false],
      ["ccap", "(R/Q)xxG Turn", false],
      ["rloop", "R-loop", false],
      ["upstream", "Upstream [−3..−1]", false],
      ["adex_q_counts", "A-(D/E)-x · Q@R3", true],
      ["lineage_state", "Lineage Role", false],
    ],
    rows: DATA.ws4_motif_rows,
    extraTitle: "Upstream-to-R-Loop 3D H-Bond & Obligate Positive-φ Audit (Experimental vs AF3)",
    extraCols: [
      ["structure", "Structure / Ensemble", false],
      ["source", "Source", false],
      ["motifs", "[−3..−1] / R-loop", false],
      ["ccap_phi", "Turn pos 4 φ", true],
      ["rhinge_phi", "R-hinge pos 2 φ", true],
      ["d_u3n_rl2o", "A(−3).N–R2.O (Å)", true],
      ["d_u2o_rl3sc", "D/E(−2).O–Q.NE2 (Å)", true],
      ["d_sc_leg", "SC Leg / Y.OH–G.O (Å)", true],
      ["note", "QC-Audited Structural Note", false],
    ],
    extraRows: DATA.ws4_struct_rows,
  }},
}};

let activeDs = "iq9";
let sortCol = null;
let sortAsc = true;

function buildTableHtml(cols, rows, sortable) {{
  const ths = cols.map(([k, lbl, isNum]) => {{
    const arrow = (sortable && sortCol === k) ? (sortAsc ? " ↑" : " ↓") : "";
    return `<th class="${{isNum ? "num" : ""}}" ${{sortable ? `data-col="${{k}}"` : ""}}>${{esc(lbl)}}${{arrow}}</th>`;
  }}).join("");
  const trs = rows.map(r => `<tr>${{cols.map(([k, _, isNum]) => {{
    const v = r[k];
    let cell = esc(v);
    if (k === "status") {{
      cell = `<span class="${{v === "Rejected" ? "tag-rej" : "tag-hi"}}">${{esc(v)}}</span>`;
    }}
    return `<td class="${{isNum ? "num mono" : ""}}">${{cell}}</td>`;
  }}).join("")}}</tr>`).join("");
  return `<div class="table-wrap"><table class="booktabs"><thead><tr>${{ths}}</tr></thead><tbody>${{trs}}</tbody></table></div>`;
}}

function getFilteredRows(dsObj) {{
  const q = document.getElementById("data-search").value.trim().toLowerCase();
  let rows = dsObj.rows.filter(r => !q || Object.values(r).some(v => String(v).toLowerCase().includes(q)));
  if (sortCol) {{
    rows = [...rows].sort((a, b) => {{
      const va = a[sortCol], vb = b[sortCol];
      const na = parseFloat(va), nb = parseFloat(vb);
      if (!isNaN(na) && !isNaN(nb)) return sortAsc ? na - nb : nb - na;
      return sortAsc ? String(va).localeCompare(String(vb)) : String(vb).localeCompare(String(va));
    }});
  }}
  return rows;
}}

function renderDataExplorer() {{
  const ds = DATASETS[activeDs];
  const rows = getFilteredRows(ds);
  let htmlOut = buildTableHtml(ds.cols, rows, true);
  if (ds.extraRows) {{
    htmlOut += `<h3>${{esc(ds.extraTitle)}}</h3>` + buildTableHtml(ds.extraCols, ds.extraRows, false);
  }}
  const cont = document.getElementById("data-table-container");
  cont.innerHTML = htmlOut;
  cont.querySelectorAll("th[data-col]").forEach(th => {{
    th.addEventListener("click", () => {{
      const c = th.dataset.col;
      if (sortCol === c) sortAsc = !sortAsc;
      else {{ sortCol = c; sortAsc = true; }}
      renderDataExplorer();
    }});
  }});
}}
renderDataExplorer();
document.querySelectorAll("#dataset-tabs .filter-btn").forEach(btn => {{
  btn.addEventListener("click", () => {{
    document.querySelectorAll("#dataset-tabs .filter-btn").forEach(x => x.classList.remove("active"));
    btn.classList.add("active");
    activeDs = btn.dataset.ds;
    sortCol = null;
    sortAsc = true;
    renderDataExplorer();
  }});
}});
document.getElementById("data-search").addEventListener("input", renderDataExplorer);
document.getElementById("export-csv-btn").addEventListener("click", () => {{
  const ds = DATASETS[activeDs];
  const rows = getFilteredRows(ds);
  const header = ds.cols.map(c => `"${{c[1].replace(/"/g, '""')}}"`).join(",");
  const lines = rows.map(r => ds.cols.map(c => `"${{String(r[c[0]] ?? "").replace(/"/g, '""')}}"`).join(","));
  const blob = new Blob([[header, ...lines].join("\\n")], {{ type: "text/csv;charset=utf-8;" }});
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url; a.download = ds.name; a.click();
  URL.revokeObjectURL(url);
}});

// QC Audit Log
document.querySelector("#qc-table tbody").innerHTML = DATA.qc_log.map(([id, flaw, cause, fix]) => `
  <tr>
    <td class="mono">${{esc(id)}}</td>
    <td><strong>${{esc(flaw)}}</strong></td>
    <td>${{esc(cause)}}</td>
    <td>${{esc(fix)}}</td>
  </tr>
`).join("");

// Telemetry Ledger & Table
document.getElementById("telemetry-ledger").innerHTML = [
  ["Project Span", "Nov 21 – Dec 25, 2026"],
  ["Active Work", ts.active_work],
  ["Agents", fmtNum(ts.agents)],
  ["Human Prompts", fmtNum(ts.pi_prompts)],
  ["Planner Turns", fmtNum(ts.turns)],
  ["Tool Calls", fmtNum(ts.tool_calls)],
  ["Total Tokens", (ts.total_tokens / 1e9).toFixed(2) + "B"],
  ["IQ-TREE 3 CPU", ts.iqtree_cpu],
  ["Python Scripts", ts.scripts + " (" + fmtNum(ts.loc) + " LOC)"],
].map(([k, v]) => `<div class="ledger-item"><span class="k">${{esc(k)}}</span><span class="v">${{esc(v)}}</span></div>`).join("");

const pRows = DATA.telemetry_phases || [];
const phaseTotalRow = `<tr>
  <td><strong>Total (Nov 21 – Dec 25, 2026)</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.agents)}}</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.pi_prompts)}}</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.turns)}}</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.tool_calls)}}</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.total_tokens)}}</strong></td>
  <td class="num mono"><strong>${{ts.cache_hit_pct !== undefined ? ts.cache_hit_pct.toFixed(2) + "%" : ""}}</strong></td>
  <td class="num mono"><strong>${{esc(ts.active_work)}}</strong></td>
</tr>`;
document.querySelector("#telemetry-table tbody").innerHTML = pRows.map(p => {{
  const t = p.totals || p;
  return `<tr>
    <td><strong>${{esc(p.label || p.name || "")}}</strong></td>
    <td class="num mono">${{esc(t.active_agents ?? t.agents ?? "")}}</td>
    <td class="num mono">${{fmtNum(t.prompts)}}</td>
    <td class="num mono">${{fmtNum(t.turns)}}</td>
    <td class="num mono">${{fmtNum(t.tool_calls)}}</td>
    <td class="num mono">${{fmtNum(t.total_all_tokens)}}</td>
    <td class="num mono">${{t.cache_hit_pct !== undefined ? t.cache_hit_pct.toFixed(2) + "%" : ""}}</td>
    <td class="num mono">${{esc(p.active_work_human || t.active_work_human || "")}}</td>
  </tr>`;
}}).join("") + phaseTotalRow;

const rRows = DATA.telemetry_roles || [];
const roleTotalRow = `<tr>
  <td><strong>Total</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.agents)}}</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.turns)}}</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.tool_calls)}}</strong></td>
  <td class="num mono"><strong>${{fmtNum(ts.total_tokens)}}</strong></td>
  <td class="num mono"><strong>100.0%</strong></td>
  <td class="num mono"><strong>${{ts.cache_hit_pct !== undefined ? ts.cache_hit_pct.toFixed(2) + "%" : ""}}</strong></td>
</tr>`;
document.querySelector("#telemetry-roles-table tbody").innerHTML = rRows.map(r => `<tr>
  <td><strong>${{esc(r.role_group)}}</strong></td>
  <td class="num mono">${{fmtNum(r.n_agents)}}</td>
  <td class="num mono">${{fmtNum(r.turns)}}</td>
  <td class="num mono">${{fmtNum(r.tool_calls)}}</td>
  <td class="num mono">${{fmtNum(r.total_tokens)}}</td>
  <td class="num mono">${{r.share_pct.toFixed(1)}}%</td>
  <td class="num mono">${{r.cache_hit_pct.toFixed(2)}}%</td>
</tr>`).join("") + roleTotalRow;

// References
function renderRefs() {{
  const q = document.getElementById("ref-search").value.trim().toLowerCase();
  const rows = DATA.refs.filter(r => !q || `${{r.authors}} ${{r.year}} ${{r.title}} ${{r.journal}} ${{r.pmid}} ${{r.doi}}`.toLowerCase().includes(q));
  document.getElementById("ref-count").textContent = `${{rows.length}} of ${{DATA.refs.length}} references`;
  document.querySelector("#ref-table tbody").innerHTML = rows.map(r => {{
    const badge = r.pmid ? `PMID ${{r.pmid}}` : `DOI`;
    return `<tr>
      <td style="white-space:nowrap;"><strong>${{esc(r.authors)}}</strong> (${{esc(r.year)}})</td>
      <td>${{esc(r.title)}}</td>
      <td style="white-space:nowrap;"><em>${{esc(r.journal)}}</em> ${{esc(r.volume)}}${{r.pages ? ", " + esc(r.pages) : ""}}</td>
      <td class="mono" style="white-space:nowrap;"><a href="${{esc(r.url)}}" target="_blank" rel="noopener">${{esc(badge)}}</a></td>
    </tr>`;
  }}).join("");
}}
renderRefs();
document.getElementById("ref-search").addEventListener("input", renderRefs);
</script>
</body>
</html>
"""


def main():
    payload = build_payload()
    html_text = render_html(payload)
    OUT_HTML.write_text(html_text, encoding="utf-8")
    mb = OUT_HTML.stat().st_size / (1024 * 1024)
    print(f"[SAVED] {OUT_HTML} ({mb:.2f} MB; {len(payload['main_figs'])} main + {len(payload['supp_figs'])} supp figs; {len(payload['refs'])} refs)")


if __name__ == "__main__":
    main()
