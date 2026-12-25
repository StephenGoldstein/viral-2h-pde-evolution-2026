#!/usr/bin/env python3
"""
Render high-resolution, pure-white-background, publication-grade 3D structural
panels using headless PyMOL for compositing into Main Figures 2, 5, and 6.

Outputs (under output/publication_figures/pymol_panels/):
  1. panel_fig2c_sobeco_3d.png       -- Sobecovirus PX207553.1 AF3 core vs Rat AKAP7 (2VFK)
  2. panel_fig5b_merbeco_tail_3d.png -- AncMerbeco vs AncHKU25 disordered N-term vs folded core
  3. panel_fig6b_rvg_loop_3d.png     -- Ligand-free RVBactive vs RVGinactive localized 93-98 loop shift
"""

import os
import re
import shutil
import subprocess
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

OUT_DIR = "output/publication_figures/pymol_panels"
os.makedirs(OUT_DIR, exist_ok=True)
PYMOL = os.environ.get("PYMOL_BIN") or shutil.which("pymol") or "pymol"


def find_motif_resis(pdb_path, regex_pat):
    struct = PDBParser(QUIET=True).get_structure("x", pdb_path)
    ch = next(struct[0].get_chains())
    res_list = [(r.id[1], seq1(r.resname)) for r in ch if r.id[0] == " "]
    seq = "".join(aa for _, aa in res_list)
    hits = []
    for m in re.finditer(regex_pat, seq):
        hits.append((res_list[m.start()][0], res_list[m.end() - 1][0], m.group(0)))
    return seq, res_list, hits


def run_pml(pml_text, name):
    pml_path = os.path.join(OUT_DIR, f"{name}.pml")
    with open(pml_path, "w") as fh:
        fh.write(pml_text)
    proc = subprocess.run([PYMOL, "-cq", pml_path], capture_output=True, text=True)
    if proc.returncode != 0:
        print(f"[FAIL] {name}:\n{proc.stdout}\n{proc.stderr}")
        raise RuntimeError(f"PyMOL failed on {name}")
    print(f"[DONE] PyMOL rendered {name}", flush=True)


def main():
    # 1. Inspect exact motif residue numbers in Sobecovirus core & RVB/RVG models
    sobeco_pdb = "results/ws3c_af3_validation/phase3_controls/pdb_chainA/PX207553_Sobecovirus_ORF3a_core79_232_AMP_m0.pdb"
    rat2vfk_pdb = "results/ws3b_rvbg_deep_dive/structure/superposed/2VFK_Rat_AKAP7_AMP_on_2VFK.pdb"
    rvb_pdb = "original_data/structural_models/RVBactive_GU_391303_ranked_0.pdb"
    rvg_pdb = "original_data/structural_models/RVGinactive_NC_021589_ranked_0.pdb"
    merb_pdb = "original_data/structural_models/AncMerbeco_ranked_0.pdb"
    hku25_pdb = "original_data/structural_models/AncHKU25_ranked_0.pdb"

    _, _, sob_m1 = find_motif_resis(sobeco_pdb, r"HLTF")
    _, _, sob_m2 = find_motif_resis(sobeco_pdb, r"HITL")
    _, _, rvb_m1 = find_motif_resis(rvb_pdb, r"H[IVLM]T[IVLM]")
    _, _, rvb_m2 = find_motif_resis(rvb_pdb, r"HM[TSNR][IVLM]")
    _, _, rvg_m1 = find_motif_resis(rvg_pdb, r"H[IVLM]T[IVLM]")
    _, _, rvg_m2 = find_motif_resis(rvg_pdb, r"HM[TSNR][IVLM]")
    print("Sobecovirus motifs:", sob_m1, sob_m2)
    print("RVBactive motifs:", rvb_m1, rvb_m2)
    print("RVGinactive motifs:", rvg_m1, rvg_m2)

    # Common crisp publication lighting (pure white bg, zero murky fog, clean ambient occlusion)
    common_setup = """
bg_color white
set ray_opaque_background, on
set antialias, 2
set orthoscopic, on
set depth_cue, 0
set ray_shadows, 0
set ambient, 0.35
set direct, 0.65
set specular, 0.20
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set cartoon_oval_length, 1.15
set cartoon_oval_width, 0.25
set cartoon_loop_radius, 0.25
set stick_radius, 0.22
set dash_gap, 0.22
set dash_length, 0.28
set dash_radius, 0.09
set label_font_id, 7
set label_size, -0.8
"""

    # --- PANEL 1: Sobecovirus PX207553.1 AF3 Core vs Rodent (Rat) AKAP7 (PDB 2VFK, 1.50 Å) ---
    m1_h, m1_t = sob_m1[0][0], sob_m1[0][0] + 2
    m2_h, m2_t = sob_m2[0][0], sob_m2[0][0] + 2
    out1 = os.path.abspath(os.path.join(OUT_DIR, "panel_fig2c_sobeco_3d.png"))
    pml1 = common_setup + f"""
load {os.path.abspath(rat2vfk_pdb)}, rat2vfk
load {os.path.abspath(sobeco_pdb)}, sobeco
remove solvent or inorganic or resn MLI or resn AMP or resn SO4
super sobeco and polymer, rat2vfk and polymer
hide everything
show cartoon, rat2vfk and polymer
show cartoon, sobeco and polymer
set_color slate_ref, [0.76, 0.80, 0.85]
set_color sob_violet, [0.43, 0.16, 0.85]
set_color cat_crimson, [0.86, 0.15, 0.15]
set_color cat_gold, [0.92, 0.55, 0.04]
color slate_ref, rat2vfk
set cartoon_transparency, 0.42, rat2vfk
color sob_violet, sobeco
select sob_cat, sobeco and resi {m1_h}+{m1_t}+{m2_h}+{m2_t}
show sticks, sob_cat and not (name C+O+N)
color cat_crimson, sobeco and resi {m1_h}+{m2_h} and not (name C+O+N)
color cat_gold, sobeco and resi {m1_t}+{m2_t} and not (name C+O+N)
orient sobeco
turn y, 18
turn x, -12
zoom sobeco, 1.8
ray 1600, 1200
png {out1}, dpi=300
"""
    run_pml(pml1, "fig2c_sobeco")

    # --- PANEL 2: AncMerbeco vs AncHKU25 Disordered N-Term Tail vs Folded Core ---
    out2 = os.path.abspath(os.path.join(OUT_DIR, "panel_fig5b_merbeco_tail_3d.png"))
    pml2 = common_setup + f"""
load {os.path.abspath(merb_pdb)}, anc_merb
load {os.path.abspath(hku25_pdb)}, anc_hku25
super (anc_hku25 and b > 70 and name CA), (anc_merb and b > 70 and name CA)
hide everything
show cartoon, anc_merb
show cartoon, anc_hku25
set_color merb_core, [0.85, 0.47, 0.02]
set_color merb_tail, [0.99, 0.73, 0.45]
set_color hku_core, [0.11, 0.31, 0.85]
set_color hku_tail, [0.58, 0.77, 0.99]
color merb_core, anc_merb and b > 70
color merb_tail, anc_merb and b < 70
color hku_core, anc_hku25 and b > 70
color hku_tail, anc_hku25 and b < 70
set cartoon_transparency, 0.20, (anc_merb or anc_hku25) and b < 70
orient anc_merb or anc_hku25
turn x, 15
turn z, -12
zoom anc_merb or anc_hku25, 0.8
ray 1600, 1200
png {out2}, dpi=300
"""
    run_pml(pml2, "fig5b_merbeco")

    # --- PANEL 3: Ligand-free RVBactive vs RVGinactive Localized 93-98 Trailing Loop Shift ---
    # Exact motif numbers in RVBactive and RVGinactive
    rvb_h1, rvb_t1 = rvb_m1[0][0], rvb_m1[0][0] + 2
    rvb_h2, rvb_t2 = rvb_m2[0][0], rvb_m2[0][0] + 2
    rvg_h1, rvg_t1 = rvg_m1[0][0], rvg_m1[0][0] + 2
    rvg_h2, rvg_n2 = rvg_m2[0][0], rvg_m2[0][0] + 2
    # Motif-2-flanking trailing loop = 6 residues immediately following H-M-(T/N)-I (i.e. +4 to +9 from H2)
    rvb_loop_s, rvb_loop_e = rvb_h2 + 4, rvb_h2 + 9
    rvg_loop_s, rvg_loop_e = rvg_h2 + 4, rvg_h2 + 9
    print(f"RVB loop: {rvb_loop_s}-{rvb_loop_e}, RVG loop: {rvg_loop_s}-{rvg_loop_e}")

    out3 = os.path.abspath(os.path.join(OUT_DIR, "panel_fig6b_rvg_loop_3d.png"))
    pml3 = common_setup + f"""
load {os.path.abspath(rvb_pdb)}, rvb
load {os.path.abspath(rvg_pdb)}, rvg
super (rvg and name CA and not resi 1-5 and not resi {rvg_loop_s}-{rvg_loop_e}), (rvb and name CA and not resi 1-5 and not resi {rvb_loop_s}-{rvb_loop_e})
hide everything
show cartoon, rvb
show cartoon, rvg
set_color rvb_scaffold, [0.68, 0.87, 0.84]
set_color rvg_scaffold, [0.96, 0.78, 0.78]
set_color rvb_vivid, [0.04, 0.47, 0.43]
set_color rvg_vivid, [0.86, 0.15, 0.15]
color rvb_scaffold, rvb
color rvg_scaffold, rvg
set cartoon_transparency, 0.62, rvb and not resi {rvb_h1}-{rvb_t1+1}+{rvb_h2}-{rvb_loop_e}
set cartoon_transparency, 0.62, rvg and not resi {rvg_h1}-{rvg_t1+1}+{rvg_h2}-{rvg_loop_e}
color rvb_vivid, rvb and resi {rvb_h1}-{rvb_t1+1}+{rvb_h2}-{rvb_loop_e}
color rvg_vivid, rvg and resi {rvg_h1}-{rvg_t1+1}+{rvg_h2}-{rvg_loop_e}
show sticks, rvb and resi {rvb_h1}+{rvb_t1}+{rvb_h2}+{rvb_t2} and not (name C+O+N)
show sticks, rvg and resi {rvg_h1}+{rvg_t1}+{rvg_h2}+{rvg_n2} and not (name C+O+N)
distance d_rvb_cb, rvb and resi {rvb_t1} and name CB, rvb and resi {rvb_t2} and name CB
distance d_rvg_cb, rvg and resi {rvg_t1} and name CB, rvg and resi {rvg_n2} and name CB
set dash_radius, 0.14
set dash_width, 4.0
hide labels
color rvb_vivid, d_rvb_cb
color rvg_vivid, d_rvg_cb
orient rvb and resi {rvb_h1}+{rvb_t1}+{rvb_h2}+{rvb_t2}+{rvb_loop_s}-{rvb_loop_e}
turn y, 32
turn x, -20
zoom rvb or rvg, 0.5
ray 1600, 1200
png {out3}, dpi=300
"""
    run_pml(pml3, "fig6b_rvg_loop")

    # Tightly auto-crop excessive white border on all 3 renders (leaving clean 24 px margin)
    from PIL import Image, ImageChops
    for path in [out1, out2, out3]:
        im = Image.open(path).convert("RGB")
        bg = Image.new("RGB", im.size, (255, 255, 255))
        diff = ImageChops.difference(im, bg)
        bbox = diff.getbbox()
        if bbox:
            pad = 28
            x0 = max(0, bbox[0] - pad)
            y0 = max(0, bbox[1] - pad)
            x1 = min(im.size[0], bbox[2] + pad)
            y1 = min(im.size[1], bbox[3] + pad)
            im.crop((x0, y0, x1, y1)).save(path, dpi=(300, 300))
            print(f"[CROP] {os.path.basename(path)} -> {(x1-x0)}x{(y1-y0)}")


if __name__ == "__main__":
    main()
