#!/usr/bin/env python3
"""
Render three pure-white-background, ray-traced PyMOL structural panels for Main Figure 5:
  1. output/publication_figures/pymol_panels/panel_fig5b_motifs_3d.png
       Whole-domain superposition of Rat AKAP7 (PDB 2VFK + 5'-AMP) and RVA VP3 (PDB 4RPT:A),
       highlighting all four AKAP7-family motifs (PxxF, mid beta-hairpin LG..V + L94P site,
       (R/Q)xxG helix-ending turn, and x-G-[E/Q]-S-R R-loop) plus catalytic His/Thr.
  2. output/publication_figures/pymol_panels/panel_fig5c_akap7_pocket.png
       Zoomed active-pocket view of Cellular AKAP7 (PDB 2VFK, 1.50 A + 5'-AMP):
       Y88 (DYQ) H-bonding G216.O (2.68 A) and E217 bracing R219 (2.83 A) over 5'-AMP.
  3. output/publication_figures/pymol_panels/panel_fig5c_rva_pocket.png
       Matched-camera zoomed view of Viral RVA VP3 (PDB 6O6B:A, 2.70 A cryo-EM, superposed
       onto 2VFK): A694.N-G789.O (3.05 A) and D695.O-Q790.NE2 (3.36 A; 2.74 A in 4RPT),
       showing Q790 carbonyl facing R792 above superposed 5'-AMP reference.
"""

import os
import shutil
import subprocess
from PIL import Image, ImageChops

OUT_DIR = "output/publication_figures/pymol_panels"
os.makedirs(OUT_DIR, exist_ok=True)
PYMOL = os.environ.get("PYMOL_BIN") or shutil.which("pymol") or "pymol"

COMMON_SETUP = """
bg_color white
set auto_zoom, off
set ray_opaque_background, on
set antialias, 2
set orthoscopic, on
set depth_cue, 0
set ray_shadows, 0
set ambient, 0.38
set direct, 0.62
set specular, 0.20
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set cartoon_oval_length, 1.15
set cartoon_oval_width, 0.26
set cartoon_loop_radius, 0.26
set stick_radius, 0.21
set stick_ball, on
set stick_ball_ratio, 1.35
set dash_gap, 0.22
set dash_length, 0.26
set dash_radius, 0.11
set dash_color, black
set sphere_scale, 0.45
"""


def run_pml(pml_text: str, name: str):
    pml_path = os.path.join(OUT_DIR, f"{name}.pml")
    with open(pml_path, "w") as fh:
        fh.write(pml_text)
    proc = subprocess.run([PYMOL, "-cq", pml_path], capture_output=True, text=True)
    if proc.returncode != 0:
        print(f"[FAIL] {name}:\n{proc.stdout}\n{proc.stderr}")
        raise RuntimeError(f"PyMOL failed on {name}")
    print(f"[DONE] PyMOL rendered {name}", flush=True)


def auto_crop(path: str, pad: int = 24):
    im = Image.open(path).convert("RGB")
    bg = Image.new("RGB", im.size, (255, 255, 255))
    diff = ImageChops.difference(im, bg)
    bbox = diff.getbbox()
    if bbox:
        x0 = max(0, bbox[0] - pad)
        y0 = max(0, bbox[1] - pad)
        x1 = min(im.size[0], bbox[2] + pad)
        y1 = min(im.size[1], bbox[3] + pad)
        im.crop((x0, y0, x1, y1)).save(path, dpi=(300, 300))
        print(f"[CROP] {os.path.basename(path)} -> {(x1 - x0)}x{(y1 - y0)}")


def main():
    p_2vfk = os.path.abspath("results/ws3_structures/pdb_refs/2VFK_raw.pdb")
    p_4rpt = os.path.abspath("results/ws4_motif_coevolution/struct/pdb_downloads/4RPT.pdb")
    p_6o6b = os.path.abspath("results/ws4_motif_coevolution/struct/pdb_downloads/6O6B.pdb")

    # ------------------------------------------------------------------
    # 1. Panel 5B: Whole-domain overlay of 2VFK (+5'-AMP) and 4RPT:A
    # ------------------------------------------------------------------
    out_5b = os.path.abspath(os.path.join(OUT_DIR, "panel_fig5b_motifs_3d.png"))
    pml_5b = COMMON_SETUP + f"""
load {p_2vfk}, akap7
load {p_4rpt}, rva
remove akap7 and not (chain A)
remove rva and not (chain A)
remove solvent or resn MLI or resn EDO or resn SO4 or resn GOL
super (rva and polymer and name CA), (akap7 and polymer and name CA)

hide everything
show cartoon, akap7 and polymer
show cartoon, rva and polymer

set_color scaf_akap, [0.80, 0.84, 0.89]
set_color scaf_rva,  [0.58, 0.82, 0.74]
set_color m_pxxf,    [0.11, 0.31, 0.85]
set_color m_hp,      [0.06, 0.46, 0.43]
set_color m_turn,    [0.43, 0.16, 0.85]
set_color m_rloop,   [0.86, 0.15, 0.15]
set_color m_amp,     [0.85, 0.47, 0.02]
set_color m_cat,     [0.12, 0.16, 0.23]
set_color m_l94,     [0.95, 0.25, 0.10]

color scaf_akap, akap7
color scaf_rva, rva
set cartoon_transparency, 0.45, akap7 and not (resi 90-93+179-189+209-212+215-219)
set cartoon_transparency, 0.52, rva

# Color the 4 AKAP7-family motifs vividly on 2VFK and softly on 4RPT
color m_pxxf,  akap7 and resi 90-93
color m_pxxf,  rva and resi 697-700
color m_hp,    akap7 and resi 179-189
color m_hp,    rva and resi 758-767
color m_turn,  akap7 and resi 209-212
color m_turn,  rva and resi 782-785
color m_rloop, akap7 and resi 215-219
color m_rloop, rva and resi 788-792

# Key sidechains + 5'-AMP + Catalytic His/Thr + L94P equivalent site (2VFK K187 CA)
show sticks, akap7 and resn AMP
color m_amp, akap7 and resn AMP and elem C
util.cnc akap7 and resn AMP
set stick_radius, 0.24, akap7 and resn AMP

show sticks, akap7 and resi 132+134+224+226 and not (name C+O+N)
color m_cat, akap7 and resi 132+134+224+226 and elem C
util.cnc akap7 and resi 132+134+224+226

show sticks, akap7 and resi 219 and not (name C+O+N)
color m_rloop, akap7 and resi 219 and elem C
util.cnc akap7 and resi 219

show sticks, akap7 and resi 90+93 and not (name C+O+N)
color m_pxxf, akap7 and resi 90+93 and elem C
util.cnc akap7 and resi 90+93

show spheres, akap7 and resi 187 and name CA
color m_l94, akap7 and resi 187 and name CA
set sphere_scale, 0.88, akap7 and resi 187 and name CA

show spheres, akap7 and resi 212 and name CA
color m_turn, akap7 and resi 212 and name CA
set sphere_scale, 0.70, akap7 and resi 212 and name CA

orient akap7 and polymer
turn y, -28
turn x, 22
turn z, 8
zoom akap7 and polymer, 1.8
ray 1800, 1400
png {out_5b}, dpi=300
"""
    run_pml(pml_5b, "fig5b_motifs_3d")

    # ------------------------------------------------------------------
    # 2 & 3. Panel 5C: Matched-camera zoomed views of 2VFK (Left) & 6O6B:A (Right)
    # ------------------------------------------------------------------
    out_5c_left = os.path.abspath(os.path.join(OUT_DIR, "panel_fig5c_akap7_pocket.png"))
    out_5c_right = os.path.abspath(os.path.join(OUT_DIR, "panel_fig5c_rva_pocket.png"))
    pml_5c = COMMON_SETUP + f"""
load {p_2vfk}, akap7
load {p_6o6b}, vp3_full
create rva_pde, vp3_full and chain A and resi 690-835
delete vp3_full
remove akap7 and not (chain A)
remove solvent or resn MLI or resn EDO or resn SO4 or resn 5GP

# Align 6O6B:A PDE domain tightly onto 2VFK
super (rva_pde and polymer and name CA), (akap7 and polymer and name CA)

set_color scaf_light, [0.86, 0.89, 0.92]
set_color up_blue,    [0.11, 0.31, 0.85]
set_color rloop_red,  [0.86, 0.15, 0.15]
set_color amp_gold,   [0.85, 0.47, 0.02]

# ---- LEFT VIEW: Cellular AKAP7 (2VFK + 5'-AMP) ----
hide everything
show cartoon, akap7 and polymer
color scaf_light, akap7
set cartoon_transparency, 0.72, akap7
set cartoon_transparency, 0.12, akap7 and resi 88-92+215-219
color up_blue, akap7 and resi 88-89
color rloop_red, akap7 and resi 215-219

# Upstream Y88 (DYQ) sticks
show sticks, akap7 and resi 88 and (name CB+CG+CD1+CD2+CE1+CE2+CZ+OH+CA+C+O+N)
color up_blue, akap7 and resi 88 and elem C
util.cnc akap7 and resi 88

# R-loop G216 (backbone), E217 (sidechain), R219 (sidechain)
show sticks, akap7 and resi 216 and (name N+CA+C+O)
show sticks, akap7 and resi 217 and not (name N+O)
show sticks, akap7 and resi 219 and not (name C+O+N)
color rloop_red, akap7 and resi 216+217+219 and elem C
util.cnc akap7 and resi 216+217+219

# 5'-AMP substrate
show sticks, akap7 and resn AMP
color amp_gold, akap7 and resn AMP and elem C
util.cnc akap7 and resn AMP
set stick_radius, 0.22, akap7 and resn AMP

# Experimental H-bonds in 2VFK (Y88.OH-G216.O = 2.68 A; E217.OE1-R219.NH2 = 2.83 A)
distance hb_yg, (akap7 and resi 88 and name OH), (akap7 and resi 216 and name O)
distance hb_er, (akap7 and resi 217 and name OE1), (akap7 and resi 219 and name NH2)
hide labels
set dash_color, black, hb_yg
set dash_color, black, hb_er

# Set optimal camera looking squarely at the upstream <-> R-loop <-> AMP triangle
select focus_c, (akap7 and (resi 88+216+217+219 or resn AMP)) or (rva_pde and resi 694+695+789+790+792)
orient focus_c
turn x, 16
turn y, -16
turn z, 14
zoom focus_c, 3.0
ray 1400, 1300
png {out_5c_left}, dpi=300

# ---- RIGHT VIEW: Viral RVA VP3 (6O6B:A cryo-EM, IDENTICAL CAMERA!) ----
disable akap7
disable hb_yg
disable hb_er

# Keep 5'-AMP from 2VFK as translucent reference (auto_zoom is OFF!)
create amp_ref, akap7 and resn AMP
enable amp_ref
hide everything, amp_ref
show sticks, amp_ref
color amp_gold, amp_ref and elem C
util.cnc amp_ref
set stick_transparency, 0.56, amp_ref
set stick_radius, 0.19, amp_ref

enable rva_pde
hide everything, rva_pde
show cartoon, rva_pde and polymer
color scaf_light, rva_pde
set cartoon_transparency, 0.72, rva_pde
set cartoon_transparency, 0.12, rva_pde and resi 694-699+788-792
color up_blue, rva_pde and resi 694-696
color rloop_red, rva_pde and resi 788-792

# Upstream A694-D695 (ADD) sticks
show sticks, rva_pde and resi 694 and (name N+CA+CB+C+O)
show sticks, rva_pde and resi 695 and (name N+CA+C+O+CB+CG+OD1+OD2)
color up_blue, rva_pde and resi 694+695 and elem C
util.cnc rva_pde and resi 694+695

# R-loop G789 (backbone), Q790 (full sidechain + CA), R792 (sidechain)
show sticks, rva_pde and resi 789 and (name N+CA+C+O)
show sticks, rva_pde and resi 790 and not (name N+O)
show sticks, rva_pde and resi 792 and not (name C+O+N)
color rloop_red, rva_pde and resi 789+790+792 and elem C
util.cnc rva_pde and resi 789+790+792

# Experimental H-bonds in 6O6B:A (A694.N-G789.O = 3.05 A; D695.O-Q790.NE2 = 3.36 A)
distance hb_ag, (rva_pde and resi 694 and name N), (rva_pde and resi 789 and name O)
distance hb_dq, (rva_pde and resi 695 and name O), (rva_pde and resi 790 and name NE2)
hide labels
set dash_color, black, hb_ag
set dash_color, black, hb_dq

ray 1400, 1300
png {out_5c_right}, dpi=300
"""
    run_pml(pml_5c, "fig5c_pockets_3d")

    # Auto-crop only 5B; keep 5C left & right identical matched-camera 1400x1300 frames
    auto_crop(out_5b, pad=22)


if __name__ == "__main__":
    main()
