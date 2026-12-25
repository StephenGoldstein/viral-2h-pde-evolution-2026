.PHONY: help env fetch-data check-syntax audit-style verify-data verify-figures verify figures supplement

CONDA_ENV ?= pnas2024_reanalysis
PYTHON    ?= $(shell command -v conda >/dev/null 2>&1 && echo "conda run -n $(CONDA_ENV) python" || echo "python3")

PUB_AUDIT_SCRIPTS := \
	scripts/pub_01_main_figs_1_2.py \
	scripts/pub_02_main_figs_3_4.py \
	scripts/pub_03_supp_figs_s1_s7.py \
	scripts/pub_05_main_fig_5_motifs.py \
	scripts/pub_06_supp_fig_s9_motif_audit.py

PUB_FIGURES := \
	output/publication_figures/Fig1_PanViral_Phylogeny.png \
	output/publication_figures/Fig2_Sobecovirus_Discovery.png \
	output/publication_figures/Fig3_Revising_ASR_and_Merbeco.png \
	output/publication_figures/Fig4_RVG_Cascade_Flagship.png \
	output/publication_figures/Fig5_Motif_Coevolution.png \
	output/publication_figures/FigS1_ModelGains_and_AlignmentSensitivity.png \
	output/publication_figures/FigS2_Embeco_AlphaCoV_Transfer.png \
	output/publication_figures/FigS3_Sobecovirus_and_Soracovirus_Controls.png \
	output/publication_figures/FigS4_Nidovirus_Recombination.png \
	output/publication_figures/FigS5_ASR_Controls.png \
	output/publication_figures/FigS6_pLDDT_and_Structural_Controls.png \
	output/publication_figures/FigS7_RVG_Controls.png \
	output/publication_figures/FigS8_FullUncollapsed_ViralPDE_Trees.png \
	output/publication_figures/FigS9_WS4_Motif_Geometry_Audit.png \
	output/publication_figures/pymol_panels/panel_fig2c_sobeco_3d.png \
	output/publication_figures/pymol_panels/panel_fig5b_merbeco_tail_3d.png \
	output/publication_figures/pymol_panels/panel_fig5b_motifs_3d.png \
	output/publication_figures/pymol_panels/panel_fig5c_akap7_pocket.png \
	output/publication_figures/pymol_panels/panel_fig5c_rva_pocket.png \
	output/publication_figures/pymol_panels/panel_fig6b_rvg_loop_3d.png

help:
	@echo "Available targets:"
	@echo "  make env             Create the reproducible Conda environment ($(CONDA_ENV))"
	@echo "  make fetch-data      Fetch pinned public RCSB PDB/mmCIF & AlphaFold DB structures"
	@echo "  make check-syntax    Compile-check all tracked Python scripts"
	@echo "  make audit-style     Run AST typography & empiricism audit on publication figure scripts"
	@echo "  make verify-data     Verify read-only original_data/ integrity (83 FigShare files)"
	@echo "  make verify-figures  Verify all 14 publication PNGs and 6 PyMOL panels exist and are valid"
	@echo "  make verify          Run all verification checks (matches GitHub Actions CI)"
	@echo "  make figures         Regenerate all 5 main and 9 supplemental figures from saved results/"
	@echo "  make supplement      Rebuild interactive_supplement.html from tracked outputs"

env:
	conda env create -f environment.yml

fetch-data:
	bash scripts/fetch_external_data.sh

check-syntax:
	@echo "Checking Python syntax across tracked scripts/..."
	@$(PYTHON) -c 'import glob, os, py_compile, subprocess; res = subprocess.run(["git", "ls-files", "--cached", "--others", "--exclude-standard", "scripts/*.py"], capture_output=True, text=True); files = sorted({f for f in res.stdout.splitlines() if os.path.isfile(f)}) if res.returncode == 0 and res.stdout.strip() else sorted(glob.glob("scripts/*.py")); [py_compile.compile(f, doraise=True) for f in files]; print(f"OK: {len(files)} scripts compiled cleanly.")'

audit-style:
	@echo "Auditing publication figure scripts (Figs 1-5, S1-S7, S9)..."
	@$(PYTHON) scripts/pub_style_audit.py $(PUB_AUDIT_SCRIPTS)

verify-data:
	@echo "Verifying original_data/ integrity..."
	@$(PYTHON) -c 'from pathlib import Path; n = sum(1 for p in Path("original_data").rglob("*") if p.is_file()); assert n == 83, f"Expected 83 files in original_data/, found {n}"; print(f"OK: original_data/ intact ({n} files).")'

verify-figures:
	@echo "Verifying publication figures..."
	@$(PYTHON) -c 'from pathlib import Path; figs = "$(PUB_FIGURES)".split(); PNG_SIG = b"\x89PNG\r\n\x1a\n"; missing = [f for f in figs if not Path(f).is_file() or Path(f).read_bytes()[:8] != PNG_SIG]; assert not missing, f"Missing/invalid PNGs: {missing}"; print(f"OK: {len(figs)} publication PNGs verified.")'

verify: check-syntax audit-style verify-data verify-figures
	@echo "All repository verification checks passed."

figures:
	$(PYTHON) scripts/pub_01_main_figs_1_2.py
	$(PYTHON) scripts/pub_02_main_figs_3_4.py
	$(PYTHON) scripts/pub_03_supp_figs_s1_s7.py
	$(PYTHON) scripts/pub_04_supp_fig_s8_full_trees.py
	$(PYTHON) scripts/pub_05_main_fig_5_motifs.py
	$(PYTHON) scripts/pub_06_supp_fig_s9_motif_audit.py
	@$(MAKE) verify-figures

supplement:
	$(PYTHON) scripts/build_interactive_supplement.py
