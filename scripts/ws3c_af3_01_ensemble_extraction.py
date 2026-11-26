#!/usr/bin/env python3
"""
Workstream 3c (AlphaFold 3 Validation) - Step 1:
Extract complete 5-model ensemble metrics (model_0..4) across ALL 24 unique AF3 Server jobs
plus the explicit duplicate seed replicate (ancalphacov_core_amp_2 -> 25 folders, 125 models).
Also export clean protein Chain A PDBs (and pLDDT>=70 masked PDBs) for US-align benchmarking.
Deterministic; zero random calls.
"""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
AF3_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "af3_predictions"
OUT_DIR = REPO_ROOT / "results" / "ws3c_af3_validation"
PDB_OUT = OUT_DIR / "pdb_chainA"
PDB_MASK70_OUT = OUT_DIR / "pdb_chainA_plddt70"
OUT_DIR.mkdir(parents=True, exist_ok=True)
PDB_OUT.mkdir(parents=True, exist_ok=True)
PDB_MASK70_OUT.mkdir(parents=True, exist_ok=True)

# Canonical ordered job list (24 unique jobs + 1 explicit seed replicate)
JOB_CATALOG = [
    # Group 1: RVB/RVG 4-Phase Cascade & 4-Step Rescue Ladder (15 jobs)
    ("rvbactive_gu391303_apo", "RVBactive_GU391303_apo", "Group1_RVBG_Cascade", False),
    ("rvbactive_gu391303_amp", "RVBactive_GU391303_AMP", "Group1_RVBG_Cascade", False),
    ("ancrvbg_n1_amp", "AncRVBG_N1_AMP", "Group1_RVBG_Cascade", False),
    ("ancrvg_n2_amp", "AncRVG_N2_AMP", "Group1_RVBG_Cascade", False),
    ("rvg_duck_mt894415_amp", "RVG_Duck_MT894415_AMP", "Group1_RVBG_Cascade", False),
    ("rvg_gull_pp239051_amp", "RVG_Gull_PP239051_AMP", "Group1_RVBG_Cascade", False),
    ("rvg_avocet_mh453852_amp", "RVG_Avocet_MH453852_AMP", "Group1_RVBG_Cascade", False),
    ("ancrvg_phase2_n5_hmrhmn_amp", "AncRVG_Phase2_N5_HMRHMN_AMP", "Group1_RVBG_Cascade", False),
    ("rvg_pigeon_kc876012_amp", "RVG_Pigeon_KC876012_AMP", "Group1_RVBG_Cascade", False),
    ("rvginactive_nc021589_apo", "RVGinactive_NC021589_apo", "Group1_RVBG_Cascade", False),
    ("rvginactive_nc021589_amp", "RVGinactive_NC021589_AMP", "Group1_RVBG_Cascade", False),
    ("rvginact_mut1_n90t_amp", "RVGinact_mut1_N90T_AMP", "Group1_RVBG_Rescue", False),
    ("rvginact_mut2_n90t_k98p_amp", "RVGinact_mut2_N90T_K98P_AMP", "Group1_RVBG_Rescue", False),
    ("rvginact_mut3_n90t_loopddgdip_amp", "RVGinact_mut3_N90T_LoopDDGDIP_AMP", "Group1_RVBG_Rescue", False),
    ("rvginact_mut4_n90t_loop_clamps_amp", "RVGinact_mut4_N90T_Loop_Clamps_AMP", "Group1_RVBG_Rescue", False),
    # Group 2: Merbecovirus Missing Model & Fig. 6E (4 jobs)
    ("ancmerbeco_core_amp", "AncMerbeco_Core_AMP", "Group2_Merbeco", False),
    ("ancmerbeco_fl_amp", "AncMerbeco_FL_AMP", "Group2_Merbeco", False),
    ("anchku25_fl_amp", "AncHKU25_FL_AMP", "Group2_Merbeco", False),
    ("anchku4_core_amp", "AncHKU4_Core_AMP", "Group2_Merbeco", False),
    # Group 3: Outgroup-Free Viral-Only Ancestors (3 jobs)
    ("ancembeco_viralonly_amp", "AncEmbeco_viralOnly_AMP", "Group3_ViralOnly_ASR", False),
    ("ancmerbeco_viralonly_amp", "AncMerbeco_viralOnly_AMP", "Group3_ViralOnly_ASR", False),
    ("ancrvbg_viralonly_amp", "AncRVBG_viralOnly_AMP", "Group3_ViralOnly_ASR", False),
    # Group 4: Shrew vs Rodent AlphaCoV (2 unique jobs + 1 explicit seed replicate)
    ("shreworf4_ky370053_amp", "ShrewOrf4_KY370053_AMP", "Group4_Shrew_vs_Rodent", False),
    ("ancalphacov_core_amp", "AncAlphaCoV_Core_AMP", "Group4_Shrew_vs_Rodent", False),
    ("ancalphacov_core_amp_2", "AncAlphaCoV_Core_AMP_rep2", "Group4_Shrew_vs_Rodent_Replicate", True),
]

RVBG_CLEFT_COLS_1BASED = [16, 17, 18, 50, 53, 54, 81, 83, 84, 85, 86, 88, 89, 90]


class ChainASelect(Select):
    def __init__(self, keep_resnums: set[int] | None = None):
        self.keep = keep_resnums

    def accept_chain(self, chain):
        return chain.id == "A"

    def accept_residue(self, residue):
        if residue.id[0] != " ":
            return False
        if self.keep is not None and residue.id[1] not in self.keep:
            return False
        return True


def find_cleft_resnums(job_name: str, seq: str) -> list[int]:
    """Identify exact 1-based catalytic cleft residue indices for cleft pLDDT / PAE metrics."""
    if any(k in job_name for k in ("RVB", "RVG")):
        # Note: all RVB/RVG sequences (incl. 114-aa duck MT894415 with gap at col 95) share exact 1-94 numbering!
        return [c for c in RVBG_CLEFT_COLS_1BASED if c <= len(seq)]
    # For CoV/Shrew sequences, locate exact catalytic Hx[ST] motifs (or conserved H1/H2 in ShrewOrf4)
    hits = [m.start() + 1 for m in re.finditer(r"H[ILVMCFYW][ST]", seq)]
    if len(hits) >= 2:
        # Take first and last canonical Hx[ST] pair ± 2 flanking residues
        m1, m2 = hits[0], hits[-1]
        # Prefer pair separated by 65..125 aa (standard 2H PDE spacing!)
        best_pair = None
        for a in hits:
            for b in hits:
                if 65 <= (b - a) <= 130:
                    best_pair = (a, b)
                    break
            if best_pair:
                break
        if best_pair:
            m1, m2 = best_pair
        res = sorted(set(range(max(1, m1 - 1), min(len(seq), m1 + 4) + 1)) |
                     set(range(max(1, m2 - 1), min(len(seq), m2 + 4) + 1)))
        return res
    # Fallback for degraded ShrewOrf4 (H39-V40-T41 is Motif 1; Motif 2 is degraded H126-L127-K128)
    m_hvt = seq.find("HVT")
    m_hlk = seq.find("HLK")
    res = []
    if m_hvt >= 0:
        res.extend(range(m_hvt, m_hvt + 6))
    if m_hlk >= 0:
        res.extend(range(m_hlk, m_hlk + 6))
    return sorted(set(r for r in res if 1 <= r <= len(seq)))


def main():
    # Verify every folder in AF3_DIR is accounted for
    disk_folders = sorted(p.name for p in AF3_DIR.iterdir() if p.is_dir())
    catalog_folders = sorted(x[0] for x in JOB_CATALOG)
    assert disk_folders == catalog_folders, f"Folder mismatch! disk={set(disk_folders)-set(catalog_folders)} cat={set(catalog_folders)-set(disk_folders)}"

    parser = MMCIFParser(QUIET=True)
    io = PDBIO()

    rows = []
    for folder, job_name, group, is_rep in JOB_CATALOG:
        jdir = AF3_DIR / folder
        # File prefix inside folder (note ancalphacov_core_amp_2 uses prefix fold_ancalphacov_core_amp)
        jr_files = list(jdir.glob("*_job_request.json"))
        assert len(jr_files) == 1, f"Expected 1 job_request.json in {jdir}"
        prefix = jr_files[0].name.replace("_job_request.json", "")
        jr = json.loads(jr_files[0].read_text())
        seed = str(jr[0]["modelSeeds"][0]) if jr[0].get("modelSeeds") else ""
        seq_req = jr[0]["sequences"][0]["proteinChain"]["sequence"]
        has_amp = len(jr[0]["sequences"]) > 1 and "ligand" in jr[0]["sequences"][1]
        cleft_res = find_cleft_resnums(job_name, seq_req)
        cleft_set = set(cleft_res)

        for m_idx in range(5):
            sc_path = jdir / f"{prefix}_summary_confidences_{m_idx}.json"
            fd_path = jdir / f"{prefix}_full_data_{m_idx}.json"
            cif_path = jdir / f"{prefix}_model_{m_idx}.cif"
            assert sc_path.exists() and fd_path.exists() and cif_path.exists(), f"Missing model {m_idx} in {jdir}"

            sc = json.loads(sc_path.read_text())
            fd = json.loads(fd_path.read_text())

            # Parse mmCIF for Cα pLDDTs & export clean PDB Chain A
            st = parser.get_structure(f"{job_name}_m{m_idx}", str(cif_path))
            model0 = next(st.get_models())
            chA = model0["A"]
            std_res = [r for r in chA if r.id[0] == " " and "CA" in r]
            cif_seq = "".join(seq1(r.get_resname()) for r in std_res)
            assert cif_seq == seq_req, f"Sequence mismatch in {cif_path}"

            ca_plddts = np.array([float(r["CA"].get_bfactor()) for r in std_res], dtype=np.float64)
            cleft_ca_plddts = np.array([float(r["CA"].get_bfactor()) for r in std_res if r.id[1] in cleft_set], dtype=np.float64)

            # Export clean Chain A PDB for ALL 125 models + pLDDT>=70 masked PDB for model_0 (and all models)
            pdb_out = PDB_OUT / f"{job_name}_m{m_idx}.pdb"
            io.set_structure(st)
            io.save(str(pdb_out), ChainASelect())
            keep70 = {r.id[1] for r in std_res if float(r["CA"].get_bfactor()) >= 70.0}
            if len(keep70) >= 20:
                io.save(str(PDB_MASK70_OUT / f"{job_name}_m{m_idx}_p70.pdb"), ChainASelect(keep70))

            # Atom-level pLDDT from full_data JSON
            atom_chains = fd["atom_chain_ids"]
            atom_plddts = np.array(fd["atom_plddts"], dtype=np.float64)
            prot_atom_p = atom_plddts[np.array([c == "A" for c in atom_chains])]
            amp_atom_p = atom_plddts[np.array([c == "B" for c in atom_chains])] if has_amp else np.array([])

            # AMP phosphorus pLDDT from mmCIF chain B
            amp_P_plddt = np.nan
            if has_amp:
                chB = model0["B"]
                amp_res = next(iter(chB))
                assert amp_res.get_resname().strip() == "AMP", f"Unexpected ligand {amp_res.get_resname()} in {cif_path}"
                amp_P_plddt = float(amp_res["P"].get_bfactor())

            # Token-level PAE matrix
            tok_chains = fd["token_chain_ids"]
            tok_res = fd["token_res_ids"]
            pae = np.array(fd["pae"], dtype=np.float64)
            idx_A = [i for i, c in enumerate(tok_chains) if c == "A"]
            idx_B = [i for i, c in enumerate(tok_chains) if c == "B"]
            idx_cleft = [i for i, (c, r) in enumerate(zip(tok_chains, tok_res)) if c == "A" and r in cleft_set]

            pae_AB_mean = pae_AB_min = pae_BA_mean = pae_BA_min = np.nan
            pae_cleft_B_mean = pae_cleft_B_min = np.nan
            pae_min_summary_AB = pae_min_summary_BA = np.nan
            if has_amp and idx_B:
                sub_AB = pae[np.ix_(idx_A, idx_B)]
                sub_BA = pae[np.ix_(idx_B, idx_A)]
                pae_AB_mean = float(np.mean(sub_AB))
                pae_AB_min = float(np.min(sub_AB))
                pae_BA_mean = float(np.mean(sub_BA))
                pae_BA_min = float(np.min(sub_BA))
                if idx_cleft:
                    sub_cB = pae[np.ix_(idx_cleft, idx_B)]
                    pae_cleft_B_mean = float(np.mean(sub_cB))
                    pae_cleft_B_min = float(np.min(sub_cB))
                cp_pae = sc.get("chain_pair_pae_min")
                if cp_pae and len(cp_pae) >= 2:
                    pae_min_summary_AB = float(cp_pae[0][1])
                    pae_min_summary_BA = float(cp_pae[1][0])

            rows.append({
                "folder": folder,
                "job_name": job_name,
                "group": group,
                "is_duplicate_replicate": is_rep,
                "seed": seed,
                "model_idx": m_idx,
                "has_amp": has_amp,
                "protein_len": len(std_res),
                "n_res_plddt_ge70": int(np.sum(ca_plddts >= 70.0)),
                "ranking_score": float(sc["ranking_score"]),
                "ptm": float(sc["ptm"]),
                "iptm": float(sc["iptm"]) if sc["iptm"] is not None else np.nan,
                "fraction_disordered": float(sc["fraction_disordered"]),
                "has_clash": float(sc["has_clash"]),
                "prot_ca_plddt_mean": round(float(np.mean(ca_plddts)), 2),
                "prot_ca_plddt_median": round(float(np.median(ca_plddts)), 2),
                "prot_ca_frac_ge70": round(float(100.0 * np.mean(ca_plddts >= 70.0)), 1),
                "prot_ca_frac_ge90": round(float(100.0 * np.mean(ca_plddts >= 90.0)), 1),
                "prot_atom_plddt_mean": round(float(np.mean(prot_atom_p)), 2),
                "cleft_ca_plddt_mean": round(float(np.mean(cleft_ca_plddts)), 2) if len(cleft_ca_plddts) else np.nan,
                "amp_plddt_mean": round(float(np.mean(amp_atom_p)), 2) if len(amp_atom_p) else np.nan,
                "amp_plddt_min": round(float(np.min(amp_atom_p)), 2) if len(amp_atom_p) else np.nan,
                "amp_plddt_max": round(float(np.max(amp_atom_p)), 2) if len(amp_atom_p) else np.nan,
                "amp_P_plddt": round(amp_P_plddt, 2) if np.isfinite(amp_P_plddt) else np.nan,
                "pae_min_summary_AB": pae_min_summary_AB,
                "pae_min_summary_BA": pae_min_summary_BA,
                "pae_prot_to_amp_mean": round(pae_AB_mean, 2) if np.isfinite(pae_AB_mean) else np.nan,
                "pae_prot_to_amp_min": round(pae_AB_min, 2) if np.isfinite(pae_AB_min) else np.nan,
                "pae_amp_to_prot_mean": round(pae_BA_mean, 2) if np.isfinite(pae_BA_mean) else np.nan,
                "pae_amp_to_prot_min": round(pae_BA_min, 2) if np.isfinite(pae_BA_min) else np.nan,
                "pae_cleft_to_amp_mean": round(pae_cleft_B_mean, 2) if np.isfinite(pae_cleft_B_mean) else np.nan,
                "pae_cleft_to_amp_min": round(pae_cleft_B_min, 2) if np.isfinite(pae_cleft_B_min) else np.nan,
            })

    all_df = pd.DataFrame(rows)
    all_df.to_csv(OUT_DIR / "af3_all_models_metrics.csv", index=False)

    # Aggregate 5-model ensemble summaries (preserving canonical job order)
    ens_rows = []
    agg_cols = [
        "ranking_score", "ptm", "iptm", "prot_ca_plddt_mean", "cleft_ca_plddt_mean",
        "amp_plddt_mean", "amp_P_plddt", "pae_cleft_to_amp_mean", "pae_cleft_to_amp_min",
        "pae_prot_to_amp_min", "fraction_disordered", "has_clash",
    ]
    for folder, job_name, group, is_rep in JOB_CATALOG:
        sub = all_df[all_df["job_name"] == job_name].sort_values("model_idx")
        m0 = sub.iloc[0]
        erow = {
            "job_name": job_name,
            "folder": folder,
            "group": group,
            "is_duplicate_replicate": is_rep,
            "seed": m0["seed"],
            "has_amp": bool(m0["has_amp"]),
            "protein_len": int(m0["protein_len"]),
            "n_models": int(len(sub)),
            "m0_prot_ca_frac_ge70": float(m0["prot_ca_frac_ge70"]),
            "m0_prot_ca_frac_ge90": float(m0["prot_ca_frac_ge90"]),
        }
        for c in agg_cols:
            vals = sub[c].dropna().values
            erow[f"m0_{c}"] = round(float(m0[c]), 3) if pd.notna(m0[c]) else np.nan
            erow[f"mean_{c}"] = round(float(np.mean(vals)), 3) if len(vals) else np.nan
            erow[f"sd_{c}"] = round(float(np.std(vals, ddof=1)), 3) if len(vals) > 1 else np.nan
        ens_rows.append(erow)

    ens_df = pd.DataFrame(ens_rows)
    ens_df.to_csv(OUT_DIR / "af3_ensemble_summary.csv", index=False)

    pd.set_option("display.width", 260)
    pd.set_option("display.max_columns", 20)
    cols_show = [
        "job_name", "protein_len", "m0_ranking_score", "m0_ptm", "m0_iptm", "mean_iptm", "sd_iptm",
        "m0_prot_ca_plddt_mean", "m0_cleft_ca_plddt_mean", "m0_amp_plddt_mean", "mean_amp_plddt_mean",
        "m0_pae_cleft_to_amp_mean", "m0_has_clash",
    ]
    print(f"Extracted {len(all_df)} models across {len(ens_df)} folders (24 unique jobs + 1 replicate).")
    print(ens_df[cols_show].to_string(index=False))


if __name__ == "__main__":
    main()
