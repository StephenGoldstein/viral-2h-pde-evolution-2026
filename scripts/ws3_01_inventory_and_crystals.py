#!/usr/bin/env python3
"""
Workstream 3 - Step 1: Complete Structural Inventory, Crystal Ref Fetching,
and pLDDT >= 70 Masking for PNAS 2024 Viral PDE Reanalysis.

Strict compliance with AGENTS.md & ANTI_MEMORY_AND_PITFALLS.md:
- Read-only access to original_data/
- Writes ONLY to results/ws3_structures/
- Strict separation of Rodent_AlphaCoV (AncAlphaCoV) vs Shrew_AlphaCoV (ShrewOrf4)
- Inspects all chains, HETATMs (including MSE), and resolutions of crystal refs
"""

import json
import os
import shutil
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
ORIG_STRUCT_DIR = REPO_ROOT / "original_data" / "structural_models"

OUT_DIR = REPO_ROOT / "results" / "ws3_structures"
PDB_REF_DIR = OUT_DIR / "pdb_refs"
MASKED_DIR = OUT_DIR / "masked_plddt70"
LOCAL_2VFK = PDB_REF_DIR / "2VFK_raw.pdb"

PDB_REF_DIR.mkdir(parents=True, exist_ok=True)
MASKED_DIR.mkdir(parents=True, exist_ok=True)

CRYSTAL_REFS = {
    "2VFK": {
        "label": "2VFK_HsAKAP7_AMP",
        "clade": "Host_AKAP7",
        "domain_type": "crystal",
        "description": "Human AKAP7 (AKAP18 delta) central PDE domain + AMP (Gold et al. 2008)",
        "preferred_chain": "A",
    },
    "2VFY": {
        "label": "2VFY_HsAKAP7_apo",
        "clade": "Host_AKAP7",
        "domain_type": "crystal",
        "description": "Human AKAP7 (AKAP18 delta) central PDE domain apo (Gold et al. 2008)",
        "preferred_chain": "A",
    },
    "4Z5V": {
        "label": "4Z5V_MHV_NS2",
        "clade": "Embeco",
        "domain_type": "crystal",
        "description": "MHV NS2 PDE domain X-ray crystal (Sui et al. 2016)",
        "preferred_chain": "A",
    },
    "4RPT": {
        "label": "4RPT_RVA_VP3",
        "clade": "RVA",
        "domain_type": "crystal",
        "description": "Rotavirus A VP3 PDE domain X-ray crystal 1.35A (Ogden et al. 2015)",
        "preferred_chain": "A",
    },
    "5AF2": {
        "label": "5AF2_RVA_VP3",
        "clade": "RVA",
        "domain_type": "crystal",
        "description": "Rotavirus A VP3 PDE domain X-ray crystal 1.39A (Brandmann & Jinek 2015)",
        "preferred_chain": "A",
    },
}

# Explicit, verified taxonomy for all 23 deposited AF2 v2.1.2 models.
# AM-05: Rodent_AlphaCoV and Shrew_AlphaCoV are STRICTLY separated.
AF2_TAXONOMY = {
    "AncEmbeco_Core": ("Embeco", "core", "Ancestral Embecovirus NS2 core (aa 9-189)"),
    "AncEmbeco": ("Embeco", "full-length", "Ancestral Embecovirus NS2 full-length"),
    "AncGrimso": ("Embeco", "full-length", "Ancestral Grimso-clade Embecovirus NS2"),
    "AncHKU24": ("Embeco", "full-length", "Ancestral HKU24-clade Embecovirus NS2"),
    "AncMHV": ("Embeco", "full-length", "Ancestral MHV-clade Embecovirus NS2"),
    "AncAlphaCoV_Core": ("Rodent_AlphaCoV", "core", "Ancestral Rodent alpha-CoV NS2 core (aa 7-188)"),
    "AncAlphaCoV": ("Rodent_AlphaCoV", "full-length", "Ancestral Rodent alpha-CoV NS2 full-length"),
    "ShrewOrf4": ("Shrew_AlphaCoV", "full-length", "Shrew alpha-CoV KY370053 degraded non-functional ORF4"),
    "AncMERS_Core": ("Merbeco", "core", "Ancestral MERS-clade NS4b core"),
    "AncHKU4_Core": ("Merbeco", "core", "Ancestral HKU4-clade NS4b core"),
    "AncMerbeco": ("Merbeco", "full-length", "Ancestral Merbecovirus NS4b full-length"),
    "AncHKU25": ("Merbeco", "full-length", "Ancestral HKU25-clade NS4b full-length"),
    "AncMERS": ("Merbeco", "full-length", "Ancestral MERS-clade NS4b full-length"),
    "AncHKU4": ("Merbeco", "full-length", "Ancestral HKU4-clade NS4b full-length"),
    "AncToV": ("Torovirus", "compact", "Ancestral Torovirus ORF1a C-term PDE"),
    "AncRVA": ("RVA", "compact", "Ancestral Rotavirus A VP3 C-term PDE"),
    "AncRVBG": ("RVBG", "compact", "Ancestral Rotavirus B/G VP3 C-term PDE"),
    "AncRVB": ("RVBG", "compact", "Ancestral Rotavirus B VP3 C-term PDE"),
    "AncRVG": ("RVBG", "compact", "Ancestral Rotavirus G VP3 C-term PDE"),
    "AncRVG_chicken": ("RVBG", "compact", "Ancestral Chicken-clade RVG VP3 PDE"),
    "AncRVG_waterbird": ("RVBG", "compact", "Ancestral Waterbird-clade RVG VP3 PDE"),
    "RVBactive_GU_391303": ("RVBG", "compact", "Extant active RVB VP3 PDE (GU391303, Ogden et al. 2015)"),
    "RVGinactive_NC_021589": ("RVBG", "compact", "Extant inactive RVG VP3 PDE (NC_021589, Ogden et al. 2015)"),
}


def fetch_crystal_pdbs():
    """Download crystal PDBs from RCSB (using local 2VFK copy for provenance verification)."""
    meta = {}
    for pdb_id, info in CRYSTAL_REFS.items():
        raw_path = PDB_REF_DIR / f"{pdb_id}_raw.pdb"
        status = "downloaded"
        if raw_path.exists() and raw_path.stat().st_size > 0:
            status = "cached_local"
        elif pdb_id == "2VFK" and LOCAL_2VFK.exists() and LOCAL_2VFK.resolve() != raw_path.resolve():
            shutil.copy2(LOCAL_2VFK, raw_path)
            status = "copied_from_local_2VFK"
        else:
            url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
            try:
                urllib.request.urlretrieve(url, raw_path)
            except Exception as exc:
                print(f"[WARN] Failed to download {pdb_id}: {exc}")
                meta[pdb_id] = {**info, "status": f"failed: {exc}"}
                continue

        # Also query RCSB REST metadata for resolution & title
        rcsb_res = None
        rcsb_title = None
        try:
            with urllib.request.urlopen(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", timeout=10) as r:
                d = json.loads(r.read())
                rcsb_res = d.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0]
                rcsb_title = d.get("struct", {}).get("title", "")
        except Exception:
            pass

        # Parse chains, standard residues, MSE residues, and non-water HETATMs
        parser = PDBParser(QUIET=True)
        struct = parser.get_structure(pdb_id, str(raw_path))
        model = next(struct.get_models())
        chain_info = {}
        ligands = []
        for chain in model:
            std_res = []
            mse_res = []
            het_names = []
            for res in chain:
                hetflag, resseq, icode = res.id
                resname = res.get_resname().strip()
                if hetflag == " " and "CA" in res:
                    std_res.append((resseq, resname))
                elif resname == "MSE" and "CA" in res:
                    mse_res.append((resseq, resname))
                elif hetflag != " " and resname != "HOH":
                    het_names.append(f"{resname}:{chain.id}{resseq}")
            if std_res or mse_res:
                all_res = sorted(std_res + mse_res, key=lambda x: x[0])
                chain_info[chain.id] = {
                    "n_std_ca": len(std_res),
                    "n_mse_ca": len(mse_res),
                    "n_total_ca": len(all_res),
                    "res_min": all_res[0][0],
                    "res_max": all_res[-1][0],
                    "ligands": het_names,
                }
            ligands.extend(het_names)

        # Pick best chain: preferred if exists and has longest or equal length, else longest
        best_chain = info["preferred_chain"]
        if best_chain not in chain_info:
            best_chain = max(chain_info, key=lambda c: chain_info[c]["n_total_ca"])
        else:
            max_len = max(v["n_total_ca"] for v in chain_info.values())
            if chain_info[best_chain]["n_total_ca"] < max_len:
                # Choose most complete chain
                best_chain = max(chain_info, key=lambda c: chain_info[c]["n_total_ca"])

        # Write clean single-chain protein-only PDB (converting MSE->MET ATOM if any, keeping altloc ' ' or 'A')
        clean_path = PDB_REF_DIR / f"{info['label']}.pdb"
        seq_chars = []
        bfactors = []
        res_nums = []
        clean_lines = []
        seen_atoms = set()
        with open(raw_path, "r") as fh:
            for line in fh:
                if line.startswith(("ATOM  ", "HETATM")):
                    rec = line[:6].strip()
                    atom_name = line[12:16].strip()
                    altloc = line[16]
                    resname = line[17:20].strip()
                    ch = line[21]
                    resseq_str = line[22:26]
                    icode = line[26]
                    if ch != best_chain:
                        continue
                    if altloc not in (" ", "A", "1"):
                        continue
                    # Standard amino acids or MSE selenomethionine
                    is_mse = (rec == "HETATM" and resname == "MSE")
                    if rec == "ATOM" or is_mse:
                        key = (resseq_str, icode, atom_name)
                        if key in seen_atoms:
                            continue
                        seen_atoms.add(key)
                        out_line = line
                        if is_mse:
                            # Convert MSE to MET ATOM record for US-align compatibility
                            atom_fixed = " SD " if atom_name == "SE" else line[12:16]
                            elem_fixed = " S" if atom_name == "SE" else line[76:78]
                            out_line = (
                                "ATOM  "
                                + line[6:12]
                                + atom_fixed
                                + " "
                                + "MET"
                                + line[20:76]
                                + elem_fixed
                                + line[78:]
                            )
                        else:
                            out_line = line[:16] + " " + line[17:]
                        clean_lines.append(out_line)
                        if atom_name == "CA":
                            aa3 = "MET" if is_mse else resname
                            seq_chars.append(seq1(aa3, custom_map={"MSE": "M"}))
                            bfactors.append(float(line[60:66]))
                            res_nums.append(int(resseq_str.strip()))
        clean_lines.append("TER\nEND\n")
        with open(clean_path, "w") as out_fh:
            out_fh.writelines(clean_lines)

        meta[pdb_id] = {
            **info,
            "status": status,
            "resolution_A": rcsb_res,
            "rcsb_title": rcsb_title,
            "selected_chain": best_chain,
            "all_chains": chain_info,
            "ligands": ligands,
            "raw_pdb": str(raw_path.relative_to(REPO_ROOT)),
            "clean_pdb": str(clean_path.relative_to(REPO_ROOT)),
            "length_aa": len(seq_chars),
            "res_start": min(res_nums) if res_nums else None,
            "res_end": max(res_nums) if res_nums else None,
            "mean_bfactor": round(float(np.mean(bfactors)), 2) if bfactors else None,
            "sequence": "".join(seq_chars),
        }
        print(
            f"[CRYSTAL] {pdb_id} ({info['label']}) | res={rcsb_res}A | chain={best_chain} "
            f"| len={len(seq_chars)} aa | MSE={chain_info[best_chain]['n_mse_ca']} "
            f"| ligs={chain_info[best_chain]['ligands'][:6]}"
        )
    return meta


class PLDDTSelect(Select):
    """Select residues whose CA B-factor (pLDDT) >= threshold."""
    def __init__(self, keep_res_ids):
        self.keep_res_ids = keep_res_ids

    def accept_residue(self, residue):
        return residue.id in self.keep_res_ids


def analyze_af2_models():
    """Inventory all 23 AF2 models, extract per-residue pLDDT, and write pLDDT>=70 masked PDBs."""
    pdb_files = sorted(ORIG_STRUCT_DIR.glob("*_ranked_0.pdb"))
    assert len(pdb_files) == 23, f"Expected 23 AF2 models, found {len(pdb_files)}"

    parser = PDBParser(QUIET=True)
    io = PDBIO()

    inv_rows = []
    per_res_rows = []

    for pdb_path in pdb_files:
        name = pdb_path.name.replace("_ranked_0.pdb", "")
        assert name in AF2_TAXONOMY, f"Unmapped AF2 model: {name}"
        clade, domain_type, desc = AF2_TAXONOMY[name]

        struct = parser.get_structure(name, str(pdb_path))
        model = next(struct.get_models())
        chain = next(model.get_chains())

        residues = [r for r in chain if r.id[0] == " " and "CA" in r]
        res_nums = [r.id[1] for r in residues]
        plddts = np.array([float(r["CA"].get_bfactor()) for r in residues], dtype=float)
        seq = "".join(seq1(r.get_resname()) for r in residues)

        n_res = len(residues)
        mask70 = plddts >= 70.0
        mask80 = plddts >= 80.0
        mask90 = plddts >= 90.0

        # Localize N-terminal and C-terminal disordered tails (consecutive <70 at ends)
        idx_ge70 = np.where(mask70)[0]
        if len(idx_ge70) > 0:
            first_ge70 = int(idx_ge70[0])
            last_ge70 = int(idx_ge70[-1])
            nterm_tail_lt70 = first_ge70
            cterm_tail_lt70 = n_res - 1 - last_ge70
            internal_lt70 = int(np.sum(~mask70[first_ge70 : last_ge70 + 1]))
            core_span_start = res_nums[first_ge70]
            core_span_end = res_nums[last_ge70]
        else:
            nterm_tail_lt70 = n_res
            cterm_tail_lt70 = 0
            internal_lt70 = 0
            core_span_start = None
            core_span_end = None

        # Write pLDDT >= 70 masked PDB (strictly retaining all residues with CA pLDDT >= 70.0)
        keep_ids = {r.id for r, keep in zip(residues, mask70) if keep}
        masked_path = MASKED_DIR / f"{name}_plddt70.pdb"
        io.set_structure(struct)
        io.save(str(masked_path), PLDDTSelect(keep_ids))

        # Verify masked PDB length
        n_masked = len(keep_ids)
        assert n_masked == int(np.sum(mask70))

        inv_rows.append({
            "model": name,
            "source_type": "AF2_v2.1.2",
            "clade": clade,
            "domain_type": domain_type,
            "description": desc,
            "pdb_path": str(pdb_path.relative_to(REPO_ROOT)),
            "masked_pdb_path": str(masked_path.relative_to(REPO_ROOT)),
            "length_aa": n_res,
            "masked_length_aa": n_masked,
            "mean_plddt": round(float(np.mean(plddts)), 2),
            "median_plddt": round(float(np.median(plddts)), 2),
            "std_plddt": round(float(np.std(plddts)), 2),
            "min_plddt": round(float(np.min(plddts)), 2),
            "max_plddt": round(float(np.max(plddts)), 2),
            "pct_ge70": round(100.0 * float(np.mean(mask70)), 2),
            "pct_ge80": round(100.0 * float(np.mean(mask80)), 2),
            "pct_ge90": round(100.0 * float(np.mean(mask90)), 2),
            "mean_plddt_ge70_subset": round(float(np.mean(plddts[mask70])), 2) if n_masked > 0 else np.nan,
            "nterm_tail_lt70_aa": nterm_tail_lt70,
            "cterm_tail_lt70_aa": cterm_tail_lt70,
            "internal_lt70_aa": internal_lt70,
            "ge70_span_start": core_span_start,
            "ge70_span_end": core_span_end,
            "resolution_A": np.nan,
            "sequence": seq,
        })

        for rnum, aa, pld in zip(res_nums, seq, plddts):
            per_res_rows.append({
                "model": name,
                "clade": clade,
                "domain_type": domain_type,
                "res_num": rnum,
                "rel_pos": round((rnum - res_nums[0]) / max(1, (res_nums[-1] - res_nums[0])), 4),
                "aa": aa,
                "plddt": round(float(pld), 2),
                "ge70": bool(pld >= 70.0),
            })

    return inv_rows, per_res_rows


def main():
    print("=== Fetching & cleaning experimental crystal structures ===")
    crystal_meta = fetch_crystal_pdbs()

    print("\n=== Analyzing all 23 AF2 models & creating pLDDT >= 70 masked PDBs ===")
    af2_rows, per_res_rows = analyze_af2_models()

    # Add crystal rows into combined model inventory
    crystal_rows = []
    for pdb_id, m in crystal_meta.items():
        if "clean_pdb" not in m:
            continue
        crystal_rows.append({
            "model": m["label"],
            "source_type": "Xray_crystal",
            "clade": m["clade"],
            "domain_type": m["domain_type"],
            "description": m["description"],
            "pdb_path": m["clean_pdb"],
            "masked_pdb_path": m["clean_pdb"],  # Crystal structures are not pLDDT-masked
            "length_aa": m["length_aa"],
            "masked_length_aa": m["length_aa"],
            "mean_plddt": np.nan,
            "median_plddt": np.nan,
            "std_plddt": np.nan,
            "min_plddt": np.nan,
            "max_plddt": np.nan,
            "pct_ge70": np.nan,
            "pct_ge80": np.nan,
            "pct_ge90": np.nan,
            "mean_plddt_ge70_subset": np.nan,
            "nterm_tail_lt70_aa": 0,
            "cterm_tail_lt70_aa": 0,
            "internal_lt70_aa": 0,
            "ge70_span_start": m["res_start"],
            "ge70_span_end": m["res_end"],
            "resolution_A": m["resolution_A"],
            "sequence": m["sequence"],
        })

    inv_df = pd.DataFrame(af2_rows + crystal_rows)
    per_res_df = pd.DataFrame(per_res_rows)

    inv_csv = OUT_DIR / "model_inventory.csv"
    per_res_csv = OUT_DIR / "per_residue_plddt.csv"
    meta_json = OUT_DIR / "crystal_refs_metadata.json"

    inv_df.to_csv(inv_csv, index=False)
    per_res_df.to_csv(per_res_csv, index=False)
    with open(meta_json, "w") as fh:
        json.dump(crystal_meta, fh, indent=2)

    print(f"\nSaved {len(inv_df)} total models ({len(af2_rows)} AF2 + {len(crystal_rows)} crystal) to {inv_csv}")
    print(f"Saved {len(per_res_df)} per-residue pLDDT records to {per_res_csv}")
    print("\n--- Summary of AF2 pLDDT & disordered tails ---")
    cols = [
        "model", "clade", "domain_type", "length_aa", "masked_length_aa",
        "mean_plddt", "median_plddt", "min_plddt", "pct_ge70",
        "nterm_tail_lt70_aa", "cterm_tail_lt70_aa", "internal_lt70_aa",
    ]
    print(inv_df[inv_df["source_type"] == "AF2_v2.1.2"][cols].to_string(index=False))


if __name__ == "__main__":
    main()
