#!/usr/bin/env python3
"""
Build and strictly validate the 24-job AlphaFold 3 Server (alphafoldserver.com)
JSON batch upload and human-readable manifest for the PNAS 2024 Viral PDE Reanalysis.

Outputs:
  - output/af3_upload/pnas2024_af3_batch.json
  - output/af3_upload/AF3_UPLOAD_MANIFEST.md

Schema verified directly against official Google DeepMind specification:
  https://github.com/google-deepmind/alphafold/blob/main/server/README.md
  - Top-level JSON array of job dicts
  - Required keys per job: name, modelSeeds ([] recommended), sequences, dialect ("alphafoldserver"), version (1)
  - Protein entity: {"proteinChain": {"sequence": "<20-AA>", "count": 1}}
  - Ligand entity:  {"ligand": {"ligand": "CCD_AMP", "count": 1}} (CCD_AMP is on the official server allowlist)
"""

import json
import re
from pathlib import Path

import dendropy
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.Seq import Seq
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
ORIG_STRUCT = REPO_ROOT / "original_data" / "structural_models"
ORIG_PHYLO = REPO_ROOT / "original_data" / "phylogenetics"
ORIG_ASR = REPO_ROOT / "original_data" / "ancestral_reconstructions"
WS2_ASR_DIR = REPO_ROOT / "results" / "ws2_asr_divergence" / "iqtree3_asr" / "track2_denovo_2vfk"
WS3B_EV_DIR = REPO_ROOT / "results" / "ws3b_rvbg_deep_dive" / "evolution"
OUT_DIR = REPO_ROOT / "output" / "af3_upload"
OUT_DIR.mkdir(parents=True, exist_ok=True)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
OFFICIAL_ALLOWED_LIGANDS = {
    "CCD_ADP", "CCD_ATP", "CCD_AMP", "CCD_GTP", "CCD_GDP",
    "CCD_FAD", "CCD_NAD", "CCD_NAP", "CCD_NDP", "CCD_HEM",
    "CCD_HEC", "CCD_PLM", "CCD_OLA", "CCD_MYR", "CCD_CIT",
    "CCD_CLA", "CCD_CHL", "CCD_BCL", "CCD_BCB",
}
SAFE_NAME_RE = re.compile(r"^[A-Za-z0-9_-]+$")


def read_single_fasta(path: Path) -> str:
    recs = list(SeqIO.parse(path, "fasta"))
    assert len(recs) == 1, f"Expected 1 record in {path}, got {len(recs)}"
    return str(recs[0].seq).strip().upper()


def read_fasta_dict(path: Path) -> dict[str, str]:
    return {r.id: str(r.seq).strip().upper() for r in SeqIO.parse(path, "fasta")}


def read_pdb_seq(path: Path) -> str:
    parser = PDBParser(QUIET=True)
    st = parser.get_structure("s", str(path))
    ch = next(next(st.get_models()).get_chains())
    return "".join(seq1(r.get_resname()) for r in ch if r.id[0] == " " and "CA" in r)


def extract_phase2_codon_asr_node13() -> tuple[str, list[str]]:
    """Extract translated ML codon ASR sequence for Phase 2 Anc(HMR+HMN) (Node13, MGK+F3X4)
    across the exact 116 RVG-occupied columns in expanded_pde_codon.fa."""
    aln_cd = read_fasta_dict(WS3B_EV_DIR / "expanded_pde_codon.fa")
    k_nc = [k for k in aln_cd if "NC_021589" in k][0]
    n_codons = len(aln_cd[k_nc]) // 3
    occ_sites = [i + 1 for i in range(n_codons) if aln_cd[k_nc][3 * i : 3 * i + 3] != "---"]
    assert len(occ_sites) == 116, f"Expected 116 RVG-occupied codon columns, got {len(occ_sites)}"

    st_cd = pd.read_csv(WS3B_EV_DIR / "iqtree3_codon" / "full34_pde_codon_asr.state", sep="\t", comment="#")
    sc = st_cd[st_cd["Node"] == "Node13"].set_index("Site")["State"]
    seq = "".join(str(Seq(sc[site]).translate()) for site in occ_sites)
    assert len(seq) == 116
    assert seq[87:90] == "HMS", f"Expected HMS at cols 88-90 in Phase 2 Node13, got {seq[87:90]}"
    assert seq[92:98] == "EDGDDK", f"Expected EDGDDK at cols 93-98 in Phase 2 Node13, got {seq[92:98]}"

    # Compare against deposited AncRVG_chicken (N4) to record exact key diffs
    anc_chk = read_single_fasta(ORIG_STRUCT / "AncRVG_chicken.fasta")
    diffs = [f"{anc_chk[i]}{i+1}{seq[i]}" for i in range(116) if anc_chk[i] != seq[i]]
    # Confirm all 6 key terrestrial-jump cleft/clamp hits are present relative to AncRVG_chicken
    for expected in ("T23E", "D35S", "N51K", "K54N", "T56V", "R105E"):
        assert expected in diffs, f"Missing expected Phase 2 hit {expected} in {diffs}"
    return seq, diffs


def extract_merbeco_core() -> tuple[str, int, int]:
    """Extract exact homologous core of AncMerbeco.fasta matching AncMERS_Core_ranked_0.pdb
    column-for-column via Merbeco_outFile_seq_marginal.txt (FastML N1 vs N13)."""
    merb_fl = read_single_fasta(ORIG_STRUCT / "AncMerbeco.fasta")
    mers_fl = read_single_fasta(ORIG_STRUCT / "AncMERS.fasta")
    mers_core = read_pdb_seq(ORIG_STRUCT / "AncMERS_Core_ranked_0.pdb")

    # Verify AncMERS_Core is exact 1-based slice [52..258] of AncMERS_FL
    i_mers = mers_fl.find(mers_core)
    assert i_mers == 51 and i_mers + len(mers_core) == len(mers_fl), "AncMERS_Core boundary mismatch!"

    # Map AncMERS residue 52 (0-based 51) onto alignment column in Merbeco FastML marginal file
    fm = read_fasta_dict(ORIG_ASR / "Merbeco_outFile_seq_marginal.txt")
    assert fm["N1"].replace("-", "").replace("X", "") == merb_fl
    assert fm["N13"].replace("-", "").replace("X", "") == mers_fl

    # Find alignment column corresponding to 1-based residue 52 of N13 (AncMERS)
    r_n13 = 0
    r_n1 = 0
    start_n1_1based = None
    for c1, c13 in zip(fm["N1"], fm["N13"]):
        if c1 not in ("-", "X"):
            r_n1 += 1
        if c13 not in ("-", "X"):
            r_n13 += 1
            if r_n13 == 52:
                assert c1 not in ("-", "X"), "Gap at homologous core start in N1!"
                start_n1_1based = r_n1
                break

    assert start_n1_1based == 46, f"Expected AncMerbeco core start = 46, got {start_n1_1based}"
    core_seq = merb_fl[start_n1_1based - 1 :]
    assert core_seq.startswith("SPLKPNDIMM") and core_seq.endswith("FPIHHDFRFWW")
    assert len(core_seq) == 201
    return core_seq, start_n1_1based, len(merb_fl)


def extract_ws2_viral_only_basal(clade: str, expected_id_2vfk: float) -> tuple[str, str, int]:
    """Extract exact Track II (de novo MAFFT-L-INS-i, unconstrained ML + midpoint rooting,
    zero AKAP7 sequence/topology) basal viral-only ancestor from B2_free_probed."""
    d = WS2_ASR_DIR / clade
    tree = dendropy.Tree.get(
        path=str(d / "B2_free_probed.treefile"),
        schema="newick",
        preserve_underscores=True,
        rooting="force-unrooted",
    )
    og = tree.find_node_with_taxon_label("__ROOT_PROBE__")
    assert og is not None, f"Missing __ROOT_PROBE__ in {d}"
    og_parent = og.parent_node
    if og_parent is not None and len(og_parent.child_nodes()) >= 3:
        basal_label = og_parent.label
    elif og_parent is not None:
        sibs = [c for c in og_parent.child_nodes() if c is not og]
        basal_label = sibs[0].label if len(sibs) == 1 else og_parent.label
    else:
        basal_label = None

    tree.reroot_at_edge(og.edge, update_bipartitions=False)
    vmrca = [c for c in tree.seed_node.child_nodes() if c is not og][0]
    if vmrca.label is None and basal_label is not None:
        vmrca.label = basal_label
    assert vmrca.label is not None

    recs = list(SeqIO.parse(d / "B2_free_probed.fa", "fasta"))
    # Strip trailing 1-column dummy probe site ('A' in __ROOT_PROBE__, verified in ws2_3)
    v_recs = [str(r.seq)[:-1].upper() for r in recs if r.id != "__ROOT_PROBE__"]
    aln_len = len(v_recs[0])

    st = pd.read_csv(d / "B2_free_probed.state", sep="\t", comment="#")
    sub = st[(st["Node"] == vmrca.label) & (st["Site"] <= aln_len)].sort_values("Site")
    raw_seq = "".join(sub["State"].tolist())
    assert len(raw_seq) == aln_len

    # Cross-verify exact WS2 scoring identity against 2VFK in A2_with_2VFK.fa
    a2 = read_fasta_dict(d / "A2_with_2VFK.fa")
    vfk_seq = [v for k, v in a2.items() if "2VFK" in k][0]
    scols = [
        i for i in range(aln_len)
        if vfk_seq[i] not in ("-", "X")
        and sum(1 for s in v_recs if s[i] not in ("-", "X", "?")) >= 0.5 * len(v_recs)
    ]
    id_pct = round(100.0 * sum(raw_seq[i] == vfk_seq[i] for i in scols) / len(scols), 2)
    assert abs(id_pct - expected_id_2vfk) < 0.02, (
        f"WS2 verification mismatch for {clade}: got {id_pct}%, expected {expected_id_2vfk}%"
    )

    # Apply >=50% viral occupancy mask (zero gaps / zero dummy probe col)
    occ = [
        i for i in range(aln_len)
        if sum(1 for s in v_recs if s[i] not in ("-", "X", "?")) >= 0.5 * len(v_recs)
    ]
    clean_seq = "".join(raw_seq[i] for i in occ)
    return clean_seq, vmrca.label, len(v_recs)


def mutate_seq(wt: str, muts: dict[int, tuple[str, str]]) -> str:
    """Apply 1-based point mutations {pos: (expected_wt_aa, new_aa)} with strict assertions."""
    chars = list(wt)
    for pos, (wt_aa, new_aa) in muts.items():
        assert chars[pos - 1] == wt_aa, f"Position {pos}: expected {wt_aa}, found {chars[pos - 1]}"
        chars[pos - 1] = new_aa
    return "".join(chars)


def diff_seqs(seq_a: str, seq_b: str) -> list[str]:
    assert len(seq_a) == len(seq_b)
    return [f"{seq_a[i]}{i+1}{seq_b[i]}" for i in range(len(seq_a)) if seq_a[i] != seq_b[i]]


def make_af3_job(name: str, seq: str, ligand_ccd: str | None) -> dict:
    entities = [{"proteinChain": {"sequence": seq, "count": 1}}]
    if ligand_ccd is not None:
        entities.append({"ligand": {"ligand": ligand_ccd, "count": 1}})
    return {
        "name": name,
        "modelSeeds": [],
        "sequences": entities,
        "dialect": "alphafoldserver",
        "version": 1,
    }


def validate_af3_batch(jobs: list[dict]):
    assert isinstance(jobs, list) and len(jobs) == 24, f"Expected exactly 24 jobs, got {len(jobs)}"
    assert len(jobs) <= 30, "Exceeds AlphaFold Server 30 jobs/day quota!"
    seen_names = set()
    for idx, j in enumerate(jobs, 1):
        assert set(j.keys()) == {"name", "modelSeeds", "sequences", "dialect", "version"}, (
            f"Job #{idx} unexpected keys: {set(j.keys())}"
        )
        name = j["name"]
        assert isinstance(name, str) and SAFE_NAME_RE.match(name), f"Unsafe job name: {name}"
        assert name not in seen_names, f"Duplicate job name: {name}"
        seen_names.add(name)
        assert j["modelSeeds"] == [], f"Job {name}: modelSeeds must be [] (officially recommended)"
        assert j["dialect"] == "alphafoldserver", f"Job {name}: wrong dialect {j['dialect']}"
        assert j["version"] == 1, f"Job {name}: wrong version {j['version']}"
        seqs = j["sequences"]
        assert isinstance(seqs, list) and 1 <= len(seqs) <= 2, f"Job {name}: bad sequences list"
        # Validate proteinChain
        assert set(seqs[0].keys()) == {"proteinChain"}
        pc = seqs[0]["proteinChain"]
        assert set(pc.keys()) == {"sequence", "count"}
        assert pc["count"] == 1
        s = pc["sequence"]
        assert len(s) >= 100, f"Job {name}: unexpectedly short protein ({len(s)} aa)"
        bad = set(s) - VALID_AA
        assert not bad, f"Job {name}: invalid AA characters {bad}"
        # Validate optional ligand
        if len(seqs) == 2:
            assert set(seqs[1].keys()) == {"ligand"}
            lg = seqs[1]["ligand"]
            assert set(lg.keys()) == {"ligand", "count"}
            assert lg["ligand"] in OFFICIAL_ALLOWED_LIGANDS, f"Unsupported ligand {lg['ligand']}"
            assert lg["count"] == 1


def main():
    # --- Load & cross-verify authoritative source sequences ---
    rvbg_fasta = read_fasta_dict(ORIG_PHYLO / "RVBG_AKAP.fasta")
    exp_pde = read_fasta_dict(WS3B_EV_DIR / "expanded_pde_aligned.fa")

    def clean_aln(s: str) -> str:
        return s.replace("-", "").replace("X", "")

    # Group 1 sources
    rvb_act = read_pdb_seq(ORIG_STRUCT / "RVBactive_GU_391303_ranked_0.pdb")
    assert rvb_act == clean_aln(rvbg_fasta["GU391303"]) == clean_aln(exp_pde["GU391303"])

    anc_rvbg = read_single_fasta(ORIG_STRUCT / "AncRVBG.fasta")
    assert anc_rvbg == read_pdb_seq(ORIG_STRUCT / "AncRVBG_ranked_0.pdb")

    anc_rvg = read_single_fasta(ORIG_STRUCT / "AncRVG.fasta")
    assert anc_rvg == read_pdb_seq(ORIG_STRUCT / "AncRVG_ranked_0.pdb")

    rvg_duck = clean_aln(rvbg_fasta["MT894415"])
    assert rvg_duck == clean_aln(exp_pde["MT894415"]) and len(rvg_duck) == 114

    rvg_gull = clean_aln(exp_pde["PP239051"])
    assert len(rvg_gull) == 115 and rvg_gull[87:91] == "HMTI" and rvg_gull[92:98] == "EGVKPI"

    rvg_avocet = clean_aln(rvbg_fasta["MH453852"])
    assert rvg_avocet == clean_aln(exp_pde["MH453852"]) and len(rvg_avocet) == 116
    assert rvg_avocet[87:91] == "HMSV" and rvg_avocet[92:98] == "EDGDDK"

    anc_phase2_n5, phase2_diffs = extract_phase2_codon_asr_node13()

    rvg_pigeon = clean_aln(rvbg_fasta["KC876012"])
    assert rvg_pigeon == clean_aln(exp_pde["KC876012"]) and len(rvg_pigeon) == 116
    assert rvg_pigeon[87:91] == "HMRV" and rvg_pigeon[92:98] == "EDGDDK"

    rvg_inact = read_pdb_seq(ORIG_STRUCT / "RVGinactive_NC_021589_ranked_0.pdb")
    assert rvg_inact == clean_aln(rvbg_fasta["NC_021589"]) == clean_aln(exp_pde["NC_021589"])
    assert len(rvg_inact) == 116 and rvg_inact[87:91] == "HMNV" and rvg_inact[92:98] == "EDGDDK"

    # Mutational rescue ladder on RVGinactive (NC_021589)
    mut1 = mutate_seq(rvg_inact, {90: ("N", "T")})
    assert diff_seqs(rvg_inact, mut1) == ["N90T"]

    mut2 = mutate_seq(rvg_inact, {90: ("N", "T"), 98: ("K", "P")})
    assert diff_seqs(rvg_inact, mut2) == ["N90T", "K98P"]

    # 93-EDGDDK-98 -> 93-DDGDIP-98 (D94, G95, D96 identical -> E93D, D97I, K98P)
    mut3 = mutate_seq(rvg_inact, {90: ("N", "T"), 93: ("E", "D"), 97: ("D", "I"), 98: ("K", "P")})
    assert mut3[92:98] == "DDGDIP"
    assert diff_seqs(rvg_inact, mut3) == ["N90T", "E93D", "D97I", "K98P"]

    # mut3 + Y3D + F35D + E105R
    mut4 = mutate_seq(
        rvg_inact,
        {3: ("Y", "D"), 35: ("F", "D"), 90: ("N", "T"), 93: ("E", "D"), 97: ("D", "I"), 98: ("K", "P"), 105: ("E", "R")},
    )
    assert mut4[92:98] == "DDGDIP"
    assert diff_seqs(rvg_inact, mut4) == ["Y3D", "F35D", "N90T", "E93D", "D97I", "K98P", "E105R"]

    # Group 2 sources
    merb_core, merb_core_start, merb_fl_len = extract_merbeco_core()
    merb_fl = read_single_fasta(ORIG_STRUCT / "AncMerbeco.fasta")
    assert merb_fl == read_pdb_seq(ORIG_STRUCT / "AncMerbeco_ranked_0.pdb")

    hku25_fl = read_single_fasta(ORIG_STRUCT / "AncHKU25.fasta")
    assert hku25_fl == read_pdb_seq(ORIG_STRUCT / "AncHKU25_ranked_0.pdb")

    hku4_core = read_pdb_seq(ORIG_STRUCT / "AncHKU4_Core_ranked_0.pdb")

    # Group 3 sources (Track II de novo viral-only, zero AKAP7 sequence/topology)
    emb_vo, emb_vo_node, emb_nvir = extract_ws2_viral_only_basal("Embeco", expected_id_2vfk=23.17)
    merb_vo, merb_vo_node, merb_nvir = extract_ws2_viral_only_basal("Merbeco", expected_id_2vfk=20.45)
    rvbg_vo, rvbg_vo_node, rvbg_nvir = extract_ws2_viral_only_basal("RVBG", expected_id_2vfk=28.16)

    # Group 4 sources
    shrew_orf4 = read_single_fasta(ORIG_STRUCT / "ShrewCoV_KY370053_Orf4.fasta")
    assert shrew_orf4 == read_pdb_seq(ORIG_STRUCT / "ShrewOrf4_ranked_0.pdb")
    alpha_core = read_pdb_seq(ORIG_STRUCT / "AncAlphaCoV_Core_ranked_0.pdb")

    # --- Assemble exact 24-job table ---
    specs = [
        # Group 1 (15 jobs)
        ("Group 1: RVB/RVG Cascade & Rescue", "RVBactive_GU391303_apo", rvb_act, None,
         "original_data/structural_models/RVBactive_GU_391303_ranked_0.pdb",
         "Active RVB baseline (apo): compare AF3 apo pincer & loop 93-98 against AF2 v2.1.2 and AMP-bound state."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVBactive_GU391303_AMP", rvb_act, "CCD_AMP",
         "original_data/structural_models/RVBactive_GU_391303_ranked_0.pdb",
         "Active RVB baseline (+AMP): measure AF3 holo T18.OG1-T90.OG1 pincer closure and AMP pose vs Rat 2VFK."),
        ("Group 1: RVB/RVG Cascade & Rescue", "AncRVBG_N1_AMP", anc_rvbg, "CCD_AMP",
         "original_data/structural_models/AncRVBG.fasta (FastML N1)",
         "Deep RVB/RVG common ancestor (HMT + DDSDIP, +AMP): ancestral holo active-site benchmark."),
        ("Group 1: RVB/RVG Cascade & Rescue", "AncRVG_N2_AMP", anc_rvg, "CCD_AMP",
         "original_data/structural_models/AncRVG.fasta (FastML N2)",
         "Basal RVG ancestor (HMT + DDGDIP, +AMP): pre-remodeled RVG reference prior to shorebird/chicken loop shift."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVG_Duck_MT894415_AMP", rvg_duck, "CCD_AMP",
         "original_data/phylogenetics/RVBG_AKAP.fasta (MT894415, ungapped)",
         "Extant Pacific black duck RVG (HMTI + 5-aa deleted loop DD-DIP, +AMP): test holo closure despite col 95 deletion."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVG_Gull_PP239051_AMP", rvg_gull, "CCD_AMP",
         "results/ws3b_rvbg_deep_dive/evolution/expanded_pde_aligned.fa (PP239051)",
         "2025 Black-headed Gull stepping stone (HMTI + 6-aa loop EGVKPI, +AMP): test whether pre-Phase 1 shorebird retains compact pincer."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVG_Avocet_MH453852_AMP", rvg_avocet, "CCD_AMP",
         "original_data/phylogenetics/RVBG_AKAP.fasta (MH453852; Red-necked Avocet)",
         "Phase 1 Red-necked Avocet (HMSV + EDGDDK, intact clamps, +AMP): test if Stage 1 loop splay already impairs holo S90-AMP engagement."),
        ("Group 1: RVB/RVG Cascade & Rescue", "AncRVG_Phase2_N5_HMRHMN_AMP", anc_phase2_n5, "CCD_AMP",
         f"results/ws3b_rvbg_deep_dive/evolution/iqtree3_codon/full34_pde_codon_asr.state (Node13; 116 RVG cols; diffs vs N4: {','.join(phase2_diffs)})",
         "Phase 2 terrestrial-jump ancestor (retains S90 [PP_Ser=0.867] + EDGDDK + 6 cleft/clamp hits T23E,D35S,N51K,K54N,T56V,R105E, +AMP): isolate Phase 2 impact before S90N/S90R."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVG_Pigeon_KC876012_AMP", rvg_pigeon, "CCD_AMP",
         "original_data/phylogenetics/RVBG_AKAP.fasta (KC876012; Pigeon HK18)",
         "Phase 3a Pigeon RVG (HMRV + EDGDDK + P78/M53 retained, +AMP): test steric/electrostatic blockade by Arg90 vs Asn90."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVGinactive_NC021589_apo", rvg_inact, None,
         "original_data/structural_models/RVGinactive_NC_021589_ranked_0.pdb",
         "Phase 3b/4 inactive chicken RVG (HMN, apo): verify whether AF3 reproduces AF2 v2.1.2 trans N90 (-178 deg), N54.O trap, and 3.1 A loop shift."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVGinactive_NC021589_AMP", rvg_inact, "CCD_AMP",
         "original_data/structural_models/RVGinactive_NC_021589_ranked_0.pdb",
         "Phase 3b/4 inactive chicken RVG (HMN, +AMP): test whether AMP presence induces cleft closure or leaves N90 trapped in trans."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVGinact_mut1_N90T_AMP", mut1, "CCD_AMP",
         "NC_021589 + N90T (1 mut)",
         "Ogden et al. (2015) failed single revertant (N90T, +AMP): test if AF3 holo T90 still fails to close the splayed 89-98 pincer onto AMP phosphate."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVGinact_mut2_N90T_K98P_AMP", mut2, "CCD_AMP",
         "NC_021589 + N90T, K98P (2 muts)",
         "Minimal loop-anchor rescue (N90T + K98P restoring invariant Pro98, +AMP): test if Pro98 alone snaps the 93-98 loop back."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVGinact_mut3_N90T_LoopDDGDIP_AMP", mut3, "CCD_AMP",
         "NC_021589 + N90T, E93D, D97I, K98P (4 muts; 93-DDGDIP-98)",
         "Full Stage 1 loop-swap rescue (N90T + ancestral 93-DDGDIP-98, +AMP): test if restoring ancestral loop collapses the pincer to RVBactive geometry."),
        ("Group 1: RVB/RVG Cascade & Rescue", "RVGinact_mut4_N90T_Loop_Clamps_AMP", mut4, "CCD_AMP",
         "NC_021589 + Y3D, F35D, N90T, E93D, D97I, K98P, E105R (7 muts)",
         "Combined Stage 1 + Stage 2 rescue (N90T + DDGDIP + D3-R115 & R105-D35 clamps, +AMP): test full restoration of both holo pincer and scaffold clamps."),

        # Group 2 (4 jobs)
        ("Group 2: Merbeco Missing Model & Fig 6E", "AncMerbeco_Core_AMP", merb_core, "CCD_AMP",
         f"original_data/structural_models/AncMerbeco.fasta residues {merb_core_start}-{merb_fl_len} (homologous to AncMERS_Core 52-258)",
         "Missing 2024 model (AF2 v2.1.2 failed to fold AncMerbeco_Core): AF3 holo core structure (+AMP) to close the Fig. 6E gap."),
        ("Group 2: Merbeco Missing Model & Fig 6E", "AncMerbeco_FL_AMP", merb_fl, "CCD_AMP",
         "original_data/structural_models/AncMerbeco.fasta (FastML N1, 246 aa)",
         "Full-length ancestral Merbecovirus NS4b (+AMP): test whether AF3 resolves N-terminal disorder & holo catalytic core vs AF2 (mean pLDDT 75.7)."),
        ("Group 2: Merbeco Missing Model & Fig 6E", "AncHKU25_FL_AMP", hku25_fl, "CCD_AMP",
         "original_data/structural_models/AncHKU25.fasta (251 aa)",
         "Full-length AncHKU25 NS4b (+AMP): Fig. 6E AF3 re-benchmark of merbecovirus intra-clade divergence."),
        ("Group 2: Merbeco Missing Model & Fig 6E", "AncHKU4_Core_AMP", hku4_core, "CCD_AMP",
         "original_data/structural_models/AncHKU4_Core_ranked_0.pdb (200 aa)",
         "Core AncHKU4 NS4b (+AMP): Fig. 6E core-domain AF3 benchmark paired with AncMerbeco_Core_AMP."),

        # Group 3 (3 jobs)
        ("Group 3: Outgroup-Free Viral-Only Ancestors", "AncEmbeco_viralOnly_AMP", emb_vo, "CCD_AMP",
         f"results/ws2_asr_divergence/iqtree3_asr/track2_denovo_2vfk/Embeco/B2_free_probed.state ({emb_vo_node}, n_viral={emb_nvir}, >=50% occ)",
         "Zero-AKAP7 Track II Embecovirus basal ancestor (+AMP): test structural tautology — does an outgroup-free ancestor still fold tightly onto AKAP7 2VFK/5JJ2?"),
        ("Group 3: Outgroup-Free Viral-Only Ancestors", "AncMerbeco_viralOnly_AMP", merb_vo, "CCD_AMP",
         f"results/ws2_asr_divergence/iqtree3_asr/track2_denovo_2vfk/Merbeco/B2_free_probed.state ({merb_vo_node}, n_viral={merb_nvir}, >=50% occ)",
         "Zero-AKAP7 Track II Merbecovirus basal ancestor (+AMP): test structural tautology without AKAP7 sequence or rooting pull."),
        ("Group 3: Outgroup-Free Viral-Only Ancestors", "AncRVBG_viralOnly_AMP", rvbg_vo, "CCD_AMP",
         f"results/ws2_asr_divergence/iqtree3_asr/track2_denovo_2vfk/RVBG/B2_free_probed.state ({rvbg_vo_node}, n_viral={rvbg_nvir}, >=50% occ)",
         "Zero-AKAP7 Track II RVB/RVG basal ancestor (+AMP): test structural tautology and intact HMT catalytic pincer without AKAP7 outgroup."),

        # Group 4 (2 jobs)
        ("Group 4: Shrew vs Rodent AlphaCoV", "ShrewOrf4_KY370053_AMP", shrew_orf4, "CCD_AMP",
         "original_data/structural_models/ShrewCoV_KY370053_Orf4.fasta (249 aa; degraded ORF4)",
         "Shrew alpha-CoV ORF4 (+AMP): test whether AF3 confirms degraded, non-AMP-binding fold (AF2 mean pLDDT 65.4) distinct from active rodent alpha-CoV."),
        ("Group 4: Shrew vs Rodent AlphaCoV", "AncAlphaCoV_Core_AMP", alpha_core, "CCD_AMP",
         "original_data/structural_models/AncAlphaCoV_Core_ranked_0.pdb (182 aa; active rodent alpha-CoV)",
         "Rodent alpha-CoV NS2 core (+AMP): active comparator verifying canonical holo AMP binding & embecovirus-like fold (strictly separate from ShrewOrf4)."),
    ]

    jobs = [make_af3_job(name, seq, lig) for _, name, seq, lig, _, _ in specs]
    validate_af3_batch(jobs)

    json_path = OUT_DIR / "pnas2024_af3_batch.json"
    with open(json_path, "w") as fh:
        json.dump(jobs, fh, indent=2)
        fh.write("\n")

    # Reload JSON from disk to guarantee clean round-trip serialization
    reloaded = json.loads(json_path.read_text())
    validate_af3_batch(reloaded)

    # Write clean human-readable manifest (relative Markdown links only — ZERO file:///)
    md_lines = [
        "# AlphaFold 3 Server Batch Upload Manifest (PNAS 2024 Viral PDE Reanalysis)",
        "",
        f"- **Upload file:** [pnas2024_af3_batch.json](pnas2024_af3_batch.json) (`{len(jobs)}` jobs — within the `30` jobs/day AlphaFold Server cap; `2` clicks via *Upload JSON* on [alphafoldserver.com](https://alphafoldserver.com)).",
        "- **Generator script:** [scripts/build_af3_upload_json.py](../../scripts/build_af3_upload_json.py) (deterministic, zero random calls; schema-verified directly against official Google DeepMind [AlphaFold Server JSON spec](https://github.com/google-deepmind/alphafold/blob/main/server/README.md)).",
        "- **Schema settings:** Top-level JSON array, `dialect: \"alphafoldserver\"`, `version: 1`, `modelSeeds: []` (officially recommended auto-seed → 5 diffusion models per job), protein entity `proteinChain` (`count: 1`, strictly 20 IUPAC AAs, zero gaps/`X`/`*`), ligand entity `ligand: \"CCD_AMP\"` (`count: 1`, verified on official AlphaFold Server ligand allowlist).",
        "- **Strict taxonomic separation (AM-05):** `ShrewOrf4_KY370053_AMP` (degraded ORF4) and `AncAlphaCoV_Core_AMP` (active rodent α-CoV NS2) are kept strictly distinct.",
        "",
        "## Complete 24-Job Summary Table",
        "",
        "| # | Group | Job Name | Len (aa) | Ligand | Exact Provenance / Mutations | Scientific Hypothesis Tested |",
        "|---:|---|---|---:|---|---|---|",
    ]
    for i, (grp, name, seq, lig, prov, hyp) in enumerate(specs, 1):
        lig_lbl = lig if lig else "apo (none)"
        md_lines.append(f"| {i} | {grp} | `{name}` | {len(seq)} | `{lig_lbl}` | `{prov}` | {hyp} |")

    md_lines += [
        "",
        "## Exact Verified Sequences (FASTA Reference Block)",
        "",
        "All sequences below are byte-for-byte identical to the `" + '"sequence"' + "` fields inside [pnas2024_af3_batch.json](pnas2024_af3_batch.json):",
        "",
        "```fasta",
    ]
    for i, (_, name, seq, lig, _, _) in enumerate(specs, 1):
        lig_lbl = lig if lig else "apo"
        md_lines.append(f">{i:02d}_{name} len={len(seq)} ligand={lig_lbl}")
        md_lines.append(seq)
    md_lines += [
        "```",
        "",
        "## Automated Validation Checks Passed",
        "",
        f"- **Job count:** `{len(jobs)}` (`<= 30` daily AlphaFold Server quota); all `{len(jobs)}` job names unique and `^[A-Za-z0-9_-]+$` compliant.",
        "- **Alphabet check:** 100% of residues across all 24 jobs belong strictly to the 20 standard IUPAC amino acids (`ACDEFGHIKLMNPQRSTVWY`); zero gaps, `'X'`, or stop codons.",
        "- **Ligand allowlist check:** Every holo job (`22/24`) uses `CCD_AMP` (`count: 1`), explicitly listed on Google DeepMind's official `alphafoldserver` ligand allowlist (`2/24` baseline apo controls omit ligand).",
        "- **Rescue-ladder mutation diffs vs. `NC_021589` (116 aa):**",
        "  - `RVGinact_mut1_N90T_AMP`: `['N90T']` (`1` diff)",
        "  - `RVGinact_mut2_N90T_K98P_AMP`: `['N90T', 'K98P']` (`2` diffs)",
        "  - `RVGinact_mut3_N90T_LoopDDGDIP_AMP`: `['N90T', 'E93D', 'D97I', 'K98P']` (`4` diffs; loop `93-EDGDDK-98 -> DDGDIP`)",
        "  - `RVGinact_mut4_N90T_Loop_Clamps_AMP`: `['Y3D', 'F35D', 'N90T', 'E93D', 'D97I', 'K98P', 'E105R']` (`7` diffs)",
        f"- **Phase 2 ancestor (`AncRVG_Phase2_N5_HMRHMN_AMP`):** Verified `HMS` (`S90`) + `EDGDDK` + all 6 terrestrial-jump hits (`T23E`, `D35S`, `N51K`, `K54N`, `T56V`, `R105E`) relative to FastML `N4` (`AncRVG_chicken.fasta`; total `{len(phase2_diffs)}` diffs vs. `N4`).",
        f"- **`AncMerbeco_Core_AMP` boundary:** Verified column-for-column in `Merbeco_outFile_seq_marginal.txt` (`N1` vs. `N13`): `AncMerbeco.fasta` residues `{merb_core_start}–{merb_fl_len}` (`201 aa`, starting at `S46` `SPLKPNDIMM...`) match `AncMERS_Core_ranked_0.pdb` (`52–258`, `207 aa`, starting at `S52` `SSLRPEDLS...`) immediately downstream of the conserved `LRY[A/V]KRRF` motif.",
        "- **Outgroup-free WS2 Track II viral-only verification:** Exact `B2_free_probed` basal nodes (`Embeco Node24`, `Merbeco Node8`, `RVBG Node20`; trailing `__ROOT_PROBE__` dummy site stripped) reproduced exact `ws2_3_circularity_summary.csv` identities to `2VFK` (`23.17%`, `20.45%`, `28.16%`).",
        "",
    ]

    manifest_path = OUT_DIR / "AF3_UPLOAD_MANIFEST.md"
    manifest_path.write_text("\n".join(md_lines))

    print(f"SUCCESS: Wrote & strictly validated {len(jobs)} AF3 Server jobs -> {json_path} ({json_path.stat().st_size} B)")
    print(f"SUCCESS: Wrote manifest -> {manifest_path} ({manifest_path.stat().st_size} B)")
    for i, (grp, name, seq, lig, _, _) in enumerate(specs, 1):
        print(f"  {i:02d}. {name:<36} | {len(seq):3d} aa | {lig or 'apo':<7} | {seq[:18]}..{seq[-12:]}")


if __name__ == "__main__":
    main()
