#!/usr/bin/env python3
"""
Workstream 3c Phase 3 [WS3c-F1b]:
Build & strictly validate the minimal 7-job AlphaFold 3 Server Phase 3 follow-up JSON batch
(output/af3_upload/pnas2024_phase3_minibatch.json + PHASE3_AF3_MINIBATCH_MANIFEST.md).

Strict rules (per PI Option A lock #103 & canonical nomenclature #99):
  - Exactly 7 crisp jobs (zero mut2-mut5; no mut4_apo):
      1. ShrewOrf4_KY370053_FL_apo                 (249 aa, apo)
      2. ShrewOrf4_KY370053_core160_apo            (160 aa, apo)
      3. AncRVA_viralOnly_AMP                      (142 aa + CCD_AMP)
      4. AncToV_viralOnly_AMP                      (141 aa + CCD_AMP)
      5. PX207553_Sobecovirus_ORF3a_FL_AMP         (250 aa + CCD_AMP)
      6. PX207553_Sobecovirus_ORF3a_core79_232_AMP (154 aa + CCD_AMP)
      7. PX207553_Sobecovirus_ORF3a_FL_apo         (250 aa, apo)
  - Extracts every protein sequence directly from verified disk sources (zero hardcoded
    unverified strings; cross-checks Track II B2_free_probed sequences against WS2 CSV).
  - Conforms strictly to official AlphaFold Server JSON schema
    (dialect="alphafoldserver", version=1, modelSeeds=[], zero "id" keys).
  - Zero random calls.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import dendropy
import pandas as pd
from Bio import SeqIO

REPO_ROOT = Path(__file__).resolve().parent.parent
WS2_DIR = REPO_ROOT / "results" / "ws2_asr_divergence" / "iqtree3_asr" / "track2_denovo_2vfk"
WS1_F3_FASTA = (
    REPO_ROOT
    / "results"
    / "ws1_phylogenetics"
    / "05_phase3_followups"
    / "ws1_f3_shrew_homologs"
    / "verified_shrew_2026_pde_candidates.fasta"
)
PHASE2_JSON = REPO_ROOT / "output" / "af3_upload" / "pnas2024_af3_batch.json"
OUT_DIR = REPO_ROOT / "output" / "af3_upload"

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
SAFE_NAME_RE = re.compile(r"^[A-Za-z0-9_.\- ]{1,80}$")
OFFICIAL_ALLOWED_LIGANDS = {"CCD_AMP"}


def read_fasta_dict(path: Path) -> dict[str, str]:
    return {r.id: str(r.seq).upper() for r in SeqIO.parse(path, "fasta")}


def extract_viral_only_b2_free(clade: str, expected_id_2vfk: float) -> tuple[str, str, int]:
    """Extract clean >=50%-occupancy viral-only basal ancestor directly from Track II
    B2_free_probed.{treefile,fa,state} (stripping trailing 1-col __ROOT_PROBE__ dummy 'A')."""
    d = WS2_DIR / clade
    tree = dendropy.Tree.get(path=str(d / "B2_free_probed.treefile"), schema="newick", preserve_underscores=True)
    og = tree.find_node_with_taxon_label("__ROOT_PROBE__")
    assert og is not None, f"__ROOT_PROBE__ missing in {clade}"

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
    v_recs = [str(r.seq)[:-1].upper() for r in recs if r.id != "__ROOT_PROBE__"]
    aln_len = len(v_recs[0])

    st = pd.read_csv(d / "B2_free_probed.state", sep="\t", comment="#")
    sub = st[(st["Node"] == vmrca.label) & (st["Site"] <= aln_len)].sort_values("Site")
    raw_seq = "".join(sub["State"].tolist())
    assert len(raw_seq) == aln_len

    # Cross-verify exact WS2 identity against 2VFK in A2_with_2VFK.fa
    a2 = read_fasta_dict(d / "A2_with_2VFK.fa")
    vfk_seq = [v for k, v in a2.items() if "2VFK" in k][0]
    scols = [
        i
        for i in range(aln_len)
        if vfk_seq[i] not in ("-", "X")
        and sum(1 for s in v_recs if s[i] not in ("-", "X", "?")) >= 0.5 * len(v_recs)
    ]
    id_pct = round(100.0 * sum(raw_seq[i] == vfk_seq[i] for i in scols) / len(scols), 2)
    assert abs(id_pct - expected_id_2vfk) < 0.02, f"{clade}: got {id_pct}%, expected {expected_id_2vfk}%"

    occ = [
        i for i in range(aln_len)
        if sum(1 for s in v_recs if s[i] not in ("-", "X", "?")) >= 0.5 * len(v_recs)
    ]
    clean_seq = "".join(raw_seq[i] for i in occ)
    return clean_seq, vmrca.label, len(v_recs)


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


def validate_af3_batch(jobs: list[dict], expected_n: int) -> None:
    assert isinstance(jobs, list) and len(jobs) == expected_n, f"Expected {expected_n} jobs, got {len(jobs)}"
    assert len(jobs) <= 30, "Exceeds AlphaFold Server 30 jobs/day quota"
    seen_names = set()
    for idx, j in enumerate(jobs, 1):
        assert set(j.keys()) == {"name", "modelSeeds", "sequences", "dialect", "version"}, f"Job #{idx} bad keys"
        name = j["name"]
        assert isinstance(name, str) and SAFE_NAME_RE.match(name), f"Unsafe job name: {name}"
        assert name not in seen_names, f"Duplicate job name: {name}"
        seen_names.add(name)
        assert j["modelSeeds"] == [], f"{name}: modelSeeds must be []"
        assert j["dialect"] == "alphafoldserver" and j["version"] == 1
        seqs = j["sequences"]
        assert isinstance(seqs, list) and 1 <= len(seqs) <= 2
        assert set(seqs[0].keys()) == {"proteinChain"}
        pc = seqs[0]["proteinChain"]
        assert set(pc.keys()) == {"sequence", "count"} and pc["count"] == 1
        s = pc["sequence"]
        assert len(s) >= 100 and not (set(s) - VALID_AA), f"{name}: invalid sequence ({len(s)} aa)"
        if len(seqs) == 2:
            assert set(seqs[1].keys()) == {"ligand"}
            lg = seqs[1]["ligand"]
            assert set(lg.keys()) == {"ligand", "count"} and lg["count"] == 1
            assert lg["ligand"] in OFFICIAL_ALLOWED_LIGANDS


def main() -> None:
    # 1. Extract Track II viral-only AncRVA & AncToV directly from disk + cross-check WS2 CSV
    rva_seq, rva_node, rva_n = extract_viral_only_b2_free("RVA", expected_id_2vfk=29.71)
    tov_seq, tov_node, tov_n = extract_viral_only_b2_free("ToV", expected_id_2vfk=27.69)
    assert len(rva_seq) == 142 and "HLTF" in rva_seq and "HITL" in rva_seq
    assert len(tov_seq) == 141 and "HISL" in tov_seq and "HLTI" in tov_seq

    # 2. Extract KY370053 & PX207553 from verified WS1-F3 FASTA
    f3 = read_fasta_dict(WS1_F3_FASTA)
    shrew_fl = f3["KY370053_Soracovirus_ORF4_FL_249aa"]
    shrew_core160 = shrew_fl[:160]
    sobeco_fl = f3["PX207553_Sobecovirus_ORF3a_XZP31214.1_FL_250aa"]
    sobeco_core = f3["PX207553_Sobecovirus_ORF3a_core_79_232_154aa"]
    assert len(shrew_fl) == 249 and shrew_fl[39:43] == "HVTL" and shrew_fl[120:124] == "HLKI"
    assert len(shrew_core160) == 160 and shrew_core160[39:43] == "HVTL" and shrew_core160[120:124] == "HLKI"
    assert len(sobeco_fl) == 250 and sobeco_fl[114:118] == "HLTF" and sobeco_fl[192:196] == "HITL"
    assert len(sobeco_core) == 154 and sobeco_core == sobeco_fl[78:232]

    # Cross-check KY370053 against Phase 2 JSON
    p2_jobs = {j["name"]: j["sequences"][0]["proteinChain"]["sequence"] for j in json.loads(PHASE2_JSON.read_text())}
    assert shrew_fl == p2_jobs["ShrewOrf4_KY370053_AMP"], "ShrewOrf4 mismatch vs Phase 2 batch"

    # Exact 7-job batch in PI-locked order (#103)
    records = [
        (
            "ShrewOrf4_KY370053_FL_apo",
            shrew_fl,
            None,
            "Shrew Soracovirus Apo Control",
            "Full-length KY370053 Soracovirus ORF4 (249 aa, HVTL/HLKI) without ligand; tests whether AF3 fold collapse (pTM 0.21 with AMP) persists apo",
            "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/verified_shrew_2026_pde_candidates.fasta",
        ),
        (
            "ShrewOrf4_KY370053_core160_apo",
            shrew_core160,
            None,
            "Shrew Soracovirus Core Control",
            "Truncated KY370053 Soracovirus ORF4 core (res 1-160, HVTL/HLKI) without disordered C-term tail; tests whether AF3 recovers the AF2 core fold (pLDDT 81-86)",
            "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/verified_shrew_2026_pde_candidates.fasta (res 1-160)",
        ),
        (
            "AncRVA_viralOnly_AMP",
            rva_seq,
            "CCD_AMP",
            "Viral-Only ASR Symmetry (5/5)",
            f"Outgroup-free Track II viral-only AncRVA ({rva_node}, n={rva_n}, intact HLTF/HITL, zero AKAP7) + 5'-AMP; completes 5/5 viral-only AF3 structural validation",
            f"results/ws2_asr_divergence/iqtree3_asr/track2_denovo_2vfk/RVA/B2_free_probed.state ({rva_node})",
        ),
        (
            "AncToV_viralOnly_AMP",
            tov_seq,
            "CCD_AMP",
            "Viral-Only ASR Symmetry (5/5)",
            f"Outgroup-free Track II viral-only AncToV ({tov_node}, n={tov_n}, intact HISL/HLTI, zero AKAP7) + 5'-AMP; completes 5/5 viral-only AF3 structural validation",
            f"results/ws2_asr_divergence/iqtree3_asr/track2_denovo_2vfk/ToV/B2_free_probed.state ({tov_node})",
        ),
        (
            "PX207553_Sobecovirus_ORF3a_FL_AMP",
            sobeco_fl,
            "CCD_AMP",
            "Candidate 2026 Shrew BetaCoV",
            "Full-length PX207553.1 (XZP31214.1, 250 aa, Sorex mirabilis Sobecovirus ORF3a, HLTF / R-loop QKRGYK / HITL) + 5'-AMP; tests 2H-PDE fold & active-site docking (pending chimera audit)",
            "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/verified_shrew_2026_pde_candidates.fasta",
        ),
        (
            "PX207553_Sobecovirus_ORF3a_core79_232_AMP",
            sobeco_core,
            "CCD_AMP",
            "Candidate 2026 Shrew BetaCoV",
            "Compact PDE core of PX207553.1 Sobecovirus ORF3a (res 79-232, 154 aa, HLTF/HITL) + 5'-AMP (N-terminal 1-78 trimmed as clean domain control)",
            "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/verified_shrew_2026_pde_candidates.fasta",
        ),
        (
            "PX207553_Sobecovirus_ORF3a_FL_apo",
            sobeco_fl,
            None,
            "Candidate 2026 Shrew BetaCoV",
            "Full-length PX207553.1 Sobecovirus ORF3a (250 aa) apo fold control (evaluates N-terminal 1-78 order & intrinsic active-site cleft geometry without ligand)",
            "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/verified_shrew_2026_pde_candidates.fasta",
        ),
    ]

    jobs = [make_af3_job(name, seq, lig) for name, seq, lig, _, _, _ in records]
    validate_af3_batch(jobs, expected_n=7)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_json = OUT_DIR / "pnas2024_phase3_minibatch.json"
    out_json.write_text(json.dumps(jobs, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# AlphaFold 3 Server Phase 3 Follow-Up Mini-Batch Manifest (7 Jobs)",
        "",
        "**JSON upload file:** [pnas2024_phase3_minibatch.json](pnas2024_phase3_minibatch.json) (`7` jobs; official `alphafoldserver` v1 schema, `modelSeeds: []`, zero `id` keys; well within 30 jobs/day quota).",
        "**Generator script:** `scripts/ws3c_phase3_03_build_af3_minibatch.py` (100% disk-extracted, zero hardcoded unverified sequences).",
        "",
        "> **Skeptical framing note on `PX207553.1` (*Sobecovirus*):** `PX207553.1` (`Sorex mirabilis` *Betacoronavirus* subgenus *Sobecovirus*, `ORF3a` `XZP31214.1`) is treated strictly as a *candidate* 2026 viral 2H-PDE pending both this AF3 structural/docking test and genome-integrity/TRS-B/GC% chimera verification in WS1.",
        "",
        "## Job Table & Sequence Provenance",
        "",
        "| # | Job Name | Group | Len (aa) | Ligand | MD5 (10-char) | Scientific Purpose | Source |",
        "|---:|---|---|---:|---|---|---|---|",
    ]
    for i, (name, seq, lig, grp, purpose, src) in enumerate(records, 1):
        md5 = hashlib.md5(seq.encode()).hexdigest()[:10]
        lines.append(f"| {i} | `{name}` | {grp} | {len(seq)} | `{lig or 'apo'}` | `{md5}` | {purpose} | `{src}` |")
    lines += [
        "",
        "## Upload Instructions (AlphaFold Server)",
        "1. Open AlphaFold Server (`alphafoldserver.com`) and click **Upload JSON**.",
        "2. Select `output/af3_upload/pnas2024_phase3_minibatch.json`.",
        "3. Confirm all **7 jobs** pass client-side preview and click **Submit**.",
    ]
    out_md = OUT_DIR / "PHASE3_AF3_MINIBATCH_MANIFEST.md"
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_json} ({out_json.stat().st_size:,} bytes, 7 jobs) and {out_md}")
    for i, (name, seq, lig, grp, _, _) in enumerate(records, 1):
        print(f"  {i}. {name:42s} | {len(seq):3d} aa | {str(lig or 'apo'):7s} | md5={hashlib.md5(seq.encode()).hexdigest()[:10]}")


if __name__ == "__main__":
    main()
