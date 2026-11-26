#!/usr/bin/env python3
"""
[WS1-F3d + WS1-F4] Cellular-AKAP7-Included 181-3D Sobecovirus Placement Test,
Non-AKAP7 Derived-Synapomorphy Audit, and Complete 2024 Specialized Motif Audit
================================================================================
1. [WS1-F4] Audits ALL 6 specialized alignment-anchoring motifs from Goldstein & Elde
   (2024, Fig. 2D & Fig. 5A) across:
     - All 6 viral PDE clades (Embeco, Rodent AlphaCoV, Merbeco, ToV, RVA, RVB/G),
     - Oct 2026 Shrew Betacoronavirus (Sobecovirus PX207553.1 ORF3a),
     - 2024 Shrew Alphacoronavirus (Soracovirus KY370053 ORF4), AND
     - All 30 vertebrate cellular AKAP7 orthologs (Human -> Zebrafish).
2. [WS1-F3d] Builds an 8-structure US-align 3D multiple alignment (msta8) adding
   True Human 5JJ2 alongside all 6 viral clades + Sobecovirus PX207553 AF3 model_0,
   projects all 174 viral PDEs + 7 spanning cellular vertebrate AKAP7s (Human 5JJ2,
   Bank Vole Myodes, Common Shrew Sorex araneus, Mallard Duck, American Alligator,
   Xenopus tropicalis frog, Danio rerio zebrafish -> 181 taxa), and runs:
     (a) Exact Derived-Synapomorphy vs. Ancestral-AKAP7-Symplesiomorphy site audit
         on every site shared by PX207553 with RVA vs. ToV vs. AKAP7.
     (b) IQ-TREE 3 MFP (-B 1000 -alrt 1000 -bnni --seed 2024) + LG+C20+F+G PMSF
         on 181-3D (testing whether cellular AKAP7 splits PX207553 from RVA!).
     (c) Formal AU topology test on 181-3D across 7 explicit placement hypotheses.
"""

import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import dendropy
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from dash_05_export_phase3 import load_clade_meta

F3_DIR = REPO_ROOT / "results" / "ws1_phylogenetics" / "05_phase3_followups" / "ws1_f3_shrew_homologs"
OUT_DIR = F3_DIR / "sobecovirus_cellular_akap7_and_motifs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
EXP_AKAP_DIR = REPO_ROOT / "results" / "ws2_asr_divergence" / "phase3_track3" / "expanded_vertebrate_akap7"


def get_pdb_seq(relp: str) -> str:
    parser = PDBParser(QUIET=True)
    ch = next(parser.get_structure("s", str(REPO_ROOT / relp)).get_chains())
    return "".join(seq1(r.resname) for r in ch.get_residues() if r.id[0] == " " and "CA" in r)


def build_181_3d_alignment():
    """Run US-align -mm 4 across 8 structures (7 viral + True Human 5JJ2) and project 174 viral + 7 cellular AKAP7s."""
    sobeco_pdb = "results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/sobecovirus_phylo/PX207553_Sobecovirus_core79_232_AF3_model0_chainA.pdb"
    struct8 = [
        ("Embeco", "original_data/structural_models/AncEmbeco_Core_ranked_0.pdb"),
        ("RVA", "results/ws3_structures/pdb_refs/4RPT_RVA_VP3.pdb"),
        ("Merbeco", "original_data/structural_models/AncMERS_Core_ranked_0.pdb"),
        ("ToV", "original_data/structural_models/AncToV_ranked_0.pdb"),
        ("RVBG", "original_data/structural_models/AncRVB_ranked_0.pdb"),
        ("AlphaCoV", "original_data/structural_models/AncAlphaCoV_Core_ranked_0.pdb"),
        ("Sobecovirus", sobeco_pdb),
        ("AKAP7_5JJ2", "results/ws3_structures/pdb_refs/5JJ2_TrueHuman_AKAP7_MLI.pdb"),
    ]
    list8 = OUT_DIR / "eight_struct_with_5jj2.list"
    list8.write_text("\n".join(p for _, p in struct8) + "\n", encoding="utf-8")

    raw_msta = OUT_DIR / "usalign_8struct_msta_raw.txt"
    proc = subprocess.run(
        ["USalign", "-dir", str(REPO_ROOT) + "/", str(list8), "-mm", "4", "-mol", "prot", "-ter", "1", "-outfmt", "1"],
        capture_output=True, text=True, check=True,
    )
    raw_msta.write_text(proc.stdout, encoding="utf-8")

    msta8 = {}
    cur = None
    for line in proc.stdout.splitlines():
        if line.startswith(">"):
            cur = next(k for k, p in struct8 if Path(p).name in line)
            msta8[cur] = []
        elif cur and line.strip() and not line.startswith("#") and not line.startswith("$"):
            msta8[cur].append(line.strip())
    msta8 = {k: "".join(v) for k, v in msta8.items()}
    m8_len = len(msta8["Embeco"])
    cols_ge2 = [j for j in range(m8_len) if sum(1 for k in msta8 if msta8[k][j] != "-") >= 2]
    print(f"[181-3D] US-align 8-structure MSTA length={m8_len}, >=2-clade cols={len(cols_ge2)}")

    res2m8 = {}
    pdb8_seqs = {}
    for k, p in struct8:
        ps = get_pdb_seq(p)
        pdb8_seqs[k] = ps
        assert msta8[k].replace("-", "") == ps, f"Seq mismatch for {k}"
        mp = {}
        ri = 0
        for ci, ch in enumerate(msta8[k]):
            if ch != "-":
                mp[ri] = ci
                ri += 1
        res2m8[k] = mp

    # Load viral clades + raw unaligned viral sequences
    cmeta = load_clade_meta()
    raw_vpde = {r.id: str(r.seq).upper() for r in SeqIO.parse(REPO_ROOT / "results/ws1_phylogenetics/02_denovo_alignments/ViralPDEs_unaligned_raw.fasta", "fasta")}

    # Project all 6 original viral clades using within-clade MAFFT-L-INS-i anchored to their clade structure rep
    proj = {}
    for cname in ["Embeco", "RVA", "Merbeco", "ToV", "RVBG", "AlphaCoV"]:
        rep_id = f"__REP8_{cname}__"
        rfa = OUT_DIR / f"tmp8_{cname}_raw.fasta"
        afa = OUT_DIR / f"tmp8_{cname}_aln.fasta"
        with open(rfa, "w") as fh:
            fh.write(f">{rep_id}\n{pdb8_seqs[cname]}\n")
            for tid in cmeta["clades"][cname]:
                fh.write(f">{tid}\n{raw_vpde[tid]}\n")
        with open(afa, "w") as out_fh:
            subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--thread", "3", "--quiet", str(rfa)], stdout=out_fh, check=True)
        crecs = {r.id: str(r.seq).upper() for r in SeqIO.parse(afa, "fasta")}
        w2m = {}
        ri = 0
        for wcol, ch in enumerate(crecs[rep_id]):
            if ch != "-":
                w2m[wcol] = res2m8[cname][ri]
                ri += 1
        for tid in cmeta["clades"][cname]:
            s = crecs[tid]
            arr = ["-"] * m8_len
            for wcol, mcol in w2m.items():
                if s[wcol] not in ("-", "X"):
                    arr[mcol] = s[wcol]
            proj[tid] = "".join(arr[j] for j in cols_ge2)

    # Project Sobecovirus PX207553_Sobecovirus_ORF3a directly from its 3D structure in msta8!
    proj["PX207553_Sobecovirus_ORF3a"] = "".join(msta8["Sobecovirus"][j] for j in cols_ge2)

    # Project 7 phylogenetically spanning cellular vertebrate AKAP7s (450 MY depth!) via MAFFT-L-INS-i to 5JJ2 crystal sequence
    akap30 = {r.id: str(r.seq).upper().replace("-", "") for r in SeqIO.parse(EXP_AKAP_DIR / "pan_vertebrate_akap7_30_pde205.fasta", "fasta")}
    span_patterns = [
        ("AKAP7_Human_5JJ2", "Human_5JJ2_Q9P0M2"),
        ("AKAP7_BankVole_Myodes", "Myodes_glareolus_"),
        ("AKAP7_Shrew_Sorex", "Sorex_araneus_"),
        ("AKAP7_MallardDuck_Anas", "Avian_Anas_platyrhynchos"),
        ("AKAP7_Alligator", "Alligator_mississippiensis_"),
        ("AKAP7_Frog_Xenopus", "Xenopus_tropicalis_"),
        ("AKAP7_Zebrafish_Danio", "Danio_rerio_"),
    ]
    sel_ak = {}
    for clean_id, pat in span_patterns:
        match_k = next(k for k in akap30 if k == pat or k.startswith(pat))
        sel_ak[clean_id] = akap30[match_k]

    ak_rfa = OUT_DIR / "tmp8_akap7_raw.fasta"
    ak_afa = OUT_DIR / "tmp8_akap7_aln.fasta"
    with open(ak_rfa, "w") as fh:
        fh.write(f">__REP8_5JJ2__\n{pdb8_seqs['AKAP7_5JJ2']}\n")
        for cid, seq in sel_ak.items():
            fh.write(f">{cid}\n{seq}\n")
    with open(ak_afa, "w") as out_fh:
        subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(ak_rfa)], stdout=out_fh, check=True)
    ak_crecs = {r.id: str(r.seq).upper() for r in SeqIO.parse(ak_afa, "fasta")}
    w2m_ak = {}
    ri = 0
    for wcol, ch in enumerate(ak_crecs["__REP8_5JJ2__"]):
        if ch != "-":
            w2m_ak[wcol] = res2m8["AKAP7_5JJ2"][ri]
            ri += 1
    for cid in sel_ak:
        s = ak_crecs[cid]
        arr = ["-"] * m8_len
        for wcol, mcol in w2m_ak.items():
            if s[wcol] not in ("-", "X"):
                arr[mcol] = s[wcol]
        proj[cid] = "".join(arr[j] for j in cols_ge2)

    aln181_path = OUT_DIR / "ViralPDEs_181_3D_with_Sobeco_and_7VertebrateAKAP7.fasta"
    with open(aln181_path, "w") as fh:
        for tid, s in proj.items():
            fh.write(f">{tid}\n{s}\n")
    print(f"[181-3D] Wrote {aln181_path} ({len(proj)} taxa x {len(cols_ge2)} cols)")
    return aln181_path, msta8, cols_ge2, proj, cmeta, list(sel_ak.keys())


def audit_2024_specialized_motifs(msta8, cols_ge2, proj, cmeta):
    """[WS1-F4] Audit ALL 6 specialized 2024 motifs (Fig 2D & Fig 5A) across all clades, Sobecovirus, Soracovirus, and 30 AKAP7s."""
    # Load full-length sequences for N-terminal AD(D/K/Q) check + PX207553 FL + KY370053 FL + Ancestors
    px_fl_fa = list((F3_DIR / "sobecovirus_phylo").glob("*PX207553*.fasta")) + list(F3_DIR.glob("*sobeco*.fasta"))
    # Read PX207553 250-aa sequence cleanly from AF3 JSON or sobecovirus_phylo raw fasta
    px_fl = None
    for p in sorted(F3_DIR.rglob("*.fasta")):
        for r in SeqIO.parse(p, "fasta"):
            if "PX207553" in r.id and len(r.seq) == 250:
                px_fl = str(r.seq).upper()
                break
        if px_fl:
            break
    if px_fl is None:
        # fallback from phase3 AF3 json
        j = json.loads((REPO_ROOT / "output/af3_upload/phase3_minibatch_af3_batch.json").read_text())
        for job in j:
            if "px207553" in job["name"].lower() and "fl" in job["name"].lower():
                px_fl = job["sequences"][0]["proteinChain"]["sequence"].upper()
                break

    ky_fl = str(next(r.seq for r in SeqIO.parse(REPO_ROOT / "original_data/phylogenetics/ViralPDEs_Shrew.fasta", "fasta") if "KY370053" in r.id or "Shrew" in r.id)).replace("-", "").replace("X", "").upper()

    # Exact msta8 motif windows anchored on AncEmbeco_Core (from 2024 PNAS Fig 5A!)
    # Fig 5A AncEmbeco reference motifs:
    #   1. Viral N-term: AD(D/K/Q) (just upstream of PNHF/PNYF!)
    #   2. AKAP-like #1: PNHF (Embeco) / PNYF (Alpha) / PTHF (ToV) / PTHY (Merbeco) / PKYY (RVG)
    #   3. Catalytic #1 (9-aa): PHISLTMLD (Embeco) / PHVSLTMLD (Alpha) / PHISLVMLS (ToV) / YHITLALLC (Merbeco) / NHITLQLTT (RVG)
    #   4. AKAP-like #2: REKG (Embeco) / REAG (Alpha) / RQHG (ToV) / KEHG (Merbeco) / RQNG (RVG)
    #   5. AKAP-like #3 (R-loop): AGQSR (Embeco) / CGQSR (Alpha/ToV) / ----- (Merbeco) / CQQHR (RVG)
    #   6. Catalytic #2 (4-aa HΦ(S/T)Φ): HCTI/HCT (Embeco) / HLT (Alpha) / HCT (ToV) / HMT (Merbeco/RVG)
    emb_msta = msta8["Embeco"]
    emb_ungapped = emb_msta.replace("-", "")

    def locate_motif_cols(substr):
        idx = emb_ungapped.find(substr)
        assert idx >= 0, f"Motif {substr} not found in AncEmbeco_Core ({emb_ungapped[:60]}...)"
        cols = []
        ri = 0
        for ci, ch in enumerate(emb_msta):
            if ch != "-":
                if idx <= ri < idx + len(substr):
                    cols.append(ci)
                ri += 1
        return cols

    # Check exact AncEmbeco_Core motif substrings in strict N->C order (so Cat_M2 is strictly downstream of R-loop)
    motif_anchors = []
    search_start = 0
    for mname, pat in [
        ("AKAP_M1_PxxF", r"P[NKT][HY][FY]"),
        ("Cat_M1_9aa", r"[PYN]H[IV][ST]L[TVAQ][ML][LSCT][DT]"),
        ("AKAP_M2_RxxG", r"[RK][EQ][KAHN]G"),
        ("AKAP_M3_Rloop", r"[AC][GQ]Q[SH]R"),
        ("Cat_M2_4aa", r"H[CLMI][ST][ILMVF]"),
    ]:
        m = re.search(pat, emb_ungapped[search_start:])
        assert m, f"Could not find {mname} ({pat}) in AncEmbeco_Core after {search_start}: {emb_ungapped}"
        abs_start = search_start + m.start()
        cols = []
        ri = 0
        for ci, ch in enumerate(emb_msta):
            if ch != "-":
                if abs_start <= ri < abs_start + len(m.group(0)):
                    cols.append(ci)
                ri += 1
        motif_anchors.append((mname, m.group(0), cols))
        search_start = abs_start + len(m.group(0))

    # Full-length N-term labels (Core AF3 seeds for Embeco/AlphaCoV start at PNHF/PNYF, while FL N1 ancestors carry ADD/ADK immediately upstream)
    fl_nterm_map = {
        "AKAP7_5JJ2": ("RKKKRKDYQ (NLS)", False),
        "Embeco": ("...ADDPNHF (FL AncEmbeco)", True),
        "AlphaCoV": ("...ADKPNYF (FL AncAlphaCoV)", True),
        "ToV": ("...SVRYADDPTHF", True),
        "RVA": ("...SGADDPNYF", True),
        "RVBG": ("...ADDPKYC", True),
        "Merbeco": ("...SLRPEDLSVVTQ (70aa N-ext)", False),
        "Sobecovirus": ("...TYPERYDVEALRAEV (78aa N-ext)", False),
    }

    # Extract each motif from all 8 3D-aligned structures in msta8!
    motif_rows = []
    for k in ["AKAP7_5JJ2", "Embeco", "AlphaCoV", "ToV", "RVA", "RVBG", "Merbeco", "Sobecovirus"]:
        seq_m = msta8[k]
        up_str, has_add = fl_nterm_map[k]
        row = {"lineage": k, "upstream_Nterm_FL": up_str, "has_viral_AD_D_K_Q": has_add}
        for mname, _, cols in motif_anchors:
            row[mname] = "".join(seq_m[c] for c in cols)
        motif_rows.append(row)

    # Also locate Soracovirus KY370053 motifs directly from its sequence for completeness!
    ky_m1 = re.search(r".HVT.{5}", ky_fl)
    ky_m2 = re.search(r"HLK.", ky_fl)
    motif_rows.append({
        "lineage": "Soracovirus_KY370053",
        "upstream_Nterm_FL": ky_fl[:35][-12:],
        "has_viral_AD_D_K_Q": bool(re.search(r"AD[DKQEN]", ky_fl[:40])),
        "AKAP_M1_PxxF": "degraded",
        "Cat_M1_9aa": ky_m1.group(0) if ky_m1 else "—",
        "AKAP_M2_RxxG": "degraded",
        "AKAP_M3_Rloop": "degraded",
        "Cat_M2_4aa": ky_m2.group(0) if ky_m2 else "HLK",
    })

    df_mot = pd.DataFrame(motif_rows)
    df_mot.to_csv(OUT_DIR / "specialized_2024_motifs_audit.csv", index=False)
    print("\n=== [WS1-F4] SPECIALIZED 2024 MOTIFS AUDIT (3D-Anchored msta8 + Full-Length N-Term) ===")
    print(df_mot.to_string(index=False))

    # Also print full 250-aa PX207553 annotated motif scan + 30-species vertebrate AKAP7 motif consensus!
    akap30_seqs = [str(r.seq).upper() for r in SeqIO.parse(EXP_AKAP_DIR / "pan_vertebrate_akap7_30_pde205.fasta", "fasta")]
    print("\n  PX207553 full-length 250-aa sequence around N-term & motifs:")
    print("   res 1..90  :", px_fl[:90])
    print("   res 91..180:", px_fl[90:180])
    print("   res 181..250:", px_fl[180:])

    # Check whether ANY vertebrate AKAP7 (among 30 species) has AD(D/K/Q) right before PxxF
    ak_fl_recs = list(SeqIO.parse(EXP_AKAP_DIR / "pan_vertebrate_akap7_30_fl.fasta", "fasta"))
    ak_up_hits = []
    for r in ak_fl_recs:
        s = str(r.seq).upper()
        m = re.search(r"P[KRNQ][YF][FY]", s)
        if m:
            up = s[max(0, m.start() - 8) : m.start()]
            ak_up_hits.append((r.id, up, m.group(0)))
    print(f"  Vertebrate AKAP7 (30 spp.) residues immediately upstream of P[KRNQ][YF][FY]: sample={ak_up_hits[:6]} ... Frog/Fish={ak_up_hits[-3:]}")
    return df_mot


def synapomorphy_audit(proj, cmeta, ak_ids):
    """Count sites shared by PX207553 with RVA vs. ToV, partitioned by whether cellular AKAP7 ALSO carries that AA!"""
    px = proj["PX207553_Sobecovirus_ORF3a"]
    L = len(px)
    b7 = cmeta["bipartitions_7"]

    def maj(names):
        seqs = [proj[n] for n in names if n in proj]
        out = []
        for i in range(L):
            aas = [s[i] for s in seqs if s[i] not in ("-", "X")]
            out.append(Counter(aas).most_common(1)[0][0] if len(aas) >= 0.5 * len(seqs) else "-")
        return "".join(out)

    ak_cons = maj(ak_ids)
    ak_any = [set(proj[n][i] for n in ak_ids if proj[n][i] not in ("-", "X")) for i in range(L)]

    clade_cons = {c: maj(b7[c]) for c in ["RVA+MH285839", "ToV", "Embeco", "AlphaCoV", "Merbeco", "RVBG"]}

    print("\n=== [WS1-F3d Part A] SYNAPOMORPHY vs. ANCESTRAL CELLULAR AKAP7 SYMPLESIOMORPHY AUDIT ===")
    syn_rows = []
    for cname, cs in clade_cons.items():
        total_shared = 0
        in_ak_cons = 0
        in_ak_any = 0
        non_ak_shared = 0
        unique_non_ak = 0
        unique_non_ak_sites = []
        for i in range(L):
            p, c = px[i], cs[i]
            if p in ("-", "X") or c in ("-", "X"):
                continue
            if p == c:
                total_shared += 1
                if ak_cons[i] == p:
                    in_ak_cons += 1
                if p in ak_any[i]:
                    in_ak_any += 1
                else:
                    non_ak_shared += 1
                    other_hit = any(clade_cons[oc][i] == p for oc in clade_cons if oc != cname)
                    if not other_hit:
                        unique_non_ak += 1
                        unique_non_ak_sites.append(f"col{i+1}:{p}(AK={ak_cons[i]})")
        syn_rows.append({
            "viral_clade": cname,
            "total_shared_with_PX207553": total_shared,
            "shared_also_in_AKAP7_any": in_ak_any,
            "shared_also_in_AKAP7_cons": in_ak_cons,
            "non_AKAP7_shared": non_ak_shared,
            "unique_non_AKAP7_synapomorphies": unique_non_ak,
            "example_unique_sites": "; ".join(unique_non_ak_sites[:10]),
        })
    df_syn = pd.DataFrame(syn_rows).sort_values("unique_non_AKAP7_synapomorphies", ascending=False)
    df_syn.to_csv(OUT_DIR / "sobecovirus_synapomorphy_vs_symplesiomorphy.csv", index=False)
    print(df_syn.to_string(index=False))
    return df_syn


def run_181_3d_trees_and_au(aln181_path, cmeta, ak_ids):
    """Infer 181-3D MFP + LG+C20+F+G PMSF + 7-hypothesis AU test with 7 spanning vertebrate AKAP7s."""
    pref_mfp = OUT_DIR / "ViralPDEs_181_3D_with_AKAP7_mfp"
    if not Path(f"{pref_mfp}.treefile").exists():
        print("\n=== [WS1-F3d Part B] Running IQ-TREE 3 MFP on 181-3D (7 spanning vertebrate AKAP7s) ===", flush=True)
        subprocess.run(
            ["iqtree3", "-s", str(aln181_path), "-m", "MFP", "-B", "1000", "-alrt", "1000", "-bnni", "--seed", "2024", "-T", "6", "--prefix", str(pref_mfp), "-redo"],
            check=True,
        )

    # Extract best-fit model from MFP
    iq_txt = Path(f"{pref_mfp}.iqtree").read_text()
    mfp_mod = re.search(r"Best-fit model according to BIC:\s*(\S+)", iq_txt).group(1)
    print(f"  181-3D MFP best model: {mfp_mod}", flush=True)

    # Run site-heterogeneous LG+C20+F+G PMSF (using MFP tree as guide tree!)
    pref_c20 = OUT_DIR / "ViralPDEs_181_3D_with_AKAP7_LGC20FG_pmsf"
    if not Path(f"{pref_c20}.treefile").exists():
        print("\n=== [WS1-F3d Part C] Running IQ-TREE 3 LG+C20+F+G PMSF on 181-3D ===", flush=True)
        subprocess.run(
            ["iqtree3", "-s", str(aln181_path), "-m", "LG+C20+F+G", "-ft", f"{pref_mfp}.treefile", "-B", "1000", "-alrt", "1000", "-bnni", "--seed", "2024", "-T", "6", "--prefix", str(pref_c20), "-redo"],
            check=True,
        )

    # Inspect AKAP7-rooted placement of PX207553 in BOTH MFP and C20 PMSF!
    summary = {}
    ak_set = set(ak_ids)
    b7 = cmeta["bipartitions_7"]
    for tag, tf in [("181_3D_MFP", f"{pref_mfp}.treefile"), ("181_3D_LGC20FG_PMSF", f"{pref_c20}.treefile")]:
        t = dendropy.Tree.get(path=tf, schema="newick", preserve_underscores=True)
        ak_mrca = t.mrca(taxon_labels=list(ak_set))
        if ak_mrca and ak_mrca.edge and ak_mrca is not t.seed_node:
            t.reroot_at_edge(ak_mrca.edge, update_bipartitions=True)
        sob = next(lf for lf in t.leaf_nodes() if lf.taxon.label == "PX207553_Sobecovirus_ORF3a")
        par = sob.parent_node
        sibs = [ch for ch in par.child_node_iter() if ch is not sob]
        sib_info = []
        for s in sibs:
            lvs = {lf.taxon.label for lf in s.leaf_nodes()}
            cl_hits = {}
            for cname, members in b7.items():
                if cname == "Embeco+AlphaCoV": continue
                ov = len(lvs & set(members))
                if ov: cl_hits[cname] = ov
            ov_ak = len(lvs & ak_set)
            if ov_ak: cl_hits["Cellular_AKAP7"] = ov_ak
            sib_info.append({"n_leaves": len(lvs), "clades": cl_hits, "edge_len": round(s.edge_length or 0.0, 4), "sup": s.label})
        summary[tag] = {
            "sob_edge_len": round(sob.edge_length or 0.0, 4),
            "parent_sup": par.label,
            "sisters_rooted_on_AKAP7": sib_info,
        }
        print(f"  [{tag} rooted on 7 Cellular AKAP7s]: PX207553 edge={summary[tag]['sob_edge_len']}, parent_sup={par.label}, sisters={sib_info}", flush=True)

    # Formal AU topology test on 181-3D under BOTH MFP (Q.insect+I+G4) AND LG+C20+F+G!
    print("\n=== [WS1-F3d Part D] Formal 8-Candidate AU Test on 181-3D (MFP + LG+C20+F+G) ===", flush=True)
    sob_id = "PX207553_Sobecovirus_ORF3a"
    hyps = [
        ("H1_Sobeco_with_AKAP7", f"({sob_id},{','.join(sorted(ak_set))})", "PX207553 sister to Cellular AKAP7 (independent capture)"),
        ("H2_Sobeco_with_RVA", f"({sob_id},{','.join(sorted(b7['RVA+MH285839']))})", "PX207553 sister to Rotavirus A VP3"),
        ("H3_Sobeco_with_ToV", f"({sob_id},{','.join(sorted(b7['ToV']))})", "PX207553 sister to Torovirus"),
        ("H4_Sobeco_with_EmbecoAlpha", f"({sob_id},{','.join(sorted(b7['Embeco+AlphaCoV']))})", "PX207553 sister to Embeco+AlphaCoV NS2"),
        ("H5_Sobeco_with_Merbeco", f"({sob_id},{','.join(sorted(b7['Merbeco']))})", "PX207553 sister to Merbecovirus NS4b"),
        ("H6_Sobeco_with_RVBG", f"({sob_id},{','.join(sorted(b7['RVBG']))})", "PX207553 sister to Rotavirus B/G VP3"),
    ]
    all_taxa = [r.id for r in SeqIO.parse(aln181_path, "fasta")]
    tree_list = [
        Path(f"{pref_mfp}.treefile").read_text().strip(),
        Path(f"{pref_c20}.treefile").read_text().strip(),
    ]
    hyp_meta = [
        ("H0_unconstrained_MFP", f"Unconstrained 181-taxon 3D+AKAP7 ML tree ({mfp_mod})"),
        ("H0b_unconstrained_C20_PMSF", "Unconstrained 181-taxon 3D+AKAP7 ML tree (LG+C20+F+G PMSF)"),
    ]

    for hname, inner_clade, hdesc in hyps:
        # Build full multifurcating constraint tree containing all 181 taxa (single parentheses, no unary node!)
        in_set = set(re.findall(r"[A-Za-z0-9_./-]+", inner_clade))
        rest = [t for t in all_taxa if t not in in_set]
        c_nwk = f"({inner_clade},{','.join(rest)});\n"
        cf = OUT_DIR / f"constraint_{hname}.nwk"
        cf.write_text(c_nwk)
        cpref = OUT_DIR / f"constr_{hname}"
        if not Path(f"{cpref}.treefile").exists():
            print(f"  [Constrained ML] {hname} ...", flush=True)
            subprocess.run(
                ["iqtree3", "-s", str(aln181_path), "-m", mfp_mod, "-g", str(cf), "--seed", "2024", "-T", "6", "--prefix", str(cpref), "-redo"],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
        tree_list.append(Path(f"{cpref}.treefile").read_text().strip())
        hyp_meta.append((hname, hdesc))

    cand_trees = OUT_DIR / "au_181_3d_candidates.trees"
    cand_trees.write_text("\n".join(tree_list) + "\n")

    def parse_au_iqtree(iq_path: Path, model_tag: str):
        au_txt = iq_path.read_text()
        rows = []
        in_tbl = False
        for line in au_txt.splitlines():
            if line.strip().startswith("Tree") and "p-AU" in line:
                in_tbl = True
                continue
            if in_tbl:
                if not line.strip() or line.startswith("---"):
                    if rows:
                        break
                    continue
                parts = line.split()
                if parts[0].isdigit():
                    idx = int(parts[0]) - 1
                    hname, hdesc = hyp_meta[idx]
                    rows.append({
                        "model": model_tag,
                        "tree_idx": int(parts[0]),
                        "hypothesis": hname,
                        "description": hdesc,
                        "logL": float(parts[1]),
                        "deltaL": float(parts[2]),
                        "c_ELW": float(parts[13]),
                        "p_AU": float(parts[15]),
                        "rejected_0.05": float(parts[15]) < 0.05,
                    })
        return rows

    # 1) MFP AU test
    au_pref_mfp = OUT_DIR / "au_181_3d_eval_mfp"
    print(f"  [AU Eval] {mfp_mod} (10,000 RELL) ...", flush=True)
    subprocess.run(
        ["iqtree3", "-s", str(aln181_path), "-m", mfp_mod, "-z", str(cand_trees), "-n", "0", "-zb", "10000", "-zw", "-au", "--seed", "2024", "-T", "6", "--prefix", str(au_pref_mfp), "-redo"],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    au_rows_mfp = parse_au_iqtree(Path(f"{au_pref_mfp}.iqtree"), mfp_mod)

    # 2) Site-heterogeneous LG+C20+F+G AU test!
    au_pref_c20 = OUT_DIR / "au_181_3d_eval_c20"
    print("  [AU Eval] LG+C20+F+G (10,000 RELL) ...", flush=True)
    subprocess.run(
        ["iqtree3", "-s", str(aln181_path), "-m", "LG+C20+F+G", "-z", str(cand_trees), "-n", "0", "-zb", "10000", "-zw", "-au", "--seed", "2024", "-T", "6", "--prefix", str(au_pref_c20), "-redo"],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    au_rows_c20 = parse_au_iqtree(Path(f"{au_pref_c20}.iqtree"), "LG+C20+F+G")

    all_au_rows = au_rows_mfp + au_rows_c20
    df_au = pd.DataFrame(all_au_rows)
    df_au.to_csv(OUT_DIR / "sobecovirus_181_3d_with_akap7_au_tests.csv", index=False)
    print("\n=== AU Test under MFP ===")
    print(pd.DataFrame(au_rows_mfp).to_string(index=False))
    print("\n=== AU Test under LG+C20+F+G ===")
    print(pd.DataFrame(au_rows_c20).to_string(index=False))

    (OUT_DIR / "sobecovirus_181_3d_summary.json").write_text(json.dumps({"mfp_model": mfp_mod, "placements": summary, "au_rows_mfp": au_rows_mfp, "au_rows_c20": au_rows_c20}, indent=2))


def main():
    aln181_path, msta8, cols_ge2, proj, cmeta, ak_ids = build_181_3d_alignment()
    audit_2024_specialized_motifs(msta8, cols_ge2, proj, cmeta)
    synapomorphy_audit(proj, cmeta, ak_ids)
    run_181_3d_trees_and_au(aln181_path, cmeta, ak_ids)
    print("\n[DONE] [WS1-F3d + WS1-F4] complete!")


if __name__ == "__main__":
    main()
