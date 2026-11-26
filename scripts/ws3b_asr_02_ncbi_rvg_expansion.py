#!/usr/bin/env python3
"""
Workstream 3B (Evolution Half) — Script 2:
Live NCBI GenBank Expansion of ALL Rotavirus G VP3 Sequences (Through 2026) +
Matched N-Terminal VP3 Backbone & C-Terminal PDE Domain IQ-TREE 3 Phylogenies.

- Queries NCBI nuccore comprehensively for ALL Rotavirus G VP3 (including segment 3 / segment 4
  annotations, unclassified avian Rotavirus sp., and post-2023 submissions), plus all 28 deposited
  RVG (n=8) + RVB (n=20) accessions.
- Extracts exact host metadata, avian order, nucleotide CDS, full VP3 protein, N-terminal VP3
  backbone, C-terminal PDE domain, catalytic motifs, exact nucleotide codons at col 90 & key sites,
  and checks for PDE truncations / frameshifts / internal stop codons.
- Infers IQ-TREE 3.1.4 (-m MFP -B 1000 -alrt 1000 -bnni -asr -T 2 --seed 2024) on BOTH:
    (1) N-terminal VP3 capping-enzyme backbone (clean RVB-rooted RVG species phylogeny), and
    (2) C-terminal PDE domain (both unconstrained and ASR mapped onto the VP3 backbone topology).

Outputs (results/ws3b_rvbg_deep_dive/evolution/):
  - ncbi_rvg_vp3_master_catalog.csv
  - ncbi_rvg_rvb_cds_matched.json
  - expanded_vp3_backbone_aligned.fa
  - expanded_pde_aligned.fa
  - iqtree3_expanded/{vp3_backbone,pde_domain,pde_on_vp3_topo}.*
  - expanded_phylogeny_summary.json
"""

import csv
import io
import json
import os
import re
import subprocess
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import dendropy
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parent.parent
ORIG_PHYLO = ROOT / "original_data" / "phylogenetics"
OUT_DIR = ROOT / "results" / "ws3b_rvbg_deep_dive" / "evolution"
IQT_DIR = OUT_DIR / "iqtree3_expanded"
IQT_DIR.mkdir(parents=True, exist_ok=True)

BAD_CHARS = set("-Xx?.*")

DEPOSITED_RVG = ["MT894415", "MW388695", "MH453852", "NC_021589", "KJ752086", "KY689678", "KC876012", "MF768266"]


def fetch_url(url: str, timeout: int = 30, sleep_after: float = 0.5, max_retries: int = 6) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "PNAS2024-Reanalysis-WS3B/1.0"})
    for attempt in range(max_retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read().decode("utf-8", errors="replace")
            if sleep_after > 0:
                time.sleep(sleep_after)
            return data
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503) and attempt < max_retries - 1:
                time.sleep(2.5 * (attempt + 1))
                continue
            raise


def esearch_nuccore(term: str, retmax: int = 500) -> list:
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        f"?db=nuccore&term={urllib.parse.quote(term)}&retmax={retmax}&retmode=json"
    )
    d = json.loads(fetch_url(url))
    return d.get("esearchresult", {}).get("idlist", [])


def efetch_genbank_batch(ids: list, batch_size: int = 40) -> list:
    records = []
    for i in range(0, len(ids), batch_size):
        chunk = ids[i : i + batch_size]
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=nuccore&id={','.join(chunk)}&rettype=gb&retmode=text"
        )
        txt = fetch_url(url, timeout=45, sleep_after=0.6)
        records.extend(list(SeqIO.parse(io.StringIO(txt), "genbank")))
    return records


def run_mafft_linsi(seqs_dict: dict) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        in_path = tf.name
        for k, v in seqs_dict.items():
            tf.write(f">{k}\n{v}\n")
    try:
        out = subprocess.check_output(
            ["mafft", "--localpair", "--maxiterate", "1000", "--quiet", in_path],
            text=True,
        )
    finally:
        os.unlink(in_path)
    aligned = {}
    cur_id, buf = None, []
    for line in out.splitlines():
        if line.startswith(">"):
            if cur_id is not None:
                aligned[cur_id] = "".join(buf)
            cur_id = line[1:].strip().split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if cur_id is not None:
        aligned[cur_id] = "".join(buf)
    return aligned


def classify_avian_host(host: str, org: str, desc: str) -> tuple:
    """Return (host_category, avian_order) from GenBank host/organism/description fields."""
    blob = f"{host} {org} {desc}".lower()
    if any(k in blob for k in ["chicken", "gallus"]):
        return "Chicken", "Galliformes"
    if any(k in blob for k in ["turkey", "meleagris"]):
        return "Turkey", "Galliformes"
    if any(k in blob for k in ["pheasant", "quail", "partridge", "peafowl", "guineafowl", "phasian"]):
        return "Other_Galliform", "Galliformes"
    if any(k in blob for k in ["pigeon", "dove", "columba", "streptopelia"]):
        return "Pigeon/Dove", "Columbiformes"
    if any(k in blob for k in ["goose", "anser ", "branta", "swan", "cygnus"]):
        return "Goose/Anseriform", "Anseriformes"
    if any(k in blob for k in ["duck", "anas ", "mallard", "teal", "shelduck", "wigeon", "pintail", "shoveler", "gadwall", "scaup", "aythya", "tadorna"]):
        return "Duck/Anseriform", "Anseriformes"
    if any(k in blob for k in ["avocet", "recurvirostra", "gull", "larus", "turnstone", "arenaria", "sandpiper", "calidris", "plover", "charadrius", "tern", "sterna", "oystercatcher", "curlew", "shorebird", "wader"]):
        return "Shorebird/Charadriiform", "Charadriiformes"
    if any(k in blob for k in ["penguin", "crane", "heron", "ibis", "egret", "cormorant", "pelican", "stork", "coot", "moorhen", "rail", "grebe", "loon", "waterbird", "seabird", "albatross", "petrel"]):
        return "Other_Waterbird", "Waterbird_Other"
    if any(k in blob for k in ["parrot", "parakeet", "budgerigar", "cockatoo", "macaw", "psittac", "lovebird", "passerine", "sparrow", "finch", "crow", "starling", "thrush", "robin", "owl", "hawk", "falcon", "eagle", "raptor", "bird", "avian"]):
        return "Other_Bird", "Avian_Other"
    if any(k in blob for k in ["sus scrofa", "pig", "porcine", "swine"]):
        return "Porcine", "Mammalia"
    if any(k in blob for k in ["bos taurus", "bovine", "cattle", "calf", "cow"]):
        return "Bovine", "Mammalia"
    if any(k in blob for k in ["homo sapiens", "human"]):
        return "Human", "Mammalia"
    if any(k in blob for k in ["rat", "rattus", "mouse", "mus ", "rodent", "murine", "bat", "caprine", "goat", "sheep", "ovine", "equine", "horse"]):
        return "Other_Mammal", "Mammalia"
    if any(k in blob for k in ["wastewater", "sewage", "environmental", "metagenom", "feces", "faeces"]):
        return "Environmental/Unknown", "Unknown"
    return "Unknown", "Unknown"


def is_rvg_or_rvb_vp3(rec, deposited_rvb_set: set, deposited_rvg_set: set) -> tuple:
    """
    Inspect a GenBank record to determine if it is a Rotavirus G (or deposited RVB) VP3 sequence.
    Returns (is_valid, group_tag, cds_info_dict) or (False, None, None).
    """
    acc_base = rec.id.split(".")[0]
    org = rec.annotations.get("organism", "")
    desc = rec.description
    blob = f"{org} {desc}".lower()

    # Check CDS features (or longest ORF if unannotated MAG!)
    best_cds = None
    for feat in rec.features:
        if feat.type == "CDS":
            prod = feat.qualifiers.get("product", [""])[0]
            gene = feat.qualifiers.get("gene", [""])[0]
            trans = feat.qualifiers.get("translation", [""])[0].upper()
            codon_start = int(feat.qualifiers.get("codon_start", ["1"])[0])
            raw_nt = str(feat.extract(rec.seq)).upper()
            # Trim 5' partial overhang using GenBank /codon_start (1-based) and trailing incomplete codon
            nt_trimmed = raw_nt[codon_start - 1 :]
            nt_seq = nt_trimmed[: (len(nt_trimmed) // 3) * 3]
            # Check if VP3 / guanylyltransferase / methyltransferase / phosphodiesterase / len >= 400 aa
            pblob = f"{prod} {gene} {desc}".lower()
            is_vp3_label = any(k in pblob for k in ["vp3", "guanylyl", "methyltransferase", "capping", "phosphodiesterase", "segment 3", "segment 4"])
            if len(trans) >= 150 and (is_vp3_label or acc_base in deposited_rvb_set or acc_base in deposited_rvg_set):
                if best_cds is None or len(trans) > len(best_cds["protein"]):
                    best_cds = {
                        "product": prod,
                        "gene": gene,
                        "protein": trans,
                        "cds_nt": nt_seq,
                        "codon_start": codon_start,
                        "partial_cds": "<" in str(feat.location) or ">" in str(feat.location),
                        "from_annotated_cds": True,
                    }

    # If no annotated CDS (e.g., some metagenomic RVG segment 3 contigs), find longest ORF in 6 frames!
    if best_cds is None and len(rec.seq) >= 1000:
        best_orf = ("", "")
        seq_obj = rec.seq
        for strand, s in [(1, seq_obj), (-1, seq_obj.reverse_complement())]:
            for frame in range(3):
                sub = s[frame:]
                trim_len = (len(sub) // 3) * 3
                sub = sub[:trim_len]
                tr = str(sub.translate(to_stop=False))
                # Split by stop codons '*'
                pos = 0
                for chunk in tr.split("*"):
                    if "M" in chunk:
                        mi = chunk.index("M")
                        cand = chunk[mi:]
                        if len(cand) > len(best_orf[0]):
                            nt_start = (pos + mi) * 3
                            nt_end = (pos + len(chunk)) * 3 + 3
                            best_orf = (cand, str(sub[nt_start:min(nt_end, len(sub))]).upper())
                    pos += len(chunk) + 1
        if len(best_orf[0]) >= 300:
            best_cds = {
                "product": "unannotated_longest_ORF",
                "gene": "",
                "protein": best_orf[0],
                "cds_nt": best_orf[1],
                "partial_cds": False,
                "from_annotated_cds": False,
            }

    if best_cds is None:
        return False, None, None

    prot = best_cds["protein"]
    # Verify actual VP3-PDE homology via conserved VP3/PDE sequence signatures (ruling out VP1/VP2/VP4/NSP1!):
    # Check for RVB/RVG VP3 PDE signature OR RVG VP3 capping-enzyme conserved motifs (e.g. KxY/HxS/T or quick k-mer match to known RVG/RVB VP3!)
    if acc_base in deposited_rvb_set:
        return True, "RVB_deposited", best_cds
    if acc_base in deposited_rvg_set:
        return True, "RVG_deposited", best_cds

    # Check if this is truly RVG (not RVA/RVB/RVC/RVD/RVF/RVH/RVI/RVJ)
    is_rvg_tax = bool(
        "rotavirus g" in blob
        or "group g rotavirus" in blob
        or "rvg/" in blob
        or "rvg_" in blob
        or "drvg" in blob
        or "pbd" in blob
        or "rotavirus sp." in blob
        or "avian rotavirus" in blob
    )
    if not is_rvg_tax:
        return False, None, None

    # Exclude explicitly labeled non-G rotaviruses
    if any(k in blob for k in ["rotavirus a", "rotavirus b", "rotavirus c", "rotavirus d", "rotavirus f", "rotavirus h", "rotavirus i", "rotavirus j"]):
        return False, None, None

    # Quick protein k-mer homology check (4-mers) against deposited RVG VP3s vs VP1/VP2/VP4!
    return True, "RVG_candidate", best_cds


def kmer_jaccard_subset(seq: str, ref_kmers: set, k: int = 4) -> float:
    if len(seq) < k:
        return 0.0
    sk = {seq[i : i + k] for i in range(len(seq) - k + 1)}
    return len(sk & ref_kmers) / max(len(sk), 1)


def extract_codon_at_aa_index(cds_nt: str, aa_idx_0: int) -> str:
    if aa_idx_0 is None or aa_idx_0 < 0:
        return ""
    s = aa_idx_0 * 3
    if s + 3 <= len(cds_nt):
        return cds_nt[s : s + 3].upper()
    return ""


def run_iqtree3(args: list, prefix: Path):
    cmd = ["iqtree3"] + args + ["-T", "2", "-pre", str(prefix), "-redo", "-quiet"]
    print(f"  Running: {' '.join(cmd)}")
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"IQ-TREE 3 failed ({res.returncode}):\nSTDERR:\n{res.stderr}\nSTDOUT:\n{res.stdout[-500:]}")
    return prefix


def main():
    print("=== WS3B-ASR-02: Live 2026 NCBI GenBank Expansion of Rotavirus G VP3 + Matched Phylogenies ===")

    # Load all 28 deposited RVB + RVG IDs from RVBG_AKAP.fasta
    dep_aln = {
        r.id: str(r.seq).upper()
        for r in SeqIO.parse(str(ORIG_PHYLO / "RVBG_AKAP.fasta"), "fasta")
        if "NM_018747" not in r.id
    }
    dep_rvg_set = set(DEPOSITED_RVG)
    dep_rvb_list = sorted(k for k in dep_aln if k not in dep_rvg_set)
    dep_rvb_set = set(dep_rvb_list)
    print(f"  Deposited: {len(dep_rvg_set)} RVG + {len(dep_rvb_set)} RVB = {len(dep_aln)} accessions")

    # 1. Fetch all 28 deposited GenBank records first so we have exact reference VP3 k-mers!
    print("  Fetching GenBank records for all 28 deposited RVB + RVG accessions...")
    dep_gb_recs = efetch_genbank_batch(DEPOSITED_RVG + dep_rvb_list, batch_size=30)
    dep_rvg_vp3_kmers = set()
    dep_rvb_vp3_kmers = set()
    dep_rvg_pde_kmers = set()
    all_gb_by_acc = {}

    for rec in dep_gb_recs:
        acc_base = rec.id.split(".")[0]
        all_gb_by_acc[acc_base] = rec
        ok, gtag, cinfo = is_rvg_or_rvb_vp3(rec, dep_rvb_set, dep_rvg_set)
        if ok and cinfo:
            p = cinfo["protein"]
            km = {p[i : i + 4] for i in range(len(p) - 3)}
            if gtag == "RVG_deposited":
                dep_rvg_vp3_kmers |= km
                pde_tail = p[-130:]
                dep_rvg_pde_kmers |= {pde_tail[i : i + 4] for i in range(len(pde_tail) - 3)}
            else:
                dep_rvb_vp3_kmers |= km
    print(f"  Built reference VP3 4-mer sets: RVG={len(dep_rvg_vp3_kmers)}, RVB={len(dep_rvb_vp3_kmers)}, RVG_PDE={len(dep_rvg_pde_kmers)}")

    # 2. Broad live NCBI GenBank queries for ALL Rotavirus G VP3 sequences through 2026!
    queries = [
        '"Rotavirus G"[Organism] AND (VP3[All Fields] OR "segment 3"[All Fields] OR "segment 4"[All Fields] OR guanylyltransferase[All Fields] OR methyltransferase[All Fields] OR capping[All Fields])',
        '"Rotavirus G"[Organism] AND (1500:3500[SLEN])',
        '("Rotavirus G"[All Fields] OR "group G rotavirus"[All Fields]) AND (1500:3500[SLEN])',
        '"Rotavirus sp."[Organism] AND (VP3[All Fields] OR guanylyltransferase[All Fields] OR methyltransferase[All Fields] OR capping[All Fields]) AND (1500:3500[SLEN])',
        '("Avian rotavirus"[All Fields] OR "bird rotavirus"[All Fields] OR "duck rotavirus"[All Fields] OR "pigeon rotavirus"[All Fields] OR "gull rotavirus"[All Fields]) AND (VP3[All Fields] OR guanylyltransferase[All Fields] OR capping[All Fields])',
    ]
    cand_uids = set()
    for q in queries:
        uids = esearch_nuccore(q, retmax=500)
        print(f"  Query -> {len(uids):3d} hits | {q[:95]}")
        cand_uids.update(uids)
    print(f"  Total unique candidate nuccore UIDs across all queries: {len(cand_uids)}")

    # Fetch candidate GenBank records in batches
    cand_recs = efetch_genbank_batch(sorted(cand_uids), batch_size=40)
    print(f"  Fetched {len(cand_recs)} candidate GenBank records")

    # Merge deposited + candidates by base accession (preferring exact deposited record if already fetched)
    for rec in cand_recs:
        acc_base = rec.id.split(".")[0]
        if acc_base not in all_gb_by_acc:
            all_gb_by_acc[acc_base] = rec

    # 3. Screen every candidate cleanly for true RVG VP3 homology (excluding VP1/VP2/VP4/NSP1 and non-RVG!)
    verified_records = {}
    rejected_log = []

    for acc_base, rec in sorted(all_gb_by_acc.items()):
        ok, gtag, cinfo = is_rvg_or_rvb_vp3(rec, dep_rvb_set, dep_rvg_set)
        if not ok or not cinfo:
            continue
        prot = cinfo["protein"]
        rvg_sim = kmer_jaccard_subset(prot, dep_rvg_vp3_kmers, k=4)
        rvb_sim = kmer_jaccard_subset(prot, dep_rvb_vp3_kmers, k=4)

        if gtag == "RVG_candidate":
            # Must clearly share RVG VP3 4-mers (true RVG VP3s share >15-95% 4-mers; VP1/VP2/RVA share <3%!)
            # AND be closer to RVG than to RVB!
            if rvg_sim < 0.12 or rvg_sim <= rvb_sim:
                rejected_log.append({
                    "acc": acc_base,
                    "org": rec.annotations.get("organism", ""),
                    "desc": rec.description[:90],
                    "len": len(prot),
                    "rvg_4mer": round(rvg_sim, 3),
                    "rvb_4mer": round(rvb_sim, 3),
                })
                continue
            gtag = "RVG_new_NCBI"

        # Parse GenBank source metadata
        host, country, colldate, strain = "", "", "", ""
        for f in rec.features:
            if f.type == "source":
                host = f.qualifiers.get("host", [""])[0]
                country = f.qualifiers.get("geo_loc_name", f.qualifiers.get("country", [""]))[0]
                colldate = f.qualifiers.get("collection_date", [""])[0]
                strain = f.qualifiers.get("strain", f.qualifiers.get("isolate", [""]))[0]
                break
        gb_date = rec.annotations.get("date", "")
        org = rec.annotations.get("organism", "")
        host_cat, avian_order = classify_avian_host(host, org, rec.description)

        # Verify CDS translates cleanly to protein (excluding trailing stop)
        cds_nt = cinfo["cds_nt"]
        trans_check = str(Seq(cds_nt).translate(to_stop=False))
        internal_stops = trans_check[:-1].count("*") if trans_check.endswith("*") else trans_check.count("*")
        cds_matches_prot = (trans_check.rstrip("*") == prot)

        # Check RefSeq duplicate (e.g. NC_021589 is RefSeq mirror of JQ920005 / KF...!)
        verified_records[acc_base] = {
            "accession": acc_base,
            "accession_ver": rec.id,
            "group": gtag,
            "lineage": "RVB" if gtag == "RVB_deposited" else "RVG",
            "organism": org,
            "strain": strain,
            "host_raw": host,
            "host_category": host_cat,
            "avian_order": avian_order,
            "country": country,
            "collection_date": colldate,
            "genbank_date": gb_date,
            "description": rec.description,
            "nt_record_len": len(rec.seq),
            "cds_nt_len": len(cds_nt),
            "protein_len": len(prot),
            "partial_cds": cinfo["partial_cds"],
            "from_annotated_cds": cinfo["from_annotated_cds"],
            "internal_stops_in_cds": internal_stops,
            "cds_matches_translation": cds_matches_prot,
            "rvg_4mer_sim": round(rvg_sim, 4),
            "rvb_4mer_sim": round(rvb_sim, 4),
            "protein": prot,
            "cds_nt": cds_nt,
        }

    rvg_list = [v for v in verified_records.values() if v["lineage"] == "RVG"]
    rvb_list = [v for v in verified_records.values() if v["lineage"] == "RVB"]
    print(f"\n  [VERIFIED VP3 DATASET] {len(rvg_list)} total RVG VP3 records ({sum(1 for x in rvg_list if x['group']=='RVG_deposited')} deposited + {sum(1 for x in rvg_list if x['group']=='RVG_new_NCBI')} newly harvested from GenBank!) + {len(rvb_list)} deposited RVB VP3 records")
    print(f"  (Filtered out {len(rejected_log)} non-VP3 / non-RVG candidate records)")

    # 4. Align ALL full-length VP3 proteins + deposited 116-aa NC_021589 PDE anchor to locate exact PDE boundary!
    print("\n--- Aligning All Verified VP3 Proteins (MAFFT-L-INS-i) to Split VP3 Backbone vs PDE Domain ---")
    ref_pde_nc = dep_aln["NC_021589"].replace("-", "").replace("X", "")
    # Verify exact PDE start in NC_021589 full VP3!
    nc_full_prot = verified_records["NC_021589"]["protein"]
    assert ref_pde_nc in nc_full_prot, "Deposited NC_021589 PDE not exact substring of full VP3!"
    nc_pde_start_0 = nc_full_prot.index(ref_pde_nc)
    print(f"  Anchored NC_021589 PDE ({len(ref_pde_nc)} aa) at full VP3 res {nc_pde_start_0+1}..{nc_pde_start_0+len(ref_pde_nc)} (total VP3 len={len(nc_full_prot)} aa)")

    full_prots = {k: v["protein"] for k, v in verified_records.items()}
    full_aln = run_mafft_linsi(full_prots)

    # Locate exact alignment column of NC_021589's PDE start (col 1 of 116-aa RVBG_AKAP.fasta = 'A' of ADYPQ)
    nc_aln_str = full_aln["NC_021589"]
    aa_seen = 0
    pde_start_aln_col = None
    for ci, ch in enumerate(nc_aln_str):
        if ch != "-":
            if aa_seen == nc_pde_start_0:
                pde_start_aln_col = ci
                break
            aa_seen += 1
    assert pde_start_aln_col is not None

    # Map every column 1..116 of RVBG_AKAP.fasta onto the full VP3 alignment!
    # Specifically, NC_021589 has ZERO gaps in RVBG_AKAP.fasta (all 116 residues are present!).
    # So the 116 residues starting at nc_pde_start_0 in NC_021589 map 1-to-1 to RVBG_AKAP cols 1..116!
    col116_to_full_ci = {}
    aa_idx = 0
    for ci, ch in enumerate(nc_aln_str):
        if ch != "-":
            if nc_pde_start_0 <= aa_idx < nc_pde_start_0 + 116:
                c116 = aa_idx - nc_pde_start_0 + 1
                col116_to_full_ci[c116] = ci
            aa_idx += 1
    assert len(col116_to_full_ci) == 116

    # Extract backbone protein/CDS, PDE protein/CDS, key site AAs + exact codons, and truncation flags!
    for acc, rec in verified_records.items():
        aln_s = full_aln[acc]
        prot = rec["protein"]
        cds_nt = rec["cds_nt"]

        # Map each alignment column ci -> 0-indexed amino acid index in `prot`
        ci_to_aapos = {}
        apos = 0
        for ci, ch in enumerate(aln_s):
            if ch != "-":
                ci_to_aapos[ci] = apos
                apos += 1

        # Backbone = all residues strictly BEFORE pde_start_aln_col
        bb_aapos = [ci_to_aapos[ci] for ci in range(pde_start_aln_col) if ci in ci_to_aapos]
        pde_aapos = [ci_to_aapos[ci] for ci in range(pde_start_aln_col, len(aln_s)) if ci in ci_to_aapos]

        bb_prot = "".join(prot[i] for i in bb_aapos)
        pde_prot = "".join(prot[i] for i in pde_aapos)
        bb_cds = "".join(extract_codon_at_aa_index(cds_nt, i) for i in bb_aapos)
        pde_cds = "".join(extract_codon_at_aa_index(cds_nt, i) for i in pde_aapos)

        # Extract exact AA and codon at key RVBG_AKAP 1..116 positions!
        def aa_and_codon(c116):
            ci = col116_to_full_ci[c116]
            if ci in ci_to_aapos:
                ai = ci_to_aapos[ci]
                return prot[ai], extract_codon_at_aa_index(cds_nt, ai)
            return "-", ""

        m1_aa = "".join(aa_and_codon(c)[0] for c in [16, 17, 18, 19])
        m2_aa = "".join(aa_and_codon(c)[0] for c in [88, 89, 90, 91])
        loop_93_98 = "".join(aa_and_codon(c)[0] for c in [93, 94, 95, 96, 97, 98])
        aa90, cod90 = aa_and_codon(90)
        aa15, cod15 = aa_and_codon(15)
        aa23, cod23 = aa_and_codon(23)
        aa35, cod35 = aa_and_codon(35)
        aa51, cod51 = aa_and_codon(51)
        aa53, cod53 = aa_and_codon(53)
        aa54, cod54 = aa_and_codon(54)
        aa78, cod78 = aa_and_codon(78)
        aa82, cod82 = aa_and_codon(82)
        aa98, cod98 = aa_and_codon(98)
        aa105, cod105 = aa_and_codon(105)
        aa3, cod3 = aa_and_codon(3)
        aa14, cod14 = aa_and_codon(14)

        # Truncation / completeness / N-gap check in PDE domain!
        pde_truncated = len(pde_prot) < 105
        n_gap_stretch = ("NNNNNN" in cds_nt) or ("XXX" in prot)
        rec.update({
            "backbone_len_aa": len(bb_prot),
            "pde_len_aa": len(pde_prot),
            "pde_truncated_lt105aa": int(pde_truncated),
            "has_assembly_ngap_or_X": int(n_gap_stretch),
            "col3_aa": aa3,
            "col14_aa": aa14,
            "col15_aa": aa15,
            "motif1_HxST": m1_aa,
            "col23_aa": aa23,
            "col35_aa": aa35,
            "col51_aa": aa51,
            "col53_aa": aa53,
            "col54_aa": aa54,
            "col78_aa": aa78,
            "col82_aa": aa82,
            "motif2_HxST": m2_aa,
            "col90_aa": aa90,
            "col90_codon": cod90,
            "loop_93_98": loop_93_98,
            "has_col95_aa": int(loop_93_98[2] != "-"),
            "col98_aa": aa98,
            "col105_aa": aa105,
            "col15_codon": cod15,
            "col51_codon": cod51,
            "col54_codon": cod54,
            "col105_codon": cod105,
            "backbone_prot": bb_prot,
            "pde_prot": pde_prot,
            "backbone_cds_nt": bb_cds,
            "pde_cds_nt": pde_cds,
        })

    # 5. Deduplicate identical full VP3 proteins (keeping deposited accessions as canonical reps!)
    prot_to_accs = defaultdict(list)
    for acc, rec in verified_records.items():
        prot_to_accs[(rec["lineage"], rec["protein"])].append(acc)

    rep_accessions = []
    for (lin, prot_s), accs in sorted(prot_to_accs.items()):
        # Prefer deposited accession as representative if in group
        dep_in_grp = [a for a in accs if a in dep_rvg_set or a in dep_rvb_set]
        rep = sorted(dep_in_grp)[0] if dep_in_grp else sorted(accs)[0]
        rep_accessions.append(rep)
        for a in accs:
            verified_records[a]["dedup_rep"] = rep
            verified_records[a]["is_dedup_rep"] = int(a == rep)
            verified_records[a]["identical_protein_group_size"] = len(accs)
            verified_records[a]["identical_protein_peers"] = ";".join(sorted(accs))

    # Print complete RVG catalog table!
    print("\n=== COMPLETE 2026 NCBI GENBANK ROTAVIRUS G VP3 CATALOG ===")
    print(f"{'Acc':11s} {'Grp':12s} {'Rep':3s} {'HostCat':22s} {'Order':15s} {'Year':6s} {'VP3':>4s} {'PDE':>3s} | {'M1':4s} {'M2':4s} {'c90':3s} | {'15':2s} {'23':2s} {'51':2s} {'54':2s} {'78':2s} {'93-98':6s} {'105':3s}")
    rvg_sorted = sorted(
        [v for v in verified_records.values() if v["lineage"] == "RVG"],
        key=lambda x: (x["avian_order"], x["motif2_HxST"], x["accession"]),
    )
    for r in rvg_sorted:
        yr = re.search(r"(\d{4})", r["collection_date"] or r["genbank_date"])
        yr_s = yr.group(1) if yr else ""
        print(
            f"{r['accession']:11s} {r['group'][:12]:12s} {'*' if r['is_dedup_rep'] else ' ':3s} "
            f"{r['host_category'][:22]:22s} {r['avian_order'][:15]:15s} {yr_s:6s} "
            f"{r['protein_len']:4d} {r['pde_len_aa']:3d} | "
            f"{r['motif1_HxST']:4s} {r['motif2_HxST']:4s} {r['col90_codon']:3s} | "
            f"{r['col15_aa']:2s} {r['col23_aa']:2s} {r['col51_aa']:2s} {r['col54_aa']:2s} {r['col78_aa']:2s} {r['loop_93_98']:6s} {r['col105_aa']:3s}"
        )

    # Save master CSV (without huge raw sequence columns) & full JSON (with CDS & proteins!)
    csv_fields = [
        "accession", "accession_ver", "lineage", "group", "is_dedup_rep", "dedup_rep",
        "identical_protein_group_size", "identical_protein_peers",
        "organism", "strain", "host_raw", "host_category", "avian_order",
        "country", "collection_date", "genbank_date", "nt_record_len", "cds_nt_len",
        "protein_len", "backbone_len_aa", "pde_len_aa", "pde_truncated_lt105aa",
        "has_assembly_ngap_or_X", "partial_cds", "internal_stops_in_cds", "cds_matches_translation",
        "col3_aa", "col14_aa", "col15_aa", "motif1_HxST", "col23_aa", "col35_aa",
        "col51_aa", "col53_aa", "col54_aa", "col78_aa", "col82_aa",
        "motif2_HxST", "col90_aa", "col90_codon", "loop_93_98", "has_col95_aa",
        "col98_aa", "col105_aa", "description",
    ]
    with open(OUT_DIR / "ncbi_rvg_vp3_master_catalog.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=csv_fields, extrasaction="ignore")
        w.writeheader()
        for r in sorted(verified_records.values(), key=lambda x: (x["lineage"], x["avian_order"], x["accession"])):
            w.writerow(r)

    with open(OUT_DIR / "ncbi_rvg_rvb_cds_matched.json", "w") as fh:
        json.dump(verified_records, fh, indent=2)

    # 6. Build matched expanded alignments for IQ-TREE 3!
    # Use all deduplicated representatives that have BOTH substantial VP3 backbone (>=450 aa) AND PDE (>=90 aa)
    tree_taxa = sorted(
        a for a in rep_accessions
        if verified_records[a]["backbone_len_aa"] >= 450 and verified_records[a]["pde_len_aa"] >= 90
    )
    # Also note any PDE-only / partial RVGs for separate PDE-only tree if present!
    pde_only_extra = sorted(
        a for a in rep_accessions
        if a not in tree_taxa and verified_records[a]["pde_len_aa"] >= 80
    )
    print(f"\n--- Building Matched Expanded Alignments: {len(tree_taxa)} complete VP3+PDE reps ({sum(1 for a in tree_taxa if verified_records[a]['lineage']=='RVG')} RVG + {sum(1 for a in tree_taxa if verified_records[a]['lineage']=='RVB')} RVB); extra partial PDE-only={len(pde_only_extra)} ---")

    bb_aln = run_mafft_linsi({a: verified_records[a]["backbone_prot"] for a in tree_taxa})
    pde_aln = run_mafft_linsi({a: verified_records[a]["pde_prot"] for a in tree_taxa + pde_only_extra})

    bb_fa = OUT_DIR / "expanded_vp3_backbone_aligned.fa"
    pde_fa = OUT_DIR / "expanded_pde_aligned.fa"
    pde_matched_fa = OUT_DIR / "expanded_pde_matched_taxa_aligned.fa"
    with open(bb_fa, "w") as fh:
        for a in tree_taxa:
            fh.write(f">{a}\n{bb_aln[a]}\n")
    with open(pde_fa, "w") as fh:
        for a in tree_taxa + pde_only_extra:
            fh.write(f">{a}\n{pde_aln[a]}\n")
    with open(pde_matched_fa, "w") as fh:
        for a in tree_taxa:
            fh.write(f">{a}\n{pde_aln[a]}\n")

    # 7. Run IQ-TREE 3 (-m MFP -B 1000 -alrt 1000 -bnni -asr -T 2 --seed 2024) on BOTH trees!
    print("\n--- Running IQ-TREE 3 on Expanded VP3 Backbone & PDE Domain ---")
    bb_pre = run_iqtree3(
        ["-s", str(bb_fa), "-st", "AA", "-m", "MFP", "-B", "1000", "-alrt", "1000", "-bnni", "-asr", "--seed", "2024"],
        IQT_DIR / "expanded_vp3_backbone",
    )
    pde_pre = run_iqtree3(
        ["-s", str(pde_fa), "-st", "AA", "-m", "MFP", "-B", "1000", "-alrt", "1000", "-bnni", "-asr", "--seed", "2024"],
        IQT_DIR / "expanded_pde_domain",
    )

    # Also parse BIC model from PDE tree and run ASR of PDE mapped directly onto the VP3 backbone topology!
    pde_iq_txt = pde_pre.with_suffix(".iqtree").read_text()
    bb_iq_txt = bb_pre.with_suffix(".iqtree").read_text()
    pde_model = re.search(r"Best-fit model according to BIC:\s*(\S+)", pde_iq_txt).group(1)
    bb_model = re.search(r"Best-fit model according to BIC:\s*(\S+)", bb_iq_txt).group(1)

    # Strip internal support labels from VP3 backbone treefile for -te fixed topology ASR of PDE
    bb_t = dendropy.Tree.get(path=str(bb_pre.with_suffix(".treefile")), schema="newick", preserve_underscores=True, rooting="force-unrooted")
    for nd in bb_t.preorder_node_iter():
        if nd.is_internal():
            nd.label = None
    bb_topo_clean = IQT_DIR / "vp3_backbone_clean_topo.nwk"
    bb_topo_clean.write_text(bb_t.as_string(schema="newick", suppress_rooting=True, unquoted_underscores=True).strip().replace("'", "") + "\n")

    pde_on_bb_pre = run_iqtree3(
        ["-s", str(pde_matched_fa), "-st", "AA", "-te", str(bb_topo_clean), "-m", pde_model, "-asr", "--seed", "2024"],
        IQT_DIR / "expanded_pde_on_vp3_topo",
    )

    # Compute normalized RF distance between VP3 backbone tree and PDE tree on matched taxa!
    t1 = dendropy.Tree.get(path=str(bb_pre.with_suffix(".treefile")), schema="newick", preserve_underscores=True, rooting="force-unrooted")
    t2 = dendropy.Tree.get(path=str(pde_pre.with_suffix(".treefile")), schema="newick", preserve_underscores=True, rooting="force-unrooted", taxon_namespace=t1.taxon_namespace)
    if pde_only_extra:
        t2.prune_taxa_with_labels(pde_only_extra)
    rf_dist = dendropy.calculate.treecompare.symmetric_difference(t1, t2)
    max_rf = 2 * (len(tree_taxa) - 3)

    # Print rooted RVG subtree structure from VP3 backbone tree (rooted between RVB and RVG!)
    rvb_taxa_in_tree = {a for a in tree_taxa if verified_records[a]["lineage"] == "RVB"}
    rvg_taxa_in_tree = {a for a in tree_taxa if verified_records[a]["lineage"] == "RVG"}
    # Find edge separating RVB and RVG in VP3 backbone tree
    rvg_mono_bb = False
    rvg_support_bb = ""
    for e in t1.postorder_edge_iter():
        if e.head_node is t1.seed_node:
            continue
        cl = {l.taxon.label for l in e.head_node.leaf_iter()}
        if cl == rvg_taxa_in_tree or cl == rvb_taxa_in_tree:
            rvg_mono_bb = True
            rvg_support_bb = e.head_node.label or ""
            t1.reroot_at_edge(e, update_bipartitions=False)
            break

    print(f"\n=== EXPANDED PHYLOGENY SUMMARY ===")
    print(f"  VP3 Backbone ({len(tree_taxa)} taxa, {len(next(iter(bb_aln.values())))} aa): BIC={bb_model}, RVG monophyletic={rvg_mono_bb} (support={rvg_support_bb})")
    print(f"  PDE Domain   ({len(tree_taxa)+len(pde_only_extra)} taxa, {len(next(iter(pde_aln.values())))} aa): BIC={pde_model}")
    print(f"  Symmetric RF(VP3 backbone vs PDE) = {rf_dist}/{max_rf} ({rf_dist/max_rf:.3f})")

    # Print ASCII tree of RVG clade from VP3 backbone!
    rvg_clade_node = None
    for ch in t1.seed_node.child_nodes():
        if {l.taxon.label for l in ch.leaf_iter()} == rvg_taxa_in_tree:
            rvg_clade_node = ch
            break
    rvg_ascii = ""
    if rvg_clade_node is not None:
        # Relabel leaves with host + motif2 + codon90 for clean summary printing
        t_disp = dendropy.Tree(seed_node=rvg_clade_node.extract_subtree())
        for l in t_disp.leaf_node_iter():
            a = l.taxon.label
            r = verified_records[a]
            l.taxon.label = f"{a}_{r['host_category']}_{r['motif2_HxST']}({r['col90_codon']})_loop{r['loop_93_98']}_105{r['col105_aa']}"
        rvg_ascii = t_disp.as_ascii_plot(show_internal_node_labels=True)
        print("\n--- RVG VP3-BACKBONE ROOTED TOPOLOGY ---")
        print(rvg_ascii)

    summary = {
        "total_verified_rvg_records": len(rvg_list),
        "deposited_rvg_records": sum(1 for x in rvg_list if x["group"] == "RVG_deposited"),
        "newly_harvested_ncbi_rvg_records": sum(1 for x in rvg_list if x["group"] == "RVG_new_NCBI"),
        "unique_dedup_rvg_vp3_proteins": sum(1 for x in rvg_list if x["is_dedup_rep"] == 1),
        "total_deposited_rvb_records": len(rvb_list),
        "n_taxa_matched_trees": len(tree_taxa),
        "n_extra_partial_pde_only": len(pde_only_extra),
        "vp3_backbone_aln_cols": len(next(iter(bb_aln.values()))),
        "pde_aln_cols": len(next(iter(pde_aln.values()))),
        "vp3_backbone_bic_model": bb_model,
        "pde_bic_model": pde_model,
        "rvg_monophyletic_in_vp3_backbone": rvg_mono_bb,
        "rvg_stem_support_vp3_backbone": rvg_support_bb,
        "rf_vp3_vs_pde": rf_dist,
        "max_rf": max_rf,
        "norm_rf": round(rf_dist / max_rf, 4),
        "rvg_motif2_counts_all_records": dict(Counter(x["motif2_HxST"] for x in rvg_list)),
        "rvg_motif2_counts_unique_reps": dict(Counter(x["motif2_HxST"] for x in rvg_list if x["is_dedup_rep"] == 1)),
        "rvg_col90_codon_counts_unique_reps": dict(Counter(f"{x['col90_aa']}:{x['col90_codon']}" for x in rvg_list if x["is_dedup_rep"] == 1)),
        "rvg_truncated_pde_count": sum(x["pde_truncated_lt105aa"] for x in rvg_list),
        "rvg_assembly_ngap_count": sum(x["has_assembly_ngap_or_X"] for x in rvg_list),
        "rvg_internal_stop_count": sum(1 for x in rvg_list if x["internal_stops_in_cds"] > 0),
        "rvg_vp3_backbone_ascii_tree": rvg_ascii,
        "rejected_candidate_count": len(rejected_log),
        "top_rejected_candidates": sorted(rejected_log, key=lambda x: -x["rvg_4mer"])[:15],
    }
    with open(OUT_DIR / "expanded_phylogeny_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\n[DONE] Saved all WS3B-ASR-02 expanded GenBank & phylogeny outputs to {OUT_DIR}")


if __name__ == "__main__":
    main()
