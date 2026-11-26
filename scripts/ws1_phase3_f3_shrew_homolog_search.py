#!/usr/bin/env python3
"""
[WS1-F3] Sensitive 2026 NCBI Homology & Genome-Mining Search for KY370053
(Soracovirus / Common shrew coronavirus Tibet-2014, 249-aa ORF4; Wu et al. 2018)

Strategy (3 orthogonal layers for 100% recall):
  1. Exhaustive NCBI E-utilities `nuccore` harvest of ALL Soracovirus, Sunacovirus,
     shrew (Sorex/Suncus/Crocidura/Blarina/Neomys/Chodsigoa/Episoriculus/Anourosorex),
     mole (Talpa/Mogera), and Eulipotyphla coronavirus sequences, extracting ALL
     annotated CDS proteins + 6-frame ORFs (>=80 aa) from records >=2,000 bp and
     scanning locally with HMMER3 (pan-viral 2H-PDE HMM + CoV+Shrew PDE HMM) AND
     BLOSUM62 Smith-Waterman alignment against KY370053 ORF4.
  2. Concurrent Live NCBI Web BLASTp against `nr` (all organisms + Viruses[ORGN] high-sensitivity).
  3. Concurrent Live NCBI Web tBLASTn against `nt` (Coronaviridae[ORGN] + Viruses[ORGN])
     to catch unannotated or frameshifted ORF4 loci in 2018-2026 coronavirus genomes.

Outputs -> results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/
"""

import json
import os
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = REPO_ROOT / "results" / "ws1_phylogenetics" / "05_phase3_followups" / "ws1_f3_shrew_homologs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
EMAIL = "pnas2024.reanalysis@local.edu"
TOOL = "pnas2024_ws1_f3_shrew_search"


def http_request(url: str, data: dict = None, timeout: int = 60, retries: int = 4) -> str:
    for attempt in range(retries):
        try:
            if data is not None:
                encoded = urllib.parse.urlencode(data).encode("utf-8")
                req = urllib.request.Request(
                    url, data=encoded, headers={"User-Agent": f"{TOOL}/1.0 ({EMAIL})"}
                )
            else:
                req = urllib.request.Request(
                    url, headers={"User-Agent": f"{TOOL}/1.0 ({EMAIL})"}
                )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as e:
            if attempt == retries - 1:
                raise
            wait_s = 3 * (attempt + 1)
            print(f"  [WARN] HTTP attempt {attempt+1} failed ({e}); retrying in {wait_s}s...", flush=True)
            time.sleep(wait_s)
    raise RuntimeError("Unreachable")


def eutils_esearch(db: str, term: str, retmax: int = 5000) -> list:
    params = {
        "db": db, "term": term, "retmax": str(retmax),
        "retmode": "json", "tool": TOOL, "email": EMAIL,
    }
    raw = http_request(f"{EUTILS}/esearch.fcgi?{urllib.parse.urlencode(params)}")
    return json.loads(raw).get("esearchresult", {}).get("idlist", [])


def eutils_esummary(db: str, ids: list) -> dict:
    out = {}
    for i in range(0, len(ids), 150):
        chunk = ids[i : i + 150]
        params = {"db": db, "id": ",".join(chunk), "retmode": "json", "tool": TOOL, "email": EMAIL}
        raw = http_request(f"{EUTILS}/esummary.fcgi", data=params)
        js = json.loads(raw).get("result", {})
        for uid in chunk:
            if uid in js:
                out[uid] = js[uid]
        time.sleep(0.4)
    return out


def eutils_efetch(db: str, ids: list, rettype: str = "gb", retmode: str = "text") -> str:
    chunks_txt = []
    for i in range(0, len(ids), 40):
        chunk = ids[i : i + 40]
        params = {
            "db": db, "id": ",".join(chunk), "rettype": rettype, "retmode": retmode,
            "tool": TOOL, "email": EMAIL,
        }
        chunks_txt.append(http_request(f"{EUTILS}/efetch.fcgi", data=params, timeout=120))
        time.sleep(0.45)
    return "\n".join(chunks_txt)


def parse_blast_xml(xml_txt: str, search_label: str) -> list:
    hits = []
    root = ET.fromstring(xml_txt)
    qlen_el = root.find(".//BlastOutput_query-len")
    qlen = int(qlen_el.text) if qlen_el is not None else 249
    for hit in root.findall(".//Hit"):
        hit_id = hit.findtext("Hit_id", "")
        hit_def = hit.findtext("Hit_def", "")
        hit_acc = hit.findtext("Hit_accession", "")
        hit_len = int(hit.findtext("Hit_len", "0"))
        for hsp in hit.findall(".//Hsp"):
            aln_len = int(hsp.findtext("Hsp_align-len", "0"))
            ident = int(hsp.findtext("Hsp_identity", "0"))
            pos = int(hsp.findtext("Hsp_positive", "0"))
            qfrom = int(hsp.findtext("Hsp_query-from", "0"))
            qto = int(hsp.findtext("Hsp_query-to", "0"))
            hfrom = int(hsp.findtext("Hsp_hit-from", "0"))
            hto = int(hsp.findtext("Hsp_hit-to", "0"))
            qcov = round(100.0 * (abs(qto - qfrom) + 1) / max(qlen, 1), 2)
            pid = round(100.0 * ident / max(aln_len, 1), 2)
            ppos = round(100.0 * pos / max(aln_len, 1), 2)
            hits.append({
                "search": search_label,
                "hit_accession": hit_acc,
                "hit_id": hit_id,
                "hit_def": hit_def,
                "hit_len": hit_len,
                "evalue": float(hsp.findtext("Hsp_evalue", "1e9")),
                "bit_score": float(hsp.findtext("Hsp_bit-score", "0")),
                "align_len": aln_len,
                "identity_count": ident,
                "pct_identity": pid,
                "pct_positive": ppos,
                "query_cov_pct": qcov,
                "q_from": qfrom,
                "q_to": qto,
                "h_from": hfrom,
                "h_to": hto,
                "h_frame": hsp.findtext("Hsp_hit-frame", ""),
                "qseq": hsp.findtext("Hsp_qseq", ""),
                "hseq": hsp.findtext("Hsp_hseq", ""),
            })
    return hits


def run_ncbi_blast_concurrent(blast_jobs: list, max_wait_sec: int = 600) -> tuple:
    """
    Submit all NCBI Web BLAST jobs concurrently (4s polite spacing), poll all
    pending RIDs together every 15s, save raw XMLs, and return (all_hits, errors).
    """
    all_hits = []
    errors = {}
    pending = {}

    for label, program, database, query_seq, expect, hitlist_size, entrez_query, word_size in blast_jobs:
        xml_path = OUT_DIR / f"{label}.xml"
        if xml_path.exists() and xml_path.stat().st_size > 200:
            print(f"  [CACHE] Reusing {xml_path.name}", flush=True)
            hits = parse_blast_xml(xml_path.read_text(encoding="utf-8"), label)
            all_hits.extend(hits)
            continue

        put_params = {
            "CMD": "Put", "PROGRAM": program, "DATABASE": database,
            "QUERY": query_seq, "EXPECT": str(expect), "HITLIST_SIZE": str(hitlist_size),
            "FORMAT_TYPE": "XML", "TOOL": TOOL, "EMAIL": EMAIL,
        }
        if entrez_query:
            put_params["ENTREZ_QUERY"] = entrez_query
        if word_size is not None:
            put_params["WORD_SIZE"] = str(word_size)

        try:
            print(f"  [BLAST-PUT] {label} ({program}/{database}, entrez={entrez_query!r}, E={expect})", flush=True)
            put_resp = http_request(BLAST_URL, data=put_params, timeout=90)
            m_rid = re.search(r"^\s*RID\s*=\s*(\S+)", put_resp, re.M)
            m_rtoe = re.search(r"^\s*RTOE\s*=\s*(\d+)", put_resp, re.M)
            if not m_rid:
                errors[label] = "No RID returned"
                continue
            rid = m_rid.group(1)
            rtoe = int(m_rtoe.group(1)) if m_rtoe else 20
            pending[label] = {"rid": rid, "rtoe": rtoe, "t_put": time.time()}
            print(f"    -> RID={rid} (RTOE={rtoe}s)", flush=True)
        except Exception as e:
            errors[label] = str(e)
            print(f"  [ERR-PUT] {label}: {e}", flush=True)
        time.sleep(4)

    t_poll_start = time.time()
    while pending and (time.time() - t_poll_start < max_wait_sec):
        time.sleep(15)
        for label in list(pending.keys()):
            rid = pending[label]["rid"]
            try:
                chk = http_request(f"{BLAST_URL}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}", timeout=60)
                if "Status=READY" in chk:
                    has_hits = "ThereAreHits=yes" in chk
                    dt = time.time() - pending[label]["t_put"]
                    print(f"  [BLAST-READY] {label} RID={rid} ({dt:.1f}s, hits={has_hits})", flush=True)
                    xml_txt = http_request(f"{BLAST_URL}?CMD=Get&FORMAT_TYPE=XML&RID={rid}", timeout=120)
                    (OUT_DIR / f"{label}.xml").write_text(xml_txt, encoding="utf-8")
                    hits = parse_blast_xml(xml_txt, label)
                    all_hits.extend(hits)
                    if hits:
                        pd.DataFrame(hits).to_csv(OUT_DIR / f"{label}_hits.csv", index=False)
                    print(f"    -> {label}: {len(hits)} HSPs saved", flush=True)
                    del pending[label]
                elif "Status=FAILED" in chk or "Status=UNKNOWN" in chk:
                    errors[label] = f"RID {rid} failed/unknown"
                    print(f"  [BLAST-FAIL] {label} RID={rid}", flush=True)
                    del pending[label]
            except Exception as e:
                print(f"  [WARN-POLL] {label}: {e}", flush=True)
            time.sleep(1.5)

    for label, info in pending.items():
        errors[label] = f"Timed out after {max_wait_sec}s (RID={info['rid']})"
        print(f"  [BLAST-TIMEOUT] {label} RID={info['rid']}", flush=True)

    return all_hits, errors


def inspect_catalytic_motifs(seq: str) -> dict:
    s = seq.upper().replace("-", "").replace("X", "")
    canon = [(m.start() + 1, m.group(0)) for m in re.finditer(r"H[A-Z][ST][ILVFMVA]", s)]
    broad = [(m.start() + 1, m.group(0)) for m in re.finditer(r"H[ILVFM][A-Z][ILVFMVA]?", s)]
    canon_pairs = [
        (p1, m1, p2, m2, p2 - p1)
        for i, (p1, m1) in enumerate(canon)
        for (p2, m2) in canon[i + 1 :]
        if 65 <= (p2 - p1) <= 115
    ]
    shrew_like = [
        (p1, m1, p2, m2, p2 - p1)
        for (p1, m1) in canon
        for (p2, m2) in broad
        if 65 <= (p2 - p1) <= 115
    ]
    return {
        "length": len(s),
        "canonical_hxst_hits": canon,
        "canonical_motif_pairs_65_115aa": canon_pairs,
        "canon_M1_plus_broad_M2_pairs": shrew_like[:8],
    }


def extract_6frame_orfs(nt_seq: str, min_aa: int = 80) -> list:
    s = Seq(re.sub(r"[^ACGTNacgtn]", "N", nt_seq))
    orfs = []
    for strand, seq_obj in [(+1, s), (-1, s.reverse_complement())]:
        slen = len(seq_obj)
        for frame in range(3):
            sub = seq_obj[frame:]
            trim_len = (len(sub) // 3) * 3
            if trim_len < min_aa * 3:
                continue
            trans = str(sub[:trim_len].translate(to_stop=False))
            pos = 0
            for part in trans.split("*"):
                if len(part) >= min_aa:
                    nt_start = frame + pos * 3 + 1
                    nt_end = nt_start + len(part) * 3 - 1
                    orfs.append({
                        "strand": strand,
                        "frame": frame + 1,
                        "nt_start": nt_start if strand == 1 else slen - nt_end + 1,
                        "nt_end": nt_end if strand == 1 else slen - nt_start + 1,
                        "seq": part,
                    })
                pos += len(part) + 1
    return orfs


def main():
    t_start = time.time()
    print("=== [WS1-F3] KY370053 Soracovirus ORF4 Homology & 2026 GenBank Mining ===", flush=True)

    # Step 0: Verify KY370053 sequence from ViralPDEs_Shrew.fasta AND live NCBI GenBank
    shrew_recs = {
        r.id: str(r.seq).replace("-", "").replace("X", "")
        for r in SeqIO.parse(REPO_ROOT / "original_data" / "phylogenetics" / "ViralPDEs_Shrew.fasta", "fasta")
    }
    query_seq = shrew_recs["KY370053_-_Orf4_translation"]
    assert len(query_seq) == 249
    (OUT_DIR / "KY370053_ORF4_query.fasta").write_text(
        f">KY370053_-_Orf4_translation\n{query_seq}\n", encoding="utf-8"
    )
    q_motifs = inspect_catalytic_motifs(query_seq)
    print(f"[0] Query KY370053 ORF4 verified: {len(query_seq)} aa | motifs={q_motifs['canon_M1_plus_broad_M2_pairs']}", flush=True)

    gb_path = OUT_DIR / "KY370053_genbank_record.gb"
    if not gb_path.exists():
        gb_path.write_text(eutils_efetch("nuccore", ["KY370053"], rettype="gb", retmode="text"), encoding="utf-8")
    gb_rec = SeqIO.read(str(gb_path), "genbank")
    ky_org = gb_rec.annotations.get("organism", "")
    ky_tax = gb_rec.annotations.get("taxonomy", [])
    ky_orf4_prot_id = None
    ky_orf4_loc = None
    for feat in gb_rec.features:
        if feat.type == "CDS" and feat.qualifiers.get("translation", [""])[0] == query_seq:
            ky_orf4_prot_id = feat.qualifiers.get("protein_id", [""])[0]
            ky_orf4_loc = str(feat.location)
            print(
                f"    GenBank EXACT 249/249: organism={ky_org!r}, taxonomy={ky_tax[-3:]}, "
                f"protein_id={ky_orf4_prot_id}, locus={ky_orf4_loc}, product={feat.qualifiers.get('product', [])}",
                flush=True,
            )

    # =========================================================================
    # STEP 1 (FAST, ~30s): Exhaustive 2026 NCBI nuccore Eulipotyphla CoV Harvest
    # =========================================================================
    print("\n[1] Exhaustive 2026 NCBI nuccore harvest of Soracovirus / Sunacovirus / Shrew / Mole CoVs...", flush=True)
    queries = {
        "soracovirus": "Soracovirus[All Fields]",
        "sunacovirus": "Sunacovirus[All Fields]",
        "shrew_cov": (
            '("Sorex"[All Fields] OR "Suncus"[All Fields] OR "Crocidura"[All Fields] OR '
            '"Blarina"[All Fields] OR "Neomys"[All Fields] OR "Chodsigoa"[All Fields] OR '
            '"Episoriculus"[All Fields] OR "Anourosorex"[All Fields] OR "Soricidae"[All Fields] OR '
            '"shrew"[All Fields]) AND ("Coronaviridae"[Organism] OR "coronavirus"[Title])'
        ),
        "eulipotyphla_mole_cov": (
            '("Talpa"[All Fields] OR "Mogera"[All Fields] OR "Eulipotyphla"[All Fields] OR '
            '"mole coronavirus"[All Fields] OR "hedgehog coronavirus"[All Fields] OR "Erinaceus"[All Fields]) '
            'AND ("Coronaviridae"[Organism] OR "coronavirus"[Title])'
        ),
    }
    uid_sources = {}
    for qname, qterm in queries.items():
        ids = eutils_esearch("nuccore", qterm, retmax=5000)
        print(f"    Query {qname:22s}: {len(ids)} nuccore records", flush=True)
        for uid in ids:
            uid_sources.setdefault(uid, []).append(qname)
        time.sleep(0.4)

    all_uids = sorted(uid_sources.keys())
    print(f"    Total unique Eulipotyphla/shrew/mole CoV nuccore UIDs: {len(all_uids)}", flush=True)
    summaries = eutils_esummary("nuccore", all_uids)

    catalog_rows = []
    long_uids = []
    for uid in all_uids:
        s = summaries.get(uid, {})
        acc = s.get("caption", "")
        acc_ver = s.get("accessionversion", acc)
        slen = int(s.get("slen", 0) or 0)
        title = s.get("title", "")
        org = s.get("organism", "")
        catalog_rows.append({
            "uid": uid, "accession": acc, "accession_version": acc_ver,
            "length_bp": slen, "organism": org, "title": title,
            "create_date": s.get("createdate", ""), "update_date": s.get("updatedate", ""),
            "matched_queries": ";".join(uid_sources[uid]),
        })
        if slen >= 2000:
            long_uids.append(uid)

    df_cat = pd.DataFrame(catalog_rows).sort_values("length_bp", ascending=False)
    df_cat.to_csv(OUT_DIR / "eulipotyphla_cov_genome_catalog.csv", index=False)
    print(
        f"    Catalog saved: {len(df_cat)} total | "
        f"{len(df_cat[df_cat['length_bp'] >= 20000])} complete/near-complete (>=20 kb) | "
        f"{len(long_uids)} records >=2 kb",
        flush=True,
    )
    for _, r in df_cat[df_cat["length_bp"] >= 15000].head(35).iterrows():
        print(f"      {r['accession_version']:14s} | {r['length_bp']:6d} bp | {r['create_date']} | {r['title'][:85]}", flush=True)

    gb_corpus_path = OUT_DIR / "eulipotyphla_cov_ge2kb.gb"
    if long_uids and (not gb_corpus_path.exists() or gb_corpus_path.stat().st_size < 1000):
        print(f"    Fetching {len(long_uids)} GenBank records (>=2 kb)...", flush=True)
        gb_corpus_path.write_text(eutils_efetch("nuccore", long_uids, rettype="gbwithparts", retmode="text"), encoding="utf-8")

    # Local HMMER3 + BLOSUM62 scan
    print("\n[2] Running local HMMER3 + BLOSUM62 scan across ALL Eulipotyphla CoV CDS & 6-frame ORFs...", flush=True)
    pan_msa = REPO_ROOT / "results" / "ws1_phylogenetics" / "02_denovo_alignments" / "alignments" / "ViralPDEs_mafft_linsi.fasta"
    pan_hmm = OUT_DIR / "panviral_173_pde.hmm"
    subprocess.run(["hmmbuild", "--amino", str(pan_hmm), str(pan_msa)], check=True, capture_output=True)

    cm = json.loads((REPO_ROOT / "results" / "ws1_phylogenetics" / "metadata" / "clade_definitions.json").read_text())
    cov_ids = set(cm["clades"]["Embeco"]) | set(cm["clades"]["AlphaCoV"]) | set(cm["clades"]["Merbeco"]) | {"KY370053_-_Orf4_translation"}
    cov_raw_fa = OUT_DIR / "cov_plus_shrew_raw.fasta"
    with open(cov_raw_fa, "w") as fh:
        for sid, sq in shrew_recs.items():
            if sid in cov_ids:
                fh.write(f">{sid}\n{sq}\n")
    cov_msa = OUT_DIR / "cov_plus_shrew_mafft.fasta"
    with open(cov_msa, "w") as out_fh:
        subprocess.run(["mafft", "--auto", "--quiet", str(cov_raw_fa)], stdout=out_fh, check=True)
    cov_hmm = OUT_DIR / "cov_plus_shrew_pde.hmm"
    subprocess.run(["hmmbuild", "--amino", str(cov_hmm), str(cov_msa)], check=True, capture_output=True)

    orf_fasta_path = OUT_DIR / "eulipotyphla_cov_all_cds_and_6frame_orfs.fasta"
    orf_meta = {}
    n_gb_recs = 0
    with open(orf_fasta_path, "w") as fh:
        for rec in SeqIO.parse(str(gb_corpus_path), "genbank"):
            n_gb_recs += 1
            acc = rec.id
            org = rec.annotations.get("organism", "")
            desc = rec.description
            tax = "; ".join(rec.annotations.get("taxonomy", [])[-4:])
            cds_idx = 0
            for feat in rec.features:
                if feat.type == "CDS":
                    tr = feat.qualifiers.get("translation", [""])[0]
                    if len(tr) >= 50:
                        cds_idx += 1
                        prod = feat.qualifiers.get("product", ["hypothetical"])[0]
                        gene = feat.qualifiers.get("gene", [""])[0]
                        pid = feat.qualifiers.get("protein_id", [f"{acc}_cds{cds_idx}"])[0]
                        oid = f"CDS|{acc}|{pid}|cds{cds_idx}"
                        orf_meta[oid] = {
                            "source_type": "annotated_CDS", "genome_acc": acc, "protein_id": pid,
                            "gene": gene, "product": prod, "location": str(feat.location),
                            "organism": org, "taxonomy": tax, "description": desc, "seq": tr,
                        }
                        fh.write(f">{oid}\n{tr}\n")
            nt_str = str(rec.seq)
            if len(nt_str) >= 240:
                for k, orf in enumerate(extract_6frame_orfs(nt_str, min_aa=80), 1):
                    if 80 <= len(orf["seq"]) <= 800:
                        oid = f"ORF6F|{acc}|s{orf['strand']}f{orf['frame']}|{orf['nt_start']}_{orf['nt_end']}|k{k}"
                        orf_meta[oid] = {
                            "source_type": "6frame_ORF", "genome_acc": acc, "protein_id": "",
                            "gene": "", "product": f"6-frame ORF ({orf['nt_start']}..{orf['nt_end']}, s{orf['strand']})",
                            "location": f"{orf['nt_start']}..{orf['nt_end']}({orf['strand']})",
                            "organism": org, "taxonomy": tax, "description": desc, "seq": orf["seq"],
                        }
                        fh.write(f">{oid}\n{orf['seq']}\n")

    print(f"    Parsed {n_gb_recs} GenBank records -> {len(orf_meta)} CDS + 6-frame ORFs", flush=True)

    hmm_hits = []
    for hlabel, hpath in [("panviral_173_hmm", pan_hmm), ("cov_plus_shrew_hmm", cov_hmm)]:
        tbl_out = OUT_DIR / f"hmmsearch_{hlabel}.tblout"
        subprocess.run(
            ["hmmsearch", "--cpu", "1", "-E", "10.0", "--tblout", str(tbl_out), str(hpath), str(orf_fasta_path)],
            check=True, capture_output=True,
        )
        for line in tbl_out.read_text().splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            toks = line.split()
            oid = toks[0]
            m = orf_meta[oid]
            mot = inspect_catalytic_motifs(m["seq"])
            hmm_hits.append({
                "hmm": hlabel, "orf_id": oid, "source_type": m["source_type"],
                "genome_acc": m["genome_acc"], "protein_id": m["protein_id"],
                "gene": m["gene"], "product": m["product"], "location": m["location"],
                "organism": m["organism"], "taxonomy": m["taxonomy"], "seq_len": len(m["seq"]),
                "evalue_full": float(toks[4]), "score_full": float(toks[5]),
                "evalue_dom": float(toks[7]), "score_dom": float(toks[8]),
                "n_canon_motif_pairs": len(mot["canonical_motif_pairs_65_115aa"]),
                "canon_pairs": str(mot["canonical_motif_pairs_65_115aa"]),
                "broad_pairs": str(mot["canon_M1_plus_broad_M2_pairs"][:3]),
                "description": m["description"],
                "seq": m["seq"],
            })

    df_hmm = pd.DataFrame(hmm_hits).sort_values("evalue_full") if hmm_hits else pd.DataFrame()
    df_hmm.to_csv(OUT_DIR / "local_hmmsearch_eulipotyphla_hits.csv", index=False)
    print(f"    Local HMMER3 hits (E <= 10): {len(df_hmm)}", flush=True)
    if len(df_hmm) > 0:
        for _, r in df_hmm.drop_duplicates(subset=["genome_acc", "source_type", "location"]).head(30).iterrows():
            print(
                f"      [{r['hmm']}] {r['genome_acc']:14s} | {r['source_type']:13s} | len={r['seq_len']:4d} | "
                f"E={r['evalue_full']:.2e} score={r['score_full']:5.1f} | {r['product'][:35]} | {r['organism'][:40]}",
                flush=True,
            )

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11.0
    aligner.extend_gap_score = -1.0

    sw_rows = []
    for oid, m in orf_meta.items():
        seq = m["seq"]
        if len(seq) > 1200:
            continue
        clean_seq = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", seq.upper())
        score = aligner.score(query_seq, clean_seq)
        if score >= 55.0:
            aln = aligner.align(query_seq, clean_seq)[0]
            q_blocks, t_blocks = aln.aligned
            aln_q_span = int(q_blocks[-1][1] - q_blocks[0][0])
            ident = sum(
                1 for (qs, qe), (ts, te) in zip(q_blocks, t_blocks)
                for qa, ta in zip(query_seq[qs:qe], clean_seq[ts:te]) if qa == ta
            )
            matched_cols = sum(qe - qs for qs, qe in q_blocks)
            pid = round(100.0 * ident / max(matched_cols, 1), 2)
            mot = inspect_catalytic_motifs(seq)
            sw_rows.append({
                "orf_id": oid, "source_type": m["source_type"], "genome_acc": m["genome_acc"],
                "protein_id": m["protein_id"], "product": m["product"], "location": m["location"],
                "organism": m["organism"], "taxonomy": m["taxonomy"], "seq_len": len(seq),
                "sw_blosum62_score": round(float(score), 1), "matched_aa_cols": matched_cols,
                "query_span_aa": aln_q_span, "pct_identity_over_matched": pid,
                "canon_pairs": str(mot["canonical_motif_pairs_65_115aa"]),
                "broad_pairs": str(mot["canon_M1_plus_broad_M2_pairs"][:3]),
                "description": m["description"], "seq": seq,
            })

    df_sw = pd.DataFrame(sw_rows).sort_values("sw_blosum62_score", ascending=False) if sw_rows else pd.DataFrame()
    df_sw.to_csv(OUT_DIR / "local_sw_ky370053_hits.csv", index=False)
    print(f"    Local Smith-Waterman hits (BLOSUM62 >= 55): {len(df_sw)}", flush=True)
    if len(df_sw) > 0:
        for _, r in df_sw.drop_duplicates(subset=["genome_acc", "seq"]).head(25).iterrows():
            print(
                f"      {r['genome_acc']:14s} | {r['source_type']:13s} | SW={r['sw_blosum62_score']:6.1f} | "
                f"id={r['pct_identity_over_matched']:5.1f}% ({r['matched_aa_cols']} aa) | len={r['seq_len']:3d} | "
                f"{r['product'][:35]} | {r['organism'][:40]}",
                flush=True,
            )

    # =========================================================================
    # STEP 2: Concurrent Live NCBI Web BLASTp (nr) & tBLASTn (nt)
    # =========================================================================
    print("\n[3] Submitting 4 concurrent live 2026 NCBI Web BLAST searches...", flush=True)
    blast_jobs = [
        ("blastp_nr_viruses_sensitive", "blastp", "nr", query_seq, 100.0, 200, "Viruses[ORGN]", 2),
        ("tblastn_nt_coronaviridae", "tblastn", "nt", query_seq, 10.0, 200, "Coronaviridae[ORGN]", None),
        ("tblastn_nt_viruses", "tblastn", "nt", query_seq, 10.0, 200, "Viruses[ORGN]", None),
        ("blastp_nr_all", "blastp", "nr", query_seq, 10.0, 100, None, None),
    ]
    all_blast_hits, blast_errors = run_ncbi_blast_concurrent(blast_jobs, max_wait_sec=540)

    if all_blast_hits:
        df_blast = pd.DataFrame(all_blast_hits)
        df_blast.to_csv(OUT_DIR / "all_ncbi_blast_hits.csv", index=False)
        print("\n    Top unique live NCBI BLAST hits (E <= 1.0):", flush=True)
        top_b = df_blast[df_blast["evalue"] <= 1.0].sort_values(["evalue", "bit_score"], ascending=[True, False])
        for _, r in top_b.drop_duplicates(subset=["search", "hit_accession"]).head(30).iterrows():
            print(
                f"      [{r['search']}] {r['hit_accession']} | E={r['evalue']:.2e} | "
                f"id={r['pct_identity']}% | cov={r['query_cov_pct']}% | len={r['hit_len']} | {r['hit_def'][:90]}",
                flush=True,
            )

    summary = {
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "elapsed_sec": round(time.time() - t_start, 2),
        "query": {
            "accession": "KY370053",
            "organism": ky_org,
            "taxonomy": ky_tax,
            "protein_id": ky_orf4_prot_id,
            "cds_location": ky_orf4_loc,
            "length_aa": len(query_seq),
            "motifs": q_motifs,
        },
        "blast_errors": blast_errors,
        "blast_hit_counts_by_search": (
            pd.DataFrame(all_blast_hits).groupby("search").size().to_dict() if all_blast_hits else {}
        ),
        "eulipotyphla_nuccore_total": len(df_cat),
        "eulipotyphla_ge2kb_fetched": n_gb_recs,
        "total_cds_and_6frame_orfs_scanned": len(orf_meta),
        "local_hmm_hits_E10": len(df_hmm),
        "local_sw_hits_score55": len(df_sw),
    }
    (OUT_DIR / "ws1_f3_search_raw_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(f"\n[DONE] [WS1-F3] searches completed in {summary['elapsed_sec']}s!", flush=True)


if __name__ == "__main__":
    main()
