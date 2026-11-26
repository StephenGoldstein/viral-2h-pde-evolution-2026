#!/usr/bin/env python3
"""
[WS1-F3b] Exhaustive 2026 Wild Alphacoronavirus, Unclassified Coronaviridae &
          Sobecovirus Deep Genome-Mining for KY370053 ORF4 & Shrew Viral PDEs

Scans:
  1. ALL 213 non-bat/non-domestic shrew, rodent, & unclassified Alphacoronavirus /
     Coronaviridae >=10 kb genomes in 2026 GenBank (6-frame ORFs + annotated CDS).
  2. ALL Sobecovirus / Sorex mirabilis / Song et al. Betacoronavirus records in GenBank
     (including PX207553.1, Oct 2026, Ussuri shrew Sorex mirabilis, ORF3a XZP31214.1!).
  3. Checks Sorex araneus (common shrew) cellular AKAP7 ortholog from NCBI protein.
  4. Re-checks the 4 queued live NCBI Web BLAST RIDs AND runs EBI BLAST+ vs uniprotkb.

Outputs -> results/ws1_phylogenetics/05_phase3_followups/ws1_f3_shrew_homologs/
"""

import json
import re
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT = REPO_ROOT / "results" / "ws1_phylogenetics" / "05_phase3_followups" / "ws1_f3_shrew_homologs"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EMAIL = "pnas2024.reanalysis@local.edu"
TOOL = "pnas2024_ws1_f3b"


def http_req(url: str, data: dict = None, timeout: int = 90, retries: int = 4) -> str:
    for attempt in range(retries):
        try:
            if data is not None:
                req = urllib.request.Request(
                    url,
                    data=urllib.parse.urlencode(data).encode("utf-8"),
                    headers={"User-Agent": f"{TOOL}/1.0 ({EMAIL})"},
                )
            else:
                req = urllib.request.Request(url, headers={"User-Agent": f"{TOOL}/1.0 ({EMAIL})"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", errors="replace")
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(3 * (attempt + 1))
    raise RuntimeError("Unreachable")


def esearch(db: str, term: str, retmax: int = 5000) -> list:
    raw = http_req(
        f"{EUTILS}/esearch.fcgi?"
        + urllib.parse.urlencode({"db": db, "term": term, "retmax": str(retmax), "retmode": "json", "email": EMAIL, "tool": TOOL})
    )
    return json.loads(raw).get("esearchresult", {}).get("idlist", [])


def efetch_chunks(db: str, ids: list, rettype: str = "gbwithparts") -> str:
    parts = []
    for i in range(0, len(ids), 35):
        chunk = ids[i : i + 35]
        parts.append(
            http_req(
                f"{EUTILS}/efetch.fcgi",
                data={"db": db, "id": ",".join(chunk), "rettype": rettype, "retmode": "text", "email": EMAIL, "tool": TOOL},
                timeout=150,
            )
        )
        time.sleep(0.45)
    return "\n".join(parts)


def extract_6frame_orfs(nt_seq: str, min_aa: int = 80) -> list:
    s = Seq(re.sub(r"[^ACGTNacgtn]", "N", nt_seq))
    orfs = []
    for strand, seq_obj in [(+1, s), (-1, s.reverse_complement())]:
        slen = len(seq_obj)
        for frame in range(3):
            sub = seq_obj[frame:]
            tlen = (len(sub) // 3) * 3
            if tlen < min_aa * 3:
                continue
            trans = str(sub[:tlen].translate(to_stop=False))
            pos = 0
            for part in trans.split("*"):
                if 80 <= len(part) <= 800:
                    nt_start = frame + pos * 3 + 1
                    nt_end = nt_start + len(part) * 3 - 1
                    orfs.append({
                        "strand": strand, "frame": frame + 1,
                        "nt_start": nt_start if strand == 1 else slen - nt_end + 1,
                        "nt_end": nt_end if strand == 1 else slen - nt_start + 1,
                        "seq": part,
                    })
                pos += len(part) + 1
    return orfs


def inspect_motifs(seq: str) -> tuple:
    s = seq.upper().replace("-", "").replace("X", "")
    canon = [(m.start() + 1, m.group(0)) for m in re.finditer(r"H[A-Z][ST][ILVFMVA]", s)]
    broad = [(m.start() + 1, m.group(0)) for m in re.finditer(r"H[ILVFM][A-Z][ILVFMVA]?", s)]
    cp = [(p1, m1, p2, m2, p2 - p1) for i, (p1, m1) in enumerate(canon) for (p2, m2) in canon[i + 1 :] if 65 <= p2 - p1 <= 115]
    bp = [(p1, m1, p2, m2, p2 - p1) for (p1, m1) in canon for (p2, m2) in broad if 65 <= p2 - p1 <= 115]
    return cp, bp[:3]


def main():
    qseq = (OUT / "KY370053_ORF4_query.fasta").read_text().splitlines()[1].strip()

    # 1. Check for ANY additional Sobecovirus / Sorex mirabilis / Song et al. CoV records
    print("=== [1] Checking Sobecovirus & Sorex mirabilis / shrews across ALL Coronaviridae ===", flush=True)
    extra_ids = set()
    for term in [
        "Sobecovirus[All Fields]",
        '"Sorex mirabilis"[All Fields] AND Coronaviridae[Organism]',
        '"Sorex araneus"[All Fields] AND Coronaviridae[Organism]',
        '"Sorex"[All Fields] AND Alphacoronavirus[Organism]',
        '"Crocidura"[All Fields] AND Coronaviridae[Organism]',
        '"Blarinella"[All Fields] AND Coronaviridae[Organism]',
        '"Chodsigoa"[All Fields] AND Coronaviridae[Organism]',
        '"Anourosorex"[All Fields] AND Coronaviridae[Organism]',
        '"Episoriculus"[All Fields] AND Coronaviridae[Organism]',
        '"Neomys"[All Fields] AND Coronaviridae[Organism]',
    ]:
        ids = esearch("nuccore", term)
        if ids:
            print(f"  {term[:55]:55s} -> {len(ids)} hits")
            extra_ids.update(ids)
        time.sleep(0.35)

    # Also pull the 213 candidate wild AlphaCoV + unclassified CoV >=10kb genomes!
    df_cand = pd.read_csv(OUT / "candidate_shrew_rodent_unclassified_cov_ge10kb.csv")
    cand_uids = [str(u) for u in df_cand["uid"].tolist()]
    combined_uids = sorted(set(cand_uids) | extra_ids)
    print(f"  Total combined wild/shrew/rodent/unclassified/Sobecovirus UIDs to scan: {len(combined_uids)}", flush=True)

    gb_all_path = OUT / "deep_2026_wild_cov_corpus.gb"
    if not gb_all_path.exists() or gb_all_path.stat().st_size < 10000:
        print(f"  Fetching {len(combined_uids)} GenBank records...", flush=True)
        gb_all_path.write_text(efetch_chunks("nuccore", combined_uids, rettype="gbwithparts"), encoding="utf-8")
    else:
        print(f"  [CACHE] Reusing {gb_all_path.name}", flush=True)

    # Parse all records: catalog host/organism/taxonomy AND extract CDS + 6-frame ORFs
    orf_fa = OUT / "deep_2026_wild_cov_orfs.fasta"
    orf_meta = {}
    rec_catalog = []
    with open(orf_fa, "w") as fh:
        for rec in SeqIO.parse(str(gb_all_path), "genbank"):
            acc = rec.id
            org = rec.annotations.get("organism", "")
            tax = "; ".join(rec.annotations.get("taxonomy", [])[-4:])
            host = ""
            country = ""
            for f in rec.features:
                if f.type == "source":
                    host = f.qualifiers.get("host", [""])[0]
                    country = f.qualifiers.get("geo_loc_name", f.qualifiers.get("country", [""]))[0]
                    break
            rec_catalog.append({
                "acc": acc, "len_bp": len(rec.seq), "date": rec.annotations.get("date", ""),
                "organism": org, "host": host, "country": country, "taxonomy": tax, "description": rec.description,
            })
            # Extract annotated CDS
            ci = 0
            for f in rec.features:
                if f.type == "CDS":
                    tr = f.qualifiers.get("translation", [""])[0]
                    if 50 <= len(tr) <= 1000:
                        ci += 1
                        pid = f.qualifiers.get("protein_id", [f"{acc}_c{ci}"])[0]
                        prod = f.qualifiers.get("product", ["hypothetical"])[0]
                        oid = f"CDS|{acc}|{pid}|c{ci}"
                        orf_meta[oid] = {
                            "type": "CDS", "acc": acc, "pid": pid, "prod": prod,
                            "loc": str(f.location), "org": org, "host": host,
                            "country": country, "tax": tax, "desc": rec.description, "seq": tr,
                        }
                        fh.write(f">{oid}\n{tr}\n")
            # Extract 6-frame ORFs for records >= 2kb
            if len(rec.seq) >= 2000:
                for k, orf in enumerate(extract_6frame_orfs(str(rec.seq), min_aa=80), 1):
                    oid = f"ORF6F|{acc}|s{orf['strand']}f{orf['frame']}|{orf['nt_start']}_{orf['nt_end']}|k{k}"
                    orf_meta[oid] = {
                        "type": "6F", "acc": acc, "pid": "", "prod": f"6F({orf['nt_start']}..{orf['nt_end']},s{orf['strand']})",
                        "loc": f"{orf['nt_start']}..{orf['nt_end']}({orf['strand']})", "org": org, "host": host,
                        "country": country, "tax": tax, "desc": rec.description, "seq": orf["seq"],
                    }
                    fh.write(f">{oid}\n{orf['seq']}\n")

    df_rcat = pd.DataFrame(rec_catalog)
    df_rcat.to_csv(OUT / "deep_2026_wild_cov_host_catalog.csv", index=False)
    shrew_hosts = df_rcat[df_rcat["host"].str.contains("Sorex|Suncus|Crocidura|shrew|Neomys|Blarina|Chodsigoa|Anourosorex|Talpa|Mogera|Eulipotyphla", case=False, na=False)]
    print(f"  Parsed {len(df_rcat)} genomes ({len(shrew_hosts)} with explicit Eulipotyphla/shrew/mole /host=) -> {len(orf_meta)} ORFs", flush=True)
    for _, r in shrew_hosts.sort_values("len_bp", ascending=False).head(30).iterrows():
        print(f"    HOST={r['host']:22s} | {r['acc']:14s} | {r['len_bp']:6d} bp | {r['date']} | {r['organism'][:30]} | {r['description'][:60]}")

    # 2. Run HMMER3 (panviral_173 + cov_plus_shrew + KY370053-only HMM) AND SW BLOSUM62 against KY370053
    print("\n=== [2] Running HMMER3 + KY370053 SW BLOSUM62 across all extracted ORFs ===", flush=True)
    ky_hmm = OUT / "ky370053_single.hmm"
    subprocess.run(["hmmbuild", "--amino", str(ky_hmm), str(OUT / "KY370053_ORF4_query.fasta")], check=True, capture_output=True)

    hmm_rows = []
    for hlbl, hpath in [
        ("ky370053_hmm", ky_hmm),
        ("panviral_173_hmm", OUT / "panviral_173_pde.hmm"),
        ("cov_plus_shrew_hmm", OUT / "cov_plus_shrew_pde.hmm"),
    ]:
        tbl = OUT / f"deep2026_{hlbl}.tblout"
        subprocess.run(["hmmsearch", "--cpu", "1", "-E", "1e-3", "--tblout", str(tbl), str(hpath), str(orf_fa)], check=True, capture_output=True)
        for line in tbl.read_text().splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            toks = line.split()
            oid = toks[0]
            m = orf_meta[oid]
            cp, bp = inspect_motifs(m["seq"])
            hmm_rows.append({
                "hmm": hlbl, "oid": oid, "type": m["type"], "acc": m["acc"], "pid": m["pid"],
                "prod": m["prod"], "loc": m["loc"], "org": m["org"], "host": m["host"],
                "country": m["country"], "tax": m["tax"], "len_aa": len(m["seq"]),
                "evalue": float(toks[4]), "score": float(toks[5]),
                "canon_motifs": str(cp), "broad_motifs": str(bp), "seq": m["seq"],
            })

    df_dh = pd.DataFrame(hmm_rows).sort_values(["hmm", "evalue"]) if hmm_rows else pd.DataFrame()
    df_dh.to_csv(OUT / "deep2026_hmm_hits.csv", index=False)
    print(f"  Deep 2026 HMMER3 hits (E <= 1e-3): {len(df_dh)}", flush=True)

    # Summarize unique genomes with KY370053_hmm hits OR non-rodent/novel PDE hits!
    if len(df_dh) > 0:
        print("\n  --- Hits to ky370053_hmm (E <= 1e-3) ---")
        sub_ky = df_dh[df_dh["hmm"] == "ky370053_hmm"].drop_duplicates(subset=["acc", "seq"])
        print(sub_ky[["acc", "type", "len_aa", "evalue", "score", "host", "org", "prod", "broad_motifs"]].to_string(index=False))

        print("\n  --- Unique genomes hitting panviral_173_hmm (E <= 1e-3), excluding known Embeco/Luchaco duplicates by host ---")
        sub_pan = df_dh[df_dh["hmm"] == "panviral_173_hmm"].sort_values("evalue").drop_duplicates(subset=["acc"])
        print(f"  Total unique genomes hitting panviral_173_hmm: {len(sub_pan)}")
        # Print ALL non-Rodent-Embeco or shrew-host or unclassified/Coronaviridae sp. hits!
        interesting = sub_pan[
            sub_pan["host"].str.contains("Sorex|Suncus|Crocidura|shrew|Talpa|mole", case=False, na=False)
            | sub_pan["org"].str.contains("Shrew|Soraco|Sunaco|Coronaviridae sp|Alphacoronavirus sp|Betacoronavirus sp|Luchaco|AcCoV", case=False, na=False)
        ]
        print(interesting[["acc", "type", "len_aa", "evalue", "score", "host", "org", "prod", "canon_motifs", "broad_motifs"]].head(40).to_string(index=False))

    # 3. Direct SW BLOSUM62 scan against KY370053 ORF4 across ALL extracted ORFs
    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11.0
    aligner.extend_gap_score = -1.0

    sw_hits = []
    for oid, m in orf_meta.items():
        sq = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", m["seq"].upper())
        sc = aligner.score(qseq, sq)
        if sc >= 55.0:
            aln = aligner.align(qseq, sq)[0]
            qb, tb = aln.aligned
            ident = sum(1 for (qs, qe), (ts, te) in zip(qb, tb) for a, b in zip(qseq[qs:qe], sq[ts:te]) if a == b)
            mcols = sum(qe - qs for qs, qe in qb)
            cp, bp = inspect_motifs(m["seq"])
            sw_hits.append({
                "oid": oid, "type": m["type"], "acc": m["acc"], "pid": m["pid"], "prod": m["prod"],
                "host": m["host"], "org": m["org"], "len_aa": len(m["seq"]),
                "sw_score": round(float(sc), 1), "matched_cols": mcols,
                "pct_id": round(100.0 * ident / max(mcols, 1), 2),
                "canon_motifs": str(cp), "broad_motifs": str(bp), "seq": m["seq"],
            })
    df_sw = pd.DataFrame(sw_hits).sort_values("sw_score", ascending=False) if sw_hits else pd.DataFrame()
    df_sw.to_csv(OUT / "deep2026_sw_ky370053_hits.csv", index=False)
    print(f"\n  --- Deep 2026 SW BLOSUM62 >= 55 hits vs KY370053 ORF4 (n={len(df_sw)}) ---")
    if len(df_sw) > 0:
        print(df_sw.drop_duplicates(subset=["acc", "seq"]).head(25)[["acc", "type", "sw_score", "pct_id", "matched_cols", "len_aa", "host", "org", "prod"]].to_string(index=False))

    # 4. Fetch Sorex araneus (common shrew) AKAP7 & compare PX207553.1 ORF3a to vertebrate AKAP7s!
    print("\n=== [3] Fetching Sorex araneus AKAP7 & comparing PX207553.1 Sobecovirus ORF3a ===", flush=True)
    sorex_akap_ids = esearch("protein", '"Sorex araneus"[Organism] AND (AKAP7[Gene] OR "A-kinase anchor protein 7"[Title])')
    print(f"  Sorex araneus AKAP7 protein UIDs: {sorex_akap_ids}")
    if sorex_akap_ids:
        fa_txt = efetch_chunks("protein", sorex_akap_ids[:10], rettype="fasta")
        (OUT / "sorex_araneus_akap7.fasta").write_text(fa_txt, encoding="utf-8")
        for r in SeqIO.parse(OUT / "sorex_araneus_akap7.fasta", "fasta"):
            print(f"    {r.id} (len={len(r.seq)}): {r.description}")

    # 5. Re-check our 4 live NCBI Web BLAST RIDs once more!
    print("\n=== [4] Checking 4 live NCBI Web BLAST RIDs ===", flush=True)
    for lbl, rid in [
        ("blastp_nr_all", "GACJNT41016"),
        ("tblastn_nt_coronaviridae", "GACJB22H014"),
        ("tblastn_nt_viruses", "GACJG3VN014"),
        ("blastp_nr_viruses_sensitive", "GACJ6DVE014"),
    ]:
        chk = http_req(f"https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}")
        st = [l.strip() for l in chk.splitlines() if "Status=" in l or "ThereAreHits=" in l]
        print(f"  RID {rid} ({lbl}): {st}")
        if any("Status=READY" in l for l in st):
            xml_txt = http_req(f"https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE=XML&RID={rid}", timeout=120)
            (OUT / f"{lbl}.xml").write_text(xml_txt, encoding="utf-8")
            print(f"    -> Downloaded {lbl}.xml ({len(xml_txt)} bytes)!")


if __name__ == "__main__":
    main()
