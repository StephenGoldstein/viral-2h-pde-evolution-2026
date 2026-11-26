#!/usr/bin/env python3
"""
Phase 3 [WS2-F1]: Fetch verified full-length Bat (Vespertilionidae + Rhinolophidae)
and Avian (Gallus gallus + Anas platyrhynchos) AKAP7 RefSeq proteins via NCBI E-utilities,
align with MAFFT-L-INS-i against Human (NP_057461.2 / 5JJ2), Mouse (NP_061217.3 / NM_018747),
and Rat (Q6JP77 / 2VFK), and extract exact homologous 205-aa PDE domains.

Outputs under results/ws2_asr_divergence/phase3_track3/:
  - vertebrate_akap7_fulllength.fasta
  - vertebrate_akap7_pde205.fasta
  - vertebrate_akap7_provenance.json
  - vertebrate_akap7_pairwise_id.csv
"""

import csv
import json
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
WS2_DIR = ROOT / "results" / "ws2_asr_divergence"
OUT_DIR = WS2_DIR / "phase3_track3"
OUT_DIR.mkdir(parents=True, exist_ok=True)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
HEADERS = {"User-Agent": "PNAS2024_Reanalysis/1.0 (scientific-audit@local)"}


def fetch_url(url: str, retries: int = 4) -> str:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=30) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed fetching {url}: {last_err}")


def search_and_fetch_akap7(organism: str, label: str, max_ret: int = 20) -> list[dict]:
    term = f'("{organism}"[Organism]) AND (AKAP7[Gene Name] OR "A-kinase anchor protein 7"[Title]) AND srcdb_refseq[PROP]'
    url = f"{EUTILS}/esearch.fcgi?db=protein&term={urllib.parse.quote(term)}&retmax={max_ret}&retmode=json"
    res = json.loads(fetch_url(url))
    ids = res.get("esearchresult", {}).get("idlist", [])
    time.sleep(0.4)
    if not ids:
        # Broader fallback without Gene Name restriction
        term2 = f'("{organism}"[Organism]) AND "A-kinase anchor protein 7"[All Fields] AND srcdb_refseq[PROP]'
        url2 = f"{EUTILS}/esearch.fcgi?db=protein&term={urllib.parse.quote(term2)}&retmax={max_ret}&retmode=json"
        res2 = json.loads(fetch_url(url2))
        ids = res2.get("esearchresult", {}).get("idlist", [])
        time.sleep(0.4)
    if not ids:
        return []

    furl = f"{EUTILS}/efetch.fcgi?db=protein&id={','.join(ids)}&rettype=fasta&retmode=text"
    fasta_txt = fetch_url(furl)
    time.sleep(0.4)

    out = []
    cur_hdr = None
    cur_seq = []
    for line in fasta_txt.splitlines():
        if line.startswith(">"):
            if cur_hdr is not None:
                seq = "".join(cur_seq).upper()
                out.append({"header": cur_hdr, "accession": cur_hdr.split()[0], "seq": seq, "len": len(seq)})
            cur_hdr = line[1:].strip()
            cur_seq = []
        elif line.strip():
            cur_seq.append(line.strip())
    if cur_hdr is not None:
        seq = "".join(cur_seq).upper()
        out.append({"header": cur_hdr, "accession": cur_hdr.split()[0], "seq": seq, "len": len(seq)})

    # Filter to canonical full-length PDE-bearing isoforms (>=240 aa, containing H[IVL][ST]L and H[LMIV][ST][FLIY] or PNYF/P[NKQ][YF][FL])
    good = []
    for r in out:
        s = r["seq"]
        if len(s) >= 240 and "X" not in s and "HITL" in s and ("HLTF" in s or "HLTL" in s or "HLTY" in s or "HLTI" in s or "HMTF" in s):
            good.append(r)
    if not good:
        # Relax motif check to any H.T. + length >= 220
        good = [r for r in out if len(r["seq"]) >= 220 and "X" not in r["seq"] and "PNYF" in r["seq"]]
    good.sort(key=lambda r: (-len(r["seq"]), r["accession"]))
    print(f"  [{label}] {organism}: {len(out)} RefSeq hits -> {len(good)} complete PDE-bearing isoforms")
    return good


def extract_205aa_pde_multi(fl_refs: dict[str, str], rat_205: str, query_seq: str) -> tuple[str, int, int, int]:
    """
    Use MAFFT-L-INS-i on full-length [Human_FL, Mouse_FL, Rat_FL, QUERY] so the conserved
    C-terminal PKA-binding tail anchors the 205-aa PDE domain boundary cleanly without
    trailing-residue drift. Project QUERY onto the exact 205 columns of Rat 2VFK (res 88-292).
    """
    tmp_in = OUT_DIR / "_tmp_akap7_fl.fa"
    with open(tmp_in, "w") as fh:
        for k, s in fl_refs.items():
            fh.write(f">{k}\n{s}\n")
        fh.write(f">QUERY\n{query_seq}\n")
    aln_txt = subprocess.check_output(
        ["mafft", "--localpair", "--maxiterate", "1000", "--quiet", str(tmp_in)],
        text=True,
    )
    tmp_in.unlink(missing_ok=True)
    seqs = {}
    cur = None
    buf = []
    for ln in aln_txt.splitlines():
        if ln.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf)
            cur = ln[1:].strip().split()[0]
            buf = []
        else:
            buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)

    a_rat = seqs["Rat_FL"]
    a_q = seqs["QUERY"]
    rat_fl = fl_refs["Rat_FL"]
    r_start = rat_fl.index(rat_205) + 1  # 1-based res 88
    r_end = r_start + 204                # 1-based res 292

    r_pos = 0
    q_pos = 0
    extracted_cols = []
    start_q, end_q = None, None
    n_gaps_in_q = 0
    n_ins_in_q = 0
    in_domain = False
    for cr, cq in zip(a_rat, a_q):
        if cq != "-":
            q_pos += 1
        if cr != "-":
            r_pos += 1
            if r_pos == r_start:
                in_domain = True
            if in_domain and r_pos <= r_end:
                if start_q is None and cq != "-":
                    start_q = q_pos
                if cq != "-":
                    end_q = q_pos
                else:
                    n_gaps_in_q += 1
                extracted_cols.append(cq)
            if r_pos == r_end:
                in_domain = False
        else:
            if in_domain and cq != "-":
                n_ins_in_q += 1

    pde_aligned_205 = "".join(extracted_cols)
    assert len(pde_aligned_205) == 205
    return pde_aligned_205, start_q, end_q, n_gaps_in_q + n_ins_in_q


def main():
    print("=== [WS2-F1] Fetching Verified Bat & Avian AKAP7 RefSeq Orthologs ===")
    refs = {r.id: str(r.seq).upper() for r in SeqIO.parse(WS2_DIR / "reference_akap7_sequences.fasta", "fasta")}
    rat_205 = refs["2VFK_Rat_AKAP7_205aa"]
    mouse_205 = refs["Mouse_NM018747_NP061217_205aa"]
    human_205 = refs["Human_NP057461_Q9P0M2_205aa"]

    targets = [
        ("Bat_Pipistrellus_kuhlii", "Pipistrellus kuhlii", "Chiroptera (Vespertilionidae — primary Merbecovirus host family)"),
        ("Bat_Myotis_lucifugus", "Myotis lucifugus", "Chiroptera (Vespertilionidae)"),
        ("Bat_Eptesicus_fuscus", "Eptesicus fuscus", "Chiroptera (Vespertilionidae)"),
        ("Bat_Rhinolophus_ferrumequinum", "Rhinolophus ferrumequinum", "Chiroptera (Rhinolophidae)"),
        ("Avian_Gallus_gallus", "Gallus gallus", "Galliformes (Chicken — RVG Galliform HMN host)"),
        ("Avian_Anas_platyrhynchos", "Anas platyrhynchos", "Anseriformes (Mallard Duck — RVG Waterbird HMT host)"),
    ]

    records = [
        {
            "key": "Human_5JJ2_Q9P0M2",
            "species": "Homo sapiens",
            "clade_role": "Primates (True Human 5JJ2 / NP_057461.2)",
            "accession": "NP_057461.2",
            "uniprot": "Q9P0M2",
            "full_len": len(refs["Human_NP057461_Q9P0M2_FL"]),
            "full_seq": refs["Human_NP057461_Q9P0M2_FL"],
            "pde_205_aligned": human_205,
            "pde_start_1idx": refs["Human_NP057461_Q9P0M2_FL"].index(human_205) + 1,
            "pde_end_1idx": refs["Human_NP057461_Q9P0M2_FL"].index(human_205) + 205,
            "indels_vs_2vfk": 0,
            "primary_panel": True,
        },
        {
            "key": "Mouse_NM018747_NP061217",
            "species": "Mus musculus",
            "clade_role": "Rodentia (Mouse — deposited *_AKAP.fasta outgroup)",
            "accession": "NP_061217.3",
            "uniprot": "Q7TN79",
            "full_len": len(refs["Mouse_NM018747_NP061217_FL"]),
            "full_seq": refs["Mouse_NM018747_NP061217_FL"],
            "pde_205_aligned": mouse_205,
            "pde_start_1idx": refs["Mouse_NM018747_NP061217_FL"].index(mouse_205) + 1,
            "pde_end_1idx": refs["Mouse_NM018747_NP061217_FL"].index(mouse_205) + 205,
            "indels_vs_2vfk": 0,
            "primary_panel": True,
        },
        {
            "key": "Rat_2VFK_Q6JP77",
            "species": "Rattus norvegicus",
            "clade_role": "Rodentia (Rat — PDB 2VFK crystal source)",
            "accession": "NP_001001801.1",
            "uniprot": "Q6JP77",
            "full_len": len(refs["Rat_Q6JP77_FL"]),
            "full_seq": refs["Rat_Q6JP77_FL"],
            "pde_205_aligned": rat_205,
            "pde_start_1idx": refs["Rat_Q6JP77_FL"].index(rat_205) + 1,
            "pde_end_1idx": refs["Rat_Q6JP77_FL"].index(rat_205) + 205,
            "indels_vs_2vfk": 0,
            "primary_panel": True,
        },
    ]

    fl_refs = {
        "Human_FL": refs["Human_NP057461_Q9P0M2_FL"],
        "Mouse_FL": refs["Mouse_NM018747_NP061217_FL"],
        "Rat_FL": refs["Rat_Q6JP77_FL"],
    }
    vesper_chosen = False
    for key, org, role in targets:
        hits = search_and_fetch_akap7(org, key)
        if not hits:
            print(f"  [WARN] No RefSeq hit found for {org}")
            continue
        best = hits[0]
        pde205, st_q, en_q, n_ind = extract_205aa_pde_multi(fl_refs, rat_205, best["seq"])
        ungapped_pde = pde205.replace("-", "")
        id_hum = round(100.0 * sum(a == b for a, b in zip(pde205, human_205) if a != "-") / len(ungapped_pde), 2)
        id_rat = round(100.0 * sum(a == b for a, b in zip(pde205, rat_205) if a != "-") / len(ungapped_pde), 2)
        is_primary = False
        if key == "Bat_Pipistrellus_kuhlii":
            is_primary = True
            vesper_chosen = True
        elif key.startswith("Bat_") and "Vespertilionidae" in role and not vesper_chosen:
            is_primary = True
            vesper_chosen = True
        elif key in ("Avian_Gallus_gallus", "Avian_Anas_platyrhynchos"):
            is_primary = True

        print(
            f"    -> {best['accession']} (len={best['len']}, span={st_q}-{en_q}, indels={n_ind}, "
            f"id_Human={id_hum}%, id_Rat={id_rat}%, H1={pde205[44:48]}, H2={pde205[136:140]})"
        )
        records.append({
            "key": key,
            "species": org,
            "clade_role": role,
            "accession": best["accession"],
            "header": best["header"],
            "full_len": best["len"],
            "full_seq": best["seq"],
            "pde_205_aligned": pde205,
            "pde_ungapped_len": len(ungapped_pde),
            "pde_start_1idx": st_q,
            "pde_end_1idx": en_q,
            "indels_vs_2vfk": n_ind,
            "pct_id_to_human_205": id_hum,
            "pct_id_to_rat_2vfk_205": id_rat,
            "motif1": pde205[44:48],
            "motif2": pde205[136:140],
            "primary_panel": is_primary,
        })

    # Write FASTAs
    with open(OUT_DIR / "vertebrate_akap7_fulllength.fasta", "w") as fh:
        for r in records:
            fh.write(f">{r['key']}|{r['accession']}|{r['species'].replace(' ', '_')}\n{r['full_seq']}\n")

    with open(OUT_DIR / "vertebrate_akap7_pde205.fasta", "w") as fh:
        for r in records:
            fh.write(f">{r['key']}|{r['accession']}|res_{r['pde_start_1idx']}_{r['pde_end_1idx']}\n{r['pde_205_aligned']}\n")

    # Compute full pairwise identity matrix across the 205-aa PDE domain
    pw_rows = []
    for a in records:
        row = {"ortholog": a["key"], "accession": a["accession"], "species": a["species"], "indels_vs_2vfk": a["indels_vs_2vfk"]}
        for b in records:
            pairs = [(x, y) for x, y in zip(a["pde_205_aligned"], b["pde_205_aligned"]) if x != "-" and y != "-"]
            row[b["key"]] = round(100.0 * sum(x == y for x, y in pairs) / len(pairs), 2) if pairs else 0.0
        pw_rows.append(row)

    with open(OUT_DIR / "vertebrate_akap7_pairwise_id.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pw_rows[0].keys()))
        w.writeheader()
        w.writerows(pw_rows)

    prov = {
        "n_orthologs": len(records),
        "primary_track3_keys": [r["key"] for r in records if r["primary_panel"]],
        "orthologs": [{k: v for k, v in r.items() if k != "full_seq"} for r in records],
    }
    (OUT_DIR / "vertebrate_akap7_provenance.json").write_text(json.dumps(prov, indent=2))
    print(f"\n[DONE] Saved {len(records)} vertebrate AKAP7 orthologs (primary panel: {prov['primary_track3_keys']})")


if __name__ == "__main__":
    main()
