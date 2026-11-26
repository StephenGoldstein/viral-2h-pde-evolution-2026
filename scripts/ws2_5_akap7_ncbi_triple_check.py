#!/usr/bin/env python3
"""
Workstream 2 — Script 5: Ironclad Live Triple-Check of PDB 2VFK / 2VFY Species Provenance
against Live NCBI RefSeq (Human GeneID 9465, Rat, Mouse), UniProt, RCSB PDB API + mmCIF,
PDBe SIFTS API, and PubMed / Europe PMC (Gold et al. 2008, J. Mol. Biol. 375:1329-1343).

Outputs:
- results/ws2_asr_divergence/akap7_ncbi_triple_check.json
- results/ws2_asr_divergence/akap7_all_isoforms_alignment_check.csv
"""

import csv
import io
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from Bio import PDB, SeqIO
from Bio.Data.PDBData import protein_letters_3to1

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "results" / "ws2_asr_divergence"
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOCAL_2VFK = ROOT / "claude_reanalysis" / "PNAS_2024_reanalysis" / "rerun" / "struct" / "2VFK.pdb"


def fetch_url(url: str, timeout: int = 25, sleep_after: float = 0.8, max_retries: int = 6) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "PNAS2024-Reanalysis-Verification/1.0"})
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


def fetch_json(url: str, timeout: int = 25, sleep_after: float = 0.4) -> dict:
    return json.loads(fetch_url(url, timeout=timeout, sleep_after=sleep_after))


def extract_pdb_atom_seq(pdb_text: str, chain_id: str = "A"):
    parser = PDB.PDBParser(QUIET=True)
    struct = parser.get_structure("pdb", io.StringIO(pdb_text))
    chain = struct[0][chain_id]
    residues = [r for r in chain if r.id[0] == " "]
    seq = "".join(protein_letters_3to1.get(r.get_resname(), "X") for r in residues)
    resnums = [r.id[1] for r in residues]
    return seq, resnums


def parse_mmcif_entity_info(cif_text: str):
    """Extract canonical entity sequence, source organism, and DBREF/SIFTS lines from raw mmCIF."""
    info = {}
    # Single-value tags
    for tag in [
        "_entity_poly.pdbx_seq_one_letter_code_can",
        "_entity_src_gen.pdbx_gene_src_scientific_name",
        "_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id",
        "_entity_src_gen.pdbx_gene_src_gene",
        "_entity_src_gen.pdbx_host_org_scientific_name",
        "_struct_ref.db_name",
        "_struct_ref.db_code",
        "_struct_ref.pdbx_db_accession",
        "_struct_ref.pdbx_seq_one_letter_code",
        "_citation.pdbx_database_id_PubMed",
        "_citation.pdbx_database_id_DOI",
        "_citation.title",
        "_pdbx_database_status.recvd_initial_deposition_date",
    ]:
        # Handle multiline ;...; or single-line value
        m_multi = re.search(rf"^{re.escape(tag)}\s*\n;(.*?)\n;", cif_text, re.M | re.S)
        if m_multi:
            info[tag] = re.sub(r"\s+", "", m_multi.group(1)) if "seq" in tag else m_multi.group(1).strip()
        else:
            m_single = re.search(rf"^{re.escape(tag)}\s+(.+)$", cif_text, re.M)
            if m_single:
                info[tag] = m_single.group(1).strip().strip("'\"")
    # Also scan _pdbx_audit_revision_history dates
    rev_dates = re.findall(r"^\d+\s+1\s+\d+\s+(\d{4}-\d{2}-\d{2})", cif_text, re.M)
    info["revision_dates_found"] = rev_dates
    return info


def best_ungapped_window_match(query: str, target: str):
    """Find best ungapped sliding-window alignment of `query` inside `target` (or vice versa)."""
    qlen, tlen = len(query), len(target)
    if tlen < qlen:
        # Check reverse overlap (query contains target)
        best = (-1, 0, [])
        for start in range(qlen - tlen + 1):
            sub = query[start : start + tlen]
            diffs = [(i + 1, sub[i], target[i]) for i in range(tlen) if sub[i] != target[i]]
            matches = tlen - len(diffs)
            if matches > best[0]:
                best = (matches, start + 1, diffs)
        return {
            "mode": "target_shorter_than_query",
            "overlap_len": tlen,
            "matches": best[0],
            "mismatches": tlen - best[0],
            "pct_identity_over_overlap": round(100.0 * best[0] / tlen, 2),
            "pct_identity_over_query": round(100.0 * best[0] / qlen, 2),
            "start_1idx": best[1],
            "end_1idx": best[1] + tlen - 1,
            "n_diffs_shown": min(len(best[2]), 50),
            "diffs": [{"pos": p, "query_aa": a, "target_aa": b} for p, a, b in best[2][:50]],
        }
    best = (-1, 0, [])
    for start in range(tlen - qlen + 1):
        sub = target[start : start + qlen]
        diffs = [(i + 1, query[i], sub[i]) for i in range(qlen) if query[i] != sub[i]]
        matches = qlen - len(diffs)
        if matches > best[0]:
            best = (matches, start + 1, diffs)
    return {
        "mode": "query_contained_in_target",
        "overlap_len": qlen,
        "matches": best[0],
        "mismatches": qlen - best[0],
        "pct_identity_over_overlap": round(100.0 * best[0] / qlen, 2),
        "pct_identity_over_query": round(100.0 * best[0] / qlen, 2),
        "start_1idx": best[1],
        "end_1idx": best[1] + qlen - 1,
        "n_diffs_shown": min(len(best[2]), 50),
        "diffs": [{"pos_query": p, "query_aa": a, "target_aa": b} for p, a, b in best[2][:50]],
    }


def fetch_ncbi_gene_refseq_proteins(gene_id: int, species_label: str):
    """Fetch ALL NCBI RefSeq protein sequences linked to an NCBI GeneID via elink + efetch."""
    elink_url = (
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi"
        f"?dbfrom=gene&db=protein&id={gene_id}&linkname=gene_protein_refseq&retmode=json"
    )
    elink = fetch_json(elink_url)
    uids = []
    for ls in elink.get("linksets", []):
        for ldb in ls.get("linksetdbs", []):
            uids.extend(ldb.get("links", []))
    uids = sorted(set(str(u) for u in uids))
    print(f"  [NCBI GeneID {gene_id} ({species_label})] Found {len(uids)} linked RefSeq protein UIDs")
    if not uids:
        return []
    efetch_url = (
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=protein&id={','.join(uids)}&rettype=fasta&retmode=text"
    )
    fasta_txt = fetch_url(efetch_url)
    records = []
    for rec in SeqIO.parse(io.StringIO(fasta_txt), "fasta"):
        records.append({
            "source": "NCBI_RefSeq",
            "species": species_label,
            "gene_id": gene_id,
            "accession": rec.id,
            "description": rec.description,
            "length": len(rec.seq),
            "sequence": str(rec.seq).upper(),
        })
    return records


def main():
    print("=== WS2-5: Ironclad Live Triple-Check of PDB 2VFK & 2VFY Species Provenance ===")
    report = {"timestamp_note": "Live API verification against RCSB PDB, PDBe SIFTS, NCBI E-utilities, UniProt, and PubMed/Europe PMC"}

    # ------------------------------------------------------------------
    # 1. LIVE RCSB PDB API + mmCIF + PDBe SIFTS FOR 2VFK AND 2VFY
    # ------------------------------------------------------------------
    print("\n--- 1. Checking Live RCSB PDB API, mmCIF, and PDBe SIFTS for 2VFK & 2VFY ---")
    local_2vfk_seq, local_2vfk_resnums = extract_pdb_atom_seq(LOCAL_2VFK.read_text(), "A")
    pdb_checks = {}

    for pdb_id in ["2VFK", "2VFY", "2VFL"]:
        entry_api = fetch_json(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}")
        poly_api = fetch_json(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/1")
        cif_txt = fetch_url(f"https://files.rcsb.org/download/{pdb_id}.cif")
        pdb_txt = fetch_url(f"https://files.rcsb.org/download/{pdb_id}.pdb")
        atom_seq, atom_resnums = extract_pdb_atom_seq(pdb_txt, "A")
        cif_info = parse_mmcif_entity_info(cif_txt)

        # PDBe SIFTS UniProt mapping check!
        try:
            sifts_api = fetch_json(f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb_id.lower()}")
        except Exception as e:
            sifts_api = {"error": str(e)}

        rcsb_src = poly_api.get("rcsb_entity_source_organism", [])
        rcsb_poly = poly_api.get("entity_poly", {})
        rcsb_ids = poly_api.get("rcsb_polymer_entity_container_identifiers", {})
        seqres_can = rcsb_poly.get("pdbx_seq_one_letter_code_can", "").replace("\n", "").strip()

        pdb_checks[pdb_id] = {
            "rcsb_title": entry_api.get("struct", {}).get("title"),
            "rcsb_deposition_date": entry_api.get("rcsb_accession_info", {}).get("deposit_date"),
            "rcsb_revision_date": entry_api.get("rcsb_accession_info", {}).get("revision_date"),
            "rcsb_primary_citation": entry_api.get("rcsb_primary_citation", {}),
            "rcsb_entity_source_organism": [
                {
                    "ncbi_scientific_name": x.get("ncbi_scientific_name"),
                    "scientific_name": x.get("scientific_name"),
                    "ncbi_taxonomy_id": x.get("ncbi_taxonomy_id"),
                    "gene_names": x.get("rcsb_gene_name"),
                }
                for x in rcsb_src
            ],
            "rcsb_polymer_uniprot_ids": rcsb_ids.get("uniprot_ids", []),
            "rcsb_reference_sequence_identifiers": rcsb_ids.get("reference_sequence_identifiers", []),
            "seqres_canonical_len": len(seqres_can),
            "seqres_canonical": seqres_can,
            "atom_chainA_len": len(atom_seq),
            "atom_chainA_resnum_range": [atom_resnums[0], atom_resnums[-1]],
            "atom_chainA_seq": atom_seq,
            "atom_matches_seqres_substring": atom_seq in seqres_can,
            "mmcif_parsed_tags": cif_info,
            "pdbe_sifts_uniprot_mapping": sifts_api,
        }
        print(f"  [{pdb_id}] RCSB source organism: {pdb_checks[pdb_id]['rcsb_entity_source_organism']}")
        print(f"  [{pdb_id}] RCSB uniprot_ids: {pdb_checks[pdb_id]['rcsb_polymer_uniprot_ids']}")
        print(f"  [{pdb_id}] SEQRES len={len(seqres_can)}: {seqres_can[:35]}...{seqres_can[-20:]}")
        print(f"  [{pdb_id}] ATOM A len={len(atom_seq)} (res {atom_resnums[0]}..{atom_resnums[-1]}): {atom_seq[:35]}...{atom_seq[-20:]}")
        print(f"  [{pdb_id}] PDBe SIFTS UniProt keys: {list(sifts_api.get(pdb_id.lower(), {}).get('UniProt', {}).keys()) if isinstance(sifts_api, dict) else sifts_api}")

    assert pdb_checks["2VFK"]["atom_chainA_seq"] == local_2vfk_seq, "Local 2VFK.pdb differs from live RCSB 2VFK.pdb!"
    seq_2vfk_atom = pdb_checks["2VFK"]["atom_chainA_seq"]
    seq_2vfk_seqres = pdb_checks["2VFK"]["seqres_canonical"]
    seq_2vfy_atom = pdb_checks["2VFY"]["atom_chainA_seq"]
    seq_2vfy_seqres = pdb_checks["2VFY"]["seqres_canonical"]
    print(f"  [CHECK] Local 2VFK == Live RCSB 2VFK ATOM: True ({len(seq_2vfk_atom)} aa)")
    print(f"  [CHECK] Live 2VFK ATOM == Live 2VFY ATOM: {seq_2vfk_atom == seq_2vfy_atom} (len {len(seq_2vfk_atom)} vs {len(seq_2vfy_atom)})")
    print(f"  [CHECK] Live 2VFK SEQRES == Live 2VFY SEQRES: {seq_2vfk_seqres == seq_2vfy_seqres} (len {len(seq_2vfk_seqres)} vs {len(seq_2vfy_seqres)})")
    report["rcsb_pdb_and_sifts_live_check"] = pdb_checks

    # ------------------------------------------------------------------
    # 2. LIVE NCBI REFSEQ FETCH FOR ALL HUMAN, RAT, AND MOUSE AKAP7 ISOFORMS + NM_018747
    # ------------------------------------------------------------------
    print("\n--- 2. Fetching ALL Live NCBI RefSeq Isoforms (Human GeneID 9465, Rat, Mouse) ---")
    # Look up exact NCBI GeneIDs for Rat and Mouse Akap7 first!
    gene_ids = {"Homo_sapiens": 9465}
    for sp_key, sp_q in [("Rattus_norvegicus", "Rattus norvegicus"), ("Mus_musculus", "Mus musculus")]:
        term_str = 'Akap7[sym] AND "' + sp_q + '"[orgn]'
        es_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            f"?db=gene&term={urllib.parse.quote(term_str)}&retmode=json"
        )
        es = fetch_json(es_url)
        ids = es.get("esearchresult", {}).get("idlist", [])
        assert len(ids) >= 1, f"Could not find NCBI GeneID for {sp_q} Akap7"
        gene_ids[sp_key] = int(ids[0])
        print(f"  Resolved {sp_key} Akap7 GeneID = {gene_ids[sp_key]}")

    all_isoforms = []
    for sp_key, gid in gene_ids.items():
        all_isoforms.extend(fetch_ncbi_gene_refseq_proteins(gid, sp_key))

    # Also fetch NM_018747 GenBank record directly and verify its exact CDS translation!
    nm_gb_txt = fetch_url(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_018747&rettype=gb&retmode=text"
    )
    nm_rec = SeqIO.read(io.StringIO(nm_gb_txt), "genbank")
    nm_cds = None
    for feat in nm_rec.features:
        if feat.type == "CDS":
            nm_cds = {
                "nuccore_accession": nm_rec.id,
                "description": nm_rec.description,
                "organism": nm_rec.annotations.get("organism"),
                "protein_id": feat.qualifiers.get("protein_id", [""])[0],
                "translation_len": len(feat.qualifiers.get("translation", [""])[0]),
                "translation": feat.qualifiers.get("translation", [""])[0],
            }
            break
    assert nm_cds is not None
    print(f"  [NM_018747 live check] {nm_cds['nuccore_accession']} -> {nm_cds['organism']} | {nm_cds['protein_id']} | len={nm_cds['translation_len']} aa")
    report["nm_018747_live_cds"] = nm_cds

    # ------------------------------------------------------------------
    # 3. LIVE UNIPROT FETCH FOR ALL HUMAN, RAT, AND MOUSE AKAP7 ENTRIES (REVIEWED + UNREVIEWED)
    # ------------------------------------------------------------------
    print("\n--- 3. Fetching ALL Live UniProt AKAP7 Entries (Human 9606, Rat 10116, Mouse 10090) ---")
    for sp_key, taxid in [("Homo_sapiens", 9606), ("Rattus_norvegicus", 10116), ("Mus_musculus", 10090)]:
        up_url = f"https://rest.uniprot.org/uniprotkb/search?query=gene_exact:AKAP7+AND+organism_id:{taxid}&format=fasta&includeIsoform=true"
        up_fa = fetch_url(up_url)
        cnt = 0
        for rec in SeqIO.parse(io.StringIO(up_fa), "fasta"):
            all_isoforms.append({
                "source": "UniProtKB_incl_isoforms",
                "species": sp_key,
                "gene_id": gene_ids[sp_key],
                "accession": rec.id,
                "description": rec.description,
                "length": len(rec.seq),
                "sequence": str(rec.seq).upper(),
            })
            cnt += 1
        print(f"  [UniProt {sp_key} (taxid {taxid})] Fetched {cnt} entries (including all splice isoforms)")

    # ------------------------------------------------------------------
    # 4. EXHAUSTIVE COMPARISON OF 2VFK & 2VFY AGAINST EVERY SINGLE HUMAN, RAT, MOUSE ISOFORM
    # ------------------------------------------------------------------
    print("\n--- 4. Exhaustive Alignment of 2VFK (ATOM 205aa & SEQRES) and 2VFY Against ALL Isoforms ---")
    alignment_rows = []
    best_by_species = {}

    for iso in all_isoforms:
        m_2vfk_atom = best_ungapped_window_match(seq_2vfk_atom, iso["sequence"])
        m_2vfk_seqres = best_ungapped_window_match(seq_2vfk_seqres, iso["sequence"])
        m_2vfy_atom = best_ungapped_window_match(seq_2vfy_atom, iso["sequence"])
        row = {
            "source": iso["source"],
            "species": iso["species"],
            "accession": iso["accession"],
            "length_aa": iso["length"],
            "vs_2VFK_ATOM_matches": m_2vfk_atom["matches"],
            "vs_2VFK_ATOM_mismatches": m_2vfk_atom["mismatches"],
            "vs_2VFK_ATOM_overlap": m_2vfk_atom["overlap_len"],
            "vs_2VFK_ATOM_pct_id": m_2vfk_atom["pct_identity_over_query"],
            "vs_2VFK_ATOM_span": f"{m_2vfk_atom['start_1idx']}-{m_2vfk_atom['end_1idx']}",
            "vs_2VFK_SEQRES_matches": m_2vfk_seqres["matches"],
            "vs_2VFK_SEQRES_mismatches": m_2vfk_seqres["mismatches"],
            "vs_2VFK_SEQRES_pct_id": m_2vfk_seqres["pct_identity_over_query"],
            "vs_2VFY_ATOM_matches": m_2vfy_atom["matches"],
            "vs_2VFY_ATOM_mismatches": m_2vfy_atom["mismatches"],
            "vs_2VFY_ATOM_pct_id": m_2vfy_atom["pct_identity_over_query"],
            "description": iso["description"],
        }
        alignment_rows.append(row)

        sp = iso["species"]
        if sp not in best_by_species or row["vs_2VFK_ATOM_pct_id"] > best_by_species[sp]["vs_2VFK_ATOM_pct_id"]:
            best_by_species[sp] = dict(row)
            best_by_species[sp]["diffs_2VFK_ATOM"] = m_2vfk_atom["diffs"]
            best_by_species[sp]["diffs_2VFK_SEQRES"] = m_2vfk_seqres["diffs"]

    # Sort CSV by species then descending identity
    alignment_rows.sort(key=lambda r: (-r["vs_2VFK_ATOM_pct_id"], r["species"], r["accession"]))
    csv_path = OUT_DIR / "akap7_all_isoforms_alignment_check.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(alignment_rows[0].keys()))
        w.writeheader()
        w.writerows(alignment_rows)

    print("\n  === BEST MATCH PER SPECIES ACROSS ALL NCBI REFSEQ + UNIPROT ISOFORMS ===")
    for sp in ["Rattus_norvegicus", "Mus_musculus", "Homo_sapiens"]:
        b = best_by_species[sp]
        n_sp = sum(1 for r in alignment_rows if r["species"] == sp)
        n_exact_205 = sum(1 for r in alignment_rows if r["species"] == sp and r["vs_2VFK_ATOM_matches"] == 205)
        print(
            f"  {sp:18s} (n={n_sp:2d} isoforms, exact_205/205={n_exact_205:2d}): "
            f"best={b['accession']} ({b['length_aa']} aa) | "
            f"2VFK_ATOM={b['vs_2VFK_ATOM_matches']}/205 ({b['vs_2VFK_ATOM_pct_id']}%, {b['vs_2VFK_ATOM_mismatches']} diffs, span {b['vs_2VFK_ATOM_span']}) | "
            f"2VFK_SEQRES={b['vs_2VFK_SEQRES_matches']}/{len(seq_2vfk_seqres)} ({b['vs_2VFK_SEQRES_pct_id']}%, {b['vs_2VFK_SEQRES_mismatches']} diffs) | "
            f"2VFY_ATOM={b['vs_2VFY_ATOM_matches']}/{len(seq_2vfy_atom)} ({b['vs_2VFY_ATOM_pct_id']}%)"
        )
    report["isoform_counts_by_species"] = {
        sp: {
            "total_isoforms_checked": sum(1 for r in alignment_rows if r["species"] == sp),
            "ncbi_refseq_count": sum(1 for r in alignment_rows if r["species"] == sp and r["source"] == "NCBI_RefSeq"),
            "uniprot_count": sum(1 for r in alignment_rows if r["species"] == sp and r["source"] == "UniProtKB_incl_isoforms"),
            "n_exact_205_of_205_matches_to_2VFK_ATOM": sum(1 for r in alignment_rows if r["species"] == sp and r["vs_2VFK_ATOM_matches"] == 205),
            "max_matches_to_2VFK_ATOM": max(r["vs_2VFK_ATOM_matches"] for r in alignment_rows if r["species"] == sp),
            "min_mismatches_to_2VFK_ATOM": min(r["vs_2VFK_ATOM_mismatches"] for r in alignment_rows if r["species"] == sp),
        }
        for sp in ["Rattus_norvegicus", "Mus_musculus", "Homo_sapiens"]
    }
    report["best_match_per_species"] = best_by_species

    # ------------------------------------------------------------------
    # 5. ORIGINAL PAPER PROVENANCE: GOLD ET AL. (2008) J. MOL. BIOL. 375:1329-1343
    # ------------------------------------------------------------------
    print("\n--- 5. Checking PubMed & Europe PMC Full-Text Metadata for Gold et al. (2008) ---")
    lit_check = {}
    for pmid in ["18082768", "18155726"]:
        try:
            esum = fetch_json(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={pmid}&retmode=json"
            )
            efet = fetch_url(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={pmid}&rettype=abstract&retmode=text"
            )
            epmc = fetch_json(
                f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:{pmid}&format=json&resultType=core"
            )
            epmc_hit = epmc.get("resultList", {}).get("result", [{}])[0]
            pmcid = epmc_hit.get("pmcid")
            fulltext_excerpts = []
            if pmcid:
                ft_text = None
                try:
                    ft_html = fetch_url(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/")
                    ft_text = re.sub(r"<[^>]+>", " ", ft_html)
                    ft_text = re.sub(r"\s+", " ", ft_text)
                except Exception as e:
                    fulltext_excerpts = [f"PMC HTML fetch error: {e}"]
                if ft_text:
                    for sent in re.split(r"(?<=[.!?])\s+", ft_text):
                        sl = sent.lower()
                        if any(k in sl for k in ["rat akap18", "image i.d.", "7315112", "pdb accession codes", "2vfk", "2vfy", "2vfl", "pgex6p1"]):
                            fulltext_excerpts.append(sent.strip()[:450])
            lit_check[f"PMID_{pmid}"] = {
                "title": esum.get("result", {}).get(pmid, {}).get("title"),
                "journal": esum.get("result", {}).get(pmid, {}).get("fulljournalname"),
                "pubdate": esum.get("result", {}).get(pmid, {}).get("pubdate"),
                "pages": esum.get("result", {}).get(pmid, {}).get("pages"),
                "pmcid": pmcid,
                "doi": epmc_hit.get("doi"),
                "abstract_text": efet.strip(),
                "fulltext_species_cloning_excerpts": fulltext_excerpts[:25],
            }
            print(f"  [PMID {pmid}] {lit_check[f'PMID_{pmid}']['title']} | PMCID={pmcid} | excerpts={len(fulltext_excerpts)}")
            for ex in fulltext_excerpts[:8]:
                print("    EXCERPT:", ex[:220])
        except Exception as e:
            lit_check[f"PMID_{pmid}"] = {"error": str(e)}

    report["gold_et_al_2008_literature_check"] = lit_check

    json_path = OUT_DIR / "akap7_ncbi_triple_check.json"
    with open(json_path, "w") as fh:
        json.dump(report, fh, indent=2)

    print(f"\n[DONE] Saved triple-check JSON to {json_path} and isoform table to {csv_path}")


if __name__ == "__main__":
    main()
