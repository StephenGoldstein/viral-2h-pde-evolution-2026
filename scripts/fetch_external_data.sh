#!/usr/bin/env bash
# =============================================================================
# scripts/fetch_external_data.sh
#
# Idempotent fetcher for all pinned public external structures required to
# replay Workstream 4 (scripts/ws4_01_motif_coevolution.py,
# scripts/ws4_02_motif_3d_audit.py) and the Figure 5 PyMOL structural renderer
# (scripts/pub_05_pymol_fig5.py) from a clean git checkout.
#
# Fetches:
#   - 11 pinned RCSB PDB/mmCIF entries:
#       5JJ2, 2VFK, 2VFY, 4Z5V, 4RPT, 5AF2, 4YE2, 6O6B, 4H7W, 1WOJ, 7T26
#   - 2 pinned AlphaFold Protein Structure Database (AFDB) models:
#       Q9P0M2 (Human AKAP7 FL), P53314 (S. cerevisiae CPD1)
#   - Derives single-chain A protein-only 4RPT_RVA_VP3.pdb from 4RPT_raw.pdb
#
# Note: Large custom AlphaFold 3 five-model ensembles (166 MB) and IQ-TREE 3
# raw intermediates (488 MB) are distributed separately via the Zenodo archive
# (~715 MB total raw results/).
#
# Usage:
#   bash scripts/fetch_external_data.sh [--dest DIR] [--force]
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEST_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dest)
      DEST_ROOT="$2"
      shift 2
      ;;
    --force)
      FORCE=1
      shift
      ;;
    -h|--help)
      sed -n '2,25p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      exit 1
      ;;
  esac
done

mkdir -p \
  "${DEST_ROOT}/results/ws3_structures/pdb_refs" \
  "${DEST_ROOT}/results/ws4_motif_coevolution/struct/pdb_downloads" \
  "${DEST_ROOT}/results/ws4_motif_coevolution/seq/outgroup_pdbs"

fetch_url() {
  local url="$1"
  local dest="$2"
  local fallback_url="${3:-}"

  if [[ "${FORCE}" -eq 0 && -s "${dest}" ]]; then
    echo "  [SKIP] ${dest#${DEST_ROOT}/} (already exists)"
    return 0
  fi

  local tmp="${dest}.part"
  local ua="Mozilla/5.0 (compatible; viral-2h-pde-reanalysis/1.0)"
  if curl -fsSL -A "${ua}" --retry 3 --retry-delay 2 -o "${tmp}" "${url}"; then
    mv "${tmp}" "${dest}"
    echo "  [GET ] ${dest#${DEST_ROOT}/} <- ${url}"
    return 0
  fi

  rm -f "${tmp}"
  if [[ -n "${fallback_url}" ]]; then
    if curl -fsSL -A "${ua}" --retry 3 --retry-delay 2 -o "${tmp}" "${fallback_url}"; then
      mv "${tmp}" "${dest}"
      echo "  [GET ] ${dest#${DEST_ROOT}/} <- ${fallback_url}"
      return 0
    fi
    rm -f "${tmp}"
  fi

  echo "  [FAIL] Could not download ${url}" >&2
  return 1
}

copy_if_needed() {
  local src="$1"
  local dest="$2"
  if [[ "${FORCE}" -eq 0 && -s "${dest}" ]]; then
    echo "  [SKIP] ${dest#${DEST_ROOT}/} (already exists)"
    return 0
  fi
  cp "${src}" "${dest}"
  echo "  [COPY] ${dest#${DEST_ROOT}/} <- ${src#${DEST_ROOT}/}"
}

extract_chain_a_pdb() {
  local src="$1"
  local dest="$2"
  if [[ "${FORCE}" -eq 0 && -s "${dest}" ]]; then
    echo "  [SKIP] ${dest#${DEST_ROOT}/} (already exists)"
    return 0
  fi
  awk '
    BEGIN { }
    /^ATOM  / || (/^HETATM/ && substr($0, 18, 3) == "MSE") {
      ch = substr($0, 22, 1)
      alt = substr($0, 17, 1)
      if (ch == "A" && (alt == " " || alt == "A" || alt == "1")) {
        key = substr($0, 23, 5) "|" substr($0, 13, 4)
        if (!(key in seen)) {
          seen[key] = 1
          line = $0
          if (substr(line, 1, 6) == "HETATM" && substr(line, 18, 3) == "MSE") {
            line = "ATOM  " substr(line, 7, 11) "MET" substr(line, 21)
          }
          if (alt != " ") {
            line = substr(line, 1, 16) " " substr(line, 18)
          }
          print line
        }
      }
    }
    END { print "END" }
  ' "${src}" > "${dest}"
  echo "  [MAKE] ${dest#${DEST_ROOT}/} (chain A protein-only extract)"
}

sha256_of() {
  if command -v shasum >/dev/null 2>&1; then
    shasum -a 256 "$1" | awk '{print substr($1, 1, 16)}'
  elif command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print substr($1, 1, 16)}'
  else
    echo "n/a"
  fi
}

echo "=== Fetching pinned RCSB PDB/mmCIF structures into ${DEST_ROOT} ==="
PDB_REFS="${DEST_ROOT}/results/ws3_structures/pdb_refs"
WS4_DL="${DEST_ROOT}/results/ws4_motif_coevolution/struct/pdb_downloads"
OUT_PDBS="${DEST_ROOT}/results/ws4_motif_coevolution/seq/outgroup_pdbs"

# Core WS3 / WS4 crystal & cryo-EM references (11 pinned RCSB entries)
fetch_url "https://files.rcsb.org/download/5JJ2.pdb" "${PDB_REFS}/5JJ2_raw.pdb"
fetch_url "https://files.rcsb.org/download/2VFK.pdb" "${PDB_REFS}/2VFK_raw.pdb"
fetch_url "https://files.rcsb.org/download/2VFY.pdb" "${PDB_REFS}/2VFY_raw.pdb"
fetch_url "https://files.rcsb.org/download/4Z5V.pdb" "${PDB_REFS}/4Z5V_raw.pdb"
fetch_url "https://files.rcsb.org/download/4RPT.pdb" "${PDB_REFS}/4RPT_raw.pdb"
fetch_url "https://files.rcsb.org/download/5AF2.pdb" "${PDB_REFS}/5AF2_raw.pdb"
fetch_url "https://files.rcsb.org/download/4YE2.cif" "${PDB_REFS}/4YE2_raw.cif"

extract_chain_a_pdb "${PDB_REFS}/4RPT_raw.pdb" "${PDB_REFS}/4RPT_RVA_VP3.pdb"

# WS4 struct/pdb_downloads copies & mmCIFs (4RPT, 5AF2, 6O6B)
copy_if_needed "${PDB_REFS}/4RPT_raw.pdb" "${WS4_DL}/4RPT.pdb"
fetch_url "https://files.rcsb.org/download/4RPT.cif" "${WS4_DL}/4RPT.cif"
copy_if_needed "${PDB_REFS}/5AF2_raw.pdb" "${WS4_DL}/5AF2.pdb"
fetch_url "https://files.rcsb.org/download/5AF2.cif" "${WS4_DL}/5AF2.cif"
fetch_url "https://files.rcsb.org/download/6O6B.pdb" "${WS4_DL}/6O6B.pdb"
fetch_url "https://files.rcsb.org/download/6O6B.cif" "${WS4_DL}/6O6B.cif"

# WS4 superfamily outgroup structures (4H7W, 1WOJ, 7T26)
fetch_url "https://files.rcsb.org/download/4H7W.pdb" "${OUT_PDBS}/4H7W_human_USB1.pdb"
fetch_url "https://files.rcsb.org/download/1WOJ.pdb" "${OUT_PDBS}/1WOJ_human_CNPase.pdb"
fetch_url "https://files.rcsb.org/download/7T26.pdb" "${OUT_PDBS}/7T26_phage_Acb1.pdb"

echo "=== Fetching pinned AlphaFold DB models (2 entries) ==="
fetch_url \
  "https://alphafold.ebi.ac.uk/files/AF-Q9P0M2-F1-model_v6.pdb" \
  "${PDB_REFS}/AF_Q9P0M2_Human_AKAP7_FL.pdb" \
  "https://alphafold.ebi.ac.uk/files/AF-Q9P0M2-F1-model_v4.pdb"
fetch_url \
  "https://alphafold.ebi.ac.uk/files/AF-P53314-F1-model_v6.pdb" \
  "${OUT_PDBS}/AF_P53314_yeast_CPD1.pdb" \
  "https://alphafold.ebi.ac.uk/files/AF-P53314-F1-model_v4.pdb"

echo ""
echo "=== Verification Summary (SHA256 prefix & byte size) ==="
EXPECTED=(
  "${PDB_REFS}/5JJ2_raw.pdb"
  "${PDB_REFS}/2VFK_raw.pdb"
  "${PDB_REFS}/2VFY_raw.pdb"
  "${PDB_REFS}/4Z5V_raw.pdb"
  "${PDB_REFS}/4RPT_raw.pdb"
  "${PDB_REFS}/4RPT_RVA_VP3.pdb"
  "${PDB_REFS}/5AF2_raw.pdb"
  "${PDB_REFS}/4YE2_raw.cif"
  "${PDB_REFS}/AF_Q9P0M2_Human_AKAP7_FL.pdb"
  "${WS4_DL}/4RPT.pdb"
  "${WS4_DL}/4RPT.cif"
  "${WS4_DL}/5AF2.pdb"
  "${WS4_DL}/5AF2.cif"
  "${WS4_DL}/6O6B.pdb"
  "${WS4_DL}/6O6B.cif"
  "${OUT_PDBS}/4H7W_human_USB1.pdb"
  "${OUT_PDBS}/1WOJ_human_CNPase.pdb"
  "${OUT_PDBS}/7T26_phage_Acb1.pdb"
  "${OUT_PDBS}/AF_P53314_yeast_CPD1.pdb"
)

TOTAL_BYTES=0
for f in "${EXPECTED[@]}"; do
  if [[ ! -s "${f}" ]]; then
    echo "  [MISSING] ${f#${DEST_ROOT}/}" >&2
    exit 1
  fi
  sz=$(wc -c < "${f}" | tr -d ' ')
  TOTAL_BYTES=$((TOTAL_BYTES + sz))
  printf "  %-64s %10d bytes  sha256=%s\n" "${f#${DEST_ROOT}/}" "${sz}" "$(sha256_of "${f}")"
done

printf "\nOK: %d external structure files verified (%d bytes total).\n" "${#EXPECTED[@]}" "${TOTAL_BYTES}"
echo "Next steps:"
echo "  - Replay WS4 sequence audit:             python scripts/ws4_01_motif_coevolution.py"
echo "  - Replay WS4 experimental + AF2 3D audit: python scripts/ws4_02_motif_3d_audit.py --experimental-only"
echo "  - Re-render Figure 5 PyMOL panels:        python scripts/pub_05_pymol_fig5.py"
echo "  - For full 23-ensemble AF3 replay, unpack raw AF3 archives from the Zenodo deposit."
