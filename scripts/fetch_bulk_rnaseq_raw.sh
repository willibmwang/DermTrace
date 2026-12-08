#!/usr/bin/env bash
# Download the three public expression tables that
# keloidbench/scripts/preprocess_bulk_rnaseq.py reads, and verify their SHA-256.
#
#   bash scripts/fetch_bulk_rnaseq_raw.sh            # into data/raw/bulk_rnaseq/
#   bash scripts/fetch_bulk_rnaseq_raw.sh /some/dir  # into another folder
#
# Files that are already present with the right checksum are left alone.
# See data/raw/bulk_rnaseq/README.md for what each file is.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="${1:-$REPO_ROOT/data/raw/bulk_rnaseq}"
mkdir -p "$DEST"

sha256() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  else
    shasum -a 256 "$1" | awk '{print $1}'
  fi
}

# fetch <name to save as> <expected sha256> <url>
fetch() {
  local name="$1" want="$2" url="$3"
  local out="$DEST/$name"
  if [[ -f "$out" && "$(sha256 "$out")" == "$want" ]]; then
    echo "present      $name"
    return
  fi
  echo "downloading  $name"
  curl -fL --retry 3 --silent --show-error -o "$out.part" "$url"
  local got
  got="$(sha256 "$out.part")"
  if [[ "$got" != "$want" ]]; then
    rm -f "$out.part"
    echo "checksum mismatch for $name" >&2
    echo "  expected $want" >&2
    echo "  got      $got" >&2
    exit 1
  fi
  mv "$out.part" "$out"
  echo "verified     $name"
}

fetch "GSE158395_exp_fin_geo.csv.gz" \
  "6da26c9cca3c81e051bb8f174774778e3bb49142227f836a185ee8c00507248e" \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158395/suppl/GSE158395_exp_fin_geo.csv.gz"

fetch "GSE188952_Processed_FPKM.tsv.gz" \
  "1a69acdb36a862c111dde5e0babeaabfc73f4f419fed90e9a54d1de9873f9a33" \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE188nnn/GSE188952/suppl/GSE188952_Processed_FPKM.tsv.gz"

# Zenodo names this file Keloid_vs_Normal_skin-25-count-2.txt; the preprocessing
# script expects it under the name below.
fetch "Sun et al Burns.txt" \
  "b111f25c6c41083b9add467fc424c9bb915d88abd763911dbbbc1c52db9636fe" \
  "https://zenodo.org/records/13292798/files/Keloid_vs_Normal_skin-25-count-2.txt?download=1"

echo "All three files are in $DEST"
