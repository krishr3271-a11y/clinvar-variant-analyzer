#!/usr/bin/env bash
# Download the latest ClinVar VCF from NCBI (public domain) into data/.
#   scripts/download_clinvar.sh            GRCh38 (default)
#   scripts/download_clinvar.sh GRCh37
# The file is about 200 MB compressed; the analyzer reads the .gz directly.
set -euo pipefail
cd "$(dirname "$0")/.."

BUILD="${1:-GRCh38}"
case "$BUILD" in
  GRCh38|GRCh37) ;;
  *) echo "usage: $0 [GRCh38|GRCh37]" >&2; exit 2 ;;
esac

BASE="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_${BUILD}"
mkdir -p data
echo "Downloading ClinVar ${BUILD} to data/ ..."
curl -fL --progress-bar -o data/clinvar.vcf.gz     "${BASE}/clinvar.vcf.gz"
curl -fsSL              -o data/clinvar.vcf.gz.md5 "${BASE}/clinvar.vcf.gz.md5"

expected=$(awk '{print $1}' data/clinvar.vcf.gz.md5)
if command -v md5sum >/dev/null; then actual=$(md5sum data/clinvar.vcf.gz | awk '{print $1}')
else actual=$(md5 -q data/clinvar.vcf.gz); fi
if [[ "$expected" != "$actual" ]]; then
  echo "Checksum mismatch: expected $expected, got $actual" >&2
  exit 1
fi
echo "OK: data/clinvar.vcf.gz (checksum verified)"
