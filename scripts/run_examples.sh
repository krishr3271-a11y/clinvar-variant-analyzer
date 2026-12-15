#!/usr/bin/env bash
# Regenerate the example reports in examples/ from data/clinvar.vcf.gz.
set -euo pipefail
cd "$(dirname "$0")/.."

[[ -f target/vcf-analyzer.jar ]] || ./build.sh
[[ -f data/clinvar.vcf.gz ]] || scripts/download_clinvar.sh

run() { java -Xmx1g -jar target/vcf-analyzer.jar -i data/clinvar.vcf.gz "$@"; }

# 1. The headline question: pathogenic / likely pathogenic variants in BRCA1 and BRCA2
run -g BRCA1,BRCA2 -s pathogenic,likely_pathogenic \
    --csv examples/brca_pathogenic.csv \
    --html examples/brca_pathogenic.html \
    --stats-csv examples/brca_pathogenic_stats.csv

# 2. Hereditary cancer panel, high-confidence (expert panel or better) pathogenic calls
run -g BRCA1,BRCA2,TP53,PALB2,ATM,CHEK2,MLH1,MSH2,MSH6,PMS2,APC,PTEN,CDH1,STK11 \
    -s pathogenic,likely_pathogenic --min-stars 3 \
    --title "Expert-reviewed pathogenic variants, hereditary cancer genes" \
    --html examples/cancer_panel_expert_reviewed.html \
    --stats-csv examples/cancer_panel_expert_reviewed_stats.csv

# 3. Whole-file summary, no filters (stats only)
run --title "All ClinVar records" \
    --html examples/clinvar_overview.html --max-html-rows 500 \
    --stats-csv examples/clinvar_overview_stats.csv
