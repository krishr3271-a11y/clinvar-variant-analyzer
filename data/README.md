# data/

Input VCFs go here. They are not committed (see `.gitignore`).

```bash
scripts/download_clinvar.sh          # ClinVar GRCh38 -> data/clinvar.vcf.gz
scripts/download_clinvar.sh GRCh37   # or the GRCh37 build
```

ClinVar is distributed by NCBI and is in the public domain:
https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/

1000 Genomes VCFs also work, e.g. one chromosome from
https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/
