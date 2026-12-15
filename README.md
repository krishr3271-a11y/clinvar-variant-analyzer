# vcf-analyzer: ClinVar variant analysis in Java

A command-line tool that streams a VCF file (ClinVar, 1000 Genomes, or any VCF 4.x),
filters variants by gene, clinical significance, review status, quality, region, type and
allele frequency, computes summary statistics, and writes CSV and HTML reports.

**Example question:** *Which variants in BRCA1 and BRCA2 does ClinVar classify as pathogenic,
and what kinds of variants are they?*

```bash
java -jar target/vcf-analyzer.jar -i data/clinvar.vcf.gz \
     -g BRCA1,BRCA2 -s pathogenic,likely_pathogenic \
     --csv examples/brca_pathogenic.csv --html examples/brca_pathogenic.html
```

It processes the full ClinVar release (4.6 million records, 200 MB gzipped) in about
6 seconds with a 1 GB heap, and needs no dependencies beyond a JDK.

## Results on real data

From the ClinVar GRCh38 release dated 2026-12-08 (`examples/`):

| | BRCA1 + BRCA2, pathogenic / likely pathogenic |
|---|---|
| Records | **9,850** of 4,621,994 |
| Indels vs SNVs | 7,430 indels (75%) · 2,374 SNVs (24%) |
| Top consequences | frameshift 6,588 · nonsense 2,236 · splice donor/acceptor 747 · missense 376 |
| Review status | 5,016 (51%) reviewed by an expert panel (3★) |
| Ti/Tv (SNVs) | **0.35** |
| Allele frequency | 98.5% have no population AF; the rest are < 0.1% |

What the numbers show:

- **Pathogenic BRCA variants are mostly loss of function.** Three quarters are indels, and
  most of those are frameshifts. Missense variants are rare among pathogenic calls because
  their effect on BRCA1/2 function is hard to prove, so most of them stay VUS.
- **Ti/Tv is low (0.35) for a reason.** Neutral variation runs at about 2.0–2.1 (whole
  genome) or about 3.0 (exome), because transitions such as C>T at CpG sites are common. Of
  the 1,755 transversions here, C>A, G>T, T>A and A>T dominate: these are the changes that
  turn codons into stop codons (TAA, TAG, TGA). Selecting for pathogenicity selects for
  nonsense mutations, which pushes Ti/Tv down. Across all of ClinVar the ratio is 1.68.
- **Pathogenic variants are rare.** None reaches 0.1% population frequency, as expected for
  high-penetrance cancer-risk alleles under purifying selection.

| Report | What it shows |
|---|---|
| [`brca_pathogenic.html`](examples/brca_pathogenic.html) | The BRCA question above: stats plus a searchable, sortable table (first 2,000 rows) |
| [`brca_pathogenic.csv`](examples/brca_pathogenic.csv) | All 9,850 variants, one row per allele |
| [`cancer_panel_expert_reviewed.html`](examples/cancer_panel_expert_reviewed.html) | 14 hereditary-cancer genes, pathogenic calls with ≥ 3★ review (6,784 records) |
| [`clinvar_overview.html`](examples/clinvar_overview.html) | Whole-file summary: 4.6 M records, 93% SNVs, Ti/Tv 1.68 |

GitHub shows HTML files as source. To view a report, download it, or open it in VS Code
with the Live Preview extension, or use the `htmlpreview.github.io` link for your repo.

## Quick start

Requirements: JDK 17 or newer. Maven is optional.

```bash
./build.sh test                  # build target/vcf-analyzer.jar and run the unit tests
scripts/download_clinvar.sh      # fetch ClinVar GRCh38 into data/ (~200 MB, checksum-verified)
scripts/run_examples.sh          # regenerate everything in examples/
```

With Maven: `mvn package` builds the same `target/vcf-analyzer.jar` and runs the tests.

## Usage

```
java -jar target/vcf-analyzer.jar --input FILE [filters] [outputs]

Input:
  -i, --input FILE         VCF or VCF.gz file ('-' reads standard input)

Filters (all optional; a record must pass every filter given):
  -g, --gene LIST          gene symbols, e.g. BRCA1,BRCA2 (ClinVar GENEINFO)
  -s, --significance LIST  clinical significance terms, e.g. pathogenic,likely_pathogenic
                           also: benign, likely_benign, vus, conflicting, drug_response
      --min-stars N        minimum ClinVar review stars (0-4)
      --min-qual N         minimum QUAL (records with QUAL '.' are dropped)
      --pass-only          keep only FILTER=PASS records
      --chrom LIST         chromosomes, e.g. 17,13 ('chr' prefix optional)
      --region CHR:S-E     genomic region, e.g. 17:43044295-43125483 (1-based, inclusive)
  -t, --type LIST          snv, insertion, deletion, indel, mnv, complex, symbolic
      --max-af X           keep variants with AF <= X (variants without AF are kept)

Allele frequency:
      --af-field LIST      INFO fields to read AF from, first present wins
                           (default: AF,AF_EXAC,AF_TGP,AF_ESP)

Outputs:
      --csv FILE           one row per filtered variant allele
      --html FILE          self-contained HTML report with stats and variant table
      --stats-csv FILE     summary statistics as metric,category,value rows
      --title TEXT         report title (default: built from the filters)
      --max-html-rows N    variant rows shown in the HTML table (default 2000)
      --top N              rows in 'top genes' and similar tables (default 15)
```

More examples:

```bash
# Rare missense VUS in TP53
java -jar target/vcf-analyzer.jar -i data/clinvar.vcf.gz -g TP53 -s vus -t snv --max-af 0.001 \
     --csv reports/tp53_vus.csv

# Everything in a region of a 1000 Genomes file, high-quality PASS calls only
java -jar target/vcf-analyzer.jar -i data/1kg_chr17.vcf.gz --region chr17:43044295-43125483 \
     --pass-only --min-qual 30 --html reports/brca1_region_1kg.html

# Read from a pipe
zcat data/clinvar.vcf.gz | java -jar target/vcf-analyzer.jar -i - -g CFTR -s pathogenic
```

## How it works

```
VcfReader ──► VariantFilter ──► SummaryStats ──► console summary
 (stream)      (predicates)        │             HtmlReportWriter
                                   └───────────► CsvReportWriter (streamed)
```

| Class | Role |
|---|---|
| `VcfReader` | Streams plain or gzip/bgzip VCF (detected by magic bytes). Parses only the 8 fixed columns, so files with thousands of genotype columns stay fast. Decodes INFO percent-encoding. Skips malformed lines with a warning instead of aborting. |
| `Variant` | Immutable record of one line, with accessors for ClinVar fields (GENEINFO, CLNSIG, CLNREVSTAT, CLNDN, MC, RS) and per-allele AF. |
| `VariantType` | Classifies each REF/ALT pair as SNV, insertion, deletion, MNV, complex, symbolic (`<DEL>`, breakends) or no-ALT. Classifies transitions and transversions. |
| `ClinVarTerms` | Splits compound CLNSIG values (`Pathogenic/Likely_pathogenic\|risk_factor`) into terms. Maps CLNREVSTAT to ClinVar's 0–4 gold stars. |
| `VariantFilter` | Combines the active filters into one predicate, with cheap positional checks first. |
| `SummaryStats` | Counts in a single pass, so memory use stays constant: type counts, Ti/Tv, the 12 substitution classes, AF bins, significance, genes, consequences, review stars, chromosomes. |
| `CsvReportWriter` / `HtmlReportWriter` | RFC 4180 CSV. The HTML is self-contained (no external assets) with light and dark themes, row search and column sorting. |

### Definitions

- **Variant type** is computed from the alleles, not taken from ClinVar's `CLNVC`, so it
  works the same on any VCF. Indels assume VCF left-padding (`REF=T, ALT=TA` is a 1 bp
  insertion).
- **Ti/Tv** counts only biallelic-base SNVs (A/C/G/T). Transitions are A↔G and C↔T.
- **Allele frequency** comes from the first INFO field present in `--af-field`. For ClinVar
  these are `AF_EXAC` (ExAC), `AF_TGP` (1000 Genomes) and `AF_ESP` (Exome Sequencing
  Project). Bins: < 0.01%, 0.01–0.1%, 0.1–1%, 1–5%, 5–50%, ≥ 50%, and missing.
- **Significance matching is by term.** `-s pathogenic` matches `Pathogenic` and
  `Pathogenic/Likely_pathogenic`, but not `Likely_pathogenic` or
  `Conflicting_classifications_of_pathogenicity`. Pass `pathogenic,likely_pathogenic` to
  get the usual P/LP set.
- **Review stars:** practice guideline 4, expert panel 3, multiple submitters without
  conflicts 2, single submitter or conflicting 1, no assertion criteria 0.
- **Record vs allele counts:** gene, significance and consequence counts are per VCF line.
  Type, Ti/Tv and AF counts are per ALT allele.

### Limits

- ClinVar leaves QUAL and FILTER empty (`.`), so `--min-qual` and `--pass-only` remove
  every ClinVar record. They are meant for call sets such as 1000 Genomes.
- About 243,000 ClinVar records (5%) have no germline classification (`CLNSIG` is
  absent). They are counted as *Not reported*. Of these, 1,862 carry only somatic or
  oncogenicity classifications (`ONC`/`SCI` fields), which this tool does not read.
- Only gene annotation that is already in the file is used (GENEINFO, GENE). For an
  unannotated VCF, filter by `--region` instead.
- The output describes the submitted classifications. It is not a clinical interpretation.

## Tests

`./build.sh test` (or `mvn test`) runs 20 JUnit 5 tests against a small synthetic VCF in
[`src/test/resources/test.vcf`](src/test/resources/test.vcf), written to cover the edge
cases: compound CLNSIG values, multi-gene GENEINFO, multi-allelic sites with per-allele AF,
symbolic alleles, `chr` prefixes, gzip input and a malformed line. GitHub Actions runs them
on every push.

## Data

ClinVar data is from NCBI and is in the public domain:
Landrum MJ et al. *ClinVar: improvements to accessing data.* Nucleic Acids Res. 2020;48(D1):D835–D844.
https://www.ncbi.nlm.nih.gov/clinvar/

## License

MIT (see [LICENSE](LICENSE)).
