# vcf-analyzer: ClinVar variant analysis in Java

[![CI](https://github.com/krishr3271-a11y/clinvar-variant-analyzer/actions/workflows/ci.yml/badge.svg)](https://github.com/krishr3271-a11y/clinvar-variant-analyzer/actions/workflows/ci.yml)
![Java 17+](https://img.shields.io/badge/Java-17%2B-blue)
![License: MIT](https://img.shields.io/badge/License-MIT-green)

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

GitHub shows HTML files as source code. To see a report as a web page, open
[brca_pathogenic.html in the browser](https://htmlpreview.github.io/?https://github.com/krishr3271-a11y/clinvar-variant-analyzer/blob/main/examples/brca_pathogenic.html),
or download the file and open it locally.

## Quick start

The only requirement is a JDK, version 17 or newer (`java -version` to check).
Maven does not need to be installed: the included Maven Wrapper downloads it on first use.

**Option 1: download and run, no build.** Get `vcf-analyzer.jar` from the
[latest release](https://github.com/krishr3271-a11y/clinvar-variant-analyzer/releases/latest), then:

```bash
java -jar vcf-analyzer.jar -i clinvar.vcf.gz -g BRCA1,BRCA2 -s pathogenic,likely_pathogenic --html brca.html
```

**Option 2: build from source.**

```bash
git clone https://github.com/krishr3271-a11y/clinvar-variant-analyzer.git
cd clinvar-variant-analyzer
./mvnw package                   # Windows: mvnw.cmd package
                                 # compiles, runs the 20 tests, writes target/vcf-analyzer.jar
scripts/download_clinvar.sh      # fetch ClinVar GRCh38 into data/ (~200 MB, checksum-verified)
scripts/run_examples.sh          # regenerate everything in examples/
```

To try it without downloading ClinVar, run it on the small test file:

```bash
java -jar target/vcf-analyzer.jar -i src/test/resources/test.vcf --html reports/test.html
```

`./build.sh test` is an alternative build that uses only `javac` (macOS and Linux).

### Graphical interface

Run the jar with no arguments (or double-click `vcf-analyzer.jar`) to open a window instead:

```bash
java -jar target/vcf-analyzer.jar          # or: java -jar target/vcf-analyzer.jar --gui
```

Choose a VCF file, set any filters, pick which reports to write, and press **Run analysis**.
The summary appears in the window, and **Open HTML report** opens the report in your browser.
The window shows the equivalent command line at the top of the results, so a run can be
repeated from a script. The GUI uses Swing, which comes with Java, so it adds no dependencies.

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

Run with no arguments, or with --gui, to open the graphical interface.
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

## Project structure

```
clinvar-variant-analyzer/
├── src/main/java/org/vcfanalyzer/   the tool itself (11 classes, described under "How it works")
├── src/test/java/org/vcfanalyzer/   JUnit 5 unit tests
├── src/test/resources/test.vcf      small synthetic VCF the tests run against
├── examples/                        reports generated from the real ClinVar release
├── scripts/
│   ├── download_clinvar.sh          downloads ClinVar from NCBI into data/ and verifies the checksum
│   └── run_examples.sh              rebuilds every report in examples/
├── data/                            input VCFs go here (not committed: ClinVar is 200 MB)
├── pom.xml                          Maven build: Java version, JUnit dependency, runnable-jar setup
├── mvnw, mvnw.cmd, .mvn/            Maven Wrapper: builds with Maven without installing it
├── build.sh                         alternative build using only javac (macOS/Linux)
├── .github/workflows/ci.yml         GitHub Actions: builds and runs the tests on every push
├── .github/workflows/release.yml    GitHub Actions: publishes a release with the jar when a version tag is pushed
├── .vscode/                         VS Code run configurations, tasks and recommended extensions
├── .gitignore                       keeps build output and large data files out of git
└── LICENSE                          MIT license
```

| Test class | What it checks |
|---|---|
| `VcfReaderTest` | Header and record parsing, gzip input, multi-allelic AF, percent-decoding, rejecting non-VCF input |
| `VariantTypeTest` | SNV / insertion / deletion / MNV / complex / symbolic classification; transitions vs transversions |
| `ClinVarTermsTest` | Compound CLNSIG matching, user-term aliases (`vus`, `conflicting`), review-star mapping |
| `FilterAndStatsTest` | Every filter, every summary statistic against hand-computed values, and an end-to-end run that writes all three reports |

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
| `VcfAnalyzer` / `CliOptions` | Entry point and argument parsing. With no arguments, `VcfAnalyzer` opens the GUI instead. |
| `AnalyzerGui` | Swing window. Turns the form into the same arguments the command line takes and parses them with `CliOptions`, so both behave identically. Runs the analysis on a background thread with a Cancel button. |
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

`./mvnw test` (or `./build.sh test`) runs 20 JUnit 5 tests against a small synthetic VCF in
[`src/test/resources/test.vcf`](src/test/resources/test.vcf), written to cover the edge
cases: compound CLNSIG values, multi-gene GENEINFO, multi-allelic sites with per-allele AF,
symbolic alleles, `chr` prefixes, gzip input and a malformed line. GitHub Actions runs them
on every push.

## Releases

Pushing a version tag publishes a GitHub release with the runnable jar attached. The tag
must match the `<version>` in `pom.xml`:

```bash
git tag v1.0.0
git push origin v1.0.0
```

For a later release, change the version in `pom.xml` first (for example to `1.1.0`), commit,
then tag `v1.1.0`.

## Data

ClinVar data is from NCBI and is in the public domain:
Landrum MJ et al. *ClinVar: improvements to accessing data.* Nucleic Acids Res. 2020;48(D1):D835–D844.
https://www.ncbi.nlm.nih.gov/clinvar/

## License

MIT (see [LICENSE](LICENSE)).
