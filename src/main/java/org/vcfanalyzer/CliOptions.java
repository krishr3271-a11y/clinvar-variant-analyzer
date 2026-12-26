package org.vcfanalyzer;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.EnumSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Set;

/** Command-line options. Hand-rolled so the tool has no runtime dependencies. */
public final class CliOptions {

    public static final List<String> DEFAULT_AF_FIELDS = List.of("AF", "AF_EXAC", "AF_TGP", "AF_ESP");

    public static final String USAGE = String.join("\n",
            "Usage: java -jar vcf-analyzer.jar --input FILE [filters] [outputs]",
            "",
            "Reads a VCF (plain or .gz), filters records, prints summary statistics,",
            "and optionally writes CSV and HTML reports.",
            "",
            "Input:",
            "  -i, --input FILE         VCF or VCF.gz file ('-' reads standard input)",
            "",
            "Filters (all optional; a record must pass every filter given):",
            "  -g, --gene LIST          gene symbols, e.g. BRCA1,BRCA2 (ClinVar GENEINFO)",
            "  -s, --significance LIST  clinical significance terms, e.g. pathogenic,likely_pathogenic",
            "                           also: benign, likely_benign, vus, conflicting, drug_response",
            "      --min-stars N        minimum ClinVar review stars (0-4)",
            "      --min-qual N         minimum QUAL (records with QUAL '.' are dropped)",
            "      --pass-only          keep only FILTER=PASS records",
            "      --chrom LIST         chromosomes, e.g. 17,13 ('chr' prefix optional)",
            "      --region CHR:S-E     genomic region, e.g. 17:43044295-43125483 (1-based, inclusive)",
            "  -t, --type LIST          snv, insertion, deletion, indel, mnv, complex, symbolic",
            "      --max-af X           keep variants with AF <= X (variants without AF are kept)",
            "",
            "Allele frequency:",
            "      --af-field LIST      INFO fields to read AF from, first present wins",
            "                           (default: AF,AF_EXAC,AF_TGP,AF_ESP)",
            "",
            "Outputs:",
            "      --csv FILE           one row per filtered variant allele",
            "      --html FILE          self-contained HTML report with stats and variant table",
            "      --stats-csv FILE     summary statistics as metric,category,value rows",
            "      --title TEXT         report title (default: built from the filters)",
            "      --max-html-rows N    variant rows shown in the HTML table (default 2000)",
            "      --top N              rows in 'top genes' and similar tables (default 15)",
            "",
            "Run with no arguments, or with --gui, to open the graphical interface.",
            "  -h, --help               show this help");

    Path input;
    boolean readStdin;
    Set<String> genes = new LinkedHashSet<>();
    Set<String> significance = new LinkedHashSet<>();
    Integer minStars;
    Double minQual;
    boolean passOnly;
    Set<String> chroms = new LinkedHashSet<>();
    Region region;
    Set<VariantType> types = EnumSet.noneOf(VariantType.class);
    Double maxAf;
    List<String> afFields = DEFAULT_AF_FIELDS;
    Path csv;
    Path html;
    Path statsCsv;
    String title;
    int maxHtmlRows = 2000;
    int top = 15;
    boolean help;

    /** A 1-based, inclusive genomic interval. */
    public record Region(String chrom, long start, long end) {
        static Region parse(String s) {
            int colon = s.lastIndexOf(':');
            int dash = s.indexOf('-', colon + 1);
            if (colon <= 0 || dash < 0) {
                throw new IllegalArgumentException("--region must look like CHR:START-END, got " + s);
            }
            String chrom = Variant.normalizeChrom(s.substring(0, colon));
            long start = Long.parseLong(s.substring(colon + 1, dash).replace(",", ""));
            long end = Long.parseLong(s.substring(dash + 1).replace(",", ""));
            if (end < start) {
                throw new IllegalArgumentException("--region end is before start: " + s);
            }
            return new Region(chrom, start, end);
        }

        @Override
        public String toString() {
            return chrom + ":" + start + "-" + end;
        }
    }

    public static CliOptions parse(String[] args) {
        CliOptions o = new CliOptions();
        for (int i = 0; i < args.length; i++) {
            String arg = args[i];
            String value = null;
            int eq = arg.indexOf('=');
            if (arg.startsWith("--") && eq > 0) {
                value = arg.substring(eq + 1);
                arg = arg.substring(0, eq);
            }
            switch (arg) {
                case "-h", "--help" -> o.help = true;
                case "--pass-only" -> o.passOnly = true;
                default -> {
                    if (value == null) {
                        if (i + 1 >= args.length) {
                            throw new IllegalArgumentException("Missing value for " + arg);
                        }
                        value = args[++i];
                    }
                    o.set(arg, value);
                }
            }
        }
        if (!o.help && o.input == null && !o.readStdin) {
            throw new IllegalArgumentException("--input is required");
        }
        return o;
    }

    private void set(String name, String value) {
        switch (name) {
            case "-i", "--input" -> {
                if ("-".equals(value)) {
                    readStdin = true;
                } else {
                    input = Path.of(value);
                }
            }
            case "-g", "--gene" -> splitList(value).forEach(g -> genes.add(g.toUpperCase(Locale.ROOT)));
            case "-s", "--significance" ->
                    splitList(value).forEach(s -> significance.add(ClinVarTerms.normalizeRequestedTerm(s)));
            case "--min-stars" -> {
                minStars = Integer.parseInt(value);
                if (minStars < 0 || minStars > 4) {
                    throw new IllegalArgumentException("--min-stars must be 0-4");
                }
            }
            case "--min-qual" -> minQual = Double.parseDouble(value);
            case "--chrom" -> splitList(value).forEach(c -> chroms.add(Variant.normalizeChrom(c)));
            case "--region" -> region = Region.parse(value);
            case "-t", "--type" -> {
                for (String t : splitList(value)) {
                    if ("indel".equalsIgnoreCase(t)) {
                        types.addAll(EnumSet.of(VariantType.INSERTION, VariantType.DELETION, VariantType.COMPLEX));
                    } else {
                        types.add(VariantType.parse(t));
                    }
                }
            }
            case "--max-af" -> maxAf = Double.parseDouble(value);
            case "--af-field" -> afFields = splitList(value);
            case "--csv" -> csv = Path.of(value);
            case "--html" -> html = Path.of(value);
            case "--stats-csv" -> statsCsv = Path.of(value);
            case "--title" -> title = value;
            case "--max-html-rows" -> maxHtmlRows = Integer.parseInt(value);
            case "--top" -> top = Integer.parseInt(value);
            default -> throw new IllegalArgumentException("Unknown option: " + name);
        }
    }

    private static List<String> splitList(String value) {
        List<String> out = new ArrayList<>();
        for (String part : value.split(",")) {
            String p = part.trim();
            if (!p.isEmpty()) {
                out.add(p);
            }
        }
        return out;
    }

    /** Human-readable list of the active filters, for report headers. */
    public List<String> describeFilters() {
        List<String> d = new ArrayList<>();
        if (!genes.isEmpty()) {
            d.add("Gene: " + String.join(", ", genes));
        }
        if (!significance.isEmpty()) {
            d.add("Clinical significance: " + String.join(", ", significance));
        }
        if (minStars != null) {
            d.add("Review stars ≥ " + minStars);
        }
        if (minQual != null) {
            d.add("QUAL ≥ " + minQual);
        }
        if (passOnly) {
            d.add("FILTER = PASS");
        }
        if (!chroms.isEmpty()) {
            d.add("Chromosome: " + String.join(", ", chroms));
        }
        if (region != null) {
            d.add("Region: " + region);
        }
        if (!types.isEmpty()) {
            List<String> names = new ArrayList<>();
            types.forEach(t -> names.add(t.label()));
            d.add("Type: " + String.join(", ", names));
        }
        if (maxAf != null) {
            d.add("AF ≤ " + maxAf);
        }
        return d;
    }

    /** Default report title, e.g. "Pathogenic variants in BRCA1, BRCA2". */
    public String effectiveTitle() {
        if (title != null) {
            return title;
        }
        StringBuilder sb = new StringBuilder();
        if (significance.isEmpty()) {
            sb.append("Variants");
        } else {
            List<String> pretty = new ArrayList<>();
            for (String s : significance) {
                pretty.add(s.replace('_', ' '));
            }
            String joined = String.join(" / ", pretty);
            sb.append(Character.toUpperCase(joined.charAt(0))).append(joined.substring(1)).append(" variants");
        }
        if (!genes.isEmpty()) {
            sb.append(" in ").append(String.join(", ", genes));
        } else if (region != null) {
            sb.append(" in ").append(region);
        }
        return sb.toString();
    }
}
