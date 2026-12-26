package org.vcfanalyzer;

import java.awt.GraphicsEnvironment;
import java.io.IOException;
import java.io.InterruptedIOException;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Entry point: stream a VCF, filter it, accumulate statistics, write reports.
 *
 * <pre>
 * java -jar vcf-analyzer.jar -i clinvar.vcf.gz -g BRCA1,BRCA2 -s pathogenic,likely_pathogenic \
 *      --csv reports/brca.csv --html reports/brca.html
 * </pre>
 *
 * With no arguments (or {@code --gui}) it opens the graphical interface, {@link AnalyzerGui}.
 */
public final class VcfAnalyzer {

    private static final long PROGRESS_EVERY = 1_000_000;
    private static final long CANCEL_CHECK_EVERY = 10_000;

    private VcfAnalyzer() {
    }

    public static void main(String[] args) {
        boolean guiRequested = args.length == 1 && "--gui".equals(args[0]);
        if ((args.length == 0 || guiRequested) && !GraphicsEnvironment.isHeadless()) {
            AnalyzerGui.launch();
            return;
        }
        if (guiRequested) {
            System.err.println("error: --gui needs a display; this Java runs headless");
            System.exit(2);
            return;
        }
        CliOptions o;
        try {
            o = CliOptions.parse(args);
        } catch (IllegalArgumentException e) {
            System.err.println("error: " + e.getMessage());
            System.err.println();
            System.err.println(CliOptions.USAGE);
            System.exit(2);
            return;
        }
        if (o.help) {
            System.out.println(CliOptions.USAGE);
            return;
        }
        try {
            run(o, System.out);
        } catch (IOException e) {
            System.err.println("error: " + e.getMessage());
            System.exit(1);
        }
    }

    static void run(CliOptions o, PrintStream out) throws IOException {
        run(o, out, System.err);
    }

    /**
     * Runs one analysis. Results go to {@code out}, progress lines to {@code progress}.
     * Interrupting the calling thread stops the scan with an {@link InterruptedIOException};
     * the GUI uses this for its Cancel button.
     */
    static void run(CliOptions o, PrintStream out, PrintStream progress) throws IOException {
        long started = System.nanoTime();
        VariantFilter filter = VariantFilter.from(o);
        SummaryStats stats = new SummaryStats(o.afFields);
        List<Variant> htmlRows = new ArrayList<>();
        long scanned = 0;
        long matched = 0;
        long malformed;
        Map<String, String> meta;
        String inputName = o.readStdin ? "standard input" : o.input.getFileName().toString();

        try (VcfReader reader = o.readStdin ? new VcfReader(System.in) : new VcfReader(o.input);
             CsvReportWriter csv = o.csv == null ? null : new CsvReportWriter(o.csv, o.afFields)) {
            meta = reader.meta();
            Variant v;
            while ((v = reader.next()) != null) {
                scanned++;
                if (scanned % CANCEL_CHECK_EVERY == 0 && Thread.currentThread().isInterrupted()) {
                    throw new InterruptedIOException("cancelled after " + scanned + " records");
                }
                if (scanned % PROGRESS_EVERY == 0) {
                    progress.printf(Locale.ROOT, "  ... %,d records scanned, %,d matched%n", scanned, matched);
                }
                if (!filter.test(v)) {
                    continue;
                }
                matched++;
                stats.add(v);
                if (csv != null) {
                    csv.write(v);
                }
                if (o.html != null && htmlRows.size() < o.maxHtmlRows) {
                    htmlRows.add(v);
                }
            }
            malformed = reader.malformedLines();
        }

        String title = o.effectiveTitle();
        printSummary(out, title, inputName, meta, o, stats, scanned, matched);

        if (o.html != null) {
            HtmlReportWriter.RunInfo run = new HtmlReportWriter.RunInfo(
                    inputName, meta, scanned, matched, malformed, o.describeFilters());
            HtmlReportWriter.write(o.html, title, run, stats, htmlRows, o);
            out.println("HTML report:  " + o.html);
        }
        if (o.csv != null) {
            out.println("Variant CSV:  " + o.csv);
        }
        if (o.statsCsv != null) {
            CsvReportWriter.writeStats(o.statsCsv, stats, o.top);
            out.println("Stats CSV:    " + o.statsCsv);
        }
        if (malformed > 0) {
            out.printf(Locale.ROOT, "Skipped %,d malformed lines.%n", malformed);
        }
        out.printf(Locale.ROOT, "Done in %.1f s.%n", (System.nanoTime() - started) / 1e9);
    }

    private static void printSummary(PrintStream out, String title, String inputName, Map<String, String> meta,
                                     CliOptions o, SummaryStats s, long scanned, long matched) {
        out.println();
        out.println(title);
        out.println("=".repeat(Math.min(title.length(), 80)));
        out.println("Input:        " + inputName
                + (meta.containsKey("fileDate") ? " (fileDate " + meta.get("fileDate") + ")" : ""));
        List<String> filters = o.describeFilters();
        out.println("Filters:      " + (filters.isEmpty() ? "none" : String.join("; ", filters)));
        out.printf(Locale.ROOT, "Records:      %,d matched of %,d scanned%n", matched, scanned);
        if (matched == 0) {
            out.println();
            return;
        }
        out.printf(Locale.ROOT, "Alleles:      %,d  (SNV %,d · indel %,d · other %,d)%n",
                s.alleles(), s.snvs(), s.indels(), s.alleles() - s.snvs() - s.indels());
        out.printf(Locale.ROOT, "Ti/Tv:        %s  (%,d transitions / %,d transversions)%n",
                SummaryStats.fmt(s.tiTvRatio(), 3), s.transitions(), s.transversions());

        out.println();
        out.println("Variant types");
        for (VariantType t : VariantType.values()) {
            if (s.count(t) > 0) {
                row(out, t.label(), s.count(t), s.alleles());
            }
        }

        if (s.hasClinVarAnnotations()) {
            out.println();
            out.println("Clinical significance");
            for (Map.Entry<String, Long> e : s.significance().top(o.top)) {
                row(out, e.getKey(), e.getValue(), s.records());
            }
        }

        out.println();
        out.println("Allele frequency (" + String.join(", ", o.afFields) + ")");
        for (Map.Entry<String, Long> e : s.afDistribution().entrySet()) {
            row(out, e.getKey(), e.getValue(), s.alleles());
        }

        out.println();
        out.println("Top genes");
        for (Map.Entry<String, Long> e : s.genes().top(Math.min(o.top, 10))) {
            row(out, e.getKey(), e.getValue(), s.records());
        }
        out.println();
    }

    private static void row(PrintStream out, String label, long n, long total) {
        String l = label.replace('_', ' ');
        if (l.length() > 44) {
            l = l.substring(0, 43) + "…";
        }
        out.printf(Locale.ROOT, "  %-45s %,10d  %5.1f%%%n", l, n, total == 0 ? 0.0 : 100.0 * n / total);
    }
}
