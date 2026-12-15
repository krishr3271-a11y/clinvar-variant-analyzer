package org.vcfanalyzer;

import java.io.BufferedWriter;
import java.io.Closeable;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.OptionalDouble;

/** Streams filtered variants to CSV, one row per ALT allele (RFC 4180 quoting). */
public final class CsvReportWriter implements Closeable {

    static final String[] HEADER = {
            "chrom", "pos", "id", "rsid", "ref", "alt", "variant_type", "genes",
            "clinical_significance", "review_status", "review_stars", "condition",
            "molecular_consequence", "allele_frequency", "qual", "filter"};

    private final BufferedWriter out;
    private final List<String> afFields;
    private long rows;

    public CsvReportWriter(Path path, List<String> afFields) throws IOException {
        Path parent = path.toAbsolutePath().getParent();
        if (parent != null) {
            Files.createDirectories(parent);
        }
        this.out = Files.newBufferedWriter(path, StandardCharsets.UTF_8);
        this.afFields = afFields;
        writeRow(HEADER);
    }

    public void write(Variant v) throws IOException {
        List<String> alts = v.alts().isEmpty() ? List.of(".") : v.alts();
        String clnsig = v.clinicalSignificance();
        for (int i = 0; i < alts.size(); i++) {
            String alt = alts.get(i);
            OptionalDouble af = v.alleleFrequency(i, afFields);
            writeRow(new String[]{
                    v.chrom(),
                    Long.toString(v.pos()),
                    v.id(),
                    v.rsId(),
                    v.ref(),
                    alt,
                    VariantType.classify(v.ref(), alt).label(),
                    String.join("|", v.genes()),
                    clnsig == null ? "" : clnsig.replace('_', ' '),
                    v.reviewStatus() == null ? "" : v.reviewStatus().replace('_', ' '),
                    clnsig == null ? "" : Integer.toString(ClinVarTerms.reviewStars(v.reviewStatus())),
                    v.condition(),
                    String.join("|", v.molecularConsequences()),
                    af.isPresent() ? Double.toString(af.getAsDouble()) : "",
                    v.hasQual() ? SummaryStats.fmt(v.qual(), 2) : "",
                    v.filter()});
            rows++;
        }
    }

    public long rows() {
        return rows;
    }

    private void writeRow(String[] cells) throws IOException {
        for (int i = 0; i < cells.length; i++) {
            if (i > 0) {
                out.write(',');
            }
            out.write(escape(cells[i]));
        }
        out.write('\n');
    }

    static String escape(String s) {
        if (s == null) {
            return "";
        }
        if (s.indexOf(',') >= 0 || s.indexOf('"') >= 0 || s.indexOf('\n') >= 0 || s.indexOf('\r') >= 0) {
            return '"' + s.replace("\"", "\"\"") + '"';
        }
        return s;
    }

    /** Write summary statistics as metric,category,value rows. */
    public static void writeStats(Path path, SummaryStats stats, int top) throws IOException {
        Path parent = path.toAbsolutePath().getParent();
        if (parent != null) {
            Files.createDirectories(parent);
        }
        try (BufferedWriter w = Files.newBufferedWriter(path, StandardCharsets.UTF_8)) {
            w.write("metric,category,value\n");
            for (SummaryStats.StatRow r : stats.toRows(top)) {
                w.write(escape(r.metric()) + "," + escape(r.category()) + "," + escape(r.value()) + "\n");
            }
        }
    }

    @Override
    public void close() throws IOException {
        out.close();
    }
}
