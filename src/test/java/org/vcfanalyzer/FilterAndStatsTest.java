package org.vcfanalyzer;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Collectors;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FilterAndStatsTest {

    private static List<Variant> filtered(String... args) throws IOException {
        String[] full = new String[args.length + 2];
        full[0] = "--input";
        full[1] = VcfReaderTest.fixture().toString();
        System.arraycopy(args, 0, full, 2, args.length);
        CliOptions o = CliOptions.parse(full);
        VariantFilter f = VariantFilter.from(o);
        List<Variant> out = new ArrayList<>();
        try (VcfReader r = new VcfReader(o.input)) {
            for (Variant v : VcfReaderTest.readAll(r)) {
                if (f.test(v)) {
                    out.add(v);
                }
            }
        }
        return out;
    }

    private static List<String> ids(List<Variant> vs) {
        return vs.stream().map(Variant::id).collect(Collectors.toList());
    }

    @Test
    void noFiltersKeepsEverything() throws IOException {
        assertEquals(10, filtered().size());
    }

    @Test
    void pathogenicBrcaVariants() throws IOException {
        assertEquals(List.of("900001", "900002", "900004"),
                ids(filtered("-g", "BRCA1,BRCA2", "-s", "pathogenic,likely_pathogenic")));
        assertEquals(List.of("900001", "900004"), ids(filtered("-g", "brca1,brca2", "-s", "pathogenic")));
    }

    @Test
    void significanceAliases() throws IOException {
        assertEquals(List.of("900005"), ids(filtered("-s", "vus")));
        assertEquals(List.of("900006"), ids(filtered("-s", "conflicting")));
        assertEquals(List.of("900007"), ids(filtered("-g", "WRAP53")));
    }

    @Test
    void positionalAndQualityFilters() throws IOException {
        assertEquals(List.of("900001", "900002"), ids(filtered("--region", "chr17:1000-1150")));
        assertEquals(3, filtered("--chrom", "chr1").size());
        assertEquals(List.of("rs999", "."), ids(filtered("--min-qual", "30")));
        assertEquals(2, filtered("--pass-only").size());
        assertEquals(3, filtered("--min-stars", "2").size());
    }

    @Test
    void typeAndFrequencyFilters() throws IOException {
        assertEquals(List.of("900002", "900004"), ids(filtered("-t", "indel")));
        assertEquals(8, filtered("--max-af", "0.01").size());
    }

    @Test
    void summaryStatistics() throws IOException {
        SummaryStats s = new SummaryStats(CliOptions.DEFAULT_AF_FIELDS);
        filtered().forEach(s::add);
        assertEquals(10, s.records());
        assertEquals(11, s.alleles());
        assertEquals(7, s.snvs());
        assertEquals(2, s.indels());
        assertEquals(1, s.count(VariantType.MNV));
        assertEquals(1, s.count(VariantType.SYMBOLIC));
        assertEquals(3, s.transitions());
        assertEquals(4, s.transversions());
        assertEquals(0.75, s.tiTvRatio(), 1e-12);
        assertEquals(6, s.afDistribution().get(SummaryStats.NO_AF_LABEL));
        assertEquals(5, s.allelesWithAf());
        assertEquals(3, s.genes().get("BRCA1"));
        assertEquals(1, s.reviewStars()[3]);
    }

    @Test
    void afBins() {
        assertEquals(0, SummaryStats.afBin(0.00005));
        assertEquals(2, SummaryStats.afBin(0.001));
        assertEquals(3, SummaryStats.afBin(0.02));
        assertEquals(5, SummaryStats.afBin(0.5));
    }

    @Test
    void endToEndWritesReports(@TempDir Path dir) throws IOException {
        Path csv = dir.resolve("out.csv");
        Path html = dir.resolve("out.html");
        Path stats = dir.resolve("stats.csv");
        CliOptions o = CliOptions.parse(new String[]{
                "-i", VcfReaderTest.fixture().toString(), "-g", "BRCA1,BRCA2",
                "-s", "pathogenic,likely_pathogenic",
                "--csv", csv.toString(), "--html", html.toString(), "--stats-csv", stats.toString()});
        ByteArrayOutputStream console = new ByteArrayOutputStream();
        VcfAnalyzer.run(o, new PrintStream(console, true, StandardCharsets.UTF_8));

        List<String> csvLines = Files.readAllLines(csv);
        assertEquals(4, csvLines.size()); // header + 3 variants
        assertTrue(csvLines.get(0).startsWith("chrom,pos,id"));
        assertTrue(csvLines.get(2).contains("\"Breast-ovarian cancer, familial, susceptibility to, 1\""));

        String page = Files.readString(html);
        assertTrue(page.contains("Pathogenic / likely pathogenic variants in BRCA1, BRCA2"));
        assertTrue(page.contains("clinvar/variation/900001"));

        assertTrue(Files.readString(stats).contains("ti_tv_ratio"));
        assertTrue(console.toString(StandardCharsets.UTF_8).contains("3 matched of 10 scanned"));
    }

    @Test
    void escaping() {
        assertEquals("\"a,b\"", CsvReportWriter.escape("a,b"));
        assertEquals("\"say \"\"hi\"\"\"", CsvReportWriter.escape("say \"hi\""));
        assertEquals("&lt;b&gt; &amp; &quot;", HtmlReportWriter.esc("<b> & \""));
    }
}
