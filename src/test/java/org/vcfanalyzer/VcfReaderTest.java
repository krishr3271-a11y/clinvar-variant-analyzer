package org.vcfanalyzer;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;

class VcfReaderTest {

    static Path fixture() {
        return Path.of("src/test/resources/test.vcf");
    }

    static List<Variant> readAll(VcfReader r) throws IOException {
        List<Variant> out = new ArrayList<>();
        Variant v;
        while ((v = r.next()) != null) {
            out.add(v);
        }
        return out;
    }

    @Test
    void readsHeaderAndRecords() throws IOException {
        try (VcfReader r = new VcfReader(fixture())) {
            assertEquals("VCFv4.1", r.meta().get("fileformat"));
            assertEquals("GRCh38", r.meta().get("reference"));
            List<Variant> vs = readAll(r);
            assertEquals(10, vs.size());
            assertEquals(1, r.malformedLines());

            Variant first = vs.get(0);
            assertEquals("17", first.chrom());
            assertEquals(1000, first.pos());
            assertEquals("Pathogenic", first.clinicalSignificance());
            assertEquals(List.of("BRCA1"), first.genes());
            assertEquals(List.of("nonsense"), first.molecularConsequences());
            assertEquals("rs11111", first.rsId());
            assertTrue(Double.isNaN(first.qual()));

            Variant multi = vs.get(7);
            assertEquals(List.of("G", "T"), multi.alts());
            assertEquals(0.6, multi.alleleFrequency(1, CliOptions.DEFAULT_AF_FIELDS).getAsDouble(), 1e-12);
            assertEquals(List.of("TP53", "WRAP53"), vs.get(6).genes());
        }
    }

    @Test
    void readsGzip() throws IOException {
        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (GZIPOutputStream gz = new GZIPOutputStream(bytes)) {
            gz.write(Files.readAllBytes(fixture()));
        }
        try (VcfReader r = new VcfReader(new ByteArrayInputStream(bytes.toByteArray()))) {
            assertEquals(10, readAll(r).size());
        }
    }

    @Test
    void rejectsNonVcf() {
        InputStream in = new ByteArrayInputStream("hello\nworld\n".getBytes(StandardCharsets.UTF_8));
        assertThrows(IOException.class, () -> new VcfReader(in));
    }

    @Test
    void decodesPercentEncoding() {
        assertEquals("a;b=c,d", VcfReader.percentDecode("a%3Bb%3Dc%2Cd"));
        assertEquals("100%", VcfReader.percentDecode("100%"));
    }
}
