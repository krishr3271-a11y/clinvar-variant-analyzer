package org.vcfanalyzer;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.Closeable;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;

/**
 * Streaming VCF reader. Reads plain or gzip/bgzip-compressed files one record at a time,
 * so a whole ClinVar release (millions of records) never has to fit in memory.
 *
 * <p>Only the eight fixed columns are parsed. Genotype columns (2,500+ samples in a
 * 1000 Genomes file) are skipped without being split, which keeps large files fast.
 */
public final class VcfReader implements Closeable {

    private static final int MAX_WARNINGS = 10;

    private final BufferedReader reader;
    private final List<String> metaLines = new ArrayList<>();
    private final Map<String, String> meta = new LinkedHashMap<>();
    private List<String> sampleNames = Collections.emptyList();
    private String pendingLine;
    private long lineNumber;
    private long malformedLines;

    public VcfReader(Path path) throws IOException {
        this(Files.newInputStream(path));
    }

    /** Reads from any stream; gzip is detected from the magic bytes, not the file name. */
    public VcfReader(InputStream raw) throws IOException {
        InputStream in = new BufferedInputStream(raw, 1 << 16);
        in.mark(2);
        int b1 = in.read();
        int b2 = in.read();
        in.reset();
        if (b1 == 0x1f && b2 == 0x8b) {
            // GZIPInputStream reads concatenated gzip members, which is what bgzip writes
            in = new GZIPInputStream(in, 1 << 16);
        }
        this.reader = new BufferedReader(new InputStreamReader(in, StandardCharsets.UTF_8), 1 << 16);
        readHeader();
    }

    private void readHeader() throws IOException {
        String line;
        while ((line = reader.readLine()) != null) {
            lineNumber++;
            if (line.startsWith("##")) {
                metaLines.add(line);
                int eq = line.indexOf('=');
                if (eq > 2 && line.charAt(eq + 1) != '<') {
                    meta.putIfAbsent(line.substring(2, eq), line.substring(eq + 1));
                }
            } else if (line.startsWith("#CHROM")) {
                String[] cols = line.split("\t");
                if (cols.length > 9) {
                    sampleNames = List.of(cols).subList(9, cols.length);
                }
            } else if (!line.isBlank()) {
                pendingLine = line;
                break;
            }
        }
        if (!meta.containsKey("fileformat")) {
            throw new IOException("Not a VCF file: no ##fileformat header line found");
        }
    }

    /** Simple header values such as fileformat, fileDate, source and reference. */
    public Map<String, String> meta() {
        return Collections.unmodifiableMap(meta);
    }

    public List<String> metaLines() {
        return Collections.unmodifiableList(metaLines);
    }

    public List<String> sampleNames() {
        return sampleNames;
    }

    /** Data lines skipped because they could not be parsed. */
    public long malformedLines() {
        return malformedLines;
    }

    /** Returns the next record, or null at end of file. Malformed lines are skipped with a warning. */
    public Variant next() throws IOException {
        while (true) {
            String line;
            if (pendingLine != null) {
                line = pendingLine;
                pendingLine = null;
            } else {
                line = reader.readLine();
                if (line == null) {
                    return null;
                }
                lineNumber++;
            }
            if (line.isEmpty() || line.charAt(0) == '#') {
                continue;
            }
            try {
                return parseLine(line);
            } catch (RuntimeException e) {
                malformedLines++;
                if (malformedLines <= MAX_WARNINGS) {
                    System.err.println("warning: skipping malformed line " + lineNumber + ": " + e.getMessage());
                } else if (malformedLines == MAX_WARNINGS + 1) {
                    System.err.println("warning: further malformed-line warnings suppressed");
                }
            }
        }
    }

    static Variant parseLine(String line) {
        String[] f = new String[8];
        int start = 0;
        for (int i = 0; i < 8; i++) {
            int tab = line.indexOf('\t', start);
            if (tab < 0) {
                if (i == 7) {
                    f[i] = line.substring(start);
                    break;
                }
                throw new IllegalArgumentException("expected 8 tab-separated columns, found " + (i + 1));
            }
            f[i] = line.substring(start, tab);
            start = tab + 1;
        }

        long pos = Long.parseLong(f[1]);
        double qual = ".".equals(f[5]) ? Double.NaN : Double.parseDouble(f[5]);
        List<String> alts = ".".equals(f[4]) ? List.of() : List.of(f[4].split(","));
        return new Variant(f[0], pos, f[2], f[3], alts, qual, f[6], parseInfo(f[7]));
    }

    static Map<String, String> parseInfo(String field) {
        if (field.isEmpty() || ".".equals(field)) {
            return Collections.emptyMap();
        }
        Map<String, String> info = new HashMap<>();
        for (String entry : field.split(";")) {
            if (entry.isEmpty()) {
                continue;
            }
            int eq = entry.indexOf('=');
            if (eq < 0) {
                info.put(entry, ""); // flag
            } else {
                info.put(entry.substring(0, eq), percentDecode(entry.substring(eq + 1)));
            }
        }
        return info;
    }

    /** VCF 4.3 percent-encoding (%3B for ';', %3D for '=', %2C for ',', and so on). */
    static String percentDecode(String s) {
        if (s.indexOf('%') < 0) {
            return s;
        }
        StringBuilder sb = new StringBuilder(s.length());
        for (int i = 0; i < s.length(); i++) {
            char c = s.charAt(i);
            if (c == '%' && i + 2 < s.length() && isHex(s.charAt(i + 1)) && isHex(s.charAt(i + 2))) {
                sb.append((char) Integer.parseInt(s.substring(i + 1, i + 3), 16));
                i += 2;
            } else {
                sb.append(c);
            }
        }
        return sb.toString();
    }

    private static boolean isHex(char c) {
        return Character.digit(c, 16) >= 0;
    }

    @Override
    public void close() throws IOException {
        reader.close();
    }
}
