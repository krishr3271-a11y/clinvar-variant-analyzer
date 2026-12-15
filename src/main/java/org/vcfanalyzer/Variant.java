package org.vcfanalyzer;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.OptionalDouble;

/**
 * One VCF data line (the eight fixed columns; sample/genotype columns are not kept).
 *
 * @param chrom  chromosome as written in the file (e.g. "17" or "chr17")
 * @param pos    1-based position
 * @param id     ID column (ClinVar: VariationID; dbSNP files: rsID), "." if missing
 * @param ref    reference allele
 * @param alts   alternate alleles (one per comma-separated ALT entry)
 * @param qual   Phred quality, or {@link Double#NaN} when the column is "."
 * @param filter FILTER column ("PASS", ".", or failing filter names)
 * @param info   parsed INFO key/value pairs; flags map to an empty string
 */
public record Variant(String chrom, long pos, String id, String ref, List<String> alts,
                      double qual, String filter, Map<String, String> info) {

    public boolean hasQual() {
        return !Double.isNaN(qual);
    }

    public boolean isPass() {
        return "PASS".equals(filter);
    }

    public String info(String key) {
        return info.get(key);
    }

    /** Chromosome without a leading "chr", so "chr17" and "17" compare equal. */
    public String normalizedChrom() {
        return normalizeChrom(chrom);
    }

    public static String normalizeChrom(String c) {
        if (c.length() > 3 && c.regionMatches(true, 0, "chr", 0, 3)) {
            return c.substring(3);
        }
        return c;
    }

    /**
     * Gene symbols for this variant. Reads ClinVar's GENEINFO ("BRCA1:672|NBR2:10230"),
     * falling back to a plain GENE or GENE_SYMBOL INFO field.
     */
    public List<String> genes() {
        String geneInfo = info.get("GENEINFO");
        if (geneInfo != null && !geneInfo.isEmpty()) {
            List<String> out = new ArrayList<>(2);
            for (String entry : geneInfo.split("\\|")) {
                int colon = entry.indexOf(':');
                String symbol = colon >= 0 ? entry.substring(0, colon) : entry;
                if (!symbol.isEmpty()) {
                    out.add(symbol);
                }
            }
            return out;
        }
        for (String key : new String[]{"GENE", "GENE_SYMBOL"}) {
            String g = info.get(key);
            if (g != null && !g.isEmpty() && !".".equals(g)) {
                return List.of(g.split("[|,]"));
            }
        }
        return Collections.emptyList();
    }

    /** Raw ClinVar CLNSIG value, or null if the file has none. */
    public String clinicalSignificance() {
        return info.get("CLNSIG");
    }

    /** ClinVar CLNREVSTAT value, or null. */
    public String reviewStatus() {
        return info.get("CLNREVSTAT");
    }

    /** ClinVar CLNDN (disease names) made readable: underscores to spaces, "|" to "; ". */
    public String condition() {
        String dn = info.get("CLNDN");
        if (dn == null) {
            return "";
        }
        return dn.replace('_', ' ').replace("|", "; ");
    }

    /**
     * ClinVar MC (molecular consequence), e.g. "SO:0001587|nonsense,SO:0001623|5_prime_UTR_variant",
     * returned as the consequence names only: ["nonsense", "5_prime_UTR_variant"].
     */
    public List<String> molecularConsequences() {
        String mc = info.get("MC");
        if (mc == null || mc.isEmpty()) {
            return Collections.emptyList();
        }
        List<String> out = new ArrayList<>(2);
        for (String entry : mc.split(",")) {
            int bar = entry.indexOf('|');
            out.add(bar >= 0 ? entry.substring(bar + 1) : entry);
        }
        return out;
    }

    /** dbSNP rsID from ClinVar's RS field, or from the ID column if it already looks like one. */
    public String rsId() {
        String rs = info.get("RS");
        if (rs != null && !rs.isEmpty()) {
            return "rs" + rs.split("\\|")[0];
        }
        return id.startsWith("rs") ? id : "";
    }

    /**
     * Allele frequency for the alt allele at {@code altIndex}, taken from the first INFO field
     * in {@code fields} that is present. Fields with one value per alt allele (Number=A) are
     * indexed; a single value is used for every allele.
     */
    public OptionalDouble alleleFrequency(int altIndex, List<String> fields) {
        for (String field : fields) {
            String raw = info.get(field);
            if (raw == null || raw.isEmpty()) {
                continue;
            }
            String[] parts = raw.split(",");
            String value = parts.length > altIndex ? parts[altIndex] : parts[0];
            if (".".equals(value)) {
                continue;
            }
            try {
                return OptionalDouble.of(Double.parseDouble(value));
            } catch (NumberFormatException ignored) {
                // a malformed value in one field should not hide a good value in the next
            }
        }
        return OptionalDouble.empty();
    }
}
