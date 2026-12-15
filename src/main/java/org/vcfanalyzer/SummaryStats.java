package org.vcfanalyzer;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.OptionalDouble;
import java.util.TreeMap;

/**
 * Summary statistics accumulated one record at a time, so memory use does not grow with
 * file size.
 *
 * <p>Record-level counts (significance, gene, review stars, consequence, chromosome) count
 * each VCF line once. Allele-level counts (variant type, Ti/Tv, allele frequency) count each
 * ALT allele, so a multi-allelic site contributes one entry per allele.
 */
public final class SummaryStats {

    /** Upper bounds (exclusive) of the allele frequency bins; the last bin is AF ≥ 0.5. */
    static final double[] AF_BIN_UPPER = {0.0001, 0.001, 0.01, 0.05, 0.5};
    static final String[] AF_BIN_LABELS = {
            "< 0.01% (ultra-rare)", "0.01–0.1%", "0.1–1% (rare)", "1–5% (low frequency)",
            "5–50% (common)", "≥ 50%"};
    static final String NO_AF_LABEL = "No AF data";

    /** A counter keyed by string, with helpers to read it back sorted. */
    public static final class Counter {
        private final Map<String, Long> counts = new HashMap<>();

        void add(String key) {
            counts.merge(key, 1L, Long::sum);
        }

        public long get(String key) {
            return counts.getOrDefault(key, 0L);
        }

        public int distinct() {
            return counts.size();
        }

        /** Entries by descending count (ties alphabetical), at most {@code limit} of them. */
        public List<Map.Entry<String, Long>> top(int limit) {
            List<Map.Entry<String, Long>> list = new ArrayList<>(counts.entrySet());
            list.sort(Map.Entry.<String, Long>comparingByValue().reversed()
                    .thenComparing(Map.Entry.comparingByKey()));
            return list.size() > limit ? list.subList(0, limit) : list;
        }

        /** All entries ordered by key with the given comparator. */
        public List<Map.Entry<String, Long>> sortedBy(Comparator<String> keyOrder) {
            Map<String, Long> sorted = new TreeMap<>(keyOrder);
            sorted.putAll(counts);
            return new ArrayList<>(sorted.entrySet());
        }
    }

    /** One row of the long-format stats table: metric, category, value. */
    public record StatRow(String metric, String category, String value) {
    }

    private final List<String> afFields;

    private long records;
    private long alleles;
    private final EnumMap<VariantType, Long> typeCounts = new EnumMap<>(VariantType.class);
    private long transitions;
    private long transversions;
    private final Counter substitutions = new Counter();
    private final long[] afBins = new long[AF_BIN_LABELS.length];
    private long afMissing;
    private double afSum;
    private final Counter significance = new Counter();
    private final Counter genes = new Counter();
    private final Counter consequences = new Counter();
    private final Counter chromosomes = new Counter();
    private final long[] stars = new long[5];
    private long withQual;
    private long withClnsig;
    private double qualSum;

    public SummaryStats(List<String> afFields) {
        this.afFields = afFields;
        for (VariantType t : VariantType.values()) {
            typeCounts.put(t, 0L);
        }
    }

    public void add(Variant v) {
        records++;
        chromosomes.add(v.normalizedChrom());
        if (v.hasQual()) {
            withQual++;
            qualSum += v.qual();
        }

        String clnsig = v.clinicalSignificance();
        significance.add(ClinVarTerms.primarySignificance(clnsig));
        if (clnsig != null) {
            withClnsig++;
            stars[ClinVarTerms.reviewStars(v.reviewStatus())]++;
        }
        List<String> g = v.genes();
        if (g.isEmpty()) {
            genes.add("(intergenic / not annotated)");
        } else {
            g.forEach(genes::add);
        }
        for (String mc : v.molecularConsequences()) {
            consequences.add(mc);
        }

        List<String> alts = v.alts();
        if (alts.isEmpty()) {
            alleles++;
            typeCounts.merge(VariantType.NO_ALT, 1L, Long::sum);
            afMissing++;
            return;
        }
        for (int i = 0; i < alts.size(); i++) {
            alleles++;
            String alt = alts.get(i);
            VariantType type = VariantType.classify(v.ref(), alt);
            typeCounts.merge(type, 1L, Long::sum);

            if (type == VariantType.SNV) {
                char r = v.ref().charAt(0);
                char a = alt.charAt(0);
                if (VariantType.isStandardBase(r) && VariantType.isStandardBase(a)) {
                    substitutions.add(Character.toUpperCase(r) + ">" + Character.toUpperCase(a));
                    if (VariantType.isTransition(r, a)) {
                        transitions++;
                    } else {
                        transversions++;
                    }
                }
            }

            OptionalDouble af = v.alleleFrequency(i, afFields);
            if (af.isPresent()) {
                double x = af.getAsDouble();
                afSum += x;
                afBins[afBin(x)]++;
            } else {
                afMissing++;
            }
        }
    }

    static int afBin(double af) {
        for (int i = 0; i < AF_BIN_UPPER.length; i++) {
            if (af < AF_BIN_UPPER[i]) {
                return i;
            }
        }
        return AF_BIN_UPPER.length;
    }

    // ---- read-back ----

    public long records() {
        return records;
    }

    public long alleles() {
        return alleles;
    }

    public long count(VariantType t) {
        return typeCounts.get(t);
    }

    public long snvs() {
        return count(VariantType.SNV);
    }

    public long indels() {
        return count(VariantType.INSERTION) + count(VariantType.DELETION) + count(VariantType.COMPLEX);
    }

    public long transitions() {
        return transitions;
    }

    public long transversions() {
        return transversions;
    }

    /** Transitions / transversions, or NaN when there are no transversions. */
    public double tiTvRatio() {
        return transversions == 0 ? Double.NaN : (double) transitions / transversions;
    }

    public Counter substitutions() {
        return substitutions;
    }

    /** Allele counts per AF bin, in bin order, with the "no AF data" bin last. */
    public LinkedHashMap<String, Long> afDistribution() {
        LinkedHashMap<String, Long> m = new LinkedHashMap<>();
        for (int i = 0; i < AF_BIN_LABELS.length; i++) {
            m.put(AF_BIN_LABELS[i], afBins[i]);
        }
        m.put(NO_AF_LABEL, afMissing);
        return m;
    }

    public long allelesWithAf() {
        return alleles - afMissing;
    }

    public double meanAf() {
        long n = allelesWithAf();
        return n == 0 ? Double.NaN : afSum / n;
    }

    public double meanQual() {
        return withQual == 0 ? Double.NaN : qualSum / withQual;
    }

    public Counter significance() {
        return significance;
    }

    public Counter genes() {
        return genes;
    }

    public Counter consequences() {
        return consequences;
    }

    public Counter chromosomes() {
        return chromosomes;
    }

    /** Records per ClinVar review-star level (index 0-4); only records with a CLNSIG count. */
    public long[] reviewStars() {
        return stars.clone();
    }

    /** True if any counted record carried a ClinVar CLNSIG annotation. */
    public boolean hasClinVarAnnotations() {
        return withClnsig > 0;
    }

    /** Order chromosomes 1..22, X, Y, MT, then anything else alphabetically. */
    public static final Comparator<String> CHROM_ORDER = Comparator
            .comparingInt(SummaryStats::chromRank)
            .thenComparing(Comparator.naturalOrder());

    private static int chromRank(String c) {
        try {
            return Integer.parseInt(c);
        } catch (NumberFormatException e) {
            return switch (c.toUpperCase()) {
                case "X" -> 23;
                case "Y" -> 24;
                case "M", "MT" -> 25;
                default -> 100;
            };
        }
    }

    /** All statistics as long-format rows, for the stats CSV. */
    public List<StatRow> toRows(int top) {
        List<StatRow> rows = new ArrayList<>();
        rows.add(new StatRow("records", "", Long.toString(records)));
        rows.add(new StatRow("alleles", "", Long.toString(alleles)));
        rows.add(new StatRow("snv_count", "", Long.toString(snvs())));
        rows.add(new StatRow("indel_count", "", Long.toString(indels())));
        for (VariantType t : VariantType.values()) {
            rows.add(new StatRow("variant_type", t.name(), Long.toString(count(t))));
        }
        rows.add(new StatRow("transitions", "", Long.toString(transitions)));
        rows.add(new StatRow("transversions", "", Long.toString(transversions)));
        rows.add(new StatRow("ti_tv_ratio", "", fmt(tiTvRatio(), 3)));
        for (Map.Entry<String, Long> e : substitutions.sortedBy(Comparator.naturalOrder())) {
            rows.add(new StatRow("substitution", e.getKey(), e.getValue().toString()));
        }
        afDistribution().forEach((k, v) -> rows.add(new StatRow("af_bin", k, v.toString())));
        rows.add(new StatRow("mean_af", "", fmt(meanAf(), 6)));
        rows.add(new StatRow("mean_qual", "", fmt(meanQual(), 2)));
        for (Map.Entry<String, Long> e : significance.top(Integer.MAX_VALUE)) {
            rows.add(new StatRow("clinical_significance", e.getKey(), e.getValue().toString()));
        }
        for (int s = 0; s < stars.length; s++) {
            rows.add(new StatRow("review_stars", Integer.toString(s), Long.toString(stars[s])));
        }
        for (Map.Entry<String, Long> e : genes.top(top)) {
            rows.add(new StatRow("gene", e.getKey(), e.getValue().toString()));
        }
        for (Map.Entry<String, Long> e : consequences.top(top)) {
            rows.add(new StatRow("molecular_consequence", e.getKey(), e.getValue().toString()));
        }
        for (Map.Entry<String, Long> e : chromosomes.sortedBy(CHROM_ORDER)) {
            rows.add(new StatRow("chromosome", e.getKey(), e.getValue().toString()));
        }
        return rows;
    }

    static String fmt(double d, int decimals) {
        return Double.isNaN(d) ? "NA" : String.format(java.util.Locale.ROOT, "%." + decimals + "f", d);
    }
}
