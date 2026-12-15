package org.vcfanalyzer;

import java.util.Locale;

/** Variant class of one REF/ALT allele pair, derived from the allele sequences themselves. */
public enum VariantType {
    SNV("SNV"),
    INSERTION("Insertion"),
    DELETION("Deletion"),
    MNV("MNV"),
    COMPLEX("Complex indel"),
    SYMBOLIC("Symbolic / SV"),
    NO_ALT("No ALT allele");

    private final String label;

    VariantType(String label) {
        this.label = label;
    }

    public String label() {
        return label;
    }

    public boolean isIndel() {
        return this == INSERTION || this == DELETION || this == COMPLEX;
    }

    /**
     * Classify a REF/ALT pair. Assumes VCF conventions: indels carry one shared padding base
     * (REF=A, ALT=AT is a 1 bp insertion).
     */
    public static VariantType classify(String ref, String alt) {
        if (alt == null || alt.isEmpty() || ".".equals(alt) || "*".equals(alt)) {
            return NO_ALT;
        }
        if (alt.charAt(0) == '<' || alt.indexOf('[') >= 0 || alt.indexOf(']') >= 0) {
            return SYMBOLIC;
        }
        int r = ref.length();
        int a = alt.length();
        if (r == 1 && a == 1) {
            return SNV;
        }
        if (r == a) {
            return MNV;
        }
        if (r < a) {
            return alt.regionMatches(true, 0, ref, 0, r) ? INSERTION : COMPLEX;
        }
        return ref.regionMatches(true, 0, alt, 0, a) ? DELETION : COMPLEX;
    }

    /**
     * True if the SNV is a transition (purine to purine, A&lt;-&gt;G, or pyrimidine to pyrimidine,
     * C&lt;-&gt;T). Call only for SNVs with A/C/G/T bases; see {@link #isStandardBase(char)}.
     */
    public static boolean isTransition(char ref, char alt) {
        char r = Character.toUpperCase(ref);
        char a = Character.toUpperCase(alt);
        return (r == 'A' && a == 'G') || (r == 'G' && a == 'A')
                || (r == 'C' && a == 'T') || (r == 'T' && a == 'C');
    }

    public static boolean isStandardBase(char c) {
        char u = Character.toUpperCase(c);
        return u == 'A' || u == 'C' || u == 'G' || u == 'T';
    }

    /** Parse a user-supplied type name; "indel" is handled by the caller as a group. */
    public static VariantType parse(String s) {
        String k = s.trim().toUpperCase(Locale.ROOT).replace('-', '_');
        switch (k) {
            case "SNP":
            case "SNV":
                return SNV;
            case "INS":
            case "INSERTION":
                return INSERTION;
            case "DEL":
            case "DELETION":
                return DELETION;
            case "MNP":
            case "MNV":
                return MNV;
            case "COMPLEX":
                return COMPLEX;
            case "SV":
            case "SYMBOLIC":
                return SYMBOLIC;
            default:
                throw new IllegalArgumentException("Unknown variant type: " + s
                        + " (expected snv, insertion, deletion, indel, mnv, complex, symbolic)");
        }
    }
}
