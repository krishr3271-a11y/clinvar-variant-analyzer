package org.vcfanalyzer;

import java.util.Collection;
import java.util.LinkedHashSet;
import java.util.Locale;
import java.util.Set;

/** Helpers for ClinVar's CLNSIG (clinical significance) and CLNREVSTAT (review status) fields. */
public final class ClinVarTerms {

    private ClinVarTerms() {
    }

    /**
     * Split a CLNSIG value into lower-case terms. "Pathogenic/Likely_pathogenic|risk_factor"
     * becomes {pathogenic, likely_pathogenic, risk_factor}.
     */
    public static Set<String> significanceTerms(String clnsig) {
        Set<String> out = new LinkedHashSet<>();
        if (clnsig == null) {
            return out;
        }
        for (String t : clnsig.toLowerCase(Locale.ROOT).split("[/|,]")) {
            String term = t.trim();
            while (term.startsWith("_")) {
                term = term.substring(1);
            }
            if (!term.isEmpty()) {
                out.add(term);
            }
        }
        return out;
    }

    /** Normalize a user-typed significance ("Likely pathogenic", "VUS") to CLNSIG spelling. */
    public static String normalizeRequestedTerm(String s) {
        String t = s.trim().toLowerCase(Locale.ROOT).replace(' ', '_').replace('-', '_');
        switch (t) {
            case "vus":
            case "uncertain":
                return "uncertain_significance";
            case "lp":
                return "likely_pathogenic";
            case "lb":
                return "likely_benign";
            case "p":
                return "pathogenic";
            case "b":
                return "benign";
            default:
                return t;
        }
    }

    /**
     * True if any requested term appears in the CLNSIG value. "conflicting" matches both the
     * current ("Conflicting_classifications_of_pathogenicity") and older
     * ("Conflicting_interpretations_of_pathogenicity") spellings.
     */
    public static boolean significanceMatches(String clnsig, Collection<String> requested) {
        Set<String> terms = significanceTerms(clnsig);
        for (String r : requested) {
            if ("conflicting".equals(r)) {
                for (String t : terms) {
                    if (t.startsWith("conflicting")) {
                        return true;
                    }
                }
            } else if (terms.contains(r)) {
                return true;
            }
        }
        return false;
    }

    /** The headline classification used for grouping in reports (the part before any "|"). */
    public static String primarySignificance(String clnsig) {
        if (clnsig == null || clnsig.isEmpty()) {
            return "Not reported";
        }
        int bar = clnsig.indexOf('|');
        String head = bar >= 0 ? clnsig.substring(0, bar) : clnsig;
        return head.replace('_', ' ');
    }

    /**
     * ClinVar review status as gold stars (0-4), following ClinVar's published mapping:
     * practice guideline = 4, expert panel = 3, multiple submitters with no conflicts = 2,
     * single submitter or conflicting classifications with criteria = 1, otherwise 0.
     */
    public static int reviewStars(String clnrevstat) {
        if (clnrevstat == null) {
            return 0;
        }
        String s = clnrevstat.toLowerCase(Locale.ROOT);
        // "no_assertion_criteria_provided" contains "criteria_provided", so rule it out first
        if (s.startsWith("no_")) {
            return 0;
        }
        if (s.contains("practice_guideline")) {
            return 4;
        }
        if (s.contains("expert_panel")) {
            return 3;
        }
        if (s.contains("multiple_submitters") && s.contains("no_conflicts")) {
            return 2;
        }
        if (s.contains("criteria_provided")) {
            return 1;
        }
        return 0;
    }
}
