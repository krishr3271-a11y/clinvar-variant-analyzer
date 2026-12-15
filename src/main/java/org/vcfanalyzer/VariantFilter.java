package org.vcfanalyzer;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.OptionalDouble;
import java.util.Set;
import java.util.function.Predicate;

/** Builds one predicate from the command-line filters. A record must pass every active filter. */
public final class VariantFilter implements Predicate<Variant> {

    private final List<Predicate<Variant>> checks = new ArrayList<>();

    public static VariantFilter from(CliOptions o) {
        VariantFilter f = new VariantFilter();

        // Cheap positional checks first: most records in a whole-genome file fail here.
        if (o.region != null) {
            CliOptions.Region r = o.region;
            f.checks.add(v -> v.normalizedChrom().equals(r.chrom()) && v.pos() >= r.start() && v.pos() <= r.end());
        }
        if (!o.chroms.isEmpty()) {
            Set<String> chroms = o.chroms;
            f.checks.add(v -> chroms.contains(v.normalizedChrom()));
        }
        if (!o.genes.isEmpty()) {
            Set<String> genes = o.genes;
            f.checks.add(v -> {
                for (String g : v.genes()) {
                    if (genes.contains(g.toUpperCase(Locale.ROOT))) {
                        return true;
                    }
                }
                return false;
            });
        }
        if (!o.significance.isEmpty()) {
            Set<String> sig = o.significance;
            f.checks.add(v -> ClinVarTerms.significanceMatches(v.clinicalSignificance(), sig));
        }
        if (o.minStars != null) {
            int min = o.minStars;
            f.checks.add(v -> ClinVarTerms.reviewStars(v.reviewStatus()) >= min);
        }
        if (o.minQual != null) {
            double min = o.minQual;
            f.checks.add(v -> v.hasQual() && v.qual() >= min);
        }
        if (o.passOnly) {
            f.checks.add(Variant::isPass);
        }
        if (!o.types.isEmpty()) {
            Set<VariantType> types = o.types;
            f.checks.add(v -> {
                for (String alt : v.alts()) {
                    if (types.contains(VariantType.classify(v.ref(), alt))) {
                        return true;
                    }
                }
                return false;
            });
        }
        if (o.maxAf != null) {
            double max = o.maxAf;
            List<String> fields = o.afFields;
            f.checks.add(v -> {
                // Keep the record if any alt allele is at or below the cutoff, or has no AF at all
                // (absent from population databases usually means very rare).
                if (v.alts().isEmpty()) {
                    return true;
                }
                for (int i = 0; i < v.alts().size(); i++) {
                    OptionalDouble af = v.alleleFrequency(i, fields);
                    if (af.isEmpty() || af.getAsDouble() <= max) {
                        return true;
                    }
                }
                return false;
            });
        }
        return f;
    }

    @Override
    public boolean test(Variant v) {
        for (Predicate<Variant> c : checks) {
            if (!c.test(v)) {
                return false;
            }
        }
        return true;
    }
}
