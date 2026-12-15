package org.vcfanalyzer;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;

class ClinVarTermsTest {

    @Test
    void splitsCompoundSignificance() {
        assertEquals(Set.of("pathogenic", "likely_pathogenic", "risk_factor"),
                ClinVarTerms.significanceTerms("Pathogenic/Likely_pathogenic|risk_factor"));
    }

    @Test
    void matchesRequestedTerms() {
        assertTrue(ClinVarTerms.significanceMatches("Pathogenic/Likely_pathogenic", List.of("pathogenic")));
        assertTrue(ClinVarTerms.significanceMatches("Likely_pathogenic", List.of("likely_pathogenic")));
        assertFalse(ClinVarTerms.significanceMatches("Likely_pathogenic", List.of("pathogenic")));
        // "pathogenicity" inside the conflicting label must not count as "pathogenic"
        assertFalse(ClinVarTerms.significanceMatches("Conflicting_classifications_of_pathogenicity",
                List.of("pathogenic")));
        assertTrue(ClinVarTerms.significanceMatches("Conflicting_interpretations_of_pathogenicity",
                List.of("conflicting")));
        assertFalse(ClinVarTerms.significanceMatches(null, List.of("benign")));
    }

    @Test
    void normalizesUserInput() {
        assertEquals("uncertain_significance", ClinVarTerms.normalizeRequestedTerm("VUS"));
        assertEquals("likely_pathogenic", ClinVarTerms.normalizeRequestedTerm("Likely pathogenic"));
    }

    @Test
    void mapsReviewStatusToStars() {
        assertEquals(4, ClinVarTerms.reviewStars("practice_guideline"));
        assertEquals(3, ClinVarTerms.reviewStars("reviewed_by_expert_panel"));
        assertEquals(2, ClinVarTerms.reviewStars("criteria_provided,_multiple_submitters,_no_conflicts"));
        assertEquals(1, ClinVarTerms.reviewStars("criteria_provided,_single_submitter"));
        assertEquals(1, ClinVarTerms.reviewStars("criteria_provided,_conflicting_classifications"));
        assertEquals(0, ClinVarTerms.reviewStars("no_assertion_criteria_provided"));
        assertEquals(0, ClinVarTerms.reviewStars("no_classification_provided"));
        assertEquals(0, ClinVarTerms.reviewStars(null));
    }
}
