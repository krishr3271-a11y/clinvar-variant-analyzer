package org.vcfanalyzer;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;

class VariantTypeTest {

    @Test
    void classifiesAlleles() {
        assertEquals(VariantType.SNV, VariantType.classify("A", "G"));
        assertEquals(VariantType.INSERTION, VariantType.classify("T", "TA"));
        assertEquals(VariantType.DELETION, VariantType.classify("AGT", "A"));
        assertEquals(VariantType.MNV, VariantType.classify("AC", "GT"));
        assertEquals(VariantType.COMPLEX, VariantType.classify("AC", "GTT"));
        assertEquals(VariantType.SYMBOLIC, VariantType.classify("A", "<DEL>"));
        assertEquals(VariantType.SYMBOLIC, VariantType.classify("A", "A[2:3000["));
        assertEquals(VariantType.NO_ALT, VariantType.classify("A", "."));
        assertEquals(VariantType.NO_ALT, VariantType.classify("A", "*"));
    }

    @Test
    void transitionsAreWithinPurinesOrPyrimidines() {
        assertTrue(VariantType.isTransition('A', 'G'));
        assertTrue(VariantType.isTransition('g', 'a'));
        assertTrue(VariantType.isTransition('C', 'T'));
        assertTrue(VariantType.isTransition('T', 'C'));
        assertFalse(VariantType.isTransition('A', 'C'));
        assertFalse(VariantType.isTransition('A', 'T'));
        assertFalse(VariantType.isTransition('G', 'C'));
        assertFalse(VariantType.isTransition('G', 'T'));
    }

    @Test
    void parsesUserTypeNames() {
        assertEquals(VariantType.SNV, VariantType.parse("snp"));
        assertEquals(VariantType.DELETION, VariantType.parse("del"));
        assertThrows(IllegalArgumentException.class, () -> VariantType.parse("bogus"));
    }
}
