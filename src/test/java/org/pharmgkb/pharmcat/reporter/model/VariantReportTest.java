package org.pharmgkb.pharmcat.reporter.model;

import org.junit.jupiter.api.Test;
import org.pharmgkb.pharmcat.haplotype.model.Variant;

import static org.junit.jupiter.api.Assertions.*;


/**
 * Test the {@link VariantReport} object
 *
 * @author Ryan Whaley
 */
class VariantReportTest {

  @Test
  void testSetCall() {
    Variant variant = new Variant(1, "rs0", "A|A", "foo");
    VariantReport variantReport = new VariantReport("chr1", "CFTR", variant);
    assertEquals("A|A", variantReport.getCall());
    assertFalse(variantReport.isMissing());

    Variant secondVariant = new Variant(2, "rs00", "|", "foo");
    VariantReport secondReport = new VariantReport("chr1", "CFTR", secondVariant);
    assertNull(secondReport.getCall());
    assertTrue(secondReport.isMissing());
  }

  @Test
  void testPartialCall() {
    // a partial call can be shown, but still counts as missing
    for (String call : new String[] {"T/.", "T|.", "./T", "T"}) {
      VariantReport variantReport = new VariantReport("chr1", "DPYD", new Variant(1, "rs0", call, "foo"));
      variantReport.setReferenceAllele("C");
      assertEquals(call, variantReport.getCall());
      assertTrue(variantReport.isPartial(), call);
      assertTrue(variantReport.isMissing(), call);
      assertFalse(variantReport.isNonReference(), call);
      assertFalse(variantReport.isHetCall(), call);
    }

    // a single allele is complete on a chromosome that can have one copy
    VariantReport haploid = new VariantReport("chrX", "G6PD", new Variant(1, "rs0", "T", "foo"));
    assertFalse(haploid.isPartial());
    assertFalse(haploid.isMissing());
  }
}
