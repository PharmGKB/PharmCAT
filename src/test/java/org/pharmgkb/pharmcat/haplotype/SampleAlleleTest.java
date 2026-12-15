package org.pharmgkb.pharmcat.haplotype;

import com.google.common.collect.Lists;
import com.google.common.collect.Sets;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;


/**
 * JUnit test for {@link SampleAllele}.
 *
 * @author Mark Woon
 */
class SampleAlleleTest {


  @Test
  void testCompare() {

    SampleAllele sa1 = new SampleAllele("chr1", 1, "A", "A", true, Lists.newArrayList("A", "G"), "0/0");
    SampleAllele sa2 = new SampleAllele("chr1", 2, "A", "A", true, Lists.newArrayList("A", "G"), "0/0");
    SampleAllele sa3 = new SampleAllele("chr2", 1, "A", "A", true, Lists.newArrayList("A", "G"), "0/0");
    SampleAllele sa4 = new SampleAllele("chrX", 1, "A", "A", true, Lists.newArrayList("A", "G"), "0/0");
    SampleAllele sa5 = new SampleAllele("chrY", 1, "A", "A", true, Lists.newArrayList("A", "G"), "0/0");
    SampleAllele sa6 = new SampleAllele("chr11", 1, "A", "A", true, Lists.newArrayList("A", "G"), "0/0");

    assertSame(Sets.newTreeSet(Sets.newHashSet(sa1, sa2)).first(), sa1);
    assertSame(Sets.newTreeSet(Sets.newHashSet(sa2, sa1)).first(), sa1);
    assertSame(Sets.newTreeSet(Sets.newHashSet(sa2, sa3)).first(), sa2);
    assertSame(Sets.newTreeSet(Sets.newHashSet(sa6, sa2)).first(), sa2);
    assertSame(Sets.newTreeSet(Sets.newHashSet(sa1, sa4)).first(), sa1);
    assertSame(Sets.newTreeSet(Sets.newHashSet(sa4, sa5)).first(), sa4);
    assertSame(Sets.newTreeSet(Sets.newHashSet(sa5, sa4)).first(), sa4);
  }


  /**
   * A haploid GT on a chromosome that always comes in pairs is treated as a partial genotype (like {@code 1|.}), but
   * is shown as it was given.
   */
  @Test
  void testHaploidOnDiploidChromosomeIsPartial() {
    SampleAllele sa = new SampleAllele("chr6", 18130687, "C", null, true, Lists.newArrayList("T", "C"), "1");
    assertEquals("C", sa.getVcfCall());
    assertEquals(".", sa.getComputedAllele2());
    assertNull(sa.getAllele2());
  }

  @Test
  void testHaploidOnChrXStaysHaploid() {
    SampleAllele sa = new SampleAllele("chrX", 154536002, "T", null, true, Lists.newArrayList("C", "T"), "1");
    assertEquals("T", sa.getVcfCall());
    assertNull(sa.getComputedAllele2());
  }
}
