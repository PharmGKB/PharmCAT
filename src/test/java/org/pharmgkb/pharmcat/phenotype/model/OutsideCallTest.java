package org.pharmgkb.pharmcat.phenotype.model;

import java.util.List;
import java.util.regex.Matcher;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.pharmgkb.pharmcat.Env;
import org.pharmgkb.pharmcat.reporter.BadOutsideCallException;

import static org.junit.jupiter.api.Assertions.*;


/**
 * This is a JUnit test for {@link OutsideCall}.
 *
 * @author Mark Woon
 */
class OutsideCallTest {
  private static Env s_env;

  @BeforeAll
  static void prepare() throws Exception {
    s_env = new Env();
  }


  @Test
  void checkActivityScoreWarning() {
    assertTrue(new OutsideCall(s_env, "CYP2D6\t\t\t1.0", 1).getWarnings().isEmpty());
    assertTrue(new OutsideCall(s_env, "CYP2D6\t\tIntermediate Metabolizer", 1).getWarnings().isEmpty());
    assertTrue(new OutsideCall(s_env, "CYP2B6\t\tNormal Metabolizer", 1).getWarnings().isEmpty());
    assertEquals(List.of("CYP2B6 does not use activity scores, so PharmCAT cannot provide recommendations from " +
            "this call. Provide a diplotype or phenotype instead."),
        new OutsideCall(s_env, "CYP2B6\t\t\t1.0", 1).getWarnings());
  }

  @Test
  void checkCyp2d6SuballelePattern() {
    Matcher m = OutsideCall.CYP2D6_SUBALLELE_PATTERN.matcher("*1.0001");
    assertTrue(m.matches());
    assertEquals("*1", m.group(1));

    m = OutsideCall.CYP2D6_SUBALLELE_PATTERN.matcher("*2");
    assertFalse(m.matches());


    OutsideCall oc = new OutsideCall(s_env, "CYP2D6\t*2/*2.001", 1);
    assertEquals("*2/*2", oc.getDiplotype());
    assertEquals(1, oc.getWarnings().size());

    oc = new OutsideCall(s_env, "CYP2D6\t*2.001/*3.024", 1);
    assertEquals("*2/*3", oc.getDiplotype());
    assertEquals(2, oc.getWarnings().size());
  }

  @Test
  void checkHlaSuballelePattern() {
    Matcher m = OutsideCall.HLA_SUBALLELE_PATTERN.matcher("*07:02:04:03");
    assertTrue(m.matches());
    assertEquals("*07:02", m.group(1));

    m = OutsideCall.HLA_SUBALLELE_PATTERN.matcher("*02:01");
    assertFalse(m.matches());

    OutsideCall oc = new OutsideCall(s_env, "HLA-A\t*02:02:02/*02:01", 1);
    assertEquals("*02:02/*02:01", oc.getDiplotype());
    assertEquals(1, oc.getWarnings().size());

    oc = new OutsideCall(s_env, "HLA-A\tA*02:02:02/A*02:01", 1);
    assertEquals("*02:02/*02:01", oc.getDiplotype());
    assertEquals(2, oc.getWarnings().size());

    oc = new OutsideCall(s_env, "HLA-A\tA*02:02:02/*02:01", 1);
    assertEquals("*02:02/*02:01", oc.getDiplotype());
    assertEquals(1, oc.getWarnings().size());

    assertThrows(BadOutsideCallException.class, () -> {
      new OutsideCall(s_env, "HLA-A\tB*02:02/*02:01", 1);
    }, "Invalid HLA-A allele: 'B*02:02'.");
  }


  @Test
  void testBad() {
    assertThrows(BadOutsideCallException.class, () -> {
      try {
        new OutsideCall(s_env, "CYP2D6", 1);
      } catch (BadOutsideCallException ex) {
        System.out.println(ex.getMessage());
        throw ex;
      }
    });

    assertThrows(BadOutsideCallException.class, () -> {
      try {
        new OutsideCall(s_env, "CYP2D6\t", 2);
      } catch (BadOutsideCallException ex) {
        System.out.println(ex.getMessage());
        throw ex;
      }
    });

    assertThrows(BadOutsideCallException.class, () -> {
      try {
        new OutsideCall(s_env, "CYP2D6\t   ", 3);
      } catch (BadOutsideCallException ex) {
        System.out.println(ex.getMessage());
        throw ex;
      }
    });

    assertThrows(BadOutsideCallException.class, () -> {
      try {
        new OutsideCall(s_env, "CYP2D6\tCYP2D6 *1/CYP2D6 *2/CYP2D6 *3", 4);
      } catch (BadOutsideCallException ex) {
        System.out.println(ex.getMessage());
        throw ex;
      }
    });
  }

  @Test
  void testGood() {
    new OutsideCall(s_env, "CYP2D6\t*1", 1);
    new OutsideCall(s_env, "CYP2D6\t*1\t",2);
    new OutsideCall(s_env, "CYP2D6\t*1\t\t",3);
    new OutsideCall(s_env, "CYP2D6\t\tIM", 4);
    new OutsideCall(s_env, "CYP2D6\t\t\t2.0", 5);
    new OutsideCall(s_env, "CYP2D6\t*1\tIM\t", 6);
    new OutsideCall(s_env, "CYP2D6\t*1\tIM\t2.0", 7);
    new OutsideCall(s_env, "CYP2D6\t*1\t\t2.0", 8);
    new OutsideCall(s_env, "CYP2D6\t\tIM\2.0", 9);

    OutsideCall oc = new OutsideCall(s_env, "UGT1A1\t*80+*28", 11);
    assertEquals(0, oc.getWarnings().size());

    // "+" gets normalized, *2 is undocumented
    oc = new OutsideCall(s_env, "UGT1A1\t*2/*80 + *28", 11);
    assertEquals("*2/*80+*28", oc.getDiplotype());
    assertEquals(2, oc.getWarnings().size());
    assertEquals(1, oc.getWarnings().stream().filter(w -> w.startsWith("Undocumented")).count());
    assertEquals(1, oc.getWarnings().stream().filter(w -> w.startsWith("Converting")).count());

    oc = new OutsideCall(s_env, "UGT1A1\t[*80 + *28]/*1", 11);
    //oc.getWarnings().forEach(System.out::println);
    assertEquals("[*80 + *28]/*1", oc.getDiplotype());
    assertEquals(1, oc.getWarnings().size());
    assertTrue(oc.getWarnings().get(0).startsWith("Undocumented"));
  }


  @Test
  void testNormalizePlus() {
    // CYP2D6 uses " + "
    OutsideCall oc = new OutsideCall(s_env, "CYP2D6\t*68 + *4/*10", 1);
    assertEquals("*68 + *4/*10", oc.getDiplotype());
    assertEquals(0, oc.getWarnings().size());

    for (String call : List.of("*68+*4/*10", "*68 +*4/*10", "*68+ *4/*10", "*68  +  *4/*10")) {
      oc = new OutsideCall(s_env, "CYP2D6\t" + call, 1);
      assertEquals("*68 + *4/*10", oc.getDiplotype(), call);
      assertEquals(List.of("Converting outside call for CYP2D6 from '" + call.substring(0, call.indexOf("/")) +
          "', to '*68 + *4'."), oc.getWarnings(), call);
    }

    oc = new OutsideCall(s_env, "CYP2D6\t*13+*68x2+*4/*36+*10", 1);
    assertEquals("*13 + *68x2 + *4/*36 + *10", oc.getDiplotype());
    assertEquals(List.of(
        "Converting outside call for CYP2D6 from '*13+*68x2+*4', to '*13 + *68x2 + *4'.",
        "Converting outside call for CYP2D6 from '*36+*10', to '*36 + *10'."
    ), oc.getWarnings());

    // UGT1A1 uses "+"
    oc = new OutsideCall(s_env, "UGT1A1\t*1/*80 + *28", 1);
    assertEquals("*1/*80+*28", oc.getDiplotype());
    assertEquals(List.of("Converting outside call for UGT1A1 from '*80 + *28', to '*80+*28'."), oc.getWarnings());

    // sub-alleles in tandem arrangements
    oc = new OutsideCall(s_env, "CYP2D6\t*68.001 + *4.001/*10", 1);
    assertEquals("*68 + *4/*10", oc.getDiplotype());
    assertEquals(List.of("PharmCAT does not support sub-alleles for CYP2D6. Using '*68 + *4' instead of " +
        "'*68.001 + *4.001'."), oc.getWarnings());

    oc = new OutsideCall(s_env, "CYP2D6\t*36.002+*10.003/*1", 1);
    assertEquals("*36 + *10/*1", oc.getDiplotype());
    assertEquals(2, oc.getWarnings().size());
    assertEquals(0, oc.getWarnings().stream().filter(w -> w.startsWith("Undocumented")).count());

    // combinations are left alone
    oc = new OutsideCall(s_env, "CYP2D6\t[*3+*4]/*1", 1);
    assertEquals("[*3+*4]/*1", oc.getDiplotype());

    // but sub-alleles in combinations are stripped
    oc = new OutsideCall(s_env, "CYP2D6\t[*2.001 + *3.002]/*1", 1);
    assertEquals("[*2 + *3]/*1", oc.getDiplotype());
    assertEquals(2, oc.getWarnings().size());
    assertEquals("PharmCAT does not support sub-alleles for CYP2D6. Using '[*2 + *3]' instead of " +
        "'[*2.001 + *3.002]'.", oc.getWarnings().get(0));
    assertTrue(oc.getWarnings().get(1).startsWith("Undocumented"));

    // other genes are left alone
    oc = new OutsideCall(s_env, "DPYD\tc.1905+1G>A (*2A)/Reference", 1);
    assertEquals("c.1905+1G>A (*2A)/Reference", oc.getDiplotype());
    assertEquals(0, oc.getWarnings().size());
  }


  @Test
  void testNoCall() {
    OutsideCall oc = new OutsideCall(s_env, "CYP2D6\t.", 1);
    assertNull(oc.getDiplotype());

    oc = new OutsideCall(s_env, "CYP2D6\t./.", 1);
    assertNull(oc.getDiplotype());
  }
}
