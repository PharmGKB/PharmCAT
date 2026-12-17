package org.pharmgkb.pharmcat;

import java.util.Set;
import java.util.TreeSet;
import java.util.stream.Collectors;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.TestInfo;
import org.pharmgkb.pharmcat.reporter.format.html.ReportHelpers;
import org.pharmgkb.pharmcat.reporter.model.MessageAnnotation;
import org.pharmgkb.pharmcat.reporter.model.result.GeneReport;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;


/**
 * This JUnit test validates CYP2C19 warning messages through the pipeline.
 * <p>
 * The test cases come from the curators' "CYP2C19 test cases" spreadsheet: only the variants listed are non-reference,
 * every other CYP2C19 position is reference.
 *
 * @author Mark Woon
 */
class Cyp2c19Test {
  private static final String sf_s1s2rs58973490 = "CYP2C19 *1/*2 rs58973490 warning";
  private static final String sf_s1s2rs12769205 = "CYP2C19 *1/*2 rs12769205 warning";
  private static final String sf_s1s2both = "CYP2C19 *1/*2 rs58973490, rs12769205 warning";
  private static final String sf_s2s38rs58973490 = "CYP2C19 *2/*38 rs58973490 warning";
  private static final String sf_s2s38rs12769205 = "CYP2C19 *2/*38 rs12769205 warning";
  private static final String sf_s2s38both = "CYP2C19 *2/*38 rs58973490, rs12769205 warning";
  private static final String sf_s38s44 = "CYP2C19 *38/*44 warning";


  @BeforeAll
  static void prepare() {
    ReportHelpers.setDebugMode(true);
    TestUtils.setSaveTestOutput(true);
  }

  @AfterEach
  void deleteDirectory(TestInfo testInfo) {
    TestUtils.deleteTestOutputDirectory(testInfo);
  }


  @Test
  void test2c19_1(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs58973490", "G", "A",
        "rs4244285", "G", "A",
        "rs3758581", "G", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*1/*2");
    assertMessages(testWrapper, sf_s1s2rs58973490);
  }

  @Test
  void test2c19_2(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs12769205", "G", "A",
        "rs58973490", "G", "A",
        "rs4244285", "G", "A",
        "rs3758581", "G", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*1/*2");
    assertMessages(testWrapper, sf_s1s2both);
  }

  @Test
  void test2c19_3(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs12769205", "G", "A",
        "rs4244285", "G", "A",
        "rs3758581", "G", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*1/*2");
    assertMessages(testWrapper, sf_s1s2rs12769205);
  }

  @Test
  void test2c19_4(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs4244285", "G", "A",
        "rs3758581", "G", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*1/*2");
    assertMessages(testWrapper);
  }

  @Test
  void test2c19_5(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs58973490", "G", "A",
        "rs4244285", "G", "A",
        "rs3758581", "A", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*2/*38");
    assertMessages(testWrapper, sf_s2s38rs58973490);
  }

  @Test
  void test2c19_6(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs12769205", "G", "A",
        "rs4244285", "G", "A",
        "rs3758581", "A", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*2/*38");
    assertMessages(testWrapper, sf_s2s38rs12769205);
  }

  @Test
  void test2c19_7(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs12769205", "G", "A",
        "rs58973490", "G", "A",
        "rs4244285", "G", "A",
        "rs3758581", "A", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*2/*38");
    assertMessages(testWrapper, sf_s2s38both);
  }

  @Test
  void test2c19_8(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs4244285", "G", "A",
        "rs3758581", "A", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*2/*38");
    assertMessages(testWrapper);
  }

  @Test
  void test2c19_9(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs17882687", "A", "C",
        "rs12769205", "G", "A",
        "rs4244285", "G", "A",
        "rs3758581", "A", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*2/*15", "*2/*35");
    assertMessages(testWrapper);
  }

  @Test
  void test2c19_10(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = run(testInfo,
        "rs12248560", "C", "T",
        "rs59734894", "C", "T",
        "rs3758581", "A", "G");
    testWrapper.testPrintCpicCalls("CYP2C19", "*38/*44");
    assertMessages(testWrapper, sf_s38s44);
  }


  /**
   * Runs the pipeline on CYP2C19 with the given variants (as rsid, allele 1, allele 2 triplets).
   */
  private PipelineWrapper run(TestInfo testInfo, String... variants) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    TestVcfBuilder vcfBuilder = testWrapper.getVcfBuilder()
        .reference("CYP2C19");
    for (int x = 0; x < variants.length; x += 3) {
      vcfBuilder.variation("CYP2C19", variants[x], variants[x + 1], variants[x + 2]);
    }
    testWrapper.execute();
    testWrapper.testCalledByMatcher("CYP2C19");
    return testWrapper;
  }

  /**
   * Checks that CYP2C19 has exactly the given ambiguity messages, by rule name.
   */
  private void assertMessages(PipelineWrapper testWrapper, String... ruleNames) {
    GeneReport report = testWrapper.getContext().getGeneReport("CYP2C19");
    assertNotNull(report);
    Set<String> names = report.getMessages().stream()
        .filter(m -> m.getExceptionType().equals(MessageAnnotation.TYPE_AMBIGUITY))
        .map(MessageAnnotation::getName)
        .map(String::trim)
        .collect(Collectors.toCollection(TreeSet::new));
    assertEquals(new TreeSet<>(Set.of(ruleNames)), names);
  }
}
