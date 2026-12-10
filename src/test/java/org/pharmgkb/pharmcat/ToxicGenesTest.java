package org.pharmgkb.pharmcat;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import com.google.common.collect.ImmutableSortedMap;
import com.google.common.collect.Ordering;
import org.jsoup.nodes.Document;
import org.jsoup.nodes.Element;
import org.jsoup.select.Elements;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.TestInfo;
import org.pharmgkb.pharmcat.haplotype.NamedAlleleMatcher;
import org.pharmgkb.pharmcat.reporter.TextConstants;
import org.pharmgkb.pharmcat.reporter.format.html.ReportHelpers;
import org.pharmgkb.pharmcat.reporter.model.MessageAnnotation;
import org.pharmgkb.pharmcat.reporter.model.PrescribingGuidanceSource;
import org.pharmgkb.pharmcat.reporter.model.VariantReport;
import org.pharmgkb.pharmcat.reporter.model.result.DrugReport;
import org.pharmgkb.pharmcat.reporter.model.result.GeneReport;
import org.pharmgkb.pharmcat.reporter.model.result.Genotype;
import org.pharmgkb.pharmcat.reporter.model.result.GuidelineReport;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.pharmgkb.pharmcat.PipelineTest.*;


/**
 * These are JUnit tests for toxic genes.
 * These are genes in the {@link NamedAlleleMatcher#TREAT_UNDOCUMENTED_VARIATIONS_AS_REFERENCE} list.
 *
 * @author Mark Woon
 */
class ToxicGenesTest {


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
  void testUncallable_partial_haplotype(TestInfo testInfo) throws Exception {

    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .variation("TPMT", "rs1256618794", "C", "A") // C -> A
        .variation("TPMT", "rs753545734", "C", "C") // C -> T
    ;
    Path vcfFile = testWrapper.execute();

    List<String> expectedCalls = UNKNOWN_CALL;

    testWrapper.testNotCalledByMatcher("TPMT");
    testWrapper.testSourceDiplotypes("TPMT", expectedCalls);
    testWrapper.testRecommendedDiplotypes("TPMT", expectedCalls);
    testWrapper.testPrintCalls("TPMT", List.of(TextConstants.UNCALLED));

    Document document = readHtmlReport(vcfFile);
    htmlCheckGenes(document,
        new ImmutableSortedMap.Builder<String, List<String>>(Ordering.natural())
            .put("TPMT", UNKNOWN_CALL)
            .build(),
        null,
        null);
  }


  /**
   * A gene that is called from a partial or single-allele genotype has data, even if that is its only record.
   */
  @Test
  void testCalledFromOnlyPartialRecord(TestInfo testInfo) throws Exception {
    Map<String, String> expectedCalls = Map.of("1/.", "T/.", "1|.", "T|.", "./1", "./T", "1", "T");
    for (String gt : expectedCalls.keySet()) {
      PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
      Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("only-partial.vcf");
      Files.writeString(vcfFile, """
          ##fileformat=VCFv4.2
          ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_1
          chr1\t97450058\trs3918290\tC\tT\t.\tPASS\t.\tGT\t%s
          """.formatted(gt));
      testWrapper.executeWithVcf(vcfFile);

      GeneReport geneReport = testWrapper.getContext().getGeneReport("DPYD");
      assertFalse(geneReport.isNoData(), "GT=" + gt);
      assertFalse(ReportHelpers.amdNoCall(geneReport), "GT=" + gt);
      testWrapper.testPrintCalls("DPYD", "c.1905+1G>A (*2A)/g.97450058?");

      // the allele table shows the genotype as it was given, but it still counts as missing
      VariantReport vr = geneReport.findVariantReport("rs3918290").orElseThrow();
      assertEquals(expectedCalls.get(gt), vr.getCall(), "GT=" + gt);
      assertTrue(vr.isPartial(), "GT=" + gt);
      assertTrue(vr.isMissing(), "GT=" + gt);
      assertTrue(geneReport.isMissingVariants(), "GT=" + gt);
      Element row = readHtmlReport(vcfFile).getElementById("chr1_97450058");
      assertNotNull(row, "GT=" + gt);
      Element cell = row.child(2);
      assertEquals(expectedCalls.get(gt) + " Partially missing", cell.text(), "GT=" + gt);
      assertTrue(cell.hasClass("missingVariant"), "GT=" + gt);
      assertTrue(row.parents().select("section.gene").text()
          .contains("83 missing or partially missing positions of the total 83 positions"), "GT=" + gt);
      // a call from a single chromosome stands out
      assertEquals(1,
          row.parents().select("section.gene div.alert-danger.single-chromosome").size(), "GT=" + gt);
      assertEquals(0, row.parents().select("section.gene div.alert-warning.single-chromosome").size(), "GT=" + gt);
    }
  }


  /**
   * A gene that is not called has data if its only record is a partial or single-allele genotype with a variant, and
   * the report says why it is not called.  A lone reference allele is discarded, which leaves the gene with no data.
   */
  @Test
  void testNotCalledFromOnlyPartialRecord(TestInfo testInfo) throws Exception {
    Map<String, String> expectedCalls = Map.of("1/.", "C/.", "1|.", "C|.", "./1", "./C", "1", "C");
    for (String gt : List.of("1/.", "1|.", "./1", "1", "0/.", "0")) {
      PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
      Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("only-partial.vcf");
      Files.writeString(vcfFile, """
          ##fileformat=VCFv4.2
          ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_1
          chr6\t18130687\trs1142345\tT\tC\t.\tPASS\t.\tGT\t%s
          """.formatted(gt));
      testWrapper.executeWithVcf(vcfFile);

      GeneReport geneReport = testWrapper.getContext().getGeneReport("TPMT");
      testWrapper.testNotCalledByMatcher("TPMT");
      Element row = readHtmlReport(vcfFile).getElementById("chr6_18130687");
      if (!expectedCalls.containsKey(gt)) {
        assertTrue(geneReport.isNoData(), "GT=" + gt);
        assertNull(row, "GT=" + gt);
        continue;
      }
      assertFalse(geneReport.isNoData(), "GT=" + gt);
      assertFalse(ReportHelpers.amdNoCall(geneReport), "GT=" + gt);
      assertNotNull(row, "GT=" + gt);
      assertEquals(expectedCalls.get(gt) + " Partially missing", row.child(2).text(), "GT=" + gt);
      assertEquals(1, row.parents().select("section.gene div.alert-danger.partial-genotype").size(), "GT=" + gt);
      // the note on its drugs does not talk about a genotype that was not matched
      DrugReport drugReport = testWrapper.getContext().getDrugReport(PrescribingGuidanceSource.CPIC_GUIDELINE,
          "azathioprine");
      assertNotNull(drugReport, "GT=" + gt);
      assertEquals(List.of("Some position data used to define TPMT alleles is missing. See <a href=\"#TPMT\">TPMT</a> " +
              "in Section III for more information."),
          drugReport.getMessages().stream()
              .filter(m -> m.getName().equals("missing-variants"))
              .map(MessageAnnotation::getMessage)
              .toList(), "GT=" + gt);
    }
  }


  @Test
  void cacna1sRef_ryr1Ref(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .reference("CACNA1S")
        .reference("RYR1");
    Path vcfFile = testWrapper.execute();

    List<String> expectedCalls = List.of(TextConstants.HOMOZYGOUS_REFERENCE);

    testWrapper.testCalledByMatcher("CACNA1S", "RYR1");

    testWrapper.testSourceDiplotypes("CACNA1S", expectedCalls);
    testWrapper.testRecommendedDiplotypes("CACNA1S", expectedCallsToRecommendedDiplotypes(expectedCalls));
    testWrapper.testPrintCalls("CACNA1S", expectedCalls);

    testWrapper.testSourceDiplotypes("RYR1", expectedCalls);
    testWrapper.testRecommendedDiplotypes("RYR1", expectedCallsToRecommendedDiplotypes(expectedCalls));
    testWrapper.testPrintCalls("RYR1", expectedCalls);

    // each gene has its own annotation which means there should be 2 CPIC annotations matched, one for each gene
    testWrapper.testMatchedAnnotations("desflurane", PrescribingGuidanceSource.CPIC_GUIDELINE, 1);
    testWrapper.testNoMatchFromSource("desflurane", PrescribingGuidanceSource.DPWG_GUIDELINE);

    Document document = readHtmlReport(vcfFile);
    htmlChecks(document, new ImmutableSortedMap.Builder<String, List<String>>(Ordering.natural())
            .put("CACNA1S", expectedCalls)
            .put("RYR1", expectedCalls)
            .build(),
        "desflurane", RecPresence.YES, RecPresence.NO);
  }


  @Test
  void testG6pdRef_male(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .male()
        .reference("G6PD");
    Path vcfFile = testWrapper.execute();

    testWrapper.testCalledByMatcher("G6PD");
    testWrapper.testReportable("G6PD");

    Document document = readHtmlReport(vcfFile);
    Elements g6pdSections = document.select(".gene.G6PD");
    assertEquals(1, g6pdSections.size());
    Elements g6pdCallElems = g6pdSections.get(0).getElementsByClass("genotype-result");
    assertEquals(1, g6pdCallElems.size());
    assertEquals("B (reference)", g6pdCallElems.text());
  }

  @Test
  void testG6pd_Ref_female(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .female()
        .reference("G6PD");
    Path vcfFile = testWrapper.execute();

    testWrapper.testCalledByMatcher("G6PD");
    testWrapper.testReportable("G6PD");

    Document document = readHtmlReport(vcfFile);
    Elements g6pdSections = document.select(".gene.G6PD");
    assertEquals(1, g6pdSections.size());
    Elements g6pdCallElems = g6pdSections.get(0).getElementsByClass("genotype-result");
    assertEquals(1, g6pdCallElems.size());
    assertEquals("B (reference)/B (reference)", g6pdCallElems.text());
  }

  @Test
  void testG6pd_MDPSCB_male(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .male()
        .reference("G6PD")
        .variation("G6PD", "rs5030868", "A");
    Path vcfFile = testWrapper.execute();

    String gene = "G6PD";
    List<String> expectedCalls = List.of("Mediterranean, Dallas, Panama, Sassari, Cagliari, Birmingham");

    testWrapper.testCalledByMatcher(gene);
    testWrapper.testSourceDiplotypes(gene, expectedCalls);
    testWrapper.testRecommendedDiplotypes(gene, expectedCalls);
    testWrapper.testReportable(gene);
    testWrapper.testPrintCalls(gene, expectedCalls);

    Document document = readHtmlReport(vcfFile);
    htmlChecks(document, gene, expectedCalls, "aspirin", RecPresence.NO, RecPresence.NO);
  }

  @Test
  void testG6pd_MDPSCB_female_homo(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .reference("G6PD")
        .variation("G6PD", "rs5030868", "A", "A");
    Path vcfFile = testWrapper.execute();

    String gene = "G6PD";
    List<String> expectedCalls = List.of("Mediterranean, Dallas, Panama, Sassari, Cagliari, Birmingham/Mediterranean, Dallas, Panama, Sassari, Cagliari, Birmingham");

    testWrapper.testCalledByMatcher(gene);
    testWrapper.testSourceDiplotypes(gene, expectedCalls);
    testWrapper.testRecommendedDiplotypes(gene, expectedCallsToRecommendedDiplotypes(expectedCalls));
    testWrapper.testReportable(gene);
    testWrapper.testPrintCalls(gene, expectedCalls);

    Document document = readHtmlReport(vcfFile);
    htmlChecks(document, gene, expectedCalls, "aspirin", RecPresence.NO, RecPresence.NO);
  }

  @Test
  void testG6pd_MDPSCB_female_het(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .reference("G6PD")
        .variation("G6PD", "rs5030868", "G", "A");
    Path vcfFile = testWrapper.execute();

    String gene = "G6PD";
    List<String> expectedCalls = List.of("B (reference)/Mediterranean, Dallas, Panama, Sassari, Cagliari, Birmingham");

    testWrapper.testCalledByMatcher(gene);
    testWrapper.testSourceDiplotypes(gene, expectedCalls);
    testWrapper.testRecommendedDiplotypes(gene, expectedCallsToRecommendedDiplotypes(expectedCalls));
    testWrapper.testReportable(gene);
    testWrapper.testPrintCalls(gene, expectedCalls);

    Document document = readHtmlReport(vcfFile);
    htmlChecks(document, gene, expectedCalls, "aspirin", RecPresence.NO, RecPresence.NO);
  }


  @Test
  void testG6pd_chatham_male(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .male()
        .reference("G6PD")
        .variation("G6PD", "rs5030869", "T");
    Path vcfFile = testWrapper.execute();

    String gene = "G6PD";
    List<String> expectedCalls = List.of("Chatham");

    testWrapper.testCalledByMatcher(gene);
    testWrapper.testSourceDiplotypes(gene, expectedCalls);
    testWrapper.testRecommendedDiplotypes(gene, expectedCalls);
    testWrapper.testReportable(gene);
    testWrapper.testPrintCalls(gene, expectedCalls);

    Document document = readHtmlReport(vcfFile);
    htmlChecks(document, gene, expectedCalls, "aspirin", RecPresence.NO, RecPresence.NO);
  }

  @Test
  void testG6pd_chatham_female_homo(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .reference("G6PD")
        .variation("G6PD", "rs5030869", "T", "T");
    Path vcfFile = testWrapper.execute();

    String gene = "G6PD";
    List<String> expectedCalls = List.of("Chatham/Chatham");

    testWrapper.testCalledByMatcher(gene);
    testWrapper.testSourceDiplotypes(gene, expectedCalls);
    testWrapper.testRecommendedDiplotypes(gene, expectedCallsToRecommendedDiplotypes(expectedCalls));
    testWrapper.testReportable(gene);
    testWrapper.testPrintCalls(gene, expectedCalls);

    Document document = readHtmlReport(vcfFile);
    htmlChecks(document, gene, expectedCalls, "aspirin", RecPresence.NO, RecPresence.NO);
  }

  @Test
  void testG6pd_chatham_female_het(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .reference("G6PD")
        .variation("G6PD", "rs5030869", "C", "T");
    Path vcfFile = testWrapper.execute();

    String gene = "G6PD";
    List<String> expectedCalls = List.of("B (reference)/Chatham");

    testWrapper.testCalledByMatcher(gene);
    testWrapper.testSourceDiplotypes(gene, expectedCalls);
    testWrapper.testRecommendedDiplotypes(gene, expectedCallsToRecommendedDiplotypes(expectedCalls));
    testWrapper.testReportable(gene);
    testWrapper.testPrintCalls(gene, expectedCalls);

    Document document = readHtmlReport(vcfFile);
    htmlChecks(document, gene, expectedCalls, "aspirin", RecPresence.NO, RecPresence.NO);
  }

  @Test
  void testG6pd_Arakawa_male(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .male()
        .reference("G6PD")
        .variation("G6PD", "chrX", 154532082, "A");
    Path vcfFile = testWrapper.execute();

    testWrapper.testCalledByMatcher("G6PD");
    testWrapper.testReportable("G6PD");

    Document document = readHtmlReport(vcfFile);
    Elements g6pdSections = document.select(".gene.G6PD");
    assertEquals(1, g6pdSections.size());
    Elements g6pdCallElems = g6pdSections.get(0).getElementsByClass("genotype-result");
    assertEquals(1, g6pdCallElems.size());
    assertEquals("Arakawa", g6pdCallElems.text());
  }

  @Test
  void testG6pd_Arakawa_female_het(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .female()
        .reference("G6PD")
        .variation("G6PD", "chrX", 154532082, "G", "A");
    Path vcfFile = testWrapper.execute();

    testWrapper.testCalledByMatcher("G6PD");
    testWrapper.testReportable("G6PD");

    Document document = readHtmlReport(vcfFile);
    Elements g6pdSections = document.select(".gene.G6PD");
    assertEquals(1, g6pdSections.size());
    Elements g6pdCallElems = g6pdSections.get(0).getElementsByClass("genotype-result");
    assertEquals(1, g6pdCallElems.size());
    assertEquals("Arakawa/B (reference)", g6pdCallElems.text());
  }

  @Test
  void testG6pd_Arakawa_female_homo(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .female()
        .reference("G6PD")
        .variation("G6PD", "chrX", 154532082, "A", "A");
    Path vcfFile = testWrapper.execute();

    testWrapper.testCalledByMatcher("G6PD");
    testWrapper.testReportable("G6PD");

    Document document = readHtmlReport(vcfFile);
    Elements g6pdSections = document.select(".gene.G6PD");
    assertEquals(1, g6pdSections.size());
    Elements g6pdCallElems = g6pdSections.get(0).getElementsByClass("genotype-result");
    assertEquals(1, g6pdCallElems.size());
    assertEquals("Arakawa/Arakawa", g6pdCallElems.text());
  }


  @Test
  void testNudt15Ref(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .reference("NUDT15");
    testWrapper.execute();

    testWrapper.testPrintCpicCalls("NUDT15", "*1/*1");
    testWrapper.testRecommendedDiplotypes("NUDT15", "*1", "*1");

    testWrapper.testMatchedAnnotations("azathioprine", 2);
    testWrapper.testMatchedAnnotations("mercaptopurine", 2);
    testWrapper.testAnyMatchFromSource("mercaptopurine", PrescribingGuidanceSource.CPIC_GUIDELINE);
    testWrapper.testAnyMatchFromSource("mercaptopurine", PrescribingGuidanceSource.DPWG_GUIDELINE);
    testWrapper.testMatchedAnnotations("thioguanine", 2);
    testWrapper.testAnyMatchFromSource("thioguanine", PrescribingGuidanceSource.CPIC_GUIDELINE);
    testWrapper.testAnyMatchFromSource("thioguanine", PrescribingGuidanceSource.DPWG_GUIDELINE);
  }

  @Test
  void testNudt15S3Wobble(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .variation("NUDT15", "rs746071566", "GAGTCG(3)", "GAGTCG(4)")
        .variation("NUDT15", "rs116855232", "C", "T")
    ;
    testWrapper.execute();

    testWrapper.testCalledByMatcher("NUDT15");
    testWrapper.testPrintCpicCalls("NUDT15", "*1/*3");
    testWrapper.testRecommendedDiplotypes("NUDT15", "*1", "*3");

    DrugReport azaReport = testWrapper.getContext().getDrugReport(PrescribingGuidanceSource.CPIC_GUIDELINE, "azathioprine");
    assertNotNull(azaReport);
    GuidelineReport azaCpicGuideline = azaReport.getGuidelines().iterator().next();
    List<Genotype> genotypes = Genotype.makeGenotypes(azaCpicGuideline.getGeneReports());
    assertEquals(1, genotypes.size());

    testWrapper.testMatchedAnnotations("azathioprine", 4);
  }

  @Test
  void testNudt15S3Ref(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .variation("NUDT15", "rs116855232", "C", "T")
    ;
    testWrapper.execute();

    testWrapper.testCalledByMatcher("NUDT15");
    testWrapper.testPrintCpicCalls("NUDT15", "*1/*3");
    testWrapper.testRecommendedDiplotypes("NUDT15", "*1", "*3");

    testWrapper.testMatchedAnnotations("azathioprine", 4);
    testWrapper.testMatchedAnnotations("mercaptopurine", 4);
    testWrapper.testMatchedAnnotations("thioguanine", 4);
  }


  @Test
  void testTpmtStar1s(TestInfo testInfo) throws Exception {
    PipelineWrapper testWrapper = new PipelineWrapper(testInfo, false);
    testWrapper.getVcfBuilder()
        .variation("TPMT", "rs1800460", "C", "T")
        .variation("TPMT", "rs1142345", "T", "C");
    testWrapper.execute();

    testWrapper.testCalledByMatcher("TPMT");
    testWrapper.testPrintCpicCalls("TPMT", "*1/*3A");
    testWrapper.testRecommendedDiplotypes("TPMT", "*1", "*3A");

    GeneReport tpmtReport = testWrapper.getContext().getGeneReport("TPMT");
    assertNotNull(tpmtReport);
    assertEquals(45, tpmtReport.getVariantReports().size());
  }
}
