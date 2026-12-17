package org.pharmgkb.pharmcat.haplotype;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Optional;
import java.util.Set;
import java.util.SortedSet;
import java.util.TreeSet;
import java.util.stream.Collectors;
import java.util.stream.Stream;
import com.google.common.base.Joiner;
import com.google.common.base.Preconditions;
import com.google.common.collect.Lists;
import com.google.common.collect.Sets;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.TestInfo;
import org.pharmgkb.common.util.PathUtils;
import org.pharmgkb.pharmcat.DiplotypeUtils;
import org.pharmgkb.pharmcat.Env;
import org.pharmgkb.pharmcat.ReportableException;
import org.pharmgkb.pharmcat.TestUtils;
import org.pharmgkb.pharmcat.TestVcfBuilder;
import org.pharmgkb.pharmcat.VcfFile;
import org.pharmgkb.pharmcat.definition.DefinitionReader;
import org.pharmgkb.pharmcat.definition.model.NamedAllele;
import org.pharmgkb.pharmcat.haplotype.model.BaseMatch;
import org.pharmgkb.pharmcat.haplotype.model.CombinationMatch;
import org.pharmgkb.pharmcat.haplotype.model.DiplotypeMatch;
import org.pharmgkb.pharmcat.haplotype.model.GeneCall;
import org.pharmgkb.pharmcat.haplotype.model.Result;
import org.pharmgkb.pharmcat.reporter.model.MessageAnnotation;
import org.pharmgkb.pharmcat.phenotype.Phenotyper;
import org.pharmgkb.pharmcat.reporter.ReportContext;
import org.pharmgkb.pharmcat.reporter.format.HtmlFormat;
import org.pharmgkb.pharmcat.util.DataManager;

import static org.hamcrest.MatcherAssert.assertThat;
import static org.hamcrest.Matchers.contains;
import static org.hamcrest.core.IsEqual.equalTo;
import static org.junit.jupiter.api.Assertions.*;
import static org.pharmgkb.pharmcat.util.DataManager.DEFAULT_EXEMPTIONS_FILE;


/**
 * JUnit test for {@link NamedAlleleMatcher}.
 *
 * @author Mark Woon
 */
public class NamedAlleleMatcherTest {
  private static Env s_env = null;

  @BeforeAll
  static void prepare() throws IOException, ReportableException {
    s_env = new Env();
    //TestUtils.setSaveTestOutput(true);
  }

  @AfterEach
  void deleteDirectory(TestInfo testInfo) {
    TestUtils.deleteTestOutputDirectory(testInfo);
  }


  /**
   * Helper method for running {@link NamedAlleleMatcher} using:
   * <ul>
   *   <li>{@code topCandidateOnly} = false</li>
   *   <li>{@code showUnmatched} = true</li>
   *   <li>{@code withExemptions} = true</li>
   * </ul>
   */
  static Result testMatchNamedAlleles(Env env, Path definitionFile, Path vcfFile) throws Exception {
    return testMatchNamedAlleles(env, definitionFile, vcfFile, false, false, true, true);
  }

  static Result testMatchNamedAlleles(Env env, Path definitionFile, Path vcfFile, boolean topCandidateOnly)
      throws Exception {
    return testMatchNamedAlleles(env, definitionFile, vcfFile, false, topCandidateOnly, true, true);
  }

  static Result testMatchNamedAlleles(Env env, Path definitionFile, Path vcfFile, boolean findCombination, boolean topCandidateOnly)
      throws Exception {
    return testMatchNamedAlleles(env, definitionFile, vcfFile, findCombination, topCandidateOnly, true, true);
  }

  /**
   * Helper method for running {@link NamedAlleleMatcher}.
   * This is used by the more specific gene tests.
   */
  static Result testMatchNamedAlleles(Env env, Path definitionFile, Path vcfFile, boolean topCandidateOnly,
      boolean showUnmatched, boolean withExemptions) throws Exception {
    return testMatchNamedAlleles(env, definitionFile, vcfFile, false, topCandidateOnly, showUnmatched,
        withExemptions);
  }

  static Result testMatchNamedAlleles(Env env, Path definitionFile, Path vcfFile, boolean findCombinations,
      boolean topCandidateOnly, boolean showUnmatched, boolean withExemptions) throws Exception {

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile),
        withExemptions ? DEFAULT_EXEMPTIONS_FILE : null);

    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(env, definitionReader, findCombinations,
        topCandidateOnly, true);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    // print
    new ResultSerializer()
        .alwaysShowUnmatchedHaplotypes(showUnmatched)
        .toHtml(result, vcfFile.getParent().resolve(PathUtils.getBaseFilename(vcfFile) + ".html"))
        .toJson(result, vcfFile.getParent().resolve(PathUtils.getBaseFilename(vcfFile) + ".json"));

    return result;
  }


  /**
   * Checks that the list of diplotype matches are what we expect.
   *
   * @param expectedPair the expected diplotype in "*1/*2" format
   * @param result the {@link NamedAlleleMatcher} results
 0  */
  static void assertDiplotypePairs(String expectedPair, Result result) {
    assertDiplotypePairs(Lists.newArrayList(expectedPair), result);
  }

  /**
   * Checks that the list of diplotype matches is what we expect.
   *
   * @param expectedPairs the set of expected diplotypes in "*1/*2" format
   * @param result the {@link NamedAlleleMatcher} results
   */
  static void assertDiplotypePairs(List<String> expectedPairs, Result result) {

    Preconditions.checkNotNull(expectedPairs);
    Preconditions.checkNotNull(result);

    List<String> pairs = new ArrayList<>();
    StringBuilder builder = new StringBuilder();
    if (!result.getGeneCalls().isEmpty()) {
      for (DiplotypeMatch dm : result.getGeneCalls().get(0).getDiplotypes()) {
        pairs.add(dm.getName());
        if (!builder.isEmpty()) {
          builder.append(", ");
        }
        builder.append(dm.getName())
            .append(" (")
            .append(dm.getScore())
            .append(")");
      }
    }

    if (expectedPairs.size() != pairs.size() || !expectedPairs.equals(pairs)) {
      System.out.println("Expected: [" + Joiner.on(", ").join(expectedPairs) + "]");
      System.out.println("Got:      " + pairs);
      System.out.println("Scores:   " + builder);
      fail("Did not get expected matches");
    }
  }

  static void assertPhasedOutput(String expected, Result result) {
    List<String> pairs = new ArrayList<>();
    GeneCall geneCall = result.getGeneCalls().get(0);

    assertTrue(geneCall.isPhased(), "Provided sample is not phased so this test is improper");

    for (DiplotypeMatch dm : result.getGeneCalls().get(0).getDiplotypes()) {
      pairs.add(dm.getName());
    }

    String testResult = pairs.stream().reduce(DiplotypeUtils.PhasedReducer).orElseThrow(RuntimeException::new);

    assertEquals(expected, testResult, "Phased output wasn't expected");
  }


  @Test
  void testCall(TestInfo testInfo) throws Exception {

    Path vcfFile  = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/haplotyper.vcf");
    Path jsonFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/haplotyper.json");

    DefinitionReader definitionReader = new DefinitionReader(List.of(jsonFile), null);

    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, true);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    Set<DiplotypeMatch> pairs = result.getGeneCalls().get(0).getDiplotypes();
    assertNotNull(pairs);
    assertEquals(1, pairs.size());
    assertEquals("*1/*2", pairs.iterator().next().getName());

    Path dir = TestUtils.getTestOutputDir(testInfo, true);
    Path jsonRezFile = dir.resolve("matcher.json");
    Path htmlRezFile = dir.resolve("matcher.html");
    namedAlleleMatcher.saveResults(result, jsonRezFile, htmlRezFile);
  }


  /**
   * This breaks down the main code path that {@link #testCall(TestInfo)} runs to simplify testing smaller chunks at a time.
   */
  @Test
  void testCallDiplotypePath() throws Exception {

    Path vcfPath  = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/haplotyper.vcf");
    Path jsonFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/haplotyper.json");
    String gene = "CYP3A5";
    String sampleId = "NA12878";

    DefinitionReader definitionReader = new DefinitionReader(List.of(jsonFile), null);

    VcfFile vcfFile = new VcfFile(vcfPath, false);
    VcfReader vcfReader = vcfFile.getReader(definitionReader, sampleId, false);

    // grab SampleAlleles for all positions related to the current gene
    MatchData data = new MatchData(sampleId, gene, vcfReader.getAlleleMap(), definitionReader.getPositions(gene), null,
        null);
    assertEquals(3, data.getNumSampleAlleles());
    assertEquals(0, data.getMissingPositions().size());
    // handle missing positions of interest in the sample
    data.marshallHaplotypes("TEST", definitionReader.getHaplotypes(gene), false);
    assertEquals(3, data.getPositions().length);
    assertEquals(2, data.getHaplotypes().size());

    // get all permutations of sample at positions of interest
    Set<String> permutations = Sets.newHashSet(
        "1:C;2:C;4:TG;",
        "1:C;2:CT;4:TG;",
        "1:T;2:C;4:T;",
        "1:T;2:CT;4:T;"
    );
    data.generateSamplePermutations();
    assertThat(data.getPermutations(), equalTo(permutations));

    SortedSet<DiplotypeMatch> pairs = new DiplotypeMatcher(s_env, data)
        .compute(false, false);
    assertNotNull(pairs);
    assertEquals(1, pairs.size());
    assertEquals("*1/*2", pairs.first().getName());
  }


  /**
   * This test triggers a
   * <code>java.lang.IllegalArgumentException: Comparison method violates its general contract!</code>
   * when using {@code Collections.sort()} in {@link DiplotypeMatcher#compute(boolean, boolean, boolean)}.
   * <p>
   * Fixed by using {@link TreeSet} instead.
   */
  @Test
  void sortException() throws Exception {
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-sortError.vcf");

    DefinitionReader definitionReader = new DefinitionReader();
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, true);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertNotNull(result.getVcfWarnings());

    for (String key : result.getVcfWarnings().keySet()) {
      System.out.println(key);
      System.out.println("\t" + result.getVcfWarnings().get(key));
    }

    assertEquals(34, result.getVcfWarnings().size());
    GeneCall rez = result.getGeneCalls().stream().filter(g -> g.getGene().equals("CYP2D6"))
        .findAny()
        .orElseThrow(() -> new IllegalStateException("CYP2D6 not called"));
    assertTrue(rez.getDiplotypes().size() >= 10,
        "CYP2D6 diplotypes size was " + rez.getDiplotypes().size() + ", expected at least 100");
  }



  @Test
  void testMismatchedRefAlleleWarnings() throws Exception {

    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-mismatchedRefAllele.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-mismatchedRefAllele.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, true);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertNotNull(result.getVcfWarnings());

    for (String key : result.getVcfWarnings().keySet()) {
      System.out.println(key);
      System.out.println("\t" + result.getVcfWarnings().get(key));
    }

    assertEquals(2, result.getVcfWarnings().size());

    assertNotNull(          result.getVcfWarnings().get("chr10:94942205"));
    assertEquals(1, result.getVcfWarnings().get("chr10:94942205").size());
    assertTrue(result.getVcfWarnings().get("chr10:94942205").iterator().next()
        .contains("does not match expected reference"));

    assertNotNull(          result.getVcfWarnings().get("chr10:94949281"));
    assertEquals(1, result.getVcfWarnings().get("chr10:94949281").size());
    assertTrue(result.getVcfWarnings().get("chr10:94949281").iterator().next()
        .contains("does not match expected reference"));
  }


  @Test
  void testCyp2d6() throws Exception {

    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-cyp2d6.json");
    Path vcfPath = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-cyp2d6.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    VcfFile vcfFile = new VcfFile(vcfPath);

    NamedAlleleMatcher naNoCyp2d6 = new NamedAlleleMatcher(s_env, definitionReader, false, false, false);
    Result result = naNoCyp2d6.call(vcfFile, null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(0, result.getGeneCalls().size());

    NamedAlleleMatcher naWithCyp2d6 = new NamedAlleleMatcher(s_env, definitionReader, false, false, true);
    result = naWithCyp2d6.call(vcfFile, null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());
  }


  @Test
  void testWobbleScoring(TestInfo testInfo) throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-cyp2d6.json");
    // without wobble scoring, if wobble is reference, this will only return *1/*2
    Path vcfFile = new TestVcfBuilder(testInfo, "*1/*12")
        .withDefinition(definitionFile)
        .variation("CYP2D6", "rs1135840", "C", "G")
        .variation("CYP2D6", "rs16947", "G", "A")
        // wobble on *12
        .variation("CYP2D6", "rs28371710", "C", "C")
        .variation("CYP2D6", "rs1058164", "G", "G")
        .missing("CYP2D6", "rs5030862")
        .phased()
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, false, true, true);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(2, matches.size());
    assertThat(matches, contains("*1/*2", "*1/*12"));
  }


  @Test
  void testCombinationBaseline() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-combination.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-combinationBaseline.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    assertEquals(1, geneCall.getDiplotypes().size());
    assertEquals("*1/*1", geneCall.getDiplotypes().iterator().next().getName());
  }

  @Test
  void testCombinationHomozygous(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = testBuilder
        // *2
        .variation("CYP2B6", "rs8192709", "T", "T")
        // *5
        .variation("CYP2B6", "rs3211371", "T", "T")
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    assertEquals("[*2 + *5]/[*2 + *5]", geneCall.getDiplotypes().iterator().next().getName());
  }

  @Test
  void testCombinationPhased() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-combination.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-combinationPhased.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("*1/[*6 + *27 + *28 + *80]", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertNotNull(dm.getHaplotype2());
    assertTrue(dm.getHaplotype2().getHaplotype().isCombination());
  }

  @Test
  void testCombinationUnphased() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-combination.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-combinationUnphased.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(8, geneCall.getDiplotypes().size());
    assertEquals(List.of(
            "*1/[*6 + *27 + *28 + *80]",
            "*6/[*27 + *28 + *80]",
            "*27/[*6 + *28 + *80]",
            "*28/[*6 + *27 + *80]",
            "*80/[*6 + *27 + *28]",
            "[*6 + *27]/[*28 + *80]",
            "[*6 + *28]/[*27 + *80]",
            "[*6 + *80]/[*27 + *28]"),
        matches);

    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("*1/[*6 + *27 + *28 + *80]", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertNotNull(dm.getHaplotype2());
    assertTrue(dm.getHaplotype2().getHaplotype().isCombination());
  }

  @Test
  void testPartialWithCombination() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-combination.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-partialWithCombination.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(1, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(4, geneCall.getDiplotypes().size());
    assertEquals(List.of(
            "*1/[*6 + *28 + g.233760973C>T]",
            "g.233760973C>T/[*6 + *28]",
            "*6/[*28 + g.233760973C>T]",
            "*28/[*6 + g.233760973C>T]"),
        matches);

    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("*1/[*6 + *28 + g.233760973C>T]", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype1().getHaplotype().isPartial());
    assertNotNull(dm.getHaplotype2());
    assertTrue(dm.getHaplotype2().getHaplotype().isCombination());
    assertTrue(dm.getHaplotype2().getHaplotype().isPartial());
  }


  @Test
  void testPartialWithCombinationUnphased(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("NAT2");
    Path vcfFile = testBuilder
        .variation("NAT2", "rs1805158", "C", "T") // 0/1
        .variation("NAT2", "rs1799930", "G", "A") // 0/1
        .variation("NAT2", "rs1208", "A", "A") // 1/1
        .variation("NAT2", "rs1799931", "G", "A") // 0/1
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertTrue(geneCall.getDiplotypes().size() > 1);
    boolean hasPartial = false;
    for (DiplotypeMatch dm : geneCall.getDiplotypes()) {
      if (dm.getHaplotype1().getHaplotype().isPartial() ||
      dm.getHaplotype2().getHaplotype().isPartial()) {
        hasPartial = true;
        break;
      }
    }
    assertTrue(hasPartial);
  }

  @Test
  void testPartial() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-combination.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-partial.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(1, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("*6/[*6 + g.233760973C>T]", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype1().getHaplotype().isPartial());
    assertNotNull(dm.getHaplotype2());
    assertFalse(dm.getHaplotype2().getHaplotype().isCombination());
    assertTrue(dm.getHaplotype2().getHaplotype().isPartial());
  }


  /**
   * This tests partial matching when combination matching produces <= 1 haplotype match.
   * It also uses an undocumented variant.
   */
  @Test
  void testPartialUnphasedWithSingleHapMatch(TestInfo testInfo) throws Exception {
    TestVcfBuilder vcfBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = vcfBuilder
        .variation("CYP2B6", "rs33973337", "A", "T")
        .variationAsIs("CYP2B6", "rs45482602", "0/2", "C", "A", "T")
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = vcfBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(1, result.getVcfWarnings().size());

    Optional<GeneCall> opt = result.getGeneCalls().stream()
        .filter(gc -> gc.getGene().equals("CYP2B6"))
        .findFirst();
    assertTrue(opt.isPresent());
    GeneCall geneCall = opt.get();
    List<String> matches = printMatches(geneCall);
    assertEquals(List.of(
            "*1/[g.40991381A>T + g.41009350C>T]",
            "g.40991381A>T/g.41009350C>T"),
        matches);

    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("*1/[g.40991381A>T + g.41009350C>T]", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype1().getHaplotype().isPartial());
    assertNotNull(dm.getHaplotype2());
    assertFalse(dm.getHaplotype2().getHaplotype().isCombination());
    assertTrue(dm.getHaplotype2().getHaplotype().isPartial());
  }

  @Test
  void testPartial2Phased(TestInfo testInfo) throws Exception {
    TestVcfBuilder vcfBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2C19");
    Path vcfFile = vcfBuilder
        .phased()
        .variation("CYP2C19", "rs12248560", "T", "C") // 1|0
        .variation("CYP2C19", "rs12769205", "A", "G") // 0|1
        .variation("CYP2C19", "rs4244285", "A", "A")  // 1|1
        .variation("CYP2C19", "rs3758581", "G", "G")  // 1|1
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = vcfBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    // the 2nd haplotype can be described as *17 + rs4244285 A or as *2 + rs12248560 T: *17 and *2 each have 2
    // positions that count, because *2's wobbles at rs12769205 and rs58973490 are reference in the sample
    assertEquals(List.of(
            "*2/[*2 + g.94761900C>T]",
            "*2/[*17 + g.94781859G>A]"),
        printMatches(geneCall));
    assertEquals(1, geneCall.getDiplotypes().stream().map(DiplotypeMatch::getScore).distinct().count(),
        "both descriptions should score the same");
    for (DiplotypeMatch dm : geneCall.getDiplotypes()) {
      assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
      assertFalse(dm.getHaplotype1().getHaplotype().isPartial());
      assertNotNull(dm.getHaplotype2());
      assertFalse(dm.getHaplotype2().getHaplotype().isCombination());
      assertTrue(dm.getHaplotype2().getHaplotype().isPartial());
    }
  }

  @Test
  void testCombo3(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = testBuilder
        .phased()
        .variation("CYP2B6", "rs34883432", "A", "T") // 0|1
        .variation("CYP2B6", "rs8192709", "C", "T")  // 0|1
        .variation("CYP2B6", "rs35773040", "A", "G") // 1|0
        .variation("CYP2B6", "rs3745274", "T", "G")  // 1|0
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    Path dir = TestUtils.getTestOutputDir(testInfo, true);
    Path htmlMatchFile = dir.resolve("match.html");
    namedAlleleMatcher.saveResults(result, null, htmlMatchFile);
    Phenotyper phenotyper = new Phenotyper(s_env, result.getMetadata(), result.getGeneCalls(), new HashSet<>(),
        result.getVcfWarnings());
    ReportContext reportContext = new ReportContext(s_env, phenotyper, TestUtils.getTestName(testInfo));
    Path htmlReportFile = dir.resolve("report.html");
    new HtmlFormat(htmlReportFile, s_env, true)
        .write(reportContext);

    // ignore novel bases
    printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("*10/[*9 + *14]", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype1().getHaplotype().isPartial());
    assertNotNull(dm.getHaplotype2());
    assertTrue(dm.getHaplotype2().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype2().getHaplotype().isPartial());
  }


  @Test
  void testCombo3WithPhaseSet(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = testBuilder
        .phased()
        .variationInPhaseSet("CYP2B6", "rs34883432", 40991346, "A", "T") // 0|1
        .variationInPhaseSet("CYP2B6", "rs8192709", 40991346, "C", "T")  // 0|1
        .variationInPhaseSet("CYP2B6", "rs35773040", 41004360, "A", "G") // 1|0
        .variationInPhaseSet("CYP2B6", "rs3745274", 41006915, "G", "T")  // 0|1
        .generate();
    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    Path dir = TestUtils.getTestOutputDir(testInfo, true);
    Path htmlMatchFile = dir.resolve("match.html");
    namedAlleleMatcher.saveResults(result, null, htmlMatchFile);
    Phenotyper phenotyper = new Phenotyper(s_env, result.getMetadata(), result.getGeneCalls(), new HashSet<>(),
        result.getVcfWarnings());
    ReportContext reportContext = new ReportContext(s_env, phenotyper, TestUtils.getTestName(testInfo));
    Path htmlReportFile = dir.resolve("report.html");
    new HtmlFormat(htmlReportFile, s_env, true)
        .write(reportContext);

    // ignore novel bases
    //printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());


    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(List.of(
            "*1/[*9 + *10 + *14]",
            "*9/[*10 + *14]",
            "*10/[*9 + *14]",
            "*14/[*9 + *10]"
            ),
        matches);
  }


  @Test
  void testCombinationWithShellPhased(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = testBuilder
        .phased()
        // c.1218G>A (*14)
        .variation("CYP2B6", "rs35773040", "G", "A") // 0|1
        // c.1627A>G (*6 and *13)
        .variation("CYP2B6", "rs3745274", "T", "T")  // 1|1
        // c.85T>C (*6 and *13)
        .variation("CYP2B6", "rs2279343", "G", "G")  // 1|1
        // *13 - additional position over *6 (GT = 1|0)
        .variation("CYP2B6", "rs12721655", "G", "A") // 1|0
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(1, matches.size());
    assertThat(matches, contains("*13/[*6 + *14]"));

    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype1().getHaplotype().isPartial());
    assertNotNull(dm.getHaplotype2());
    assertTrue(dm.getHaplotype2().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype2().getHaplotype().isPartial());
  }


  /**
   * Make sure shell allele (*6) eliminates children from consideration (*4 + *9), with a partial.
   */
  @Test
  void testShellWithPartial(TestInfo testInfo) throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-cyp2b6.json");
    Path vcfFile = new TestVcfBuilder(testInfo)
        .withDefinition(definitionFile)
        .phased()
        // c.1627A>G (*6 and *13)
        .variation("CYP2B6", "rs3745274", "T", "G")
        // c.85T>C (*6 and *13)
        .variation("CYP2B6", "rs2279343", "G", "A")
        // *13 - additional position over *6
        .variationAsIs("CYP2B6", "rs139029625", "2|0", "G", "A", "C")
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(1, matches.size());
    assertThat(matches, contains("*1/[*6 + g.41010006G>C]"));
  }

  @Test
  void testCombinationWithShellMissing(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = testBuilder
        // c.1218G>A (*14)
        .variation("CYP2B6", "rs35773040", "G", "A") // 0|1   -/*14
        // c.1627A>G (*6 and *13)
        .variation("CYP2B6", "rs3745274", "T", "T")  // 1|1   *6 or *13
        // c.85T>C (*6 and *13)
        .variation("CYP2B6", "rs2279343", "G", "G")  // 1|1
        // *13 - additional position over *6
        .missing("CYP2B6", "rs12721655")
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(List.of(
            "*6/[*6 + *14]",
            "*6/[*13 + *14]",
            "*13/[*6 + *14]",
            "*13/[*13 + *14]"
        ),
        matches);
  }

  @Test
  void testPartialReferenceUnphased() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-cyp2b6.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-partialReferenceUnphased.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(1, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(2, matches.size());
    assertEquals(List.of(
            "*1/[*9 + g.41012316T>G]",
            "*9/g.41012316T>G"),
        matches);


    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("*1/[*9 + g.41012316T>G]", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype1().getHaplotype().isPartial());
    assertNotNull(dm.getHaplotype2());
    assertFalse(dm.getHaplotype2().getHaplotype().isCombination());
    assertTrue(dm.getHaplotype2().getHaplotype().isPartial());
  }

  @Test
  void testPartialReferencePhased() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-cyp2b6.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-partialReferencePhased.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(2, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("*9/[g.41006968T>A + g.41012316T>G]", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertFalse(dm.getHaplotype1().getHaplotype().isPartial());
    assertNotNull(dm.getHaplotype2());
    assertFalse(dm.getHaplotype2().getHaplotype().isCombination());
    assertTrue(dm.getHaplotype2().getHaplotype().isPartial());
  }


  @Test
  void testPartialReferenceDouble() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-cyp2b6.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-partialReferenceDouble.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(1, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("g.41006968T>A/g.41006968T>A", dm.getName());
    assertFalse(dm.getHaplotype1().getHaplotype().isCombination());
    assertTrue(dm.getHaplotype1().getHaplotype().isPartial());
    assertNotNull(dm.getHaplotype2());
    assertFalse(dm.getHaplotype2().getHaplotype().isCombination());
    assertTrue(dm.getHaplotype2().getHaplotype().isPartial());
  }


  @Test
  void testDpydEffectivelyPhased(TestInfo testInfo) throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = new TestVcfBuilder(testInfo, "Reference/c.62G>A")
        .withDefinition(definitionFile)
        // c.62G>A
        .variation("DPYD", "rs80081766", "C", "T")
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("Reference/c.62G>A", dm.getName());
    System.out.println(geneCall.getHaplotypes());
    assertEquals(2, geneCall.getHaplotypes().size());
    List<String> names = geneCall.getHaplotypes().stream()
        .map(BaseMatch::getName)
        .toList();
    assertThat(names, contains("Reference", "c.62G>A"));
  }


  @Test
  void testDpydEffectivelyPhased2(TestInfo testInfo) throws Exception {
    // c.1218G>A/c.1218G>A c.1627A>G (*5)/c.1627A>G (*5) c.85T>C (*9A)
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = new TestVcfBuilder(testInfo, "[c.85T>C (*9A) + c.1218G>A + c.1627A>G (*5)]/[c.1218G>A + c.1627A>G (*5)]")
        .withDefinition(definitionFile)
        // c.1218G>A
        .variation("DPYD", "rs61622928", "T", "T")
        // c.1627A>G (*5)
        .variation("DPYD", "rs1801159", "C", "C")
        // c.85T>C (*9A)
        .variation("DPYD", "rs1801265", "A", "G")
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("[c.1218G>A + c.1627A>G (*5)]/[c.85T>C (*9A) + c.1218G>A + c.1627A>G (*5)]", dm.getName());
    System.out.println(geneCall.getHaplotypes());
    assertEquals(2, geneCall.getHaplotypes().size());
    Set<String> names = geneCall.getHaplotypes().stream()
        .flatMap(h -> {
          if (h instanceof CombinationMatch cm) {
            return cm.getComponentHaplotypes().stream()
                .map(NamedAllele::getName);
          }
          return Stream.of(h.getHaplotype().getName());
        })
        .collect(Collectors.toCollection(TreeSet::new));
    assertThat(new ArrayList<>(names), contains("c.1218G>A", "c.1627A>G (*5)", "c.85T>C (*9A)"));
  }


  @Test
  void testDpydPhased(TestInfo testInfo) throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = new TestVcfBuilder(testInfo, "Reference/c.62G>A + c.1129-5923C>G, c.1236G>A (HapB3) + c.3067C>A")
        .withDefinition(definitionFile)
        // c.62G>A
        .variation("DPYD", "rs80081766", "C", "T")
        // c.3067C>A
        .variation("DPYD", "rs114096998", "G", "T")
        .phased()
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("Reference/[c.62G>A + c.3067C>A]", dm.getName());
    System.out.println(geneCall.getHaplotypes());
    assertEquals(2, geneCall.getHaplotypes().size());
    List<String> names = geneCall.getHaplotypes().stream()
        .map(BaseMatch::getName)
        .toList();
    assertThat(names, contains("Reference", "[c.62G>A + c.3067C>A]"));
  }

  @Test
  void testDpydUnPhased(TestInfo testInfo) throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = new TestVcfBuilder(testInfo, "Reference/c.62G>A + c.1129-5923C>G, c.1236G>A (HapB3) + c.3067C>A")
        .withDefinition(definitionFile)
        // c.62G>A
        .variation("DPYD", "rs80081766", "C", "T")
        // c.3067C>A
        .variation("DPYD", "rs114096998", "G", "T")
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    assertEquals(0, geneCall.getDiplotypes().size());
    assertEquals(0, geneCall.getHaplotypes().size());
    assertEquals(2, geneCall.getHaplotypeMatches().size());
    List<String> names = geneCall.getHaplotypeMatches().stream()
        .map(BaseMatch::getName)
        .toList();
    assertThat(names, contains("c.62G>A", "c.3067C>A"));
  }

  @Test
  void testDpydPhasedDouble(TestInfo testInfo) throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = new TestVcfBuilder(testInfo, "c.62G>A + c.3067C>A/c.62G>A + c.1129-5923C>G, c.1236G>A (HapB3) + c.3067C>A")
        .withDefinition(definitionFile)
        // c.1129-5923C>G, c.1236G>A (HapB3)
        .variation("DPYD", "rs75017182", "G", "C")
        .variation("DPYD", "rs56038477", "C", "T")
        // c.62G>A
        .variation("DPYD", "rs80081766", "T", "T")
        // c.3067C>A
        .variation("DPYD", "rs114096998", "T", "T")
        .phased()
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    System.out.println("diplotypes:");
    printMatches(geneCall);
    System.out.println("\nhaplotypes:");
    System.out.println(geneCall.getHaplotypes());
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("[c.62G>A + c.3067C>A]/[c.62G>A + c.1129-5923C>G, c.1236G>A (HapB3) + c.3067C>A]", dm.getName());
    assertEquals(2, geneCall.getHaplotypes().size());
    List<String> names = geneCall.getHaplotypes().stream()
        .map(BaseMatch::getName)
        .toList();
    assertThat(names, contains("[c.62G>A + c.3067C>A]", "[c.62G>A + c.1129-5923C>G, c.1236G>A (HapB3) + c.3067C>A]"));
  }


  @Test
  void testDpydHomozygous(TestInfo testInfo) throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = new TestVcfBuilder(testInfo, "c.62G>A + c.3067C>A/c.62G>A + c.3067C>A")
        .withDefinition(definitionFile)
        // c.62G>A
        .variation("DPYD", "rs80081766", "T", "T")
        // c.3067C>A
        .variation("DPYD", "rs114096998", "T", "T")
        .phased()
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    System.out.println(geneCall.getHaplotypes());
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("[c.62G>A + c.3067C>A]/[c.62G>A + c.3067C>A]", dm.getName());
    List<String> names = geneCall.getHaplotypes().stream()
        .map(BaseMatch::getName)
        .toList();
    assertThat(names, contains("[c.62G>A + c.3067C>A]"));
  }


  @Test
  void testDpydEffectivelyPhasedCombination(TestInfo testInfo) throws Exception {
    // this test is based on NA18973
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = new TestVcfBuilder(testInfo, "c.1627A>G (*5)/c.1627A>G (*5) + c.85T>C (*9A)")
        .withDefinition(definitionFile)
        .variation("DPYD", "rs1801159", "C", "C")
        .variation("DPYD", "rs1801265", "A", "G")
        .missing("DPYD", "rs148799944", "rs140114515", "rs1801268", "rs72547601", "rs72547602",
            "rs141044036", "rs147545709", "rs55674432", "rs146529561", "rs137999090", "rs138545885", "rs55971861",
            "rs72549303", "rs147601618", "rs145773863", "rs138616379", "rs148994843", "rs138391898", "rs111858276",
            "rs72549304", "rs142512579", "rs764666241", "rs140602333", "rs78060119", "rs143154602", "rs72549306",
            "rs145112791", "rs150437414", "rs1801266", "rs72549307", "rs72549308", "rs139834141", "rs141462178",
            "rs150385342", "rs72549309", "rs80081766", "rs150036960")
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    System.out.println(geneCall.getHaplotypes());
    assertEquals(1, geneCall.getDiplotypes().size());
    DiplotypeMatch dm = geneCall.getDiplotypes().iterator().next();
    assertEquals("c.1627A>G (*5)/[c.85T>C (*9A) + c.1627A>G (*5)]", dm.getName());
    assertEquals(2, geneCall.getHaplotypes().size());
    List<String> names = geneCall.getHaplotypes().stream()
        .map(BaseMatch::getName)
        .toList();
    assertThat(names, contains("c.1627A>G (*5)", "[c.85T>C (*9A) + c.1627A>G (*5)]"));
  }


  @Test
  void testDpydUnphasedHomozygousNoFunction(TestInfo testInfo) throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = new TestVcfBuilder(testInfo, "c.1627A>G (*5)/c.1627A>G (*5) + c.85T>C (*9A)")
        .withDefinition(definitionFile)
        .variation("DPYD", "rs72547601", "C", "C") // c.2933A>G
        .variation("DPYD", "rs67376798", "A", "T") // c.2846A>T
        .variation("DPYD", "rs60139309", "T", "C") // c.2582A>G
        .generate();

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    // ignore novel bases
    //printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    printMatches(geneCall);
    System.out.println(geneCall.getHaplotypes());
    assertEquals(0, geneCall.getDiplotypes().size());
    assertEquals(0, geneCall.getHaplotypes().size());
    assertEquals(4, geneCall.getHaplotypeMatches().size());
    assertThat(geneCall.getHaplotypeMatches().stream().map(BaseMatch::toString).toList(),
        contains("c.2582A>G", "c.2846A>T", "c.2933A>G", "c.2933A>G"));
  }


  /**
   * This tests that sorting {@link DiplotypeMatch} works correctly.
   * Problem originally found by Andrew while testing DPYD.
   */
  @Test
  void testDiplotypeMatcher() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-dpyd.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-diplotypeMatcher.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    // this problem doesn't happen consistently, which is why we are doing this in a loop
    for (int x = 0; x < 10; x += 1) {
      NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
      Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
      assertEquals(1, result.getGeneCalls().size());
    }
  }


  @Test
  void testUnknownAltMultisample() throws Exception {
    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-ryr1.json");
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/NamedAlleleMatcher-unknownAltMultisample.vcf");

    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);
    NamedAlleleMatcher namedAlleleMatcher = new NamedAlleleMatcher(s_env, definitionReader, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), "Sample_2");
    // ignore novel bases
    printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
  }


  /**
   * This tests permutation generation works as expected when we get all phased data, all unphased data, and a mix of
   * phased and unphased data.
   */
  @Test
  void testPermutationGeneration(TestInfo testInfo) throws Exception {
    Path definitionFile = DataManager.DEFAULT_DEFINITION_DIR.resolve("CYP2C19_translation.json");

    // all phased
    assertDiplotypePairs(Lists.newArrayList("*2/*17"), testMatchNamedAlleles(s_env, definitionFile,
        new TestVcfBuilder(testInfo, "*2/*17")
            .phased()
            .variation("CYP2C19", "rs12248560", "C", "T")
            .variation("CYP2C19", "rs12769205", "G", "A")
            .variation("CYP2C19", "rs4244285", "A", "G")
            .variation("CYP2C19", "rs3758581", "G", "G")
            .generate()));

    // all unphased
    assertDiplotypePairs(Lists.newArrayList("*2/*17"), testMatchNamedAlleles(s_env, definitionFile,
        new TestVcfBuilder(testInfo, "*2/*17")
            .variation("CYP2C19", "rs12248560", "C", "T")
            .variation("CYP2C19", "rs12769205", "G", "A")
            .variation("CYP2C19", "rs4244285", "A", "G")
            .variation("CYP2C19", "rs3758581", "G", "G")
            .generate()));

    // mix of phased and unphased
    assertDiplotypePairs(Lists.newArrayList("*2/*17"), testMatchNamedAlleles(s_env, definitionFile,
        new TestVcfBuilder(testInfo, "*2/*17")
            .variation("CYP2C19", "rs12248560", "C", "T")
            .variation("CYP2C19", "rs12769205", true, "G", "A")
            .variation("CYP2C19", "rs4244285", true, "A", "G")
            .variation("CYP2C19", "rs3758581", "G", "G")
            .generate()));
  }


  @Test
  void testPartialMissingAllele(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = testBuilder
        // *2
        .variation("CYP2B6", "rs8192709", ".", "T")
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(false, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(1, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(0, matches.size());
  }

  @Test
  void testPartialMissingAllele_combination1(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = testBuilder
        // *2
        .variation("CYP2B6", "rs8192709", "T", ".")
        .generate();


    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(1, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(1, matches.size());
    assertEquals(1, geneCall.getDiplotypes().size());
    assertEquals("*2/g.40991369?", geneCall.getDiplotypes().iterator().next().getName());
  }

  @Test
  void testPartialMissingAllele_combination_phased(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = testBuilder
        .phased()
        // *2
        .variation("CYP2B6", "rs8192709", ".", "T")
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(1, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(1, matches.size());
    assertEquals(1, geneCall.getDiplotypes().size());
    assertEquals("*2/g.40991369?", geneCall.getDiplotypes().iterator().next().getName());
  }

  @Test
  void unphasedPrioritySameScore(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("NAT2");
    Path vcfFile = testBuilder
        // 18400593:G/A
        .variation("NAT2", "rs1799930", "G", "A")
        // 18400806:G/A
        .variation("NAT2", "rs1208", "G", "A")
        // 18400860:G/A
        .variation("NAT2", "rs1799931", "G", "A")
        .generate();

    // without priority
    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(null, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(2, matches.size());
    assertEquals(2, geneCall.getDiplotypes().size());
    assertEquals(List.of("*6/*40", "*7/*34"), matches);
    assertEquals(0, geneCall.getWarnings().size());

    // with priority
    namedAlleleMatcher = testBuilder.getMatcher(DEFAULT_EXEMPTIONS_FILE, true, true, false);
    result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    geneCall = result.getGeneCalls().get(0);
    matches = printMatches(geneCall);
    assertEquals(1, matches.size());
    assertEquals(1, geneCall.getDiplotypes().size());
    assertEquals(List.of("*7/*34"), matches);
    assertEquals(1, geneCall.getWarnings().size());
  }

  @Test
  void unphasedPriorityDifferentScore(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("NAT2");
    Path vcfFile = testBuilder
        // 18400593:G/A (*6 and *34)
        .variation("NAT2", "rs1799930", "G", "A")
        // 18400806:G/A (*4 and *6)
        .variation("NAT2", "rs1208", "G", "A")
        .generate();

    // without priority
    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(null, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(2, matches.size());
    assertEquals(2, geneCall.getDiplotypes().size());
    assertEquals(List.of("*1/*6", "*4/*34"), matches);
    assertEquals(0, geneCall.getWarnings().size());

    // with priority
    namedAlleleMatcher = testBuilder.getMatcher(DEFAULT_EXEMPTIONS_FILE, true, true, false);
    result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    geneCall = result.getGeneCalls().get(0);
    matches = printMatches(geneCall);
    assertEquals(1, matches.size());
    assertEquals(1, geneCall.getDiplotypes().size());
    assertEquals(List.of("*1/*6"), matches);
    assertEquals(1, geneCall.getWarnings().size());
    System.out.println(geneCall.getWarnings());
    assertEquals("unphased-priority", geneCall.getWarnings().get(0).getName());

    Path dir = TestUtils.getTestOutputDir(testInfo, true);
    Path jsonRezFile = dir.resolve("matcher.json");
    Path htmlRezFile = dir.resolve("matcher.html");
    namedAlleleMatcher.saveResults(result, jsonRezFile, htmlRezFile);
  }


  @Test
  void requiredPosition(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("NAT2");
    Path vcfFile = testBuilder
        .reference("NAT2")
        .missing("NAT2", "rs1801279")
        .generate();

    // without requiredPositions
    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(null, true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    assertEquals(0, geneCall.getWarnings().size());

    List<String> matches = printMatches(geneCall);
    assertEquals(1, matches.size());
    assertEquals(1, geneCall.getDiplotypes().size());
    assertEquals(List.of("*1/*1"), matches);

    // with requiredPositions
    namedAlleleMatcher = testBuilder.getMatcher(DEFAULT_EXEMPTIONS_FILE, true, true, false);
    result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    geneCall = result.getGeneCalls().get(0);
    assertEquals(1, geneCall.getWarnings().size());
    System.out.println(geneCall.getWarnings());
    assertEquals("missing-required-position", geneCall.getWarnings().get(0).getName());
    assertTrue(geneCall.getWarnings().get(0).getMessage().contains("missing required variant"));

    matches = printMatches(geneCall);
    assertEquals(0, matches.size());
    assertEquals(0, geneCall.getDiplotypes().size());

    Path dir = TestUtils.getTestOutputDir(testInfo, true);
    Path jsonRezFile = dir.resolve("matcher.json");
    Path htmlRezFile = dir.resolve("matcher.html");
    namedAlleleMatcher.saveResults(result, jsonRezFile, htmlRezFile);
  }


  @Test
  void testNat2Combination(TestInfo testInfo) throws Exception {
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("NAT2");
    Path vcfFile = testBuilder
        .phased()
        .variation("NAT2", "rs1801279", "A", "G") // 1|0
        .variationAsIs("NAT2", "rs12720065", "2|0", "C", "A", "G")// 2|0
        .variation("NAT2", "rs1799930", "A", "G") // 1|0
        .variation("NAT2", "rs1208", "A", "G")    // 1|0
        .reference("NAT2",
            "rs200893121", "rs72466456", "rs201339185", "rs532310930", "rs45477599", "rs149283608", "rs72466457",
            "rs1805158",
            //"rs1801279",
            "rs72466458", "rs561124342", "rs549917500", "rs1801280", "rs183409091", "rs4986996",
            //"rs12720065",
            "rs72466460", "rs139351995", "rs537007806", "rs139512288", "rs72554617", "rs200585149", "rs369500066",
            "rs572750517", "rs79050330", "rs375746304",
            // rs1799930
            "rs45618543", "rs56387565", "rs138707146", "rs568110818", "rs45518335", "rs55700793", "rs539346244",
            // rs1208
            "rs56393504", "rs1799931"
        )
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(true, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);

    Path dir = TestUtils.getTestOutputDir(testInfo, true);
    Path htmlMatchFile = dir.resolve("match.html");
    namedAlleleMatcher.saveResults(result, null, htmlMatchFile);
    Phenotyper phenotyper = new Phenotyper(s_env, result.getMetadata(), result.getGeneCalls(), new HashSet<>(),
        result.getVcfWarnings());
    ReportContext reportContext = new ReportContext(s_env, phenotyper, TestUtils.getTestName(testInfo));
    Path htmlReportFile = dir.resolve("report.html");
    new HtmlFormat(htmlReportFile, s_env, true)
        .write(reportContext);

    // ignore novel bases
    printWarnings(result);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(List.of(
            "*1/[*15 + *44]",
            "*1/[*36 + *46]"
        ),
        matches);
  }


  @Test
  void testWobbleScoringWithMultipleSequenceMatches(TestInfo testInfo) throws Exception {
    // Because of the wobble on *18, this allele combination will match *6/*18 and *9/*18.
    // This means the BaseMatch for *18 will have multiple sequences.
    // If scores are not calculated correctly, then one will be favored over the other
    TestVcfBuilder testBuilder = new TestVcfBuilder(testInfo)
        .forGene("CYP2B6");
    Path vcfFile = new TestVcfBuilder(testInfo)
        .variation("CYP2B6", "rs3745274", "G", "T")  // 0/1
        .variation("CYP2B6", "rs2279343", "A", "G")  // 0/1
        .variation("CYP2B6", "rs28399499", "T", "C") // 0/1
        .generate();

    NamedAlleleMatcher namedAlleleMatcher = testBuilder.getMatcher(false, true, false);
    Result result = namedAlleleMatcher.call(new VcfFile(vcfFile), null);
    assertEquals(0, result.getVcfWarnings().size());
    assertEquals(1, result.getGeneCalls().size());

    GeneCall geneCall = result.getGeneCalls().get(0);
    List<String> matches = printMatches(geneCall);
    assertEquals(2, matches.size());
    assertThat(matches, contains("*6/*18", "*9/*18"));
  }


  @SuppressWarnings("unused")
  private static void printWarnings(Result result) {
    for (String key : result.getVcfWarnings().keySet()) {
      System.out.println(key);
      System.out.println("\t" + result.getVcfWarnings().get(key));
    }
  }

  /**
   * A single ALT allele on an autosome cannot be interpreted as a diplotype, however it is written.
   * This is the only TPMT position in the VCF.
   */
  @Test
  void testSingleAltAlleleOnAutosomeIsNotCalled(TestInfo testInfo) throws Exception {
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("single-alt.vcf");
    for (String gt : List.of("1", "./1", "1/.", "1|.", ".|1")) {
      Files.writeString(vcfFile, """
          ##fileformat=VCFv4.2
          ##contig=<ID=chr6,assembly=GRCh38.p13,species="Homo sapiens">
          ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_1
          chr6\t18130687\trs1142345\tT\tC\t.\tPASS\t.\tGT\t%s
          """.formatted(gt));

      Result result = new TestVcfBuilder(testInfo).getMatcher(false, true, false).call(new VcfFile(vcfFile), null);

      GeneCall geneCall = result.getGeneCalls().stream()
          .filter(gc -> gc.getGene().equals("TPMT"))
          .findFirst()
          .orElseThrow();
      assertEquals(List.of(), printMatches(geneCall), "GT=" + gt);
    }
  }

  /**
   * A haploid GT on an autosome among normal diploid calls is not called.
   * This pins existing behavior: it was already not called before haploid GTs were treated as partial.
   */
  @Test
  void testHaploidOnAutosomeAmongDiploidPositionsIsNotCalled(TestInfo testInfo) throws Exception {
    TestVcfBuilder vcfBuilder = new TestVcfBuilder(testInfo)
        .forGene("TPMT");
    Path vcfFile = vcfBuilder
        .reference("TPMT")
        .variationAsIs("TPMT", "rs1142345", "1", "T", "C")
        .generate();

    Result result = vcfBuilder.getMatcher(false, true, false).call(new VcfFile(vcfFile), null);

    GeneCall geneCall = result.getGeneCalls().stream()
        .filter(gc -> gc.getGene().equals("TPMT"))
        .findFirst()
        .orElseThrow();
    assertEquals(List.of(), printMatches(geneCall));
  }

  /**
   * A haploid GT on chrX is a legitimate call (one X chromosome) and must keep working.
   */
  @Test
  void testHaploidOnChrXIsCalled(TestInfo testInfo) throws Exception {
    TestVcfBuilder vcfBuilder = new TestVcfBuilder(testInfo)
        .forGene("G6PD")
        .male();
    Path vcfFile = vcfBuilder
        .variationAsIs("G6PD", "rs1050828", "1", "C", "T")
        .generate();

    Result result = vcfBuilder.getMatcher(false, true, false).call(new VcfFile(vcfFile), null);

    GeneCall geneCall = result.getGeneCalls().stream()
        .filter(gc -> gc.getGene().equals("G6PD"))
        .findFirst()
        .orElseThrow();
    // not using printMatches() because a haploid match has no second haplotype
    assertEquals(List.of("Asahi"), geneCall.getDiplotypes().stream().map(DiplotypeMatch::getName).toList());
  }


  /**
   * Calls a gene from a VCF holding a single record, so that record is the only data for the gene.
   */
  private static GeneCall callSingleRecord(TestInfo testInfo, String gene, String record, boolean findCombinations)
      throws Exception {
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("single-record.vcf");
    Files.writeString(vcfFile, """
        ##fileformat=VCFv4.2
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_1
        %s
        """.formatted(record));
    Result result = new TestVcfBuilder(testInfo).getMatcher(findCombinations, true, false)
        .call(new VcfFile(vcfFile), null);
    return result.getGeneCalls().stream()
        .filter(gc -> gc.getGene().equals(gene))
        .findFirst()
        .orElseThrow();
  }

  private static List<String> callNames(GeneCall geneCall) {
    List<String> names = new ArrayList<>();
    geneCall.getDiplotypes().forEach(d -> names.add("diplotype: " + d.getName()));
    geneCall.getHaplotypeMatches().forEach(h -> names.add("haplotype: " + h.getName()));
    return names;
  }

  private static final List<String> SINGLE_ALLELE_GTS = List.of("1", "1|.", ".|1", "1/.", "./1");

  /**
   * DPYD and RYR1 (lowest-function genes) are on diploid chromosomes: a single known allele must never be reported
   * as a haploid match or as two copies of the same allele, even when it is the only record for the gene.
   * However the single allele is written, the call is the same.
   */
  @Test
  void testLowestFunctionGeneSingleAlleleOnlyRecord(TestInfo testInfo) throws Exception {
    // record -> gene, expected call
    Map<String, List<String>> records = Map.of(
        "chr1\t97573863\trs56038477\tC\tT\t.\tPASS\t.\tGT\t",
        List.of("DPYD", "diplotype: Reference/c.1129-5923C>G, c.1236G>A (HapB3)"),
        "chr1\t97579893\trs75017182\tG\tC\t.\tPASS\t.\tGT\t",
        List.of("DPYD", "diplotype: Reference/c.1129-5923C>G"),
        "chr1\t97450058\trs3918290\tC\tT\t.\tPASS\t.\tGT\t",
        List.of("DPYD", "diplotype: c.1905+1G>A (*2A)/g.97450058?"),
        "chr19\t38433867\trs193922744\tT\tG\t.\tPASS\t.\tGT\t",
        List.of("RYR1", "diplotype: c.38T>G/g.38433867?")
    );
    for (String record : records.keySet()) {
      String gene = records.get(record).get(0);
      for (String gt : SINGLE_ALLELE_GTS) {
        GeneCall geneCall = callSingleRecord(testInfo, gene, record + gt, false);
        assertEquals(List.of(records.get(record).get(1)), callNames(geneCall), record + gt);
        // however it is written, only one of the two alleles is known
        assertEquals(List.of("Genotype based on input from a single chromosome."),
            geneCall.getWarnings().stream()
                .filter(w -> w.getName().equals("single-chromosome"))
                .map(MessageAnnotation::getMessage)
                .toList(), record + gt);
      }
    }
  }

  /**
   * A single allele among diploid reference positions is called the same way however it is written.
   */
  @Test
  void testLowestFunctionGeneSingleAlleleAmongReference(TestInfo testInfo) throws Exception {
    for (String gt : SINGLE_ALLELE_GTS) {
      TestVcfBuilder dpydBuilder = new TestVcfBuilder(testInfo)
          .forGene("DPYD");
      Path vcfFile = dpydBuilder
          .variationAsIs("DPYD", "rs3918290", gt, "C", "T")
          .generate();
      Result result = dpydBuilder.getMatcher(false, true, false).call(new VcfFile(vcfFile), null);
      assertEquals(List.of("diplotype: c.1905+1G>A (*2A)/g.97450058?"),
          callNames(result.getGeneCalls().stream().filter(gc -> gc.getGene().equals("DPYD")).findFirst().orElseThrow()),
          "DPYD GT=" + gt);

      TestVcfBuilder ryr1Builder = new TestVcfBuilder(testInfo)
          .forGene("RYR1");
      vcfFile = ryr1Builder
          .variationAsIs("RYR1", "rs193922744", gt, "T", "G")
          .generate();
      result = ryr1Builder.getMatcher(false, true, false).call(new VcfFile(vcfFile), null);
      assertEquals(List.of("diplotype: c.38T>G/g.38433867?"),
          callNames(result.getGeneCalls().stream().filter(gc -> gc.getGene().equals("RYR1")).findFirst().orElseThrow()),
          "RYR1 GT=" + gt);
    }
  }

  /**
   * In combination (research) mode, a single allele is reported with the other allele unknown.
   */
  @Test
  void testSingleAltAlleleOnAutosomeWithCombinations(TestInfo testInfo) throws Exception {
    for (String gt : SINGLE_ALLELE_GTS) {
      GeneCall geneCall = callSingleRecord(testInfo, "TPMT",
          "chr6\t18130687\trs1142345\tT\tC\t.\tPASS\t.\tGT\t" + gt, true);
      assertEquals(List.of("diplotype: *3A/g.18130687?", "diplotype: *3C/g.18130687?"), callNames(geneCall),
          "only record, GT=" + gt);

      TestVcfBuilder vcfBuilder = new TestVcfBuilder(testInfo)
          .forGene("TPMT");
      Path vcfFile = vcfBuilder
          .variationAsIs("TPMT", "rs1142345", gt, "T", "C")
          .generate();
      Result result = vcfBuilder.getMatcher(true, true, false).call(new VcfFile(vcfFile), null);
      assertEquals(List.of("diplotype: *3C/g.18130687?"),
          callNames(result.getGeneCalls().stream().filter(gc -> gc.getGene().equals("TPMT")).findFirst().orElseThrow()),
          "among reference, GT=" + gt);
    }
  }


  private static GeneCall callG6pd(TestVcfBuilder vcfBuilder, String gt, boolean findCombinations) throws Exception {
    Path vcfFile = vcfBuilder
        .variationAsIs("G6PD", "rs1050828", gt, "C", "T")
        .generate();
    Result result = vcfBuilder.getMatcher(findCombinations, true, false).call(new VcfFile(vcfFile), null);
    return result.getGeneCalls().stream()
        .filter(gc -> gc.getGene().equals("G6PD"))
        .findFirst()
        .orElseThrow();
  }

  /**
   * A genotype with more than two alleles cannot be interpreted.  If any of them is a variant the gene is not called;
   * if not, it is a missing position.
   */
  @Test
  void testMoreThanTwoAlleles(TestInfo testInfo) throws Exception {
    // record -> gene
    Map<String, String> records = Map.of(
        "chr1\t97450058\trs3918290\tC\tT\t.\tPASS\t.\tGT\t", "DPYD",
        "chr10\t94781859\trs4244285\tG\tA\t.\tPASS\t.\tGT\t", "CYP2C19",
        "chrX\t154536002\trs1050828\tC\tT\t.\tPASS\t.\tGT\t", "G6PD"
    );
    for (boolean findCombinations : List.of(false, true)) {
      for (String record : records.keySet()) {
        String gene = records.get(record);
        for (String gt : List.of("0/1/1", "0/0/1", "././1", "1|1|0", "1/1/1/1")) {
          GeneCall geneCall = callSingleRecord(testInfo, gene, record + gt, findCombinations);
          assertEquals(List.of(), callNames(geneCall), gene + ", GT=" + gt);
          assertEquals(List.of("unsupported-genotype"), noteNames(geneCall), gene + ", GT=" + gt);
        }
        // nothing but reference: same as having no record for the position
        for (String gt : List.of("0/0/0", "././0")) {
          GeneCall geneCall = callSingleRecord(testInfo, gene, record + gt, findCombinations);
          assertEquals(List.of(), callNames(geneCall), gene + ", GT=" + gt);
          assertEquals(List.of(), noteNames(geneCall), gene + ", GT=" + gt);
        }
      }
    }
  }

  /**
   * The PharmCAT preprocessor writes a genotype with more than two alleles, and sets a filter, when it cannot combine
   * the records for a position.  The filter is for the record, so it says nothing about a sample with a usable
   * genotype.
   */
  @Test
  void testMoreThanTwoAllelesFromPreprocessor(TestInfo testInfo) throws Exception {
    String record = "chr1\t97450058\trs3918290\tC\tT\t.\tPCATxCONFLICT\t.\tGT\t";
    GeneCall geneCall = callSingleRecord(testInfo, "DPYD", record + "1/1/.", false);
    assertEquals(List.of(), callNames(geneCall));
    assertEquals(List.of("Cannot call DPYD - found a genotype with more than two alleles at chr1:97450058 " +
            "(GT=1/1/., from records for the position that the PharmCAT preprocessor could not combine), and only 1 " +
            "or 2 are supported"),
        geneCall.getWarnings().stream()
            .filter(m -> m.getName().equals("unsupported-genotype"))
            .map(MessageAnnotation::getMessage)
            .toList());

    geneCall = callSingleRecord(testInfo, "DPYD", record + "0/1", false);
    assertEquals(List.of(), noteNames(geneCall));
    assertFalse(callNames(geneCall).isEmpty());
  }

  /**
   * A record given again with a usable genotype does not replace a genotype with more than two alleles: the genotypes
   * are not the same, so the gene is not called.
   */
  @Test
  void testMoreThanTwoAllelesThenDuplicate(TestInfo testInfo) throws Exception {
    String record = "chr1\t97450058\trs3918290\tC\tT\t.\tPASS\t.\tGT\t";
    GeneCall geneCall = callSingleRecord(testInfo, "DPYD", record + "0/1/1\n" + record + "0/1", false);
    assertEquals(List.of("unsupported-genotype"), noteNames(geneCall));
    assertEquals(List.of(), callNames(geneCall));

    record = "chrX\t154536002\trs1050828\tC\tT\t.\tPASS\t.\tGT\t";
    for (String gt : List.of("./0", "0|.")) {
      geneCall = callSingleRecord(testInfo, "G6PD", record + "0/1/1\n" + record + gt, false);
      assertEquals(List.of("unsupported-genotype"), noteNames(geneCall), gt);
      assertEquals(List.of(), callNames(geneCall), gt);
    }
  }

  /**
   * The PharmCAT preprocessor's output can have another record after one with a genotype it could not combine: an
   * INDEL record (bcftools does not join it with a SNP record) or a non-PGx record.  Neither undoes the genotype.
   */
  @Test
  void testMoreThanTwoAllelesFromPreprocessorThenOtherRecord(TestInfo testInfo) throws Exception {
    String conflict = "chr1\t97450058\trs3918290\tC\tT\t.\tPCATxCONFLICT;PCATxDUPLICATE\t.\tGT\t1/1/.\n";
    for (String filter : List.of("PASS", "PCATxALT")) {
      GeneCall geneCall = callSingleRecord(testInfo, "DPYD",
          conflict + "chr1\t97450058\trs3918290\tC\tCA\t.\t" + filter + "\t.\tGT\t0/1", false);
      assertEquals(List.of("unsupported-genotype"), noteNames(geneCall), filter);
      assertEquals(List.of(), callNames(geneCall), filter);
    }
  }


  /**
   * A record given more than once (same position, REF and ALT) gets the same call as the PharmCAT preprocessor's output
   * for it.  Each case is the sample's genotypes in the records, in order, and the genotype the preprocessor (with
   * bcftools 1.25) wrote for them, in a record with the PCATxCONFLICT and PCATxDUPLICATE filters.
   */
  @Test
  void testRepeatedRecordSameAsPreprocessor(TestInfo testInfo) throws Exception {
    // genotypes in the repeated records, in order, then the genotype in the preprocessor's output
    List<String[]> cases = List.of(
        new String[] { "0/1", "0/1", "0/1" },
        new String[] { "0/1", "1/0", "0/1" },
        new String[] { "0/1", "0|1", "0/1" },
        new String[] { "0|1", "1|0", "1/./." },
        new String[] { "0/1", "1/1", "1/1/." },
        new String[] { "./.", "0/1", "0/1" },
        new String[] { "0/1", "./.", "0/1" },
        new String[] { "./0", "0/1", "1/./." },
        new String[] { "0/1", "./0", "1/./." },
        new String[] { "0/0", "0/.", "0/./." },
        new String[] { "0/0", "0", "0/./." },
        new String[] { "1", "1/.", "1/./." },
        new String[] { "0/0", "0/0", "0/0" },
        new String[] { "0/0", "0/1", "1/./." },
        new String[] { "0|1", "0|1", "0|1" },
        new String[] { "1|.", ".|1", "1/./." },
        new String[] { "./0", "./0", "./0" },
        new String[] { "0/.", "./0", "0/." },
        new String[] { "0/0", "0/.", "0/1", "1/./." },
        new String[] { "0/1", "./.", "1/1", "1/1/." }
    );
    List<String[]> chrXCases = List.of(
        new String[] { "1", "1", "1" },
        new String[] { "1", "0", "1/./." },
        new String[] { "0", "0/0", "0/./." },
        new String[] { "./0", "0/1", "1/./." },
        new String[] { "0/1", "0/1", "0/1" },
        new String[] { ".", "1", "1" },
        new String[] { "0/0", "0/.", "0/./." },
        new String[] { "0", "0", "0" },
        new String[] { "0/1", "1/1", "1/1/." },
        new String[] { "1", "1/.", "1/./." }
    );
    Map<String, List<String[]>> casesByGene = Map.of("DPYD", cases, "G6PD", chrXCases);
    Map<String, String> recordByGene = Map.of(
        "DPYD", "chr1\t97450058\trs3918290\tC\tT\t.\t%s\t.\tGT\t",
        "G6PD", "chrX\t154536002\trs1050828\tC\tT\t.\t%s\t.\tGT\t");
    for (String gene : casesByGene.keySet()) {
      String record = recordByGene.get(gene);
      for (String[] c : casesByGene.get(gene)) {
        StringBuilder repeated = new StringBuilder();
        for (int x = 0; x < c.length - 1; x += 1) {
          if (x > 0) {
            repeated.append("\n");
          }
          repeated.append(record.formatted("PASS")).append(c[x]);
        }
        String preprocessedGt = c[c.length - 1];
        String desc = gene + " " + String.join(" + ", Arrays.copyOf(c, c.length - 1)) + " -> " + preprocessedGt;

        GeneCall fromRepeated = callSingleRecord(testInfo, gene, repeated.toString(), false);
        GeneCall fromPreprocessed = callSingleRecord(testInfo, gene,
            record.formatted("PCATxCONFLICT;PCATxDUPLICATE") + preprocessedGt, false);
        assertEquals(callNames(fromPreprocessed), callNames(fromRepeated), desc);

        boolean notCalled = preprocessedGt.split("[/|]").length > 2 &&
            Arrays.stream(preprocessedGt.split("[/|]")).anyMatch(a -> !a.equals("0") && !a.equals("."));
        assertEquals(notCalled ? List.of("conflicting-records") : List.of(), noteNames(fromRepeated), desc);
      }
    }
  }


  /**
   * Records at the same position for different ALT alleles cannot be combined without the PharmCAT preprocessor, so
   * the gene is not called if the sample has a genotype in more than one of them.
   */
  @Test
  void testRecordsForDifferentAlts(TestInfo testInfo) throws Exception {
    String recordT = "chr1\t97450058\trs3918290\tC\tT\t.\tPASS\t.\tGT\t";
    String recordA = "chr1\t97450058\trs3918290\tC\tA\t.\tPASS\t.\tGT\t";
    List<String> calledFromT = callNames(callSingleRecord(testInfo, "DPYD", recordT + "0/1", false));
    assertFalse(calledFromT.isEmpty());

    for (String[] gts : List.of(new String[] { "0/1", "0/1" }, new String[] { "0/0", "0/0" },
        new String[] { "0/1", "0/." })) {
      String desc = String.join(" + ", gts);
      GeneCall geneCall = callSingleRecord(testInfo, "DPYD", recordT + gts[0] + "\n" + recordA + gts[1], false);
      assertEquals(List.of(), callNames(geneCall), desc);
      assertEquals(List.of("conflicting-records"), noteNames(geneCall), desc);
    }

    // a sample that is missing in all but one of them is called from that one, whichever it is
    GeneCall geneCall = callSingleRecord(testInfo, "DPYD", recordT + "0/1\n" + recordA + "./.", false);
    assertEquals(calledFromT, callNames(geneCall));
    assertEquals(List.of(), noteNames(geneCall));
    geneCall = callSingleRecord(testInfo, "DPYD", recordA + "./.\n" + recordT + "0/1", false);
    assertEquals(calledFromT, callNames(geneCall));
    assertEquals(List.of(), noteNames(geneCall));
  }

  /**
   * bcftools does not join a SNP record with an INDEL record, so the PharmCAT preprocessor's output can have both at
   * a position, and the first one is used.
   */
  @Test
  void testSnpAndIndelRecords(TestInfo testInfo) throws Exception {
    String recordT = "chr1\t97450058\trs3918290\tC\tT\t.\tPASS\t.\tGT\t";
    String recordCa = "chr1\t97450058\trs3918290\tC\tCA\t.\tPASS\t.\tGT\t";
    List<String> calledFromT = callNames(callSingleRecord(testInfo, "DPYD", recordT + "0/1", false));
    assertFalse(calledFromT.isEmpty());

    GeneCall geneCall = callSingleRecord(testInfo, "DPYD", recordT + "0/1\n" + recordCa + "0/1", false);
    assertEquals(calledFromT, callNames(geneCall));
    assertEquals(List.of(), noteNames(geneCall));
  }

  /**
   * Gets the names of the gene's notes, apart from the one about AMP Tier 1 positions (which a single record always
   * gets).
   */
  private static List<String> noteNames(GeneCall geneCall) {
    return geneCall.getWarnings().stream()
        .map(MessageAnnotation::getName)
        .filter(n -> !n.equals("missing-amp1-position"))
        .toList();
  }

  /**
   * A haploid sample that matches several alleles gets one haploid candidate per allele, not pairs of them.
   */
  @Test
  void testHaploidOnChrXWithSeveralMatches(TestInfo testInfo) throws Exception {
    GeneCall geneCall = callSingleRecord(testInfo, "G6PD", "chrX\t154536002\trs1050828\tC\tT\t.\tPASS\t.\tGT\t1",
        false);
    assertEquals(List.of("diplotype: 202G>A_376A>G_1264C>G", "diplotype: A- 202A_376G", "diplotype: Asahi",
        "diplotype: Hechi"), callNames(geneCall).stream().sorted().toList());
    for (DiplotypeMatch dm : geneCall.getDiplotypes()) {
      assertNull(dm.getHaplotype2());
    }
  }

  /**
   * chrX with a mix of haploid and two-allele genotypes is not called: there is no way to tell if the sample has one
   * or two copies of chrX.
   */
  @Test
  void testMixedPloidyOnChrXIsNotCalled(TestInfo testInfo) throws Exception {
    for (boolean findCombinations : List.of(false, true)) {
      // haploid among diploid
      for (String gt : List.of("1", "0")) {
        GeneCall geneCall = callG6pd(new TestVcfBuilder(testInfo).forGene("G6PD").female(), gt, findCombinations);
        assertEquals(List.of(), callNames(geneCall), "female, GT=" + gt);
        assertEquals(List.of("mixed-ploidy"), geneCall.getWarnings().stream().map(MessageAnnotation::getName).toList());
      }
      // diploid among haploid
      for (String gt : List.of("./1", "1/.", "1|.", ".|1", "./0", "0/1", "1/1")) {
        GeneCall geneCall = callG6pd(new TestVcfBuilder(testInfo).forGene("G6PD").male(), gt, findCombinations);
        assertEquals(List.of(), callNames(geneCall), "male, GT=" + gt);
        assertEquals(List.of("mixed-ploidy"), geneCall.getWarnings().stream().map(MessageAnnotation::getName).toList());
      }
    }
  }

  /**
   * A haploid genotype among two-allele genotypes on a chromosome that always has two copies is handled like a partial
   * genotype: a variant allele ({@code 1}) like {@code 1/.}, and a reference allele ({@code 0}) like {@code 0/.}, a
   * missing position.
   */
  @Test
  void testHaploidOnAutosomeAmongDiploid(TestInfo testInfo) throws Exception {
    for (String gt : List.of("1", "1/.")) {
      GeneCall geneCall = callAmongReference(testInfo, "TPMT", "rs1142345", gt, "T", "C", false);
      assertEquals(List.of(), callNames(geneCall), "TPMT, GT=" + gt);
      assertEquals(List.of("Cannot call TPMT - only one allele is known at chr6:18130687 (GT=" + gt +
          "); two alleles are needed at every position"), noteMessages(geneCall, "partial-genotype"), "TPMT, GT=" + gt);
      assertEquals(List.of(), noteMessages(geneCall, "mixed-ploidy"), "TPMT, GT=" + gt);
    }
    for (String gt : List.of("0", "0/.")) {
      GeneCall geneCall = callAmongReference(testInfo, "TPMT", "rs1142345", gt, "T", "C", false);
      assertEquals(List.of("diplotype: *1/*1"), callNames(geneCall), "TPMT, GT=" + gt);
      assertEquals(List.of(), noteMessages(geneCall, "mixed-ploidy"), "TPMT, GT=" + gt);
      assertEquals(List.of(), noteMessages(geneCall, "partial-genotype"), "TPMT, GT=" + gt);
      assertEquals(List.of(), noteMessages(geneCall, "single-chromosome"), "TPMT, GT=" + gt);
    }

    // gene, combinations -> rsid, ref, alt, call for 1, call for 0
    Map<List<Object>, List<String>> called = Map.of(
        List.of("DPYD", false), List.of("rs3918290", "C", "T",
            "diplotype: c.1905+1G>A (*2A)/g.97450058?", "diplotype: Reference/Reference"),
        List.of("RYR1", false), List.of("rs193922744", "T", "G",
            "diplotype: c.38T>G/g.38433867?", "diplotype: Reference/Reference"),
        List.of("TPMT", true), List.of("rs1142345", "T", "C",
            "diplotype: *3C/g.18130687?", "diplotype: *1/*1")
    );
    for (List<Object> key : called.keySet()) {
      String gene = (String)key.get(0);
      boolean findCombinations = (Boolean)key.get(1);
      List<String> v = called.get(key);
      for (String gt : List.of("1", "0")) {
        String desc = gene + ", GT=" + gt + ", combinations=" + findCombinations;
        GeneCall geneCall = callAmongReference(testInfo, gene, v.get(0), gt, v.get(1), v.get(2), findCombinations);
        assertEquals(List.of(v.get(gt.equals("1") ? 3 : 4)), callNames(geneCall), desc);
        assertEquals(List.of(), noteMessages(geneCall, "mixed-ploidy"), desc);
        // a haploid reference is a missing position, so the call is not based on it
        assertEquals(gt.equals("1") ? List.of("Genotype based on input from a single chromosome.") : List.of(),
            noteMessages(geneCall, "single-chromosome"), desc);
      }
    }
  }

  private static GeneCall callAmongReference(TestInfo testInfo, String gene, String rsid, String gt, String ref,
      String alt, boolean findCombinations) throws Exception {
    TestVcfBuilder vcfBuilder = new TestVcfBuilder(testInfo).forGene(gene);
    Path vcfFile = vcfBuilder
        .variationAsIs(gene, rsid, gt, ref, alt)
        .generate();
    Result result = vcfBuilder.getMatcher(findCombinations, true, false).call(new VcfFile(vcfFile), null);
    return result.getGeneCalls().stream()
        .filter(gc -> gc.getGene().equals(gene))
        .findFirst()
        .orElseThrow();
  }

  private static List<String> noteMessages(GeneCall geneCall, String name) {
    return geneCall.getWarnings().stream()
        .filter(w -> w.getName().equals(name))
        .map(MessageAnnotation::getMessage)
        .toList();
  }

  /**
   * chrX is diploid when every genotype has two alleles: a partial genotype is then handled as on an autosome.
   */
  @Test
  void testPartialOnDiploidChrX(TestInfo testInfo) throws Exception {
    for (String gt : List.of("./1", "1/.", "1|.", ".|1")) {
      GeneCall geneCall = callG6pd(new TestVcfBuilder(testInfo).forGene("G6PD").female(), gt, false);
      assertEquals(List.of(), callNames(geneCall), "default, GT=" + gt);
      assertEquals(List.of("Cannot call G6PD - only one allele is known at chrX:154536002 (GT=" + gt +
          "); two alleles are needed at every position"), noteMessages(geneCall, "partial-genotype"), "GT=" + gt);
      assertEquals(List.of("partial-genotype"), noteNames(geneCall), "default, GT=" + gt);

      geneCall = callG6pd(new TestVcfBuilder(testInfo).forGene("G6PD").female(), gt, true);
      assertEquals(List.of("diplotype: Asahi/g.154536002?"), callNames(geneCall), "research, GT=" + gt);
      assertEquals(List.of("single-chromosome"), noteNames(geneCall), "research, GT=" + gt);
    }
  }

  /**
   * A lone reference allele on a diploid chrX is discarded as a missing position, like on an autosome.
   */
  @Test
  void testPartialReferenceOnDiploidChrX(TestInfo testInfo) throws Exception {
    for (String gt : List.of("./0", "0/.", "0|.", ".|0")) {
      for (boolean findCombinations : List.of(false, true)) {
        GeneCall geneCall = callG6pd(new TestVcfBuilder(testInfo).forGene("G6PD").female(), gt, findCombinations);
        assertEquals(List.of("diplotype: B (reference)/B (reference)"), callNames(geneCall),
            "GT=" + gt + ", findCombinations=" + findCombinations);
        assertEquals(List.of(), geneCall.getWarnings());
      }
    }
  }

  /**
   * A partial genotype that is the only record on chrX is diploid, not haploid.
   */
  @Test
  void testPartialOnlyRecordOnChrX(TestInfo testInfo) throws Exception {
    for (String gt : List.of("./1", "1/.", "1|.", ".|1")) {
      String record = "chrX\t154536002\trs1050828\tC\tT\t.\tPASS\t.\tGT\t" + gt;
      assertEquals(List.of(), callNames(callSingleRecord(testInfo, "G6PD", record, false)), "default, GT=" + gt);
      assertEquals(List.of("diplotype: 202G>A_376A>G_1264C>G/g.154536002?", "diplotype: A- 202A_376G/g.154536002?",
              "diplotype: Asahi/g.154536002?", "diplotype: Hechi/g.154536002?"),
          callNames(callSingleRecord(testInfo, "G6PD", record, true)), "research, GT=" + gt);
    }
  }


  static List<String> printMatches(GeneCall geneCall) {
    List<String> names = new ArrayList<>();
    for (DiplotypeMatch d : geneCall.getDiplotypes()) {
      if (d.getHaplotype1() instanceof CombinationMatch && d.getHaplotype2() instanceof CombinationMatch) {
        System.out.println(d.getName());
      } else {
        System.out.println(d.getName() + " (" + d.getScore() + ": " + d.getHaplotype1().getHaplotype().getScore() +
            " / " + Objects.requireNonNull(d.getHaplotype2()).getHaplotype().getScore() + ")");
      }
      names.add(d.getName());
    }
    return names;
  }
}
